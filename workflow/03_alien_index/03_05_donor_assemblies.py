#!/usr/bin/env python3
import pandas as pd
import requests
import time
import threading
from concurrent.futures import ThreadPoolExecutor, as_completed
from Bio import Entrez

# --- CONFIGURATION ---
CLEAN_HGT_FILE  = 'hgt_candidates_final_clean_final.csv'
OUT_FILE        = 'global_donor_species_summary.csv'
Entrez.email    = "kilianklages@icloud.com"
DATASETS_API    = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{taxon}/dataset_report"
SLEEP           = 0.4    # per-thread sleep; 5 threads = ~2 req/s per thread, well under NCBI limit
MAX_RETRY       = 3
MAX_WORKERS     = 5      # NCBI allows ~10 req/s with API key; 5 threads is safe without one
print_lock      = threading.Lock()

# --- RETRY WRAPPER ---
def entrez_fetch(func, *args, **kwargs):
    for attempt in range(MAX_RETRY):
        try:
            result = func(*args, **kwargs)
            time.sleep(SLEEP)
            return result
        except Exception as e:
            if "429" in str(e) or "Too Many" in str(e):
                wait = SLEEP * (2 ** (attempt + 1))
                time.sleep(wait)
            else:
                raise
    raise RuntimeError(f"Failed after {MAX_RETRY} retries")

# --- KINGDOM LOOKUP ---
def get_kingdom(txid):
    """Walk the NCBI lineage and return domain/kingdom, handling new NCBI rank names."""
    try:
        handle = entrez_fetch(Entrez.efetch, db="taxonomy", id=txid, retmode="xml")
        records = Entrez.read(handle)
        handle.close()

        lineage = records[0].get("LineageEx", [])
        domain, kingdom = None, None
        for taxon in lineage:
            rank = taxon.get("Rank", "")
            name = taxon.get("ScientificName", "")
            if rank in ("superkingdom", "domain"):
                domain = name
            elif rank == "kingdom":
                kingdom = name

        # Bacteria/Archaea: domain is sufficient, skip noisy kingdom rank (e.g. Bacillati)
        if domain in ("Bacteria", "Archaea"):
            return domain
        # Eukaryota: use kingdom rank (Fungi, Viridiplantae, Metazoa...)
        if kingdom:
            return kingdom
        # Stramenopiles, Alveolata etc. have no kingdom rank — return domain
        if domain == "Eukaryota":
            return "Eukaryota"
        return domain or "Unknown"

    except Exception:
        return "Lookup Error"

import re

# --- ASSEMBLY LOOKUP ---
def get_best_assembly(species_name):
    def fetch_taxid(term):
        try:
            handle = entrez_fetch(Entrez.esearch, db="taxonomy", term=term)
            record = Entrez.read(handle)
            handle.close()
            return record['IdList']
        except Exception:
            return []

    # 1st Try: Strict Scientific Name
    id_list = fetch_taxid(f"{species_name}[Scientific Name]")
    
    # 2nd Try: Broad Organism search (catches MAGs like 'Micromonosporaceae bacterium')
    if not id_list:
        id_list = fetch_taxid(f"{species_name}[Organism]")
        
    # 3rd Try: Strip strain IDs (e.g., "Micromonospora sp. DSM 115978" -> "Micromonospora sp.")
    if not id_list and " sp. " in species_name:
        generic_sp = re.sub(r' sp\..*', ' sp.', species_name)
        id_list = fetch_taxid(f"{generic_sp}[Organism]")

    if not id_list:
        return "No Taxonomy Found", "No", "No Match", "Unknown"

    # If multiple taxids, pick the bacterial one
    txid = None
    if len(id_list) == 1:
        txid = id_list[0]
    else:
        for candidate in id_list:
            k = get_kingdom(candidate)
            if k == "Bacteria":
                txid = candidate
                break
        if txid is None:
            txid = id_list[0]

    # Get kingdom from lineage
    kingdom = get_kingdom(txid)

    # Search tiers for the best assembly
    tiers = [
        {"filters.reference_only": "true",  "filters.assembly_source": "refseq", "label": "Reference/Representative"},
        {"filters.reference_only": "false", "filters.assembly_source": "refseq", "label": "Fallback (best RefSeq)"},
        {"filters.reference_only": "false",                                       "label": "Fallback (any)"},
    ]
    
    for tier in tiers:
        label = tier.pop("label")
        params = {**tier, "page_size": 1, "returned_content": "COMPLETE"}
        try:
            r = requests.get(
                DATASETS_API.format(taxon=txid),
                params=params,
                headers={"Accept": "application/json"},
                timeout=10
            )
            time.sleep(SLEEP)
            if r.status_code == 200:
                reports = r.json().get("reports", [])
                if reports:
                    return reports[0]["accession"], "Yes", label, kingdom
        except Exception:
            continue

    return "No Assembly Found", "No", "N/A", kingdom


# --- WORKER ---
def process_row(args):
    idx, species_name, total = args
    result = get_best_assembly(species_name)
    with print_lock:
        if (idx + 1) % 50 == 0:
            print(f"  -> Queried {idx + 1}/{total} species...")
    return idx, result

# --- LOAD & PROCESS ---
print(f"Loading clean HGT candidates from {CLEAN_HGT_FILE}...")
hgt = pd.read_csv(CLEAN_HGT_FILE)
hgt['genome'] = hgt['qseqid'].astype(str).str.split('|').str[0]

print("Extracting exact species names from protein titles...")
hgt['exact_donor'] = hgt['top_out_stitle'].str.extract(r'\[([^\]]+)\]$')
hgt['exact_donor'] = hgt['exact_donor'].fillna(hgt['top_out_sscinames'])
hgt['exact_donor'] = hgt['exact_donor'].str.replace("MULTISPECIES: ", "").str.replace("unclassified ", "")

print("Aggregating data by exact donor species...")
summary = hgt.groupby('exact_donor').agg(
    Total_Genes=('qseqid', 'count'),
    Unique_Frankia_Hosts=('genome', 'nunique')
).reset_index().sort_values('Total_Genes', ascending=False)
print(f"Found {len(summary)} unique donor species.")

# --- PARALLEL QUERY ---
print(f"Querying NCBI for assemblies + kingdom ({MAX_WORKERS} threads)...")
total = len(summary)
results = {}

with ThreadPoolExecutor(max_workers=MAX_WORKERS) as executor:
    futures = {
        executor.submit(process_row, (i, row['exact_donor'], total)): i
        for i, (_, row) in enumerate(summary.iterrows())
    }
    for future in as_completed(futures):
        idx, result = future.result()
        results[idx] = result

# Reassemble in order
gcf_list, avail_list, tier_list, kingdom_list = [], [], [], []
for i in range(total):
    acc, avail, tier, kingdom = results[i]
    gcf_list.append(acc)
    avail_list.append(avail)
    tier_list.append(tier)
    kingdom_list.append(kingdom)

summary['GCF_Accession']  = gcf_list
summary['Files_Available'] = avail_list
summary['Assembly_Tier']   = tier_list
summary['Kingdom']         = kingdom_list

summary.to_csv(OUT_FILE, index=False)
print(f"\n✅ Success! Saved to {OUT_FILE}")

# --- KINGDOM BREAKDOWN ---
print("\n" + "="*50)
print("KINGDOM BREAKDOWN")
print("="*50)
for kingdom, count in summary['Kingdom'].value_counts().items():
    print(f"  {kingdom:<25} {count}")
print("="*50)

non_bacteria = summary[~summary['Kingdom'].isin(['Bacteria', 'Archaea', 'Unknown', 'Lookup Error'])]
print(f"\n⚠️  Non-bacterial donors: {len(non_bacteria)}")
if len(non_bacteria) > 0:
    print(non_bacteria[['exact_donor', 'Kingdom', 'GCF_Accession']].to_string(index=False))

# --- TOP 15 ---
print("\n" + "="*110)
print("TOP 15 EXACT DONOR SPECIES TO THE FRANKIACEAE PANGENOME")
print("="*110)
print(f"{'Exact Species Name':<40} | {'Total Genes':<12} | {'# Hosts':<8} | {'GCF Accession':<20} | {'Kingdom':<15} | {'Tier'}")
print("-" * 110)
for _, row in summary.head(15).iterrows():
    name = str(row['exact_donor'])[:39]
    print(f"{name:<40} | {row['Total_Genes']:<12} | {row['Unique_Frankia_Hosts']:<8} | {row['GCF_Accession']:<20} | {row['Kingdom']:<15} | {row['Assembly_Tier']}")
print("="*110)
