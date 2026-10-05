#!/usr/bin/env python3
"""
resolve_donor_taxonomy_ncbi.py
--------------------------------
Queries NCBI Taxonomy for each unique donor genus found by
extract_donor_genus.py, resolving the full lineage (superkingdom -> genus).

Caches results locally (ncbi_taxonomy_cache.json) so re-running only
queries genera not already resolved - safe to interrupt and resume.
"""

import json
import os
import time
import pandas as pd
from Bio import Entrez

# --- REQUIRED: fill these in before running ---
Entrez.email = "kilianklages@icloud.com"   # <-- NCBI requires this, not optional
Entrez.api_key = None                      # <-- optional: your NCBI API key, raises rate limit 3->10 req/sec

INPUT_COUNTS = "donor_genus_counts.csv"
CACHE_FILE   = "ncbi_taxonomy_cache.json"
OUTPUT_CSV   = "donor_genus_taxonomy.csv"

SLEEP_SEC = 0.34 if Entrez.api_key is None else 0.11  # respects NCBI rate limits

WANTED_RANKS = ["superkingdom", "phylum", "class", "order", "family", "genus"]


def load_cache():
    if os.path.exists(CACHE_FILE):
        with open(CACHE_FILE) as f:
            return json.load(f)
    return {}


def save_cache(cache):
    with open(CACHE_FILE, "w") as f:
        json.dump(cache, f, indent=2)


def query_taxon(name):
    """Returns a dict of {rank: name, ...} plus TaxID and matched scientific name, or an error status."""
    try:
        handle = Entrez.esearch(db="taxonomy", term=f"{name}[Scientific Name]")
        record = Entrez.read(handle)
        handle.close()
        time.sleep(SLEEP_SEC)

        if not record["IdList"]:
            return {"Query_Status": "not_found"}

        taxid = record["IdList"][0]
        handle = Entrez.efetch(db="taxonomy", id=taxid, retmode="xml")
        tax_record = Entrez.read(handle)
        handle.close()
        time.sleep(SLEEP_SEC)

        entry = tax_record[0]
        lineage = {lin["Rank"]: lin["ScientificName"] for lin in entry.get("LineageEx", [])}
        # The queried taxon itself may itself be one of the wanted ranks (e.g. genus)
        if entry.get("Rank") in WANTED_RANKS:
            lineage[entry["Rank"]] = entry["ScientificName"]

        result = {"TaxID": taxid, "Matched_Name": entry["ScientificName"], "Query_Status": "resolved"}
        for rank in WANTED_RANKS:
            result[rank] = lineage.get(rank, "")
        return result

    except Exception as e:
        return {"Query_Status": f"error: {e}"}


def main():
    if Entrez.email == "YOUR_EMAIL@example.com":
        raise SystemExit("❌ Set Entrez.email to your real email address before running (NCBI requirement).")

    print(f"Loading {INPUT_COUNTS}...")
    counts = pd.read_csv(INPUT_COUNTS)
    genera = counts["Donor_Genus"].dropna().unique().tolist()
    print(f"  -> {len(genera)} unique genera to resolve.")

    cache = load_cache()
    print(f"  -> {len(cache)} already cached from a previous run.")

    for i, genus in enumerate(genera, 1):
        if genus in cache:
            continue
        print(f"  [{i}/{len(genera)}] Querying NCBI for: {genus}")
        cache[genus] = query_taxon(genus)
        save_cache(cache)  # save incrementally, safe to Ctrl+C and resume

    rows = []
    for genus in genera:
        row = {"Donor_Genus": genus}
        row.update(cache.get(genus, {"Query_Status": "missing_from_cache"}))
        rows.append(row)

    result_df = pd.DataFrame(rows)
    result_df = counts.merge(result_df, on="Donor_Genus", how="left")
    result_df.to_csv(OUTPUT_CSV, index=False)
    print(f"\n✅ Full taxonomy table saved to: {OUTPUT_CSV}")

    print("\nQuery status breakdown:")
    print(result_df["Query_Status"].value_counts().to_string())

    not_found = result_df[result_df["Query_Status"] != "resolved"]
    if len(not_found) > 0:
        print(f"\n⚠️  {len(not_found)} genus/genera could not be resolved:")
        print(not_found[["Donor_Genus", "Example_Raw_Name", "Query_Status"]].to_string(index=False))


if __name__ == "__main__":
    main()
