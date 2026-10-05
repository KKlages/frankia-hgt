#!/usr/bin/env python3
"""
Streaming / chunked version of the Alien Index pipeline.

Why: the original script loads the entire BLAST TSV (potentially ~10^8-10^9
rows for a 27GB file) into memory as a pandas DataFrame, then makes several
full copies during ghost-hit filtering and ingroup/outgroup splitting. That's
what triggered the OOM kill at 128GB.

This version streams the file in chunks. All the row-level logic (ghost-hit
filtering, ingroup/outgroup classification) is unchanged and 100%
row-independent, so chunking it changes nothing about correctness. The only
thing that needs care is the per-hit AI score in step 7, which needs the
GLOBAL best ingroup bitscore per qseqid -- not knowable until the whole file
has been seen once. Hence two passes:

  Pass 1: stream chunks -> filter -> classify -> update a small running
          dict of {qseqid: best_ingroup_bitscore} and {qseqid: best_outgroup_bitscore}
          (and the top outgroup hit's metadata). This dict has one entry per
          UNIQUE query sequence (~a few million), not one per HSP (~10^8-10^9).

  Pass 2: stream chunks again -> filter -> classify -> for outgroup rows,
          compute AI_hit = bitscore - bs_ingroup[qseqid] using the dict
          finalized in pass 1 -> write matching rows to disk incrementally.

Memory footprint: O(chunk_size + number of unique qseqids), not O(total HSPs).
"""
import pandas as pd
import numpy as np
import gc
import os

# --- Config ---
BLAST_FILE   = "frankia_vs_combined_fast_v2.tsv"
MAPPING_FILE = "all_frankia_with_taxid.tsv"
OUT_FULL     = "alien_index_results_final.csv"
OUT_HGT      = "hgt_candidates_final_clean_final_test.csv"
OUT_ALL_HITS = "alien_index_all_hits.csv"

CHUNK_SIZE = 2_000_000   # rows per chunk; lower this if still tight on memory

INGROUP_TAXIDS  = r'\b(85013|1854)\b'
INGROUP_PATTERN = r'Frankia|Protofrankia|Parafrankia|Pseudofrankia'

cols = ['qseqid', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen',
        'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore',
        'staxids', 'sscinames', 'sskingdoms', 'stitle']

# only these are actually used downstream -- skip loading the rest
USE_COLS = ['qseqid', 'sseqid', 'pident', 'evalue', 'bitscore',
            'staxids', 'sscinames', 'stitle']

string_dtypes = {'qseqid': str, 'sseqid': str, 'staxids': str,
                  'sscinames': str, 'stitle': str}

# --- Load TaxID mapping (small file, fine in memory) ---
print("Loading TaxID mapping...")
map_df = pd.read_csv(MAPPING_FILE, sep='\t')
map_df['TaxID'] = pd.to_numeric(map_df['TaxID'], errors='coerce').fillna(-1).astype(int).astype(str)
taxid_map = dict(zip(map_df['Genome'].str.strip(), map_df['TaxID']))


def masked_substring_check(mask: np.ndarray, needle_arr: np.ndarray, haystack_arr: np.ndarray) -> np.ndarray:
    """Substring check restricted to masked rows; benchmarked faster than
    numpy.char.find (whose astype('U') conversion cost outweighs its gain)."""
    n = len(mask)
    result = np.zeros(n, dtype=bool)
    idx = np.flatnonzero(mask)
    if idx.size == 0:
        return result
    needles   = needle_arr[idx].tolist()
    haystacks = haystack_arr[idx].tolist()
    found = [nd in hs for nd, hs in zip(needles, haystacks)]
    result[idx] = found
    return result


def process_chunk(chunk: pd.DataFrame) -> pd.DataFrame:
    """Apply ghost-hit filtering + ingroup/outgroup classification to one chunk.
    Identical logic to the original script, just scoped to a chunk."""
    chunk['stitle']    = chunk['stitle'].fillna('').astype(str)
    chunk['staxids']   = chunk['staxids'].fillna('').astype(str)
    chunk['sscinames'] = chunk['sscinames'].fillna('').astype(str)
    chunk['sseqid']    = chunk['sseqid'].fillna('').astype(str)

    chunk['q_genome']    = chunk['qseqid'].str.split(r'\|').str[0]
    chunk['q_taxid']     = chunk['q_genome'].map(taxid_map).fillna('-1').astype(str)
    chunk['query_locus'] = chunk['qseqid'].str.split('|').str[-1].fillna('')

    self_exact = (chunk['qseqid'] == chunk['sseqid']).to_numpy()

    locus_mask  = (chunk['query_locus'].str.len() > 3).to_numpy()
    cross_locus = masked_substring_check(locus_mask, chunk['query_locus'].to_numpy(), chunk['stitle'].to_numpy())

    valid_taxid  = (chunk['q_taxid'] != '-1').to_numpy()
    q_tax_padded = (';' + chunk['q_taxid'] + ';').to_numpy()
    s_tax_padded = (';' + chunk['staxids'] + ';').to_numpy()
    cross_taxid  = masked_substring_check(valid_taxid, q_tax_padded, s_tax_padded)

    genome_mask = (chunk['q_genome'].str.len() > 3).to_numpy()
    cross_name  = masked_substring_check(genome_mask, chunk['q_genome'].to_numpy(), chunk['stitle'].to_numpy())

    to_drop = self_exact | cross_locus | cross_taxid | cross_name
    chunk = chunk[~to_drop].copy()

    taxid_match = chunk['staxids'].str.contains(INGROUP_TAXIDS, na=False, regex=True)
    name_match  = (
        chunk['sscinames'].str.contains(INGROUP_PATTERN, case=False, na=False, regex=True) |
        chunk['stitle'].str.contains(INGROUP_PATTERN, case=False, na=False, regex=True) |
        chunk['sseqid'].str.contains(INGROUP_PATTERN, case=False, na=False, regex=True)
    )
    chunk['is_ingroup'] = taxid_match | name_match
    return chunk


# =====================================================================
# PASS 1: stream the file once, accumulate per-qseqid best bitscores
# =====================================================================
print("PASS 1: scanning file to compute per-query best ingroup/outgroup bitscores...")

best_ingroup  = {}   # qseqid -> best ingroup bitscore
best_outgroup = {}   # qseqid -> best outgroup bitscore
best_out_row  = {}   # qseqid -> dict of top outgroup hit's metadata

reader = pd.read_csv(
    BLAST_FILE, sep='\t', header=None, names=cols, usecols=USE_COLS,
    dtype=string_dtypes, engine='c', on_bad_lines='skip', chunksize=CHUNK_SIZE
)

n_chunks = 0
for chunk in reader:
    n_chunks += 1
    chunk['pident']   = pd.to_numeric(chunk['pident'], errors='coerce', downcast='float')
    chunk['evalue']   = pd.to_numeric(chunk['evalue'], errors='coerce', downcast='float')
    chunk['bitscore'] = pd.to_numeric(chunk['bitscore'], errors='coerce', downcast='float')

    chunk = process_chunk(chunk)
    ingroup  = chunk[chunk['is_ingroup']]
    outgroup = chunk[~chunk['is_ingroup']]

    # merge this chunk's per-query max into the running dicts
    if len(ingroup):
        chunk_in_max = ingroup.groupby('qseqid', sort=False)['bitscore'].max()
        for qid, val in chunk_in_max.items():
            prev = best_ingroup.get(qid)
            if prev is None or val > prev:
                best_ingroup[qid] = val

    if len(outgroup):
        chunk_out_max = outgroup.groupby('qseqid', sort=False)['bitscore'].max()
        for qid, val in chunk_out_max.items():
            prev = best_outgroup.get(qid)
            if prev is None or val > prev:
                best_outgroup[qid] = val

        # track the single best outgroup hit (with metadata) per qseqid
        top_rows = (
            outgroup.sort_values('bitscore', ascending=False)
            .groupby('qseqid', sort=False)
            .first()[['sseqid', 'pident', 'evalue', 'bitscore', 'sscinames', 'stitle']]
        )
        for qid, row in top_rows.iterrows():
            prev = best_out_row.get(qid)
            if prev is None or row['bitscore'] > prev['bitscore']:
                best_out_row[qid] = row.to_dict()

    del chunk, ingroup, outgroup
    gc.collect()
    print(f"  processed chunk {n_chunks} ({n_chunks * CHUNK_SIZE:,} rows scanned so far)")

print(f"PASS 1 done. Unique queries with an ingroup hit:  {len(best_ingroup):,}")
print(f"             Unique queries with an outgroup hit: {len(best_outgroup):,}")

# --- Build & save the small summary outputs (steps 5-6 of the original) ---
print(f"Saving full alien index results to {OUT_FULL}...")
all_qseqids = sorted(set(best_ingroup) | set(best_outgroup))

summary = pd.DataFrame(index=pd.Index(all_qseqids, name='qseqid'))
summary['bs_ingroup']  = pd.Series(best_ingroup).reindex(all_qseqids).fillna(0)
summary['bs_outgroup'] = pd.Series(best_outgroup).reindex(all_qseqids).fillna(0)
summary['AI_norm']     = summary['bs_outgroup'] - summary['bs_ingroup']

top_out_df = pd.DataFrame.from_dict(best_out_row, orient='index').add_prefix('top_out_')
summary = summary.join(top_out_df)

summary.to_csv(OUT_FULL)

print(f"Saving HGT candidates (AI_norm > 0) to {OUT_HGT}...")
hgt_candidates = summary[summary['AI_norm'] > 0]
hgt_candidates.to_csv(OUT_HGT)
print(f"  Total HGT candidates found: {len(hgt_candidates):,}")

# =====================================================================
# PASS 2: stream the file again to write per-hit AI scores for all
# outgroup hits (step 7), now that best_ingroup is finalized
# =====================================================================
print("PASS 2: scanning file again to write per-hit AI scores for outgroup hits...")

if os.path.exists(OUT_ALL_HITS):
    os.remove(OUT_ALL_HITS)

reader = pd.read_csv(
    BLAST_FILE, sep='\t', header=None, names=cols, usecols=USE_COLS,
    dtype=string_dtypes, engine='c', on_bad_lines='skip', chunksize=CHUNK_SIZE
)

write_header = True
n_chunks = 0
for chunk in reader:
    n_chunks += 1
    chunk['pident']   = pd.to_numeric(chunk['pident'], errors='coerce', downcast='float')
    chunk['evalue']   = pd.to_numeric(chunk['evalue'], errors='coerce', downcast='float')
    chunk['bitscore'] = pd.to_numeric(chunk['bitscore'], errors='coerce', downcast='float')

    chunk = process_chunk(chunk)
    outgroup = chunk[~chunk['is_ingroup']][
        ['qseqid', 'sseqid', 'pident', 'evalue', 'bitscore', 'sscinames', 'stitle']
    ].copy()

    outgroup['bs_ingroup'] = outgroup['qseqid'].map(best_ingroup).fillna(0)
    outgroup['AI_hit'] = outgroup['bitscore'] - outgroup['bs_ingroup']
    outgroup = outgroup[outgroup['AI_hit'] > 0]

    # sort within the chunk; since the input file is already grouped by
    # qseqid (BLAST's default output order), this gives a correctly
    # sorted result overall PROVIDED a given qseqid's rows don't straddle
    # two chunks. If you need a guaranteed global sort regardless, sort
    # the final CSV afterward, e.g.:
    #   (head -n1 alien_index_all_hits.csv && tail -n+2 alien_index_all_hits.csv \
    #      | sort -t, -k1,1 -k8,8gr) > alien_index_all_hits_sorted.csv
    outgroup = outgroup.sort_values(['qseqid', 'AI_hit'], ascending=[True, False])

    outgroup.to_csv(OUT_ALL_HITS, mode='a', header=write_header, index=False)
    write_header = False

    del chunk, outgroup
    gc.collect()
    print(f"  processed chunk {n_chunks} ({n_chunks * CHUNK_SIZE:,} rows scanned so far)")

print("Done!")
