#!/usr/bin/env python3
"""Compare guide_counts.csv and the MTX of one library with an expected table.
Usage: check.py LIBRARY_DIR EXPECTED_CSV"""
import csv
import gzip
import sys

lib_dir, expected = sys.argv[1], sys.argv[2]
with open(f'{lib_dir}/guide_counts.csv') as f:
    got = {(r['cell_barcode'], r['feature_name']): int(r['umi_count']) for r in csv.DictReader(f)}
with open(expected) as f:
    want = {(r['cell_barcode'], r['feature_name']): int(r['count']) for r in csv.DictReader(f)}

# the MTX must hold the same counts
m = f'{lib_dir}/feature_bc_matrix'
features = [line.split('\t')[1] for line in gzip.open(f'{m}/features.tsv.gz', 'rt')]
barcodes = [line.strip()[:-2] for line in gzip.open(f'{m}/barcodes.tsv.gz', 'rt')]
lines = gzip.open(f'{m}/matrix.mtx.gz', 'rt').read().splitlines()[2:]
mtx = {(barcodes[int(j) - 1], features[int(i) - 1]): int(v)
       for i, j, v in (line.split() for line in lines)}

diff = sorted(k for k in set(got) | set(want) if got.get(k, 0) != want.get(k, 0))
print(f'{lib_dir}: {sum(got.values())} UMIs, {len(diff)} (cell, feature) pairs differ '
      f'from expected, MTX {"matches" if mtx == got else "DIFFERS"}')
for k in diff[:10]:
    print('  ', k, 'got', got.get(k, 0), 'expected', want.get(k, 0))
sys.exit(1 if diff or mtx != got else 0)
