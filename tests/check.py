#!/usr/bin/env python3
"""Compare output_by_gene_FC.csv counts with an expected table. Usage: check.py OUT EXPECTED"""
import csv
import sys


def load(path):
    with open(path, encoding='utf-8-sig') as f:
        return {(r['cell_barcode'], r['gene_name']): int(r['count']) for r in csv.DictReader(f)}


got = load(sys.argv[1] + '/output_by_gene_FC.csv')
want = load(sys.argv[2])
diff = sorted(k for k in set(got) | set(want) if got.get(k, 0) != want.get(k, 0))
print(f'{sys.argv[1]}: {sum(got.values())} UMIs, {len(diff)} (cell, guide) pairs differ from expected')
for k in diff[:10]:
    print('  ', k, 'got', got.get(k, 0), 'expected', want.get(k, 0))
sys.exit(1 if diff else 0)
