"""Output files: guide_counts.csv, read_matches.csv.gz, 10x MTX and summaries."""

import csv
import gzip
import os
import sys

from .chemistry import CRISPR_TYPE
from .pipeline import READ_METRICS, RawRecord


def write_outputs(lib_dir, counts, raw_records, stats, features, max_sub, params):
    """Write all output files for one library into lib_dir."""
    os.makedirs(lib_dir, exist_ok=True)
    sub_range = range(1, max_sub + 1)

    # guide_counts.csv: UMIs per (cell, feature), split by best match type
    with open(os.path.join(lib_dir, 'guide_counts.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['cell_barcode', 'feature_name', 'umi_count', 'umi_exact']
                   + [f'umi_sub_{k}' for k in sub_range] + ['umi_indel'])
        for (cell, gname), c in sorted(counts.items()):
            total = c['exact'] + sum(c['sub'].values()) + c['indel']
            w.writerow([cell, gname, total, c['exact']]
                       + [c['sub'].get(k, 0) for k in sub_range] + [c['indel']])

    # read_matches.csv.gz: every matched read end before UMI collapsing
    with gzip.open(os.path.join(lib_dir, 'read_matches.csv.gz'), 'wt',
                   newline='', compresslevel=4) as f:
        w = csv.writer(f)
        w.writerow(RawRecord._fields)
        w.writerows(raw_records)

    # feature_bc_matrix/: 10x MTX (features x cells), barcodes with "-1" suffix
    mtx_dir = os.path.join(lib_dir, 'feature_bc_matrix')
    os.makedirs(mtx_dir, exist_ok=True)
    feature_index = {name: i for i, (name, _, _) in enumerate(features, start=1)}
    cells = sorted({cell for cell, _ in counts})
    cell_index = {cell: j for j, cell in enumerate(cells, start=1)}
    entries = sorted((cell_index[cell], feature_index[gname],
                      c['exact'] + sum(c['sub'].values()) + c['indel'])
                     for (cell, gname), c in counts.items())
    with gzip.open(os.path.join(mtx_dir, 'matrix.mtx.gz'), 'wt') as f:
        f.write('%%MatrixMarket matrix coordinate integer general\n')
        f.write(f'{len(features)} {len(cells)} {len(entries)}\n')
        for j, i, v in entries:
            f.write(f'{i} {j} {v}\n')
    with gzip.open(os.path.join(mtx_dir, 'barcodes.tsv.gz'), 'wt') as f:
        f.writelines(f'{cell}-1\n' for cell in cells)
    with gzip.open(os.path.join(mtx_dir, 'features.tsv.gz'), 'wt') as f:
        f.writelines(f'{name}\t{name}\t{CRISPR_TYPE}\n' for name, _, _ in features)

    # summary.csv: one metric per row
    umi_metrics = (['umis', 'umis_from_r1', 'umis_from_r2', 'umis_exact']
                   + [f'umis_sub_{k}' for k in sub_range]
                   + ['umis_indel', 'cells', 'features_detected', 'runtime_seconds'])
    with open(os.path.join(lib_dir, 'summary.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['metric', 'value'])
        for k in READ_METRICS + umi_metrics:
            w.writerow([k, stats.get(k, 0)])

    # summary.txt: readable version with parameters
    n = max(stats['read_pairs'], 1)

    def pct(k):
        return f"{stats.get(k, 0):>14,}  ({stats.get(k, 0) / n * 100:6.2f}% of read pairs)"

    lines = [f"Library: {params['library_id']} ({params['library_type']})"]
    lines += [f"{k}: {v}" for k, v in params.items() if k not in ('library_id', 'library_type')]
    lines += ['', '== Read pairs ==']
    for k in READ_METRICS[:-2]:
        lines.append(f'{k:<30}{pct(k)}')
    lines += ['', '== UMIs ==']
    for k in umi_metrics[:-1]:
        lines.append(f'{k:<30}{stats.get(k, 0):>14,}')
    lines.append(f"{'umis_spacer_priority_applied':<30}{stats['umis_spacer_priority_applied']:>14,}"
                 f"  ({stats['umis_spacer_priority_changed']:,} differ from read-count vote)")
    lines.append(f"{'runtime_seconds':<30}{stats['runtime_seconds']:>14}")
    with open(os.path.join(lib_dir, 'summary.txt'), 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print('\n'.join(lines), file=sys.stderr, flush=True)
    print(f"[{params['library_id']}] Wrote outputs to {lib_dir}", file=sys.stderr, flush=True)
