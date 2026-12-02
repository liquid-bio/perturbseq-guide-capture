"""End-to-end runs on a synthetic dual-spacer library with known truth, for
every chemistry, with the plain read-count vote and with spacer priority."""
import csv
import gzip
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
CAPTURES = 'TGGAATTCTCGGGTGCCAAGG,CCTTGGCACCCGAGAATTCCA'
BARCODES = os.path.join('cellranger', 'lib', 'python', 'cellranger', 'barcodes')
MATCHING = ['--max-n', '2', '--allow-indels', '--max-indels', '1',
            '--indel-max-substitutions', '2', '--workers', '2', '--chunk-size', '1000']

# chemistry, UMI length, CS1 translation, how barcode files are given
CASES = [
    ('SC3Pv3', 12, True, 'cellranger'),
    ('SC3Pv3LT', 12, True, 'files'),
    ('SC3Pv4', 12, True, 'files'),
    ('SC5Pv3', 12, False, 'files'),
    ('SC5P', 10, False, 'files'),
    ('SC3Pv2', 10, False, 'files'),
]


def read_counts(path, count_column):
    with open(path) as f:
        return {(r['cell_barcode'], r['feature_name']): int(r[count_column]) for r in csv.DictReader(f)}


def read_mtx(mtx_dir):
    with gzip.open(os.path.join(mtx_dir, 'features.tsv.gz'), 'rt') as f:
        features = [line.split('\t')[1] for line in f]
    with gzip.open(os.path.join(mtx_dir, 'barcodes.tsv.gz'), 'rt') as f:
        barcodes = [line.strip()[:-2] for line in f]
    with gzip.open(os.path.join(mtx_dir, 'matrix.mtx.gz'), 'rt') as f:
        entries = f.read().splitlines()[2:]
    return {(barcodes[int(j) - 1], features[int(i) - 1]): int(v)
            for i, j, v in (line.split() for line in entries)}


@pytest.fixture(scope='module', params=CASES, ids=[c[0] for c in CASES])
def library(request, tmp_path_factory):
    chemistry, umi_length, translation, barcode_source = request.param
    d = str(tmp_path_factory.mktemp(chemistry))
    subprocess.run([sys.executable, os.path.join(HERE, 'make_synthetic.py'), d, str(umi_length),
                    'translation' if translation else 'no-translation'], check=True)
    if barcode_source == 'cellranger':
        barcode_args = ['--cellranger', os.path.join(d, 'cellranger')]
    else:
        barcode_args = ['--barcode-whitelist', os.path.join(d, BARCODES, '3M-february-2018_TRU.txt.gz')]
        if translation:
            barcode_args += ['--barcode-translation',
                             os.path.join(d, BARCODES, 'translation', '3M-february-2018_NXT.txt.gz')]
    return d, chemistry, barcode_args


@pytest.mark.parametrize('rule', ['vote', 'spacer_priority'])
def test_counts_match_truth(library, rule):
    d, chemistry, barcode_args = library
    out = os.path.join(d, f'out_{rule}')
    extra = ['--construct-barcode-captures', CAPTURES] if rule == 'spacer_priority' else []
    subprocess.run([sys.executable, '-m', 'perturbseq_guide_capture',
                    '--feature-ref', os.path.join(d, 'feature_reference.csv'),
                    '--libraries', os.path.join(d, 'libraries.tsv'), '--output-dir', out,
                    '--chemistry', chemistry] + barcode_args + MATCHING + extra,
                   check=True, capture_output=True)
    got = read_counts(os.path.join(out, 'guides', 'guide_counts.csv'), 'umi_count')
    want = read_counts(os.path.join(d, f'expected_{rule}.csv'), 'count')
    assert got == want
    assert read_mtx(os.path.join(out, 'guides', 'feature_bc_matrix')) == got
