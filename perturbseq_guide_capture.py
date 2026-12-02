#!/usr/bin/env python3
"""
perturbseq-guide-capture - count CRISPR guide UMIs per cell from 10x Genomics FASTQs.

Reads R1/R2 FASTQ pairs and a Cell Ranger feature reference, and writes
per-cell, per-feature UMI counts. Compared with Cell Ranger's guide capture it:

- scans both R1 and R2, with any number of capture patterns, (BC) at the start
  or end of the pattern, and protospacers of different lengths;
- allows mismatches in the capture sequence (--capture-mismatches) and
  protospacer (--protospacer-mismatches), Cell Ranger style N-base expansion
  (--max-n), and an optional edlib fallback for indels (--allow-indels);
- corrects cell barcodes with Cell Ranger's 1MM_multi_Nbase_pseudocounts
  posterior. For 3' chemistries, CRISPR Guide Capture libraries carry capture
  sequence (CS1) barcodes, which are corrected against the CS1 list and
  translated to polyA barcodes so they match the gene expression library.

Matching is substitution-first: a unique substitution-only hit (exact,
sub_1, sub_2) is final; edlib is used only when that layer gives no_match or
ambiguous. Ties at any stage are rejected rather than guessed.

UMI resolution: each (cell barcode, UMI) is assigned to one feature name by
read-count vote, ties broken by (mismatches + indels, mismatches), still-tied
UMIs discarded. With --construct-barcode-captures, two or more agreeing spacer
slots override a conflicting construct barcode before the vote.

Pipeline: parse_args -> load_reference -> process_library -> process_chunk
-> write_outputs.
"""

import argparse
import csv
import gzip
import multiprocessing as mp
import os
import sys
import time
from collections import defaultdict, namedtuple
from decimal import ROUND_HALF_UP, Decimal


# Install with `pip install edlib` when indel matching is used.
try:
    import edlib
    EDLIB_IMPORT_ERROR = None
except ImportError as exc:
    edlib = None
    EDLIB_IMPORT_ERROR = exc


# edlib scans every reference gRNA for an indel-enabled candidate. Kept as a
# module constant so large-library behavior can be tuned without API changes.
EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD = 5000


# ---------------------------------------------------------------------------
# Chemistries
# ---------------------------------------------------------------------------

BARCODE_LENGTH = 16
GEX_TYPE = 'Gene Expression'
CRISPR_TYPE = 'CRISPR Guide Capture'

# UMI length, cell barcode whitelist and CS1 -> polyA translation table per 10x
# chemistry (values from Cell Ranger's chemistry_defs.json). File names are
# those in <cellranger>/lib/python/cellranger/barcodes[/translation], Cell
# Ranger 7.x name first where 10.x renamed the file.
CHEMISTRIES = {
    'SC3Pv2': {'description': "3' v2", 'umi_length': 10,
               'whitelist': ['737K-august-2016.txt'], 'translation': None},
    'SC3Pv3': {'description': "3' v3, v3.1, v3 HT", 'umi_length': 12,
               'whitelist': ['3M-february-2018.txt.gz', '3M-february-2018_TRU.txt.gz'],
               'translation': ['3M-february-2018.txt.gz', '3M-february-2018_NXT.txt.gz']},
    'SC3Pv3LT': {'description': "3' v3 LT", 'umi_length': 12,
                 'whitelist': ['9K-LT-march-2021.txt.gz'],
                 'translation': ['9K-LT-march-2021.txt.gz']},
    'SC3Pv4': {'description': "GEM-X 3' v4", 'umi_length': 12,
               'whitelist': ['3M-3pgex-may-2023_TRU.txt.gz'],
               'translation': ['3M-3pgex-may-2023_NXT.txt.gz']},
    'SC5P': {'description': "5' v1, v2, HT", 'umi_length': 10,
             'whitelist': ['737K-august-2016.txt'], 'translation': None},
    'SC5Pv3': {'description': "GEM-X 5' v3", 'umi_length': 12,
               'whitelist': ['3M-5pgex-jan-2023.txt.gz'], 'translation': None},
}


def find_cellranger_file(cellranger_dir, subdir, names):
    """Return the first existing barcode file among names, or None."""
    base = os.path.join(cellranger_dir, 'lib', 'python', 'cellranger', 'barcodes', subdir)
    for name in names:
        path = os.path.join(base, name)
        if os.path.exists(path):
            return path
    return None


# ---------------------------------------------------------------------------
# Utility functions
# ---------------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description='Count CRISPR guide UMIs per cell from 10x Genomics R1/R2 FASTQ files.'
    )
    io = parser.add_argument_group('input / output')
    io.add_argument('--feature-ref', required=True,
                    help='Cell Ranger feature reference CSV')
    io.add_argument('--libraries', required=True,
                    help='TSV with columns library_id, library_type, fastq_r1, fastq_r2; '
                         f'library_type is "{GEX_TYPE}" or "{CRISPR_TYPE}"')
    io.add_argument('--output-dir', required=True, help='Output directory')

    chem = parser.add_argument_group('chemistry and cell barcodes')
    chem.add_argument('--chemistry', choices=sorted(CHEMISTRIES), default='SC3Pv3',
                      help='10x chemistry; sets UMI length and which whitelist files '
                           '--cellranger looks up (default: SC3Pv3)')
    chem.add_argument('--cellranger',
                      help='Cell Ranger installation directory; used to find the '
                           'whitelist and translation table for --chemistry')
    chem.add_argument('--barcode-whitelist',
                      help='Cell barcode whitelist, one barcode per line (plain or .gz); '
                           'overrides --cellranger')
    chem.add_argument('--barcode-translation',
                      help='Two-column polyA <-> CS1 barcode table (plain or .gz) for '
                           "3' feature barcoding; overrides --cellranger")
    chem.add_argument('--umi-length', type=int,
                      help='UMI length after the 16 bp cell barcode on R1 '
                           '(default: set by --chemistry)')
    chem.add_argument('--cell-barcode-min-confidence', type=float, default=0.975,
                      help='Minimum posterior confidence to correct a cell barcode (default: 0.975)')

    match = parser.add_argument_group('guide matching')
    match.add_argument('--capture-mismatches', default='10%',
                       help='Mismatches allowed in the capture sequence: integer or '
                            'percentage of its length, e.g. 2 or 10%% (default: 10%%)')
    match.add_argument('--protospacer-mismatches', default='10%',
                       help='Mismatches allowed in the protospacer, same format (default: 10%%)')
    match.add_argument('--max-n', type=int, default=0,
                       help='Maximum N bases in the capture or protospacer region (default: 0)')
    match.add_argument('--allow-indels', action='store_true',
                       help='Enable the edlib fallback for protospacers with indels')
    match.add_argument('--max-indels', type=int, default=1,
                       help='Maximum insertions plus deletions in the fallback (default: 1)')
    match.add_argument('--indel-max-substitutions', type=int, default=2,
                       help='Maximum substitutions in the fallback (default: 2)')
    match.add_argument('--construct-barcode-captures', default='',
                       help='Comma-separated capture sequences (pattern without "(BC)") '
                            'that read a construct barcode; all other capture sequences '
                            'are spacer slots. When set, a UMI whose spacer slots (>=2) '
                            'all agree on one construct is assigned to it even if the '
                            'construct barcode points elsewhere. (default: off)')

    run = parser.add_argument_group('run')
    run.add_argument('--workers', type=int, default=1,
                     help='Worker processes (default: 1)')
    run.add_argument('--chunk-size', type=int, default=200000,
                     help='Read pairs per chunk (default: 200000)')
    run.add_argument('--report-interval', type=int, default=1000000,
                     help='Report progress every N read pairs (default: 1000000)')

    args = parser.parse_args()
    if args.max_indels < 0:
        parser.error('--max-indels must be a non-negative integer')
    if args.allow_indels and edlib is None:
        parser.error('--allow-indels requires the Python package edlib '
                     f'(pip install edlib). Import error: {EDLIB_IMPORT_ERROR}')
    args.construct_barcode_captures = {
        x.strip().upper() for x in args.construct_barcode_captures.split(',') if x.strip()
    } or None
    return args


def normalize_read_name(name):
    """Normalize FASTQ read name for R1/R2 pairing."""
    name = name.strip()
    if name.startswith('@'):
        name = name[1:]
    name = name.split()[0]
    if name.endswith('/1') or name.endswith('/2'):
        name = name[:-2]
    return name


def hamming_distance(s1, s2):
    """Return Hamming distance between two equal-length strings."""
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))


def parse_mm_arg(arg, seq_len):
    """Parse mismatch argument: integer or percentage string.

    A percentage is converted to len * pct / 100 rounded half up to an
    integer, so 0% is 0 and 10% of 15 bp is 2.
    """
    arg = str(arg).strip()
    if arg.endswith('%'):
        mm = Decimal(seq_len) * Decimal(arg[:-1]) / 100
        return int(mm.quantize(Decimal(1), rounding=ROUND_HALF_UP))
    return max(0, int(arg))


def max_mismatch_allowed(seq_len, mm_arg='10%'):
    """Compute allowed mismatches from argument for a given sequence length."""
    return parse_mm_arg(mm_arg, seq_len)


def count_n_bases(seq):
    """Count number of N bases in sequence."""
    return seq.upper().count('N')


def expand_n_bases(seq):
    """Enumerate all sequences obtained by replacing each N with A/C/G/T.
    
    If seq contains no N, yields seq itself.
    """
    seq = seq.upper()
    positions = [i for i, c in enumerate(seq) if c == 'N']
    if not positions:
        yield seq
        return
    bases = 'ACGT'
    # iterative expansion to avoid deep recursion
    variants = [seq]
    for pos in positions:
        new_variants = []
        for variant in variants:
            for base in bases:
                new_variants.append(variant[:pos] + base + variant[pos + 1:])
        variants = new_variants
    for variant in variants:
        yield variant


def get_bucket_slices(seq_len):
    """Return 3 bucket slices for pigeonhole 2-mm search."""
    if seq_len >= 20:
        return [(0, 8), (8, 16), (16, seq_len)]
    elif seq_len >= 14:
        return [(0, 5), (5, 10), (10, seq_len)]
    elif seq_len >= 9:
        return [(0, 3), (3, 6), (6, seq_len)]
    else:
        third = seq_len // 3
        return [(0, third), (third, 2 * third), (2 * third, seq_len)]


# ---------------------------------------------------------------------------
# Reference loading and mismatch lookup construction
# ---------------------------------------------------------------------------

def _parse_pattern_position(raw_pattern):
    """Parse pattern string and identify (BC) position.
    
    Returns (capture_seq, capture_pos) where capture_pos is 'front' or 'back'.
    'front' means (BC) is at the beginning: read = [gRNA][capture_seq]
    'back' means (BC) is at the end:       read = [capture_seq][gRNA]
    
    Whitespace inside the pattern is removed.
    """
    pattern = raw_pattern.replace(' ', '').replace('\t', '').upper()
    bc_tag = '(BC)'
    if pattern.count(bc_tag) != 1 or not (pattern.startswith(bc_tag) or pattern.endswith(bc_tag)):
        raise ValueError(f'pattern {raw_pattern} is not supported: it must contain one (BC), '
                         'at its start or end')
    if pattern.startswith(bc_tag):
        return pattern[len(bc_tag):], 'front'
    return pattern[:-len(bc_tag)], 'back'


def build_capture_lookup(capture_seq, max_mm):
    """Pre-compute exact, 1-mm variants and 2-mm bucket index for fast lookup."""
    cap_len = len(capture_seq)
    variants = {capture_seq: 0}
    if max_mm >= 1:
        for i in range(cap_len):
            for base in 'ACGT':
                if base == capture_seq[i]:
                    continue
                variant = capture_seq[:i] + base + capture_seq[i + 1:]
                if variant not in variants:
                    variants[variant] = 1

    # Bucket index for 2-mm pigeonhole search
    slices = get_bucket_slices(cap_len)
    buckets = [defaultdict(list) for _ in range(3)]
    for idx, (start, end) in enumerate(slices):
        buckets[idx][capture_seq[start:end]].append(start)

    return {
        'seq': capture_seq,
        'len': cap_len,
        'max_mm': max_mm,
        'variants': variants,
        'slices': slices,
        'buckets': buckets,
    }


def build_grna_mismatch_lookup(grna_map):
    """Build exact / 1-mm / 2-mm bucket lookup for a set of gRNA sequences."""
    if not grna_map:
        return {
            'exact': {},
            'mm1': {},
            'buckets': None,
            'slices': None,
            'max_mm': 0,
            'seq_len': 0,
            'grna_map': {},
        }

    seq_len = len(next(iter(grna_map.keys())))

    exact = dict(grna_map)

    mm1 = {}
    for seq, value in grna_map.items():
        for i in range(seq_len):
            for base in 'ACGT':
                if base == seq[i]:
                    continue
                variant = seq[:i] + base + seq[i + 1:]
                if variant in exact:
                    continue
                if variant not in mm1:
                    mm1[variant] = value
                elif mm1[variant] != value:
                    mm1[variant] = None
    mm1 = {k: v for k, v in mm1.items() if v is not None}

    # Bucket index for 2-mm
    slices = get_bucket_slices(seq_len)
    buckets = [defaultdict(list) for _ in range(3)]
    for seq, value in grna_map.items():
        for idx, (start, end) in enumerate(slices):
            buckets[idx][seq[start:end]].append((seq, value))

    return {
        'exact': exact,
        'mm1': mm1,
        'buckets': buckets,
        'slices': slices,
        'max_mm': 0,  # will be set per-library
        'seq_len': seq_len,
        'grna_map': grna_map,
    }


def load_reference(ref_csv, pattern_mm_arg='10%', sequence_mm_arg='10%'):
    """Load the feature reference CSV and build capture / protospacer lookups.

    Rows are grouped by (read, capture sequence, (BC) position). Also returns
    the unique feature names, in order of first appearance, as ref_data['features'].
    """
    # Intermediate structure: capture_groups[(read, capture_seq, capture_pos)] = grna_map
    capture_groups = defaultdict(dict)
    features = {}
    skipped_types = defaultdict(int)

    with open(ref_csv, 'r', newline='', encoding='utf-8') as f:
        reader = csv.DictReader(f)
        for row in reader:
            read = row.get('read', '').strip().upper()
            raw_pattern = row.get('pattern', '').strip()
            sequence = row.get('sequence', '').strip().upper()
            gid = row.get('id', '').strip()
            gname = row.get('name', '').strip()
            target_gene_id = row.get('target_gene_id', '').strip()
            target_gene_name = row.get('target_gene_name', '').strip()

            if read not in ('R1', 'R2') or not sequence or not gid:
                continue
            feature_type = row.get('feature_type', CRISPR_TYPE).strip()
            if feature_type != CRISPR_TYPE:
                skipped_types[feature_type] += 1
                continue

            capture_seq, capture_pos = _parse_pattern_position(raw_pattern)
            if not capture_seq:
                continue
            if set(capture_seq) - set('ACGT'):
                raise ValueError(f'feature {gid}: pattern {raw_pattern} is not supported; '
                                 'patterns must be (BC) plus an A/C/G/T capture sequence '
                                 '(no N, ^ or other symbols)')

            key = (read, capture_seq, capture_pos)
            value = (gid, gname, sequence, target_gene_id, target_gene_name)
            previous = capture_groups[key].get(sequence)
            if previous is not None and previous[1] != gname:
                raise ValueError(f'features {previous[0]} ({previous[1]}) and {gid} ({gname}) '
                                 f'have the same sequence {sequence} under pattern {raw_pattern}')
            capture_groups[key][sequence] = value
            features.setdefault(gname, (gname, target_gene_id, target_gene_name))

    for feature_type, n in skipped_types.items():
        print(f'Skipping {n:,} feature reference rows of type "{feature_type}"',
              file=sys.stderr, flush=True)
    if not capture_groups:
        raise ValueError('No valid capture sequences found in reference CSV.')

    ref_data = {
        'pattern_mm_arg': pattern_mm_arg,
        'sequence_mm_arg': sequence_mm_arg,
        'captures': {},  # read -> { (capture_seq, capture_pos): capture_info }
        'features': list(features.values()),
    }

    for (read, capture_seq, capture_pos), grna_map in capture_groups.items():
        lengths = {len(seq) for seq in grna_map}
        if len(lengths) > 1:
            raise ValueError(f'{read} pattern {capture_seq}: protospacers of different lengths '
                             f'{sorted(lengths)}; use one capture pattern per protospacer length')
        capture_len = len(capture_seq)
        capture_max_mm = max_mismatch_allowed(capture_len, pattern_mm_arg)
        capture_lookup = build_capture_lookup(capture_seq, capture_max_mm)

        lookups = build_grna_mismatch_lookup(grna_map)

        capture_info = {
            'capture_seq': capture_seq,
            'capture_pos': capture_pos,
            'capture_len': capture_len,
            'capture_max_mm': capture_max_mm,
            'capture_lookup': capture_lookup,
            'lookups': lookups,
        }

        if read not in ref_data['captures']:
            ref_data['captures'][read] = {}
        ref_data['captures'][read][(capture_seq, capture_pos)] = capture_info

    return ref_data


# ---------------------------------------------------------------------------
# Cell barcode whitelist and translation
# ---------------------------------------------------------------------------

def _open_text(path):
    """Open a plain or gzip-compressed text file."""
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'r', encoding='utf-8', errors='replace')


def load_barcode_whitelist(whitelist_path, translation_path=None):
    """Load the polyA (gene expression) whitelist and, optionally, the
    CS1 -> polyA translation used by 3' feature barcoding libraries.

    The translation table may list its columns in either order; the column
    that overlaps the whitelist more is taken as the polyA side.
    """
    with _open_text(whitelist_path) as f:
        polya = set(f.read().split())
    if translation_path is None:
        return {'polya': polya, 'cs1': None, 'cs1_to_polya': None}

    with _open_text(translation_path) as f:
        pairs = [tuple(line.split()[:2]) for line in f if len(line.split()) >= 2]
    col1 = {a for a, _ in pairs}
    col2 = {b for _, b in pairs}
    if len(col2 & polya) > len(col1 & polya):
        cs1_to_polya = {a: b for a, b in pairs}
    else:
        cs1_to_polya = {b: a for a, b in pairs}
    return {'polya': polya, 'cs1': set(cs1_to_polya), 'cs1_to_polya': cs1_to_polya}


# ---------------------------------------------------------------------------
# Cell barcode correction (Cell Ranger 3.0+ 1MM_multi_Nbase_pseudocounts)
# ---------------------------------------------------------------------------

def correct_cell_barcode(obs_bc, qual, whitelist_set, prior_counts, threshold,
                         whitelist_size=None, total_prior=None):
    """Cell barcode correction aligned with Cell Ranger 3.0+ 1MM_multi_Nbase_pseudocounts.

    Cell Ranger aligned:
      - 1-mismatch enumeration includes N as a regular substitution base.
      - Barcodes containing N are NOT pre-filtered; N is treated like any other base.
      - Pseudocount=1 prior with QV cap 33 / floor 0.
      - Ambiguous corrections (multiple variants satisfying the threshold equally)
        are rejected by the posterior confidence criterion.
    """
    # Cell Ranger aligned: exact match short-circuit
    if obs_bc in whitelist_set:
        return obs_bc

    if total_prior is None:
        total_prior = sum(prior_counts.values())
    if whitelist_size is None:
        whitelist_size = len(whitelist_set)
    if whitelist_size == 0:
        return None
    denom = total_prior + whitelist_size

    best_cand = None
    best_post = 0.0
    total_post = 0.0

    # Cell Ranger aligned: enumerate 1-mm variants with bases 'ACGTN'
    for i, orig in enumerate(obs_bc):
        qv_raw = ord(qual[i]) - 33
        qv = min(33.0, max(0.0, float(qv_raw)))  # cap 33, floor 0
        p_err = 10.0 ** (-qv / 10.0)

        for base in 'ACGTN':
            if base == orig:
                continue
            cand = obs_bc[:i] + base + obs_bc[i + 1:]
            if cand in whitelist_set:
                count = prior_counts.get(cand, 0)
                prior = (count + 1.0) / denom  # pseudocount = 1
                post = prior * p_err
                total_post += post
                if post > best_post:
                    best_post = post
                    best_cand = cand

    if best_cand is None or total_post <= 0.0:
        return None

    confidence = best_post / total_post
    if confidence > threshold:
        return best_cand
    return None


# ---------------------------------------------------------------------------
# Capture pattern matching
# ---------------------------------------------------------------------------

CaptureMatch = namedtuple('CaptureMatch', ['pos', 'mm', 'indel', 'grna_start'])


def find_capture_with_mismatches(seq, capture_info, max_n_bases=0,
                                 allow_indel=False, max_indel=1):
    """Search the capture sequence in seq, allowing substitutions only.

    Returns CaptureMatch(pos, mm, indel_count, grna_start) for the position
    with the fewest mismatches that leaves room for the protospacer, or None.
    N in the read matches any base, up to max_n_bases N per capture.
    """
    capture_seq = capture_info['capture_seq']
    capture_pos = capture_info['capture_pos']
    cap_len = capture_info['capture_len']
    max_mm = capture_info['capture_max_mm']
    lookup = capture_info['capture_lookup']
    seq_len = len(seq)
    grna_len = capture_info['lookups']['seq_len']
    min_grna_len = grna_len - max_indel if allow_indel else grna_len

    if seq_len < cap_len:
        return None

    def grna_start_if_room(pos):
        """Protospacer start for a capture at pos, or None if the read is too short."""
        if capture_pos == 'back':
            grna_start = pos + cap_len
            return grna_start if grna_start + min_grna_len <= seq_len else None
        return pos - grna_len if pos >= min_grna_len else None

    # Step 1: exact and 1-mismatch variants, fewest mismatches first.
    by_mm = defaultdict(list)
    for variant, mm in lookup['variants'].items():
        by_mm[mm].append(variant)
    for mm in sorted(by_mm.keys()):
        for variant in by_mm[mm]:
            start = 0
            while True:
                pos = seq.find(variant, start)
                if pos == -1:
                    break
                grna_start = grna_start_if_room(pos)
                if grna_start is not None:
                    return CaptureMatch(pos, mm, 0, grna_start)
                start = pos + 1

    # Step 2: search with >= 2 mismatches. The 3-segment pigeonhole seeds only
    # guarantee a clean segment for <= 2 mismatches, so larger thresholds (or
    # captures shorter than 9 bp) scan every position instead.
    if max_mm >= 2:
        best = None

        def consider(candidate_pos):
            nonlocal best
            window = seq[candidate_pos:candidate_pos + cap_len]
            mm = hamming_distance(window, capture_seq)
            if (mm <= max_mm and (best is None or mm < best[1])
                    and count_n_bases(window) <= max_n_bases):
                grna_start = grna_start_if_room(candidate_pos)
                if grna_start is not None:
                    best = (candidate_pos, mm, grna_start)

        if max_mm > 2 or cap_len < 9:
            for candidate_pos in range(seq_len - cap_len + 1):
                consider(candidate_pos)
        else:
            checked = set()
            for bucket in lookup['buckets']:
                for substr, positions_in_capture in bucket.items():
                    start = 0
                    while True:
                        pos = seq.find(substr, start)
                        if pos == -1:
                            break
                        for cap_offset in positions_in_capture:
                            candidate_pos = pos - cap_offset
                            if candidate_pos in checked:
                                continue
                            if candidate_pos < 0 or candidate_pos + cap_len > seq_len:
                                continue
                            checked.add(candidate_pos)
                            consider(candidate_pos)
                        start = pos + 1
        if best is not None:
            return CaptureMatch(best[0], best[1], 0, best[2])

    # Reads with N and no hit above: scan every position, N matching any base.
    if max_n_bases > 0 and 'N' in seq:
        best = None
        for pos in range(seq_len - cap_len + 1):
            window = seq[pos:pos + cap_len]
            n_count = count_n_bases(window)
            if n_count > max_n_bases:
                continue
            mm = sum(a != b and a != 'N' for a, b in zip(window, capture_seq))
            if mm <= max_mm and (best is None or mm < best[1]):
                grna_start = grna_start_if_room(pos)
                if grna_start is not None:
                    best = (pos, mm, grna_start)
        return None if best is None else CaptureMatch(best[0], best[1], 0, best[2])

    return None


# ---------------------------------------------------------------------------
# gRNA sequence matching
# ---------------------------------------------------------------------------

def _collect_grna_substitution_candidates(candidate, lookups, max_dist):
    """Collect all reference gRNAs within Hamming distance <= max_dist.
    
    Returns list of (value, mm) without indels.
    """
    exact = lookups['exact']
    mm1 = lookups['mm1']
    buckets = lookups['buckets']
    slices = lookups['slices']

    matches = []
    if candidate in exact:
        matches.append((exact[candidate], 0))
        return matches

    seen = set()
    if max_dist >= 1:
        if candidate in mm1:
            # Fast path for unambiguous 1-mm variants.
            matches.append((mm1[candidate], 1))
            seen.add(mm1[candidate][2])  # sequence
        else:
            # Enumerate 1-mm variants to catch ambiguous cases that mm1
            # intentionally drops (mm1 stores only unambiguous variants).
            #
            for i, orig in enumerate(candidate):
                for base in 'ACGT':
                    if base == orig:
                        continue
                    variant = candidate[:i] + base + candidate[i + 1:]
                    if variant in exact:
                        seq = exact[variant][2]
                        if seq not in seen:
                            seen.add(seq)
                            matches.append((exact[variant], 1))

    if max_dist < 2:
        return matches

    # Use bucket index for distance 2
    for bucket, (start, end) in zip(buckets, slices):
        substr = candidate[start:end]
        for seq, value in bucket.get(substr, []):
            if seq in seen:
                continue
            mm = hamming_distance(candidate, seq)
            if 2 <= mm <= max_dist:
                seen.add(seq)
                matches.append((value, mm))

    # For max_dist > 2, fall back to full scan (rare)
    if max_dist > 2:
        for seq, value in lookups['grna_map'].items():
            if seq in seen:
                continue
            mm = hamming_distance(candidate, seq)
            if mm <= max_dist:
                matches.append((value, mm))

    return matches


# N in the read matches any base in edlib's prefilter, as in the exact alignment.
EDLIB_N_EQUALITIES = [('N', base) for base in 'ACGT']


def anchored_alignment_subs(reference, window, capture_pos, max_indel):
    """Fewest substitutions for aligning the whole reference to the window
    with exactly k indels, for k = 0..max_indel (a large value if impossible).

    The alignment is anchored at the capture-adjacent end of the window:
    window bases skipped there are insertions. The far end is free, because
    the window extends past the protospacer into unrelated read sequence, but
    the last reference base must be aligned to a read base: a deletion there
    would only stand in for a substitution. The exception is a window shorter
    than the reference (the read ends inside the protospacer), where the
    remaining reference bases count as deletions. N in the window matches any base.
    """
    if capture_pos == 'front':
        reference, window = reference[::-1], window[::-1]
    m, n = len(reference), len(window)
    inf = m + n + 1
    best, prev = [], None
    for k in range(max_indel + 1):
        cur = [[inf] * (n + 1) for _ in range(m + 1)]
        if k == 0:
            cur[0][0] = 0
        for i in range(m + 1):
            row, up = cur[i], cur[i - 1] if i else None
            for j in range(n + 1):
                v = row[j]
                if i and j:
                    v = min(v, up[j - 1] + (reference[i - 1] != window[j - 1]
                                            and window[j - 1] != 'N'))
                if k and i:
                    v = min(v, prev[i - 1][j])      # reference base deleted in the read
                if k and j:
                    v = min(v, prev[i][j - 1])      # extra base inserted in the read
                row[j] = v
        last = cur[m - 1]
        ends = [last[j - 1] + (reference[m - 1] != window[j - 1] and window[j - 1] != 'N')
                for j in range(1, n + 1)]
        best.append(min(ends + ([cur[m][n]] if n < m else [])))
        prev = cur
    return best


def collect_grna_edlib_candidates(candidate_window, lookups, indel_sub_mm, max_indel,
                                  capture_pos, indel_free_max_mm):
    """Return (value, substitutions, indels) for references that align to the
    window within the thresholds, using the fewest indels, then the fewest
    substitutions.

    edlib (semi-global edit distance) only preselects references whose edit
    distance can be within the thresholds; the counts come from the exact
    capture-anchored alignment above. Indel-free alignments must respect
    indel_free_max_mm (--protospacer-mismatches); alignments with indels,
    indel_sub_mm (--indel-max-substitutions), and must need fewer
    substitutions than any alignment with fewer indels.
    """
    if edlib is None:
        raise RuntimeError('edlib is required for indel-aware gRNA matching')

    matches = []
    cutoff = max(indel_sub_mm, indel_free_max_mm) + max_indel
    for reference, value in lookups['grna_map'].items():
        result = edlib.align(reference, candidate_window, mode='HW', task='distance',
                             k=cutoff, additionalEqualities=EDLIB_N_EQUALITIES)
        if result['editDistance'] < 0:
            continue
        subs_by_indels = anchored_alignment_subs(reference, candidate_window,
                                                 capture_pos, max_indel)
        for indels, subs in enumerate(subs_by_indels):
            # An indel is only accepted if it explains the read with fewer
            # substitutions than any alignment with fewer indels; otherwise a
            # phantom terminal deletion would let any read with up to
            # indel_sub_mm substitutions through.
            if indels and subs >= min(subs_by_indels[:indels]):
                continue
            if subs <= (indel_free_max_mm if indels == 0 else indel_sub_mm):
                matches.append((value, subs, indels))
                break
    return matches


def match_grna_with_mismatches(
    candidate_20, candidate_quals_20, candidate_window=None,
    candidate_window_quals=None, lookups=None, max_n_bases=0,
    allow_indel=False, max_indel=1, indel_sub_mm=2, capture_pos=None,
    return_all=False
):
    """Use substitution-first matching with an indel fallback.

    A unique substitution-only result is final.  This intentionally gives
    sub_2 priority over a possible indel_1 result.  The indel fallback is
    consulted only when substitution matching cannot make a unique assignment.
    """
    seq_len = lookups['seq_len']
    max_mm = lookups.get('max_mm', max_mismatch_allowed(seq_len))

    def _resolve_matches(matches, score):
        if not matches:
            return None, [], 'no_match'
        matches.sort(key=lambda x: score(x) + (x[0][0],))
        best = matches[0]
        if len(matches) > 1 and score(matches[1]) == score(best):
            return None, matches, 'ambiguous'
        return best, matches, 'unique'

    sub_matches = []
    seen_sub_keys = set()
    if candidate_20 is not None and len(candidate_20) >= seq_len:
        observed = candidate_20[:seq_len]
        if count_n_bases(observed) <= max_n_bases:
            for cand in expand_n_bases(observed):
                for value, mm in _collect_grna_substitution_candidates(cand, lookups, max_mm):
                    key = (value[0], value[1], value[2], mm)
                    if key not in seen_sub_keys:
                        seen_sub_keys.add(key)
                        sub_matches.append((value, mm, 0, observed))

    sub_best, sub_all, sub_reason = _resolve_matches(sub_matches, lambda x: (x[1],))
    if sub_reason == 'unique' or not allow_indel or max_indel == 0:
        return sub_best, sub_all, sub_reason

    # Indel fallback. N in the part of the window an alignment can reach
    # (protospacer + max_indel bases from the capture side) counts toward
    # --max-n; N further out is ignored.
    edlib_matches = []
    if candidate_window is not None:
        reach = seq_len + max_indel
        reachable = candidate_window[:reach] if capture_pos == 'back' else candidate_window[-reach:]
        if count_n_bases(reachable) <= max_n_bases:
            for value, mm, indel in collect_grna_edlib_candidates(
                    candidate_window, lookups, indel_sub_mm, max_indel,
                    capture_pos, max_mm):
                edlib_matches.append((value, mm, indel, candidate_window))

    # Within true fallback, fewer indels are preferred before substitutions.
    return _resolve_matches(edlib_matches, lambda x: (x[2], x[1]))


# ---------------------------------------------------------------------------
# Chunk processing
# ---------------------------------------------------------------------------

RawRecord = namedtuple('RawRecord', [
    'cell_barcode', 'umi', 'feature_id', 'feature_name',
    'target_gene_id', 'target_gene_name', 'read', 'capture_sequence',
    'observed_sequence', 'reference_sequence', 'substitutions', 'indels', 'read_name'
])

# Read-level counters, in the order written to summary.csv.
READ_METRICS = [
    'read_pairs',
    'read_pairs_name_mismatch',
    'read_pairs_too_short',
    'cell_barcode_exact',
    'cell_barcode_corrected',
    'cell_barcode_invalid',
    'read_pairs_valid_barcode',
    'r1_capture_found', 'r1_feature_matched', 'r1_no_match', 'r1_ambiguous', 'r1_indel_matches',
    'r2_capture_found', 'r2_feature_matched', 'r2_no_match', 'r2_ambiguous', 'r2_indel_matches',
    'read_pairs_matched_r1_only', 'read_pairs_matched_r2_only',
    'read_pairs_matched_both', 'read_pairs_matched_neither',
    'umis_spacer_priority_applied', 'umis_spacer_priority_changed',
]


def make_empty_stats():
    return {k: 0 for k in READ_METRICS}


def _process_one_read(read_seq, read_quals, capture_infos, max_n_bases,
                      allow_indel, max_indel, indel_sub_mm,
                      return_all=False):
    """Process one read end (R1 or R2) across all capture groups.
    
    Returns (best_match, all_matches, pattern_matched, grna_reason) where:
      best_match = (value, mm, indel, observed_candidate, capture_info) or None
      all_matches = list of (value, mm, indel, observed_candidate, capture_info)
      pattern_matched = bool indicating whether a unique capture was found
      grna_reason = 'unique', 'no_match', or 'ambiguous'; None means no unique
        capture was available, so gRNA matching was not attempted.
    """
    all_capture_matches = []

    # Find best capture match across all capture groups
    for cap_key, cap_info in capture_infos.items():
        cap_match = find_capture_with_mismatches(
            read_seq, cap_info, max_n_bases=max_n_bases,
            allow_indel=allow_indel and max_indel > 0, max_indel=max_indel
        )
        if cap_match is not None:
            all_capture_matches.append((cap_key, cap_info, cap_match))

    if not all_capture_matches:
        return None, [], False, None

    # Choose capture with smallest mm+indel
    all_capture_matches.sort(key=lambda x: (x[2].mm + x[2].indel, x[2].mm))
    chosen_key, chosen_info, chosen_match = all_capture_matches[0]

    # Check uniqueness of best capture
    if len(all_capture_matches) > 1:
        second = all_capture_matches[1]
        if (second[2].mm + second[2].indel, second[2].mm) == \
           (chosen_match.mm + chosen_match.indel, chosen_match.mm):
            return None, [], False, None

    seq_len = chosen_info['lookups']['seq_len']
    read_len = len(read_seq)
    capture_pos = chosen_info['capture_pos']
    capture_start = chosen_match.pos
    capture_end = capture_start + chosen_info['capture_len']

    def _slice_candidate(start, length):
        if start < 0 or start + length > read_len:
            return None, None
        seq_part = read_seq[start:start + length]
        qual_part = read_quals[start:start + length] if read_quals else None
        return seq_part, qual_part

    # Retain the exact candidate for hash/bucket matching and make one
    # wide window for edlib, leaving max_indel bases of flank at each end.
    # The window is clipped at the read end, as long as it can still hold a
    # protospacer with max_indel deletions.
    wide = seq_len + 2 * max_indel
    if capture_pos == 'back':
        start_20 = capture_end
        start_wide, end_wide = capture_end, min(read_len, capture_end + wide)
    else:
        start_20 = capture_start - seq_len
        start_wide, end_wide = max(0, capture_start - wide), capture_start
    candidate_20, candidate_quals_20 = _slice_candidate(start_20, seq_len)
    candidate_window, candidate_window_quals = None, None
    if end_wide - start_wide >= seq_len - max_indel:
        candidate_window = read_seq[start_wide:end_wide]
        candidate_window_quals = read_quals[start_wide:end_wide] if read_quals else None
    best_match, all_matches, grna_reason = match_grna_with_mismatches(
        candidate_20, candidate_quals_20,
        candidate_window=candidate_window, candidate_window_quals=candidate_window_quals,
        lookups=chosen_info['lookups'], max_n_bases=max_n_bases,
        allow_indel=allow_indel, max_indel=max_indel,
        indel_sub_mm=indel_sub_mm, capture_pos=capture_pos,
        return_all=return_all
    )

    if best_match is None:
        # A unique capture was found but gRNA did not match (ambiguous
        # gRNA assignment counts here); pattern_matched is True, grna_mapped is False.
        return None, [], True, grna_reason

    # Attach capture info only to the unique best match. A single read end
    # should contribute at most one gRNA assignment; lower-ranked candidates
    # are kept out of raw output and UMI voting.
    best_match_with_cap = (best_match[0], best_match[1], best_match[2], best_match[3], chosen_info)
    all_matches_with_cap = [best_match_with_cap]
    return best_match_with_cap, all_matches_with_cap, True, grna_reason


BARCODE_SLOT = 'barcode'


def _vote_umi_gene(gname_dict):
    """Pick the gene_name supported by the most reads.

    On a tie, use the best quality score (mm+indel, mm); if that is also
    tied, return None (the UMI is discarded).
    """
    max_count = max(v[0] for v in gname_dict.values())
    candidates = [(g, v) for g, v in gname_dict.items() if v[0] == max_count]
    if len(candidates) == 1:
        return candidates[0][0]
    candidates.sort(key=lambda x: x[1][1][:2])
    if candidates[1][1][1][:2] == candidates[0][1][1][:2]:
        return None
    return candidates[0][0]


def _spacer_consensus(slots):
    """Return construct B if >=2 spacer slots all read only B and the barcode
    slot read some other construct; otherwise None."""
    spacer_sets = [g for s, g in slots.items() if s != BARCODE_SLOT]
    if len(spacer_sets) < 2 or any(len(g) != 1 for g in spacer_sets):
        return None
    spacers = set.union(*spacer_sets)
    if len(spacers) != 1:
        return None
    (b,) = spacers
    if slots.get(BARCODE_SLOT, set()) - {b}:
        return b
    return None


def _resolve_umi_gene_conflicts(umi_gene_votes, umi_slots=None, stats=None):
    """Cell Ranger aligned: one (cell, umi) -> one gname by read count vote.

    For each (cell_barcode, UMI), pick the gene_name supported by the most
    reads. On a tie, use the best quality score (mm+indel, mm, ...); if that
    is also tied, discard the UMI.

    If umi_slots is given (--construct-barcode-captures), spacer consensus is checked
    first: when two or more spacer slots agree on one construct and the
    barcode slot points to another, the spacer construct wins without a vote.
    """
    gene_umi_records = {}
    for (cell, umi), gname_dict in umi_gene_votes.items():
        gname = _vote_umi_gene(gname_dict)
        if umi_slots is not None:
            spacer_gname = _spacer_consensus(umi_slots[(cell, umi)])
            if spacer_gname is not None:
                stats['umis_spacer_priority_applied'] += 1
                if spacer_gname != gname:
                    stats['umis_spacer_priority_changed'] += 1
                gname = spacer_gname
        if gname is not None:
            gene_umi_records[(cell, umi, gname)] = gname_dict[gname][2]
    return gene_umi_records


def process_chunk(chunk, ref_data):
    """Process a chunk of read pairs and return partial results."""
    captures = ref_data['captures']
    r1_captures = captures.get('R1', {})
    r2_captures = captures.get('R2', {})
    bc_len = BARCODE_LENGTH
    umi_len = ref_data['umi_length']
    source_set = ref_data['source_set']
    translation = ref_data['translation']
    prior_counts = ref_data['bc_prior_counts']
    total_prior = sum(prior_counts.values())
    whitelist_size = len(source_set)
    bc_threshold = ref_data['cell_barcode_min_confidence']
    max_n_bases = ref_data['max_n']
    allow_indel = ref_data['allow_indels']
    max_indel = ref_data['max_indels']
    indel_sub_mm = ref_data['indel_max_substitutions']
    barcode_captures = ref_data['construct_barcode_captures']

    stats = make_empty_stats()
    umi_gene_votes = {}  # (cell, umi) -> {feature_name: [count, best_score, best_record]}
    umi_slots = {} if barcode_captures is not None else None  # (cell, umi) -> {slot: {feature_name}}
    raw_records = []

    for r1_name, r1_seq_raw, r1_qual, r2_name, r2_seq_raw, r2_qual in chunk:
        stats['read_pairs'] += 1

        if len(r1_seq_raw) < bc_len + umi_len or len(r1_qual) < bc_len:
            stats['read_pairs_too_short'] += 1
            continue

        r1_seq = r1_seq_raw.upper()
        r2_seq = r2_seq_raw.upper()
        r2_quals = r2_qual if r2_qual else chr(33 + 30) * len(r2_seq)

        if normalize_read_name(r1_name) != normalize_read_name(r2_name):
            stats['read_pairs_name_mismatch'] += 1
            continue

        obs_bc = r1_seq[:bc_len]
        umi = r1_seq[bc_len:bc_len + umi_len]

        # Cell barcode correction; N in the UMI does not discard the read here.
        corrected = correct_cell_barcode(
            obs_bc, r1_qual, source_set, prior_counts, bc_threshold,
            whitelist_size=whitelist_size, total_prior=total_prior
        )
        if corrected is None:
            stats['cell_barcode_invalid'] += 1
            continue
        if corrected == obs_bc:
            stats['cell_barcode_exact'] += 1
        else:
            stats['cell_barcode_corrected'] += 1
        if translation is not None:
            cell_barcode = translation.get(corrected)
            if cell_barcode is None:
                stats['cell_barcode_invalid'] += 1
                continue
        else:
            cell_barcode = corrected

        stats['read_pairs_valid_barcode'] += 1

        ends = []
        for read, seq, quals, read_captures in (('r1', r1_seq, r1_qual, r1_captures),
                                                 ('r2', r2_seq, r2_quals, r2_captures)):
            best, matches, capture_found, reason = _process_one_read(
                seq, quals, read_captures, max_n_bases,
                allow_indel, max_indel, indel_sub_mm, return_all=True
            )
            if capture_found:
                stats[read + '_capture_found'] += 1
            if best is not None:
                stats[read + '_feature_matched'] += 1
                if best[2] > 0:
                    stats[read + '_indel_matches'] += 1
            elif reason == 'no_match':
                stats[read + '_no_match'] += 1
            elif reason == 'ambiguous':
                stats[read + '_ambiguous'] += 1
            ends.append(matches)
        r1_all, r2_all = ends

        if r1_all and r2_all:
            stats['read_pairs_matched_both'] += 1
        elif r1_all:
            stats['read_pairs_matched_r1_only'] += 1
        elif r2_all:
            stats['read_pairs_matched_r2_only'] += 1
        else:
            stats['read_pairs_matched_neither'] += 1

        # ---- Build raw records (matched read ends only) ----
        read_name = normalize_read_name(r1_name)
        for read, matches in (('R1', r1_all), ('R2', r2_all)):
            for value, mm, indel, observed_sequence, cap_info in matches:
                gid, gname, seq, target_gid, target_gname = value
                raw_records.append(RawRecord(
                    cell_barcode=cell_barcode, umi=umi,
                    feature_id=gid, feature_name=gname,
                    target_gene_id=target_gid, target_gene_name=target_gname,
                    read=read, capture_sequence=cap_info['capture_seq'],
                    observed_sequence=observed_sequence, reference_sequence=seq,
                    substitutions=mm, indels=indel, read_name=read_name
                ))

        # ---- Update UMI votes ----
        # Reads with N in the UMI are kept in raw_records but excluded from voting.
        if 'N' in umi or not (r1_all or r2_all):
            continue

        if barcode_captures is not None:
            slots = umi_slots.setdefault((cell_barcode, umi), {})
            for value, mm, indel, observed_sequence, cap_info in r1_all + r2_all:
                slot = (BARCODE_SLOT if cap_info['capture_seq'] in barcode_captures
                        else cap_info['capture_seq'])
                slots.setdefault(slot, set()).add(value[1])

        gene_matches = defaultdict(list)
        for is_r1, matches in ((True, r1_all), (False, r2_all)):
            for value, mm, indel, observed_sequence, cap_info in matches:
                gid, gname, seq, target_gid, target_gname = value
                gene_matches[gname].append((gid, mm, indel, is_r1, target_gid, target_gname))

        # Per read pair: one candidate per feature name, counting supporting read ends.
        votes = umi_gene_votes.setdefault((cell_barcode, umi), {})
        for gname, matches in gene_matches.items():
            # Priority: lower mm+indel, lower mm, R1 preferred, smaller id
            best = min(matches, key=lambda x: (x[1] + x[2], x[1], not x[3], x[0]))
            best_gid, best_mm, best_indel, best_is_r1, best_target_gid, best_target_gname = best
            score = (best_mm + best_indel, best_mm, not best_is_r1, best_gid)
            record = (best_gid, best_mm, best_is_r1, best_indel,
                      best_target_gid, best_target_gname)
            if gname not in votes:
                votes[gname] = [0, score, record]
            votes[gname][0] += len(matches)
            if score < votes[gname][1]:
                votes[gname][1] = score
                votes[gname][2] = record

    # UMI conflicts are resolved once, globally, in process_library after all
    # chunks are merged.
    return raw_records, umi_gene_votes, umi_slots, stats


# ---------------------------------------------------------------------------
# Worker setup for multiprocessing
# ---------------------------------------------------------------------------

_REF_DATA = None


def init_worker(ref_data):
    """Initialize worker process with shared reference data."""
    global _REF_DATA
    _REF_DATA = ref_data


def worker_process_chunk(chunk):
    """Wrapper called by pool workers."""
    return process_chunk(chunk, _REF_DATA)


def _count_barcode_priors(read_pairs, source_set):
    """Count exact whitelist hits of R1 cell barcodes across all R1 files."""
    prior_counts = defaultdict(int)
    for r1_path, _ in read_pairs:
        with _open_text(r1_path) as f:
            for i, line in enumerate(f):
                if i % 4 == 1:
                    obs = line[:BARCODE_LENGTH].upper()
                    if obs in source_set:
                        prior_counts[obs] += 1
    return prior_counts


def _read_chunks(read_pairs, chunk_size, lib_id):
    """Yield lists of (r1_name, r1_seq, r1_qual, r2_name, r2_seq, r2_qual)."""
    chunk = []
    for pair_idx, (r1_path, r2_path) in enumerate(read_pairs, start=1):
        print(f"[{lib_id}] Reading file pair {pair_idx}/{len(read_pairs)}\n"
              f"  R1: {r1_path}\n  R2: {r2_path}", file=sys.stderr, flush=True)
        with _open_text(r1_path) as f1, _open_text(r2_path) as f2:
            while True:
                r1_lines = [f1.readline() for _ in range(4)]
                r2_lines = [f2.readline() for _ in range(4)]
                if not r1_lines[0].strip() and not r2_lines[0].strip():
                    break
                if not (r1_lines[3] and r2_lines[3]):
                    sys.exit(f'ERROR: {r1_path} and {r2_path} have different numbers of reads, '
                             'or one ends with an incomplete record')
                chunk.append((r1_lines[0].strip(), r1_lines[1].strip(), r1_lines[3].strip(),
                              r2_lines[0].strip(), r2_lines[1].strip(), r2_lines[3].strip()))
                if len(chunk) >= chunk_size:
                    yield chunk
                    chunk = []
    if chunk:
        yield chunk


# ---------------------------------------------------------------------------
# Library processing
# ---------------------------------------------------------------------------

def _set_lookup_max_mm(ref_data, pattern_mm_arg, sequence_mm_arg):
    """Update max_mm for all lookups based on sequence lengths and arguments."""
    for read, capture_dict in ref_data['captures'].items():
        for key, cap_info in capture_dict.items():
            cap_len = cap_info['capture_len']
            cap_info['capture_max_mm'] = max_mismatch_allowed(cap_len, pattern_mm_arg)
            cap_info['capture_lookup'] = build_capture_lookup(
                cap_info['capture_seq'], cap_info['capture_max_mm']
            )

            seq_len = cap_info['lookups']['seq_len']
            if seq_len > 0:
                cap_info['lookups']['max_mm'] = max_mismatch_allowed(seq_len, sequence_mm_arg)


def process_library(lib_id, lib_type, read_pairs, ref_data, bc_data, args):
    """Process one library made of one or more R1/R2 FASTQ pairs."""
    # 3' feature barcoding libraries carry CS1 barcodes, corrected against the
    # CS1 list and translated to polyA barcodes so they match gene expression.
    if lib_type == CRISPR_TYPE and bc_data['cs1'] is not None:
        source_set, translation = bc_data['cs1'], bc_data['cs1_to_polya']
    else:
        source_set, translation = bc_data['polya'], None

    print(f"[{lib_id}] Counting cell barcode priors from {len(read_pairs)} R1 file(s) ...",
          file=sys.stderr, flush=True)
    prior_counts = _count_barcode_priors(read_pairs, source_set)
    print(f"[{lib_id}] Prior: {sum(prior_counts.values()):,} exact whitelist observations, "
          f"{len(prior_counts):,} unique barcodes", file=sys.stderr, flush=True)

    lib_ref_data = {
        **ref_data,
        'source_set': source_set,
        'translation': translation,
        'bc_prior_counts': prior_counts,
    }

    umi_gene_votes = {}
    umi_slots = {} if ref_data['construct_barcode_captures'] is not None else None
    raw_records = []
    stats = make_empty_stats()
    t0 = time.time()
    progress = {'since_report': 0, 'last_time': t0}

    def merge(result):
        _merge_partial_results(raw_records, umi_gene_votes, umi_slots, stats, *result)
        progress['since_report'] += result[3]['read_pairs']
        if progress['since_report'] >= args.report_interval:
            _print_progress(lib_id, stats, t0)
            progress['since_report'] = 0

    if args.workers <= 1:
        for chunk in _read_chunks(read_pairs, args.chunk_size, lib_id):
            merge(process_chunk(chunk, lib_ref_data))
    else:
        # Results are merged in submission order, so output is deterministic.
        with mp.Pool(args.workers, initializer=init_worker, initargs=(lib_ref_data,)) as pool:
            pending = []
            for chunk in _read_chunks(read_pairs, args.chunk_size, lib_id):
                if len(pending) >= 2 * args.workers:
                    merge(pending.pop(0).get())
                pending.append(pool.apply_async(worker_process_chunk, (chunk,)))
            for res in pending:
                merge(res.get())

    elapsed = time.time() - t0

    # Resolve UMI conflicts globally after all chunks are merged: one
    # (cell, umi) -> one feature name (spacer consensus first if
    # --construct-barcode-captures is set, then read-count vote).
    assignments = _resolve_umi_gene_conflicts(umi_gene_votes, umi_slots, stats)

    # counts[(cell, feature)] = {'exact': n, 'sub': {k: n}, 'indel': n}
    counts = defaultdict(lambda: {'exact': 0, 'sub': defaultdict(int), 'indel': 0})
    umi_stats = defaultdict(int)
    for (cell, umi, gname), (gid, mm, is_r1, indel, target_gid, target_gname) in assignments.items():
        if indel > 0:
            counts[(cell, gname)]['indel'] += 1
            umi_stats['umis_indel'] += 1
        elif mm == 0:
            counts[(cell, gname)]['exact'] += 1
            umi_stats['umis_exact'] += 1
        else:
            counts[(cell, gname)]['sub'][mm] += 1
            umi_stats[f'umis_sub_{mm}'] += 1
        umi_stats['umis_from_r1' if is_r1 else 'umis_from_r2'] += 1

    stats['umis'] = len(assignments)
    stats.update(umi_stats)
    stats['cells'] = len({k[0] for k in counts})
    stats['features_detected'] = len({k[1] for k in counts})
    stats['runtime_seconds'] = round(elapsed, 1)
    return counts, raw_records, stats


def _merge_partial_results(raw_records, umi_gene_votes, umi_slots, stats,
                           partial_raw, partial_votes, partial_slots, partial_stats):
    """Merge a chunk's results into the global results."""
    raw_records.extend(partial_raw)

    if umi_slots is not None:
        for key, slots in partial_slots.items():
            merged = umi_slots.setdefault(key, {})
            for slot, gnames in slots.items():
                merged.setdefault(slot, set()).update(gnames)

    # Accumulate UMI votes across chunks / processes.
    for key, gname_dict in partial_votes.items():
        votes = umi_gene_votes.setdefault(key, {})
        for gname, (count, score, record) in gname_dict.items():
            if gname not in votes:
                votes[gname] = [0, score, record]
            votes[gname][0] += count
            if score < votes[gname][1]:
                votes[gname][1] = score
                votes[gname][2] = record

    for k in stats:
        stats[k] += partial_stats.get(k, 0)


def _print_progress(lib_id, stats, t0):
    elapsed = time.time() - t0
    rps = stats['read_pairs'] / elapsed if elapsed > 0 else 0
    print(f"[{lib_id}] {stats['read_pairs']:,} read pairs | "
          f"R1 capture={stats['r1_capture_found']:,} matched={stats['r1_feature_matched']:,} | "
          f"R2 capture={stats['r2_capture_found']:,} matched={stats['r2_feature_matched']:,} | "
          f"{rps:,.0f} read pairs/sec", file=sys.stderr, flush=True)


# ---------------------------------------------------------------------------
# Output writing
# ---------------------------------------------------------------------------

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
    pct = lambda k: f"{stats.get(k, 0):>14,}  ({stats.get(k, 0) / n * 100:6.2f}% of read pairs)"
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


# ---------------------------------------------------------------------------
# Library list loading and main
# ---------------------------------------------------------------------------

def load_libraries(path):
    """Load the library TSV; rows with the same library_id are merged."""
    libraries = {}
    with open(path, newline='') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            lib_id, lib_type = row['library_id'].strip(), row['library_type'].strip()
            if lib_type not in (GEX_TYPE, CRISPR_TYPE):
                sys.exit(f'ERROR: library {lib_id}: library_type must be "{GEX_TYPE}" '
                         f'or "{CRISPR_TYPE}", got "{lib_type}"')
            if lib_id in libraries and libraries[lib_id][0] != lib_type:
                sys.exit(f'ERROR: library {lib_id} is listed with two library types')
            libraries.setdefault(lib_id, (lib_type, []))[1].append(
                (row['fastq_r1'].strip(), row['fastq_r2'].strip()))
    return libraries


def main():
    args = parse_args()
    chem = CHEMISTRIES[args.chemistry]
    umi_length = args.umi_length or chem['umi_length']
    libraries = load_libraries(args.libraries)

    whitelist = args.barcode_whitelist
    translation = args.barcode_translation
    if args.cellranger:
        whitelist = whitelist or find_cellranger_file(args.cellranger, '', chem['whitelist'])
        if chem['translation']:
            translation = translation or find_cellranger_file(
                args.cellranger, 'translation', chem['translation'])
    if whitelist is None:
        sys.exit('ERROR: give --barcode-whitelist, or --cellranger with a Cell Ranger '
                 f'installation that ships {chem["whitelist"][0]}')
    if chem['translation'] is None:
        if translation is not None:
            sys.exit(f'ERROR: {args.chemistry} does not use a barcode translation table')
    elif translation is None and any(t == CRISPR_TYPE for t, _ in libraries.values()):
        sys.exit(f'ERROR: {args.chemistry} CRISPR Guide Capture libraries need the CS1 -> polyA '
                 'table: give --barcode-translation or --cellranger')

    print(f"Loading feature reference: {args.feature_ref}", file=sys.stderr, flush=True)
    ref_data = load_reference(args.feature_ref, args.capture_mismatches,
                              args.protospacer_mismatches)
    _set_lookup_max_mm(ref_data, args.capture_mismatches, args.protospacer_mismatches)
    if args.allow_indels and any(
            len(info['lookups']['grna_map']) > EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD
            for captures in ref_data['captures'].values() for info in captures.values()):
        print('WARNING: edlib indel matching scans every reference sequence; large '
              f'libraries (>{EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD:,}) may be slow.',
              file=sys.stderr, flush=True)
    if args.construct_barcode_captures is not None:
        known = {cap_seq for captures in ref_data['captures'].values()
                 for cap_seq, _ in captures}
        unknown = args.construct_barcode_captures - known
        if unknown:
            sys.exit('ERROR: --construct-barcode-captures not found in reference patterns: '
                     + ','.join(sorted(unknown)))
    for read, capture_dict in ref_data['captures'].items():
        for (cap_seq, cap_pos), info in capture_dict.items():
            print(f"{read} capture: {cap_seq} ({cap_pos}, {info['capture_len']} bp, "
                  f"max_mm={info['capture_max_mm']}) -> {len(info['lookups']['exact'])} "
                  f"sequences of {info['lookups']['seq_len']} bp, "
                  f"max_mm={info['lookups']['max_mm']}", file=sys.stderr, flush=True)
    max_sub = max(info['lookups']['max_mm'] for captures in ref_data['captures'].values()
                  for info in captures.values())

    print(f"Loading cell barcode whitelist: {whitelist}", file=sys.stderr, flush=True)
    if translation:
        print(f"Loading CS1 -> polyA translation: {translation}", file=sys.stderr, flush=True)
    bc_data = load_barcode_whitelist(whitelist, translation)

    ref_data.update({
        'umi_length': umi_length,
        'cell_barcode_min_confidence': args.cell_barcode_min_confidence,
        'max_n': args.max_n,
        'allow_indels': args.allow_indels,
        'max_indels': args.max_indels,
        'indel_max_substitutions': args.indel_max_substitutions,
        'construct_barcode_captures': args.construct_barcode_captures,
    })
    features = ref_data.pop('features')

    for lib_id, (lib_type, read_pairs) in libraries.items():
        print(f"\n[{lib_id}] {lib_type}, {len(read_pairs)} FASTQ pair(s)",
              file=sys.stderr, flush=True)
        counts, raw_records, stats = process_library(
            lib_id, lib_type, read_pairs, ref_data, bc_data, args)
        params = {
            'library_id': lib_id, 'library_type': lib_type,
            'chemistry': f"{args.chemistry} ({chem['description']}), UMI {umi_length} bp",
            'barcode_whitelist': whitelist,
            'barcode_translation': translation if lib_type == CRISPR_TYPE else None,
            'capture_mismatches': args.capture_mismatches,
            'protospacer_mismatches': args.protospacer_mismatches,
            'max_n': args.max_n,
            'indels': (f'up to {args.max_indels} with up to {args.indel_max_substitutions} '
                       'substitutions' if args.allow_indels else 'off'),
            'construct_barcode_captures': ','.join(sorted(args.construct_barcode_captures or [])) or 'off',
        }
        write_outputs(os.path.join(args.output_dir, lib_id), counts, raw_records, stats,
                      features, max_sub, params)

    print("\nAll libraries processed.", file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
