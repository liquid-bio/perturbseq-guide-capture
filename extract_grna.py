#!/usr/bin/env python3
"""
extract_grna.py - count CRISPR guide UMIs per cell from 10x Feature Barcode FASTQs.

Reads R1/R2 FASTQ pairs and a Cell Ranger style feature reference, and writes
per-cell, per-guide UMI counts. Compared with Cell Ranger's guide capture it:

- scans both R1 and R2, with any number of capture patterns, (BC) at the start
  or end of the pattern, and protospacers of different lengths;
- allows mismatches in the capture pattern (--pattern-mm) and protospacer
  (--sequence-mm), Cell Ranger style N-base expansion (--max-n-bases), and an
  optional edlib fallback for indels (--allow-indel);
- corrects cell barcodes with Cell Ranger's 1MM_multi_Nbase_pseudocounts
  posterior (TruSeq whitelist for GEX, Nextera + translation for Feature
  Barcode libraries), so both library types land in the same barcode space.

Matching is substitution-first: a unique substitution-only hit (perfect,
sub_1, sub_2) is final; edlib is used only when that layer gives no_match or
ambiguous. Ties at any stage are rejected rather than guessed.

UMI resolution: each (cell barcode, UMI) is assigned to one guide name by
read-count vote, ties broken by (mm+indel, mm), still-tied UMIs discarded.
With --barcode-captures, two or more agreeing spacer slots override a
conflicting construct barcode before the vote.

Pipeline: parse_args -> load_reference -> process_library -> process_chunk
-> write_outputs.
"""

import argparse
import csv
import gzip
import math
import multiprocessing as mp
import os
import re
import sys
import time
from collections import defaultdict, namedtuple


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
# Utility functions
# ---------------------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description='Count CRISPR guide UMIs per cell from 10x Genomics R1+R2 FASTQ files'
    )
    parser.add_argument(
        '--ref-csv', required=True,
        help='Path to Cell Ranger Feature Reference CSV file'
    )
    parser.add_argument(
        '--lib-list', required=True,
        help='Path to library TSV (columns: name, r1, r2)'
    )
    parser.add_argument(
        '--output-dir', required=True,
        help='Output directory'
    )
    parser.add_argument(
        '--report-interval', type=int, default=1000000,
        help='Report progress every N reads (default: 1000000)'
    )
    parser.add_argument(
        '--workers', type=int, default=1,
        help='Number of parallel worker processes (default: 1)'
    )
    parser.add_argument(
        '--chunk-size', type=int, default=200000,
        help='Number of read pairs per chunk for multiprocessing (default: 200000)'
    )
    parser.add_argument(
        '--whitelist-tru', required=True,
        help='Path to TruSeq cell barcode whitelist (1 column)'
    )
    parser.add_argument(
        '--translation-nxt', required=True,
        help='Path to Nextera<->TruSeq translation table (2 columns)'
    )
    parser.add_argument(
        '--fc-library-names', default='',
        help='Comma-separated library names that are Feature Barcode (Nextera). '
             'All others are treated as Gene Expression (TruSeq).'
    )
    parser.add_argument(
        '--bc-confidence-threshold', type=float, default=0.975,
        help='Minimum posterior confidence for cell barcode correction (default: 0.975)'
    )
    parser.add_argument(
        '--pattern-mm', default='10%',
        help='Allowed mismatches for capture pattern matching. '
             'Integer (e.g. 1, 2) or percentage string (e.g. 10%%). (default: 10%%)'
    )
    parser.add_argument(
        '--sequence-mm', default='10%',
        help='Allowed mismatches for gRNA sequence matching. '
             'Integer or percentage string. (default: 10%%)'
    )
    parser.add_argument(
        '--max-n-bases', type=int, default=0,
        help='Maximum allowed N bases in capture pattern/gRNA region. '
             'N bases in cell barcodes or UMIs are no longer used as a discard criterion. '
             '(default: 0)'
    )
    parser.add_argument(
        '--allow-indel', action='store_true',
        help='Enable indel-aware fallback matching for gRNA. (default: False)'
    )
    parser.add_argument(
        '--max-indel', type=int, default=1,
        help='Maximum allowed insertions plus deletions for gRNA matching. (default: 1)'
    )
    parser.add_argument(
        '--indel-sub-mm', type=int, default=2,
        help='Maximum substitution mismatches allowed in the indel gRNA path. (default: 2)'
    )
    parser.add_argument(
        '--barcode-captures', default='',
        help='Comma-separated capture sequences (reference pattern without "(BC)") '
             'whose features are construct barcodes. All other capture sequences are '
             'treated as spacer slots. When set, a UMI whose spacer slots (>=2) all '
             'agree on one construct is assigned to that construct even if barcode '
             'reads point elsewhere. (default: off)'
    )
    args = parser.parse_args()
    if args.max_indel < 0:
        parser.error('--max-indel must be a non-negative integer')
    args.barcode_captures = {
        x.strip().upper() for x in args.barcode_captures.split(',') if x.strip()
    } or None
    if args.allow_indel and edlib is None:
        print(
            'ERROR: --allow-indel requires the Python package edlib '
            '(pip install edlib). Import error: {}'.format(EDLIB_IMPORT_ERROR),
            file=sys.stderr
        )
        sys.exit(1)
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
    
    Percentage is converted as max(1, round(len * pct / 100)).
    """
    arg = str(arg).strip()
    if arg.endswith('%'):
        pct = float(arg[:-1])
        return max(1, round(seq_len * pct / 100))
    else:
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
    if pattern.startswith(bc_tag):
        capture_seq = pattern[len(bc_tag):]
        capture_pos = 'front'
    elif pattern.endswith(bc_tag):
        capture_seq = pattern[:-len(bc_tag)]
        capture_pos = 'back'
    else:
        # Fallback: assume back (legacy style)
        capture_seq = pattern.replace('(BC)', '').replace('(bc)', '')
        capture_pos = 'back'
    return capture_seq, capture_pos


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
    """Load feature reference CSV and build capture / gRNA lookup structures.
    
    """
    # Intermediate structure: capture_groups[(read, capture_seq, capture_pos)] = grna_map
    capture_groups = defaultdict(dict)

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

            capture_seq, capture_pos = _parse_pattern_position(raw_pattern)
            if not capture_seq:
                continue

            key = (read, capture_seq, capture_pos)
            value = (gid, gname, sequence, target_gene_id, target_gene_name)
            capture_groups[key][sequence] = value

    if not capture_groups:
        raise ValueError('No valid capture sequences found in reference CSV.')

    ref_data = {
        'pattern_mm_arg': pattern_mm_arg,
        'sequence_mm_arg': sequence_mm_arg,
        'captures': {},  # read -> { (capture_seq, capture_pos): capture_info }
    }

    for (read, capture_seq, capture_pos), grna_map in capture_groups.items():
        capture_len = len(capture_seq)
        capture_max_mm = max_mismatch_allowed(capture_len, pattern_mm_arg)
        capture_lookup = build_capture_lookup(capture_seq, capture_max_mm)

        lookups = build_grna_mismatch_lookup(grna_map)
        # Per-library max_mm will be set in process_library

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
# Whitelist and translation
# ---------------------------------------------------------------------------

def load_whitelist_and_translation(tru_path, nxt_path):
    """Load TruSeq whitelist and Nextera<->TruSeq translation table.

    The NXT file may have columns in either order. We auto-detect which
    column corresponds to TruSeq by overlap with the TRU whitelist and
    treat the other column as Nextera.
    """
    # Fast bulk load
    with open(tru_path, 'r', encoding='utf-8') as f:
        tru_set = set(f.read().split())

    with open(nxt_path, 'r', encoding='utf-8') as f:
        lines = f.read().splitlines()

    pairs = []
    col1_list = []
    col2_list = []
    for line in lines:
        parts = line.split()
        if len(parts) >= 2:
            pairs.append((parts[0], parts[1]))
            col1_list.append(parts[0])
            col2_list.append(parts[1])

    col1_set = set(col1_list)
    col2_set = set(col2_list)
    col1_in_tru = len(col1_set & tru_set)
    col2_in_tru = len(col2_set & tru_set)

    if col2_in_tru > col1_in_tru:
        # column 2 is TruSeq, column 1 is Nextera
        nxt_set = col1_set
        nxt_to_tru = {a: b for a, b in pairs}
    else:
        # column 1 is TruSeq, column 2 is Nextera
        nxt_set = col2_set
        nxt_to_tru = {b: a for a, b in pairs}

    return {
        'tru_set': tru_set,
        'nxt_set': nxt_set,
        'nxt_to_tru': nxt_to_tru,
    }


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
                                 allow_indel=False):
    """Search capture sequence in seq, allowing substitution mismatches only.
    
    capture_info contains 'seq', 'len', 'max_mm', 'lookup', 'capture_pos'.
    Returns CaptureMatch(pos, mm, indel_count, grna_start) or None.
    """
    capture_seq = capture_info['capture_seq']
    capture_pos = capture_info['capture_pos']
    cap_len = capture_info['capture_len']
    max_mm = capture_info['capture_max_mm']
    lookup = capture_info['capture_lookup']
    seq_len = len(seq)
    grna_len = capture_info['lookups']['seq_len']
    min_grna_len = grna_len - 1 if allow_indel else grna_len

    if seq_len < cap_len:
        return None

    # Step 1: substitution-only search with priority exact -> 1mm -> 2mm
    #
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
                # Verify actual Hamming distance (handles N in seq)
                actual_mm = hamming_distance(seq[pos:pos + cap_len], capture_seq)
                if actual_mm <= mm:
                    # Check N base limit in the matched region
                    n_in_region = count_n_bases(seq[pos:pos + cap_len])
                    if n_in_region > max_n_bases:
                        start = pos + 1
                        continue
                    if capture_pos == 'back':
                        grna_start = pos + cap_len
                        has_enough_grna = grna_start + min_grna_len <= seq_len
                    else:  # front
                        grna_start = pos - grna_len
                        has_enough_grna = pos >= min_grna_len
                    if grna_start < 0 and not allow_indel:
                        start = pos + 1
                        continue
                    if not has_enough_grna:
                        start = pos + 1
                        continue
                    return CaptureMatch(pos, actual_mm, 0, grna_start)
                start = pos + 1

    # Step 2: 2-mm bucketed search using pigeonhole principle
    #
    if max_mm >= 2 and cap_len >= 9:
        best_pos = -1
        best_mm = max_mm + 1
        checked = set()
        slices = lookup['slices']
        buckets = lookup['buckets']
        for idx, (slice_start, slice_end) in enumerate(slices):
            bucket = buckets[idx]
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
                        window = seq[candidate_pos:candidate_pos + cap_len]
                        mm = hamming_distance(window, capture_seq)
                        if mm < best_mm and mm <= max_mm:
                            # Check N limit only for promising candidates
                            n_in_window = count_n_bases(window)
                            if n_in_window <= max_n_bases:
                                best_pos = candidate_pos
                                best_mm = mm
                    start = pos + 1
        if best_pos != -1:
            if capture_pos == 'back':
                grna_start = best_pos + cap_len
                has_enough_grna = grna_start + min_grna_len <= seq_len
            else:
                grna_start = best_pos - grna_len
                has_enough_grna = best_pos >= min_grna_len
            if has_enough_grna and (grna_start >= 0 or allow_indel):
                return CaptureMatch(best_pos, best_mm, 0, grna_start)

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


def parse_cigar_ops(cigar):
    """Parse an edlib CIGAR string into (substitutions, insertions, deletions)."""
    substitutions = insertions = deletions = 0
    for count, op in re.findall(r'(\d+)([=XIDM])', cigar or ''):
        count = int(count)
        if op == 'X':
            substitutions += count
        elif op == 'I':
            insertions += count
        elif op == 'D':
            deletions += count
        # edlib task='path' emits =/X/I/D; M is retained for compatibility.
    return substitutions, insertions, deletions


def _capture_anchored_endpoint_indels(locations, candidate_length, capture_pos):
    """Count HW-free target bases at the capture-adjacent gRNA endpoint.

    In HW mode target prefix/suffix outside the aligned infix are free. The
    endpoint next to a matched capture sequence is not a biological flank:
    skipped bases there represent a terminal gRNA insertion and must count as
    indels. The far endpoint is deliberately left free because the wide window
    contains read sequence beyond the unanchored gRNA end.
    """
    if not locations or capture_pos not in ('back', 'front'):
        return 0
    if capture_pos == 'back':
        # gRNA starts immediately after capture; choose the leftmost optimum.
        start, _end = min(locations, key=lambda loc: loc[0])
        return start
    # gRNA ends immediately before capture; choose the rightmost optimum.
    _start, end = max(locations, key=lambda loc: loc[1])
    return candidate_length - 1 - end


def collect_grna_edlib_candidates(candidate_window, lookups, max_mm, max_indel,
                                   capture_pos=None):
    """Return threshold-passing (value, substitutions, indels) edlib hits.

    Reference is the edlib query and the wide candidate window is the target.
    ``capture_pos`` enables correction for target bases HW would otherwise
    freely trim at the gRNA endpoint adjacent to the capture sequence.
    """
    if edlib is None:
        raise RuntimeError('edlib is required for indel-aware gRNA matching')

    matches = []
    cutoff = max_mm + max_indel
    for reference, value in lookups['grna_map'].items():
        result = edlib.align(reference, candidate_window, mode='HW',
                             task='path', k=cutoff)
        if result['editDistance'] < 0:
            continue
        substitutions, insertions, deletions = parse_cigar_ops(result['cigar'])
        indels = insertions + deletions
        indels += _capture_anchored_endpoint_indels(
            result.get('locations'), len(candidate_window), capture_pos
        )
        if substitutions <= max_mm and indels <= max_indel:
            matches.append((value, substitutions, indels))
    return matches


def match_grna_edlib(candidate_window, lookups, max_mm, max_indel,
                      capture_pos=None):
    """Public edlib matching entry point."""
    return collect_grna_edlib_candidates(
        candidate_window, lookups, max_mm, max_indel, capture_pos=capture_pos
    )


def match_grna_with_mismatches(
    candidate_20, candidate_quals_20, candidate_window=None,
    candidate_window_quals=None, lookups=None, max_n_bases=0,
    allow_indel=False, max_indel=1, indel_sub_mm=2, capture_pos=None,
    return_all=False
):
    """Use substitution-first matching with an edlib-only fallback.

    A unique substitution-only result is final.  This intentionally gives
    sub_2 priority over a possible indel_1 result.  edlib is consulted only
    when substitution matching cannot make a unique assignment.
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

    # Strict fallback: keep indel=0 results because HW can trim a terminal
    # indel for free. The capture-side endpoint audit in collect_* corrects it.
    edlib_matches = []
    seen_edlib_keys = set()
    if candidate_window is not None and count_n_bases(candidate_window) <= max_n_bases:
        for window in expand_n_bases(candidate_window):
            for value, mm, indel in collect_grna_edlib_candidates(
                    window, lookups, indel_sub_mm, max_indel,
                    capture_pos=capture_pos):
                key = (value[0], value[1], value[2], mm, indel)
                if key not in seen_edlib_keys:
                    seen_edlib_keys.add(key)
                    edlib_matches.append((value, mm, indel, candidate_window))

    # Within true fallback, fewer indels are preferred before substitutions.
    return _resolve_matches(edlib_matches, lambda x: (x[2], x[1]))


# ---------------------------------------------------------------------------
# Chunk processing
# ---------------------------------------------------------------------------

RawRecord = namedtuple('RawRecord', [
    'cell_barcode', 'umi', 'gene_id', 'gene_name',
    'target_gene_id', 'target_gene_name', 'observed_sequence',
    'matched_ref_sequence',
    'mismatch', 'indel', 'source_read', 'read_name'
])


def make_empty_stats():
    return {
        'total_reads': 0,
        'reads_after_bc_correction': 0,
        'name_mismatch_skipped': 0,
        'cell_barcode_exact': 0,
        'cell_barcode_corrected': 0,
        'cell_barcode_uncorrectable': 0,
        'r1_pattern_matched': 0,
        'r2_pattern_matched': 0,
        'r1_grna_mapped': 0,
        'r2_grna_mapped': 0,
        'r1_grna_no_match': 0,
        'r1_grna_ambiguous': 0,
        'r2_grna_no_match': 0,
        'r2_grna_ambiguous': 0,
        'r1_indel_matches': 0,
        'r2_indel_matches': 0,
        'reads_r1_only_mapped': 0,
        'reads_r2_only_mapped': 0,
        'reads_both_mapped': 0,
        'reads_neither_mapped': 0,
        'umi_spacer_priority_applied': 0,
        'umi_spacer_priority_changed': 0,
    }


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
            allow_indel=allow_indel and max_indel > 0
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
    if capture_pos == 'back':
        start_20 = capture_end
        start_wide = capture_end
    else:
        start_20 = capture_start - seq_len
        start_wide = capture_start - (seq_len + 2 * max_indel)
    candidate_20, candidate_quals_20 = _slice_candidate(start_20, seq_len)
    candidate_window, candidate_window_quals = _slice_candidate(
        start_wide, seq_len + 2 * max_indel
    )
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

    If umi_slots is given (--barcode-captures), spacer consensus is checked
    first: when two or more spacer slots agree on one construct and the
    barcode slot points to another, the spacer construct wins without a vote.
    """
    gene_umi_records = {}
    for (cell, umi), gname_dict in umi_gene_votes.items():
        gname = _vote_umi_gene(gname_dict)
        if umi_slots is not None:
            spacer_gname = _spacer_consensus(umi_slots[(cell, umi)])
            if spacer_gname is not None:
                stats['umi_spacer_priority_applied'] += 1
                if spacer_gname != gname:
                    stats['umi_spacer_priority_changed'] += 1
                gname = spacer_gname
        if gname is not None:
            gene_umi_records[(cell, umi, gname)] = gname_dict[gname][2]
    return gene_umi_records


def process_chunk(chunk, ref_data):
    """Process a chunk of read pairs and return partial results."""
    captures = ref_data['captures']
    r1_captures = captures.get('R1', {})
    r2_captures = captures.get('R2', {})

    bc_data = ref_data.get('bc_data')
    is_fc = ref_data.get('is_fc', False)
    bc_threshold = ref_data.get('bc_confidence_threshold', 0.975)
    max_n_bases = ref_data.get('max_n_bases', 0)
    allow_indel = ref_data.get('allow_indel', False)
    max_indel = ref_data.get('max_indel', 1)
    indel_sub_mm = ref_data.get('indel_sub_mm', 2)
    barcode_captures = ref_data.get('barcode_captures')

    stats = make_empty_stats()
    umi_gene_votes = {}  # (cell, umi) -> {gname: [count, best_score, best_record]}
    umi_slots = {} if barcode_captures is not None else None  # (cell, umi) -> {slot: {gname}}
    raw_records = []

    # ---- Cell barcode correction setup ----
    source_set = None
    nxt_to_tru = None
    prior_counts = ref_data.get('bc_prior_counts')
    whitelist_size = None
    if bc_data is not None:
        if is_fc:
            source_set = bc_data['nxt_set']
            nxt_to_tru = bc_data['nxt_to_tru']
            whitelist_size = len(bc_data['nxt_set'])
        else:
            source_set = bc_data['tru_set']
            whitelist_size = len(bc_data['tru_set'])

    total_prior = sum(prior_counts.values()) if prior_counts else 0

    # ---- Main loop ----
    for r1_name, r1_seq_raw, r1_qual, r2_name, r2_seq_raw, r2_qual in chunk:
        stats['total_reads'] += 1

        if len(r1_seq_raw) < 28 or len(r1_qual) < 16:
            continue

        r1_seq = r1_seq_raw.upper()
        r2_seq = r2_seq_raw.upper()
        r1_quals = r1_qual
        r2_quals = r2_qual if r2_qual else ''.join([chr(33 + 30)] * len(r2_seq))

        if normalize_read_name(r1_name) != normalize_read_name(r2_name):
            stats['name_mismatch_skipped'] += 1
            continue

        obs_bc = r1_seq[:16]
        umi = r1_seq[16:28]

        # Cell barcode correction
        # Cell Ranger aligned: N in UMI no longer triggers discard
        if source_set is not None:
            corrected_source = correct_cell_barcode(
                obs_bc, r1_qual, source_set, prior_counts, bc_threshold,
                whitelist_size=whitelist_size,
                total_prior=total_prior
            )
            if corrected_source is None:
                stats['cell_barcode_uncorrectable'] += 1
                continue
            if corrected_source == obs_bc:
                stats['cell_barcode_exact'] += 1
            else:
                stats['cell_barcode_corrected'] += 1
            if is_fc:
                cell_barcode = nxt_to_tru.get(corrected_source)
                if cell_barcode is None:
                    stats['cell_barcode_uncorrectable'] += 1
                    continue
            else:
                cell_barcode = corrected_source
        else:
            cell_barcode = obs_bc

        stats['reads_after_bc_correction'] += 1

        # ---- R1 processing ----
        r1_best, r1_all, r1_pattern_matched, r1_grna_reason = _process_one_read(
            r1_seq, r1_quals, r1_captures, max_n_bases,
            allow_indel, max_indel, indel_sub_mm,
            return_all=True
        )

        if r1_pattern_matched:
            stats['r1_pattern_matched'] += 1
        if r1_best is not None:
            stats['r1_grna_mapped'] += 1
            if r1_best[2] > 0:
                stats['r1_indel_matches'] += 1
        elif r1_grna_reason == 'no_match':
            stats['r1_grna_no_match'] += 1
        elif r1_grna_reason == 'ambiguous':
            stats['r1_grna_ambiguous'] += 1

        # ---- R2 processing ----
        r2_best, r2_all, r2_pattern_matched, r2_grna_reason = _process_one_read(
            r2_seq, r2_quals, r2_captures, max_n_bases,
            allow_indel, max_indel, indel_sub_mm,
            return_all=True
        )

        if r2_pattern_matched:
            stats['r2_pattern_matched'] += 1
        if r2_best is not None:
            stats['r2_grna_mapped'] += 1
            if r2_best[2] > 0:
                stats['r2_indel_matches'] += 1
        elif r2_grna_reason == 'no_match':
            stats['r2_grna_no_match'] += 1
        elif r2_grna_reason == 'ambiguous':
            stats['r2_grna_ambiguous'] += 1

        # ---- Update read-level mapping category stats ----
        r1_mapped = r1_best is not None
        r2_mapped = r2_best is not None
        if r1_mapped and r2_mapped:
            stats['reads_both_mapped'] += 1
        elif r1_mapped:
            stats['reads_r1_only_mapped'] += 1
        elif r2_mapped:
            stats['reads_r2_only_mapped'] += 1
        else:
            stats['reads_neither_mapped'] += 1

        # ---- Build raw records ----
        # Only output reads that successfully matched a gRNA
        for value, mm, indel, observed_sequence, cap_info in r1_all + r2_all:
            gid, gname, seq, target_gid, target_gname = value
            source_read = 'R1' if cap_info in r1_captures.values() else 'R2'
            raw_records.append(RawRecord(
                cell_barcode=cell_barcode,
                umi=umi,
                gene_id=gid,
                gene_name=gname,
                target_gene_id=target_gid,
                target_gene_name=target_gname,
                observed_sequence=observed_sequence,
                matched_ref_sequence=seq,
                mismatch=mm,
                indel=indel,
                source_read=source_read,
                read_name=normalize_read_name(r1_name)
            ))

        # ---- Update UMI gene votes (deduplicated) ----
        # Collect per-read-pair votes and merge into chunk-level umi_gene_votes.
        # Reads with N in UMI are kept in raw_records but excluded from voting.
        if 'N' in umi.upper():
            continue

        if barcode_captures is not None:
            slots = umi_slots.setdefault((cell_barcode, umi), {})
            for value, mm, indel, observed_sequence, cap_info in r1_all + r2_all:
                slot = (BARCODE_SLOT if cap_info['capture_seq'] in barcode_captures
                        else cap_info['capture_seq'])
                slots.setdefault(slot, set()).add(value[1])

        gene_matches = defaultdict(list)
        for value, mm, indel, observed_sequence, cap_info in r1_all:
            gid, gname, seq, target_gid, target_gname = value
            is_r1 = True
            gene_matches[gname].append((gid, mm, indel, is_r1, target_gid, target_gname))
        for value, mm, indel, observed_sequence, cap_info in r2_all:
            gid, gname, seq, target_gid, target_gname = value
            is_r1 = False
            gene_matches[gname].append((gid, mm, indel, is_r1, target_gid, target_gname))

        # Per read pair: one candidate per gname, counting supporting read ends.
        pair_candidates = {}
        for gname, matches in gene_matches.items():
            # Priority: lower mm+indel, lower mm, R1 preferred, smaller gid
            best = min(matches, key=lambda x: (x[1] + x[2], x[1], not x[3], x[0]))
            best_gid, best_mm, best_indel, best_is_r1, best_target_gid, best_target_gname = best
            score = (best_mm + best_indel, best_mm, not best_is_r1, best_gid)
            record = (best_gid, best_mm, best_is_r1, best_indel,
                      best_target_gid, best_target_gname)
            # This read pair may support the same gname from both R1 and R2
            count = len(matches)
            pair_candidates[gname] = (count, score, record)

        # Merge pair-level candidates into chunk-level umi_gene_votes
        for gname, (count, score, record) in pair_candidates.items():
            umi_key = (cell_barcode, umi)
            if umi_key not in umi_gene_votes:
                umi_gene_votes[umi_key] = {}
            if gname not in umi_gene_votes[umi_key]:
                umi_gene_votes[umi_key][gname] = [0, score, record]
            umi_gene_votes[umi_key][gname][0] += count
            if score < umi_gene_votes[umi_key][gname][1]:
                umi_gene_votes[umi_key][gname][1] = score
                umi_gene_votes[umi_key][gname][2] = record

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


def _open_fastq(path):
    """Open plain text or gzip-compressed FASTQ."""
    open_func = gzip.open if path.endswith('.gz') else open
    return open_func(path, 'rt', encoding='utf-8', errors='replace')


def _count_barcode_priors(r1_path, source_set):
    """Count global exact-match frequencies for whitelist barcodes from R1."""
    prior_counts = defaultdict(int)
    total = 0
    with _open_fastq(r1_path) as f:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline()
            f.readline()  # plus line
            f.readline()  # quality line
            if not seq:
                break
            seq = seq.strip()
            if len(seq) >= 16:
                obs = seq[:16].upper()
                if obs in source_set:
                    prior_counts[obs] += 1
                    total += 1
    return prior_counts, total


def _count_barcode_priors_for_pairs(read_pairs, source_set):
    """Count barcode priors across all R1 files belonging to one library."""
    merged_counts = defaultdict(int)
    merged_total = 0
    for r1_path, _ in read_pairs:
        prior_counts, prior_total = _count_barcode_priors(r1_path, source_set)
        merged_total += prior_total
        for bc, count in prior_counts.items():
            merged_counts[bc] += count
    return merged_counts, merged_total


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


def process_library(lib_name, read_pairs, ref_data, args):
    """Process one logical library made of one or more R1/R2 FASTQ pairs."""
    workers = args.workers
    chunk_size = args.chunk_size
    report_interval = args.report_interval
    read_pairs = [
        (os.path.normpath(r1), os.path.normpath(r2))
        for r1, r2 in read_pairs
    ]

    fc_names = set(
        x.strip() for x in args.fc_library_names.split(',') if x.strip()
    )
    is_fc = lib_name in fc_names

    # Update lookup max_mm per args
    ref_data = {
        **ref_data,
        'pattern_mm_arg': args.pattern_mm,
        'sequence_mm_arg': args.sequence_mm,
    }
    _set_lookup_max_mm(ref_data, args.pattern_mm, args.sequence_mm)

    lib_ref_data = {
        **ref_data,
        'is_fc': is_fc,
        'bc_confidence_threshold': args.bc_confidence_threshold,
        'max_n_bases': args.max_n_bases,
        'allow_indel': args.allow_indel,
        'max_indel': args.max_indel,
        'indel_sub_mm': args.indel_sub_mm,
        'barcode_captures': args.barcode_captures,
    }

    # ---- Global barcode prior counting (Pass 1) ----
    bc_data = ref_data.get('bc_data')
    if bc_data is not None:
        source_set = bc_data['nxt_set'] if is_fc else bc_data['tru_set']
        print(
            f"[{lib_name}] Counting global barcode priors from "
            f"{len(read_pairs)} R1 file(s) ...",
            file=sys.stderr, flush=True
        )
        prior_counts, prior_total = _count_barcode_priors_for_pairs(
            read_pairs, source_set
        )
        lib_ref_data['bc_prior_counts'] = prior_counts
        print(
            f"[{lib_name}] Prior: {prior_total:,} exact whitelist observations, "
            f"{len(prior_counts):,} unique barcodes",
            file=sys.stderr, flush=True
        )

    umi_gene_votes = {}  # global (cell, umi) -> gene vote accumulator
    umi_slots = {} if lib_ref_data.get('barcode_captures') is not None else None
    raw_records = []
    stats = make_empty_stats()

    t0 = time.time()
    last_report_time = t0
    reads_since_report = 0
    total_reads_reported = 0

    if workers <= 1:
        # Single-threaded streaming
        chunk = []
        for pair_idx, (r1_path, r2_path) in enumerate(read_pairs, start=1):
            print(
                f"[{lib_name}] Reading file pair {pair_idx}/{len(read_pairs)}\n"
                f"  R1: {r1_path}\n  R2: {r2_path}",
                file=sys.stderr, flush=True
            )
            with _open_fastq(r1_path) as f1, _open_fastq(r2_path) as f2:
                while True:
                    r1_lines = [f1.readline() for _ in range(4)]
                    r2_lines = [f2.readline() for _ in range(4)]

                    if not r1_lines[0] or not r2_lines[0]:
                        break

                    chunk.append((
                        r1_lines[0].strip(),
                        r1_lines[1].strip(),
                        r1_lines[3].strip(),
                        r2_lines[0].strip(),
                        r2_lines[1].strip(),
                        r2_lines[3].strip(),
                    ))

                    if len(chunk) >= chunk_size:
                        partial_raw, partial_votes, partial_slots, partial_stats = process_chunk(chunk, lib_ref_data)
                        _merge_partial_results(
                            raw_records, umi_gene_votes, umi_slots, stats,
                            partial_raw, partial_votes, partial_slots, partial_stats
                        )
                        reads_since_report += len(chunk)
                        total_reads_reported += len(chunk)
                        chunk = []

                        if reads_since_report >= report_interval:
                            _print_progress(
                                lib_name, total_reads_reported, stats, t0,
                                last_report_time
                            )
                            reads_since_report = 0
                            last_report_time = time.time()

        if chunk:
            partial_raw, partial_votes, partial_slots, partial_stats = process_chunk(chunk, lib_ref_data)
            _merge_partial_results(
                raw_records, umi_gene_votes, umi_slots, stats,
                partial_raw, partial_votes, partial_slots, partial_stats
            )
            total_reads_reported += len(chunk)

    else:
        # Multi-process chunked processing
        pool = mp.Pool(workers, initializer=init_worker, initargs=(lib_ref_data,))

        try:
            chunk_buffer = []
            pending_results = []
            max_inflight = workers * 2

            for pair_idx, (r1_path, r2_path) in enumerate(read_pairs, start=1):
                print(
                    f"[{lib_name}] Reading file pair {pair_idx}/{len(read_pairs)}\n"
                    f"  R1: {r1_path}\n  R2: {r2_path}",
                    file=sys.stderr, flush=True
                )
                with _open_fastq(r1_path) as f1, _open_fastq(r2_path) as f2:
                    while True:
                        r1_lines = [f1.readline() for _ in range(4)]
                        r2_lines = [f2.readline() for _ in range(4)]

                        if not r1_lines[0] or not r2_lines[0]:
                            break

                        chunk_buffer.append((
                            r1_lines[0].strip(),
                            r1_lines[1].strip(),
                            r1_lines[3].strip(),
                            r2_lines[0].strip(),
                            r2_lines[1].strip(),
                            r2_lines[3].strip(),
                        ))

                        if len(chunk_buffer) >= chunk_size:
                            if len(pending_results) >= max_inflight:
                                partial_raw, partial_votes, partial_slots, partial_stats = pending_results.pop(0).get()
                                _merge_partial_results(
                                    raw_records, umi_gene_votes, umi_slots, stats,
                                    partial_raw, partial_votes, partial_slots, partial_stats
                                )
                                processed = partial_stats['total_reads']
                                reads_since_report += processed
                                total_reads_reported += processed
                                if reads_since_report >= report_interval:
                                    _print_progress(
                                        lib_name, total_reads_reported, stats, t0,
                                        last_report_time
                                    )
                                    reads_since_report = 0
                                    last_report_time = time.time()

                            pending_results.append(
                                pool.apply_async(worker_process_chunk, (chunk_buffer,))
                            )
                            chunk_buffer = []

                if chunk_buffer:
                    pending_results.append(
                        pool.apply_async(worker_process_chunk, (chunk_buffer,))
                    )

            # Collect remaining results
            for res in pending_results:
                partial_raw, partial_votes, partial_slots, partial_stats = res.get()
                _merge_partial_results(
                    raw_records, umi_gene_votes, umi_slots, stats,
                    partial_raw, partial_votes, partial_slots, partial_stats
                )
                processed = partial_stats['total_reads']
                reads_since_report += processed
                total_reads_reported += processed
                if reads_since_report >= report_interval:
                    _print_progress(
                        lib_name, total_reads_reported, stats, t0,
                        last_report_time
                    )
                    reads_since_report = 0
                    last_report_time = time.time()

        finally:
            pool.close()
            pool.join()

    elapsed = time.time() - t0
    rps = stats['total_reads'] / elapsed if elapsed > 0 else 0

    # Resolve UMI gene conflicts globally after all chunks are merged.
    # One (cell, umi) is assigned to exactly one gname (spacer consensus first
    # if --barcode-captures is set, then read count vote).
    gene_umi_records = _resolve_umi_gene_conflicts(umi_gene_votes, umi_slots, stats)

    # Build output counts with explicit substitution / indel separation.
    # gene_counts[(cell, gname)] = {'perfect': n, 'sub': {1: n1, ...}, 'indel': n}
    gene_counts = defaultdict(lambda: {'perfect': 0, 'sub': defaultdict(int), 'indel': 0})

    umi_from_r1 = 0
    umi_from_r2 = 0
    umi_with_indel = 0
    sub_mm_distribution = defaultdict(int)
    indel_distribution = defaultdict(int)

    for (cell, umi, gname), (gid, mm, is_r1, indel, target_gid, target_gname) in gene_umi_records.items():
        if mm == 0 and indel == 0:
            gene_counts[(cell, gname)]['perfect'] += 1
            sub_mm_distribution[0] += 1
        elif indel == 0:
            gene_counts[(cell, gname)]['sub'][mm] += 1
            sub_mm_distribution[mm] += 1
        else:
            gene_counts[(cell, gname)]['indel'] += 1
            indel_distribution[indel] += 1
        if is_r1:
            umi_from_r1 += 1
        else:
            umi_from_r2 += 1
        if indel > 0:
            umi_with_indel += 1

    stats['unique_cells'] = len(set(k[0] for k in gene_umi_records))
    stats['unique_genes'] = len(set(k[2] for k in gene_umi_records))
    stats['unique_ids'] = len(set(v[0] for v in gene_umi_records.values()))
    stats['total_umi'] = len(gene_umi_records)
    stats['umi_from_r1'] = umi_from_r1
    stats['umi_from_r2'] = umi_from_r2
    stats['umi_with_indel'] = umi_with_indel
    stats['sub_mm_distribution'] = dict(sub_mm_distribution)
    stats['indel_distribution'] = dict(indel_distribution)
    stats['elapsed'] = elapsed
    stats['rps'] = rps

    stats['allow_indel'] = args.allow_indel
    return gene_counts, raw_records, stats


def _merge_partial_results(raw_records, umi_gene_votes, umi_slots, stats,
                           partial_raw, partial_votes, partial_slots, partial_stats):
    """Merge a chunk's results into the global results."""
    raw_records.extend(partial_raw)

    if umi_slots is not None:
        for key, slots in partial_slots.items():
            merged = umi_slots.setdefault(key, {})
            for slot, gnames in slots.items():
                merged.setdefault(slot, set()).update(gnames)

    # Accumulate UMI gene votes across chunks / processes.
    for (cell, umi), gname_dict in partial_votes.items():
        if (cell, umi) not in umi_gene_votes:
            umi_gene_votes[(cell, umi)] = {}
        for gname, (count, score, record) in gname_dict.items():
            if gname not in umi_gene_votes[(cell, umi)]:
                umi_gene_votes[(cell, umi)][gname] = [0, score, record]
            umi_gene_votes[(cell, umi)][gname][0] += count
            if score < umi_gene_votes[(cell, umi)][gname][1]:
                umi_gene_votes[(cell, umi)][gname][1] = score
                umi_gene_votes[(cell, umi)][gname][2] = record

    for k in stats:
        stats[k] += partial_stats.get(k, 0)


def _print_progress(lib_name, total_reads, stats, t0, last_report_time):
    """Print progress to stderr."""
    elapsed = time.time() - t0
    interval_time = time.time() - last_report_time
    rps = total_reads / elapsed if elapsed > 0 else 0
    interval_rps = stats['total_reads'] / interval_time if interval_time > 0 else 0
    print(
        f"[{lib_name}] {total_reads:,} reads processed | "
        f"R1 pat={stats['r1_pattern_matched']:,} grna={stats['r1_grna_mapped']:,} | "
        f"R2 pat={stats['r2_pattern_matched']:,} grna={stats['r2_grna_mapped']:,} | "
        f"{rps:,.0f} reads/sec overall ({interval_rps:,.0f} interval)",
        file=sys.stderr, flush=True
    )


# ---------------------------------------------------------------------------
# Output writing
# ---------------------------------------------------------------------------

def determine_max_mm(gene_counts):
    """Determine maximum observed substitution mismatch level."""
    max_sub_mm = 0
    for counts in gene_counts.values():
        for mm in counts['sub'].keys():
            if mm > max_sub_mm:
                max_sub_mm = mm
    return max_sub_mm


def write_outputs(lib_name, output_dir, gene_counts, raw_records, stats):
    """Write all output files for one library."""
    os.makedirs(output_dir, exist_ok=True)

    max_sub_mm = determine_max_mm(gene_counts)
    if max_sub_mm == 0:
        max_sub_mm = 1

    allow_indel = stats.get('allow_indel', False)
    # Output columns split into sub_X and indel_1.
    sub_cols = [f'sub_{mm}' for mm in range(1, max_sub_mm + 1)]
    indel_cols = ['indel_1'] if allow_indel else []

    # A. output_by_gene
    gene_path = os.path.join(output_dir, f'output_by_gene_{lib_name}.csv')
    with open(gene_path, 'w', newline='', encoding='utf-8-sig') as f:
        writer = csv.writer(f)
        writer.writerow(['cell_barcode', 'gene_name', 'count', 'perfect_match'] + sub_cols + indel_cols)
        for (cell, gname), counts in sorted(gene_counts.items()):
            total = counts['perfect'] + sum(counts['sub'].values()) + counts['indel']
            row = [cell, gname, total, counts['perfect']]
            for mm in range(1, max_sub_mm + 1):
                row.append(counts['sub'].get(mm, 0))
            if allow_indel:
                row.append(counts['indel'])
            writer.writerow(row)

    # B. output_raw_reads
    raw_path = os.path.join(output_dir, f'output_raw_reads_{lib_name}.csv')
    with open(raw_path, 'w', newline='', encoding='utf-8-sig') as f:
        writer = csv.writer(f)
        writer.writerow([
            'cell_barcode', 'umi', 'gene_id', 'gene_name',
            'target_gene_id', 'target_gene_name', 'observed_sequence',
            'matched_ref_sequence',
            'mismatch', 'indel', 'source_read', 'read_name'
        ])
        for rec in raw_records:
            writer.writerow([
                rec.cell_barcode, rec.umi, rec.gene_id, rec.gene_name,
                rec.target_gene_id, rec.target_gene_name, rec.observed_sequence,
                rec.matched_ref_sequence,
                rec.mismatch, rec.indel, rec.source_read, rec.read_name
            ])

    # C. output_stats
    stats_path = os.path.join(output_dir, f'output_stats_{lib_name}.csv')
    sub_mm_dist = stats.get('sub_mm_distribution', {})
    indel_dist = stats.get('indel_distribution', {})
    max_obs_sub_mm = max(sub_mm_dist.keys() | {0})
    umi_mm_cols = ['umi_perfect_match'] + \
        [f'umi_substitution_{mm}' for mm in range(1, max_obs_sub_mm + 1)]
    if allow_indel:
        umi_mm_cols.append('umi_indel_1')

    before_cols = [
        'stage', 'total_reads_processed', 'reads_after_bc_correction',
        'cell_barcode_exact', 'cell_barcode_corrected', 'cell_barcode_uncorrectable',
        'name_mismatch_skipped',
        'r1_pattern_matched', 'r2_pattern_matched',
        'r1_grna_mapped', 'r2_grna_mapped',
        'r1_grna_no_match', 'r1_grna_ambiguous',
        'r2_grna_no_match', 'r2_grna_ambiguous',
        'r1_indel_matches', 'r2_indel_matches',
        'reads_r1_only_mapped', 'reads_r2_only_mapped',
        'reads_both_mapped', 'reads_neither_mapped'
    ]
    after_cols = [
        'total_umi', 'umi_from_r1', 'umi_from_r2'
    ] + umi_mm_cols + [
        'umi_with_indel', 'pattern_matched_after_dedup', 'grna_mapped_after_dedup',
        'unique_cells', 'unique_genes', 'unique_ids',
        'umi_spacer_priority_applied', 'umi_spacer_priority_changed'
    ]
    header = before_cols + after_cols

    with open(stats_path, 'w', newline='', encoding='utf-8-sig') as f:
        writer = csv.writer(f)
        writer.writerow(header)

        before_row = ['before_dedup']
        for col in before_cols[1:]:
            # Map output column names to internal stat keys
            key = col
            if col == 'total_reads_processed':
                key = 'total_reads'
            before_row.append(stats.get(key, 0))
        before_row.extend([''] * len(after_cols))
        writer.writerow(before_row)

        after_row = ['after_dedup']
        after_row.extend([''] * (len(before_cols) - 1))
        after_row.extend([
            stats.get('total_umi', 0),
            stats.get('umi_from_r1', 0),
            stats.get('umi_from_r2', 0),
            sub_mm_dist.get(0, 0),
        ])
        for mm in range(1, max_obs_sub_mm + 1):
            after_row.append(sub_mm_dist.get(mm, 0))
        if allow_indel:
            after_row.append(indel_dist.get(1, 0))
        after_row.extend([
            stats.get('umi_with_indel', 0),
            stats.get('total_umi', 0),
            stats.get('total_umi', 0),
            stats.get('unique_cells', 0),
            stats.get('unique_genes', 0),
            stats.get('unique_ids', 0),
            stats.get('umi_spacer_priority_applied', 0),
            stats.get('umi_spacer_priority_changed', 0),
        ])
        writer.writerow(after_row)

    # D. output_log
    log_path = os.path.join(output_dir, f'output_log_{lib_name}.log')
    total = stats['total_reads']
    with open(log_path, 'w', encoding='utf-8') as f:
        f.write(f"Library: {lib_name}\n")
        f.write("Cell barcode correction mode: Cell Ranger 3.0+ 1MM_multi_Nbase_pseudocounts\n")
        f.write(f"Run time: {stats['elapsed']:.2f} seconds\n")
        f.write(f"Processing speed: {stats['rps']:,.0f} reads/sec\n")
        f.write(f"Total reads processed: {total:,}\n\n")

        f.write("=== Before Deduplication ===\n")
        f.write(f"Total reads processed:        {total:,}\n")
        f.write(f"Reads after BC correction:    {stats['reads_after_bc_correction']:,}\n")
        f.write("Cell barcode correction summary\n")
        f.write(f"  Exact whitelist:    {stats['cell_barcode_exact']:,} "
                f"({stats['cell_barcode_exact'] / max(total, 1) * 100:.2f}%)\n")
        f.write(f"  Corrected (1-mm):   {stats['cell_barcode_corrected']:,} "
                f"({stats['cell_barcode_corrected'] / max(total, 1) * 100:.2f}%)\n")
        f.write(f"  Uncorrectable:      {stats['cell_barcode_uncorrectable']:,} "
                f"({stats['cell_barcode_uncorrectable'] / max(total, 1) * 100:.2f}%)\n")
        f.write("Read-level mapping summary\n")
        f.write(f"  R1 pattern matched: {stats['r1_pattern_matched']:,}\n")
        f.write(f"  R1 gRNA mapped:     {stats['r1_grna_mapped']:,}\n")
        f.write(f"  R1 gRNA no match:   {stats['r1_grna_no_match']:,}\n")
        f.write(f"  R1 gRNA ambiguous:   {stats['r1_grna_ambiguous']:,}\n")
        f.write(f"  R1 indel matches:   {stats['r1_indel_matches']:,}\n")
        f.write(f"  R2 pattern matched: {stats['r2_pattern_matched']:,}\n")
        f.write(f"  R2 gRNA mapped:     {stats['r2_grna_mapped']:,}\n")
        f.write(f"  R2 gRNA no match:   {stats['r2_grna_no_match']:,}\n")
        f.write(f"  R2 gRNA ambiguous:   {stats['r2_grna_ambiguous']:,}\n")
        f.write(f"  R2 indel matches:   {stats['r2_indel_matches']:,}\n")
        f.write(f"  R1 only mapped:     {stats['reads_r1_only_mapped']:,}\n")
        f.write(f"  R2 only mapped:     {stats['reads_r2_only_mapped']:,}\n")
        f.write(f"  Both mapped:        {stats['reads_both_mapped']:,}\n")
        f.write(f"  Neither mapped:     {stats['reads_neither_mapped']:,}\n")
        f.write(f"  Name mismatch skipped: {stats['name_mismatch_skipped']:,}\n\n")

        f.write("=== After Deduplication ===\n")
        f.write(f"Total UMIs:           {stats['total_umi']:,}\n")
        f.write(f"UMIs from R1:         {stats['umi_from_r1']:,}\n")
        f.write(f"UMIs from R2:         {stats['umi_from_r2']:,}\n")
        f.write(f"UMIs with indel:      {stats['umi_with_indel']:,}\n")
        sub_mm_dist = stats.get('sub_mm_distribution', {})
        indel_dist = stats.get('indel_distribution', {})
        f.write("Mismatch distribution\n")
        f.write(f"  Perfect match (0):  {sub_mm_dist.get(0, 0):,}\n")
        for mm in sorted(sub_mm_dist.keys()):
            if mm == 0:
                continue
            f.write(f"  Substitution {mm}:    {sub_mm_dist.get(mm, 0):,}\n")
        if allow_indel:
            f.write(f"  Indel 1:            {indel_dist.get(1, 0):,}\n")
        f.write(f"Unique cells:         {stats['unique_cells']:,}\n")
        f.write(f"Unique genes:         {stats['unique_genes']:,}\n")
        f.write(f"Unique IDs:           {stats['unique_ids']:,}\n")
        f.write(f"Spacer priority applied: {stats['umi_spacer_priority_applied']:,} UMIs "
                f"({stats['umi_spacer_priority_changed']:,} differ from read-count vote)\n")

    print(f"[{lib_name}] Wrote outputs to {output_dir}", file=sys.stderr)


def print_summary(lib_name, stats):
    """Print concise summary to stderr."""
    total = stats['total_reads']
    print(f"\n[{lib_name}] Summary", file=sys.stderr)
    print("  BC correction mode: Cell Ranger 3.0+ 1MM_multi_Nbase_pseudocounts", file=sys.stderr)
    print(f"  Total reads processed: {total:,}", file=sys.stderr)
    print(f"  Reads after BC correction: {stats['reads_after_bc_correction']:,}", file=sys.stderr)
    print(f"  R1 pattern matched:    {stats['r1_pattern_matched']:,} "
          f"({stats['r1_pattern_matched'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  R1 gRNA mapped:        {stats['r1_grna_mapped']:,} "
          f"({stats['r1_grna_mapped'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  R1 gRNA no match:      {stats['r1_grna_no_match']:,}", file=sys.stderr)
    print(f"  R1 gRNA ambiguous:     {stats['r1_grna_ambiguous']:,}", file=sys.stderr)
    print(f"  R2 pattern matched:    {stats['r2_pattern_matched']:,} "
          f"({stats['r2_pattern_matched'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  R2 gRNA mapped:        {stats['r2_grna_mapped']:,} "
          f"({stats['r2_grna_mapped'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  R2 gRNA no match:      {stats['r2_grna_no_match']:,}", file=sys.stderr)
    print(f"  R2 gRNA ambiguous:     {stats['r2_grna_ambiguous']:,}", file=sys.stderr)
    print(f"  BC exact:              {stats['cell_barcode_exact']:,} "
          f"({stats['cell_barcode_exact'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  BC corrected:          {stats['cell_barcode_corrected']:,} "
          f"({stats['cell_barcode_corrected'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  BC uncorrectable:      {stats['cell_barcode_uncorrectable']:,} "
          f"({stats['cell_barcode_uncorrectable'] / max(total, 1) * 100:.2f}%)", file=sys.stderr)
    print(f"  Unique cells:          {stats['unique_cells']:,}", file=sys.stderr)
    print(f"  Unique genes:          {stats['unique_genes']:,}", file=sys.stderr)
    print(f"  Unique IDs:            {stats['unique_ids']:,}", file=sys.stderr)
    print(f"  Total UMIs:            {stats['total_umi']:,}", file=sys.stderr)
    print(f"  Spacer priority:       {stats['umi_spacer_priority_applied']:,} applied, "
          f"{stats['umi_spacer_priority_changed']:,} changed", file=sys.stderr)
    print(f"  Run time:              {stats['elapsed']:.2f} sec", file=sys.stderr)


# ---------------------------------------------------------------------------
# Library list loading and main
# ---------------------------------------------------------------------------

def _library_group_name(name):
    """Group split FASTQ rows into logical library names.

    Exact duplicate names are always merged. In addition, rows whose names
    start with FC or GE are grouped as FC/GE, which covers common split-lane
    names such as FC_1, FC-L007, GEX_L007, or GE_2.
    """
    raw = name.strip()
    upper = raw.upper()
    for prefix in ('FC', 'GE'):
        if upper.startswith(prefix):
            return prefix
    return raw


def load_libraries(lib_list_path):
    """Load library list from TSV and group split files by logical name."""
    grouped = {}
    with open(lib_list_path, 'r', encoding='utf-8') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            name = row.get('name', '').strip()
            r1 = row.get('r1', '').strip()
            r2 = row.get('r2', '').strip()
            if name and r1 and r2:
                group_name = _library_group_name(name)
                if group_name not in grouped:
                    grouped[group_name] = []
                grouped[group_name].append((r1, r2))
    return list(grouped.items())


def main():
    args = parse_args()

    ref_csv = os.path.normpath(args.ref_csv)
    lib_list = os.path.normpath(args.lib_list)
    output_dir = os.path.normpath(args.output_dir)

    print(f"Loading reference: {ref_csv}", file=sys.stderr, flush=True)
    ref_data = load_reference(ref_csv, args.pattern_mm, args.sequence_mm)

    if args.allow_indel and any(
            len(info['lookups']['grna_map']) > EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD
            for captures in ref_data['captures'].values() for info in captures.values()):
        print('WARNING: edlib indel matching scans every gRNA reference; large libraries '
              f'(>{EDLIB_LARGE_LIBRARY_WARNING_THRESHOLD:,}) may be slow. Consider future '
              'k-mer prefiltering.', file=sys.stderr, flush=True)

    if args.barcode_captures is not None:
        known = {cap_seq for captures in ref_data['captures'].values()
                 for cap_seq, _ in captures}
        unknown = args.barcode_captures - known
        if unknown:
            sys.exit('ERROR: --barcode-captures not found in reference patterns: '
                     + ','.join(sorted(unknown)))
        print(f"Spacer priority on; barcode captures: "
              f"{','.join(sorted(args.barcode_captures))}", file=sys.stderr, flush=True)

    print(f"Loading whitelist: {os.path.normpath(args.whitelist_tru)}",
          file=sys.stderr, flush=True)
    print(f"Loading translation table: {os.path.normpath(args.translation_nxt)}",
          file=sys.stderr, flush=True)
    bc_data = load_whitelist_and_translation(args.whitelist_tru, args.translation_nxt)
    ref_data['bc_data'] = bc_data
    print(
        f"TruSeq whitelist: {len(bc_data['tru_set']):,} barcodes | "
        f"Nextera whitelist: {len(bc_data['nxt_set']):,} barcodes | "
        f"Translation map: {len(bc_data['nxt_to_tru']):,} entries",
        file=sys.stderr, flush=True
    )

    print(
        f"Pattern MM: {args.pattern_mm} | Sequence MM: {args.sequence_mm} | "
        f"Max N: {args.max_n_bases} | Indel: {args.allow_indel} "
        f"(max={args.max_indel}, sub_mm={args.indel_sub_mm})",
        file=sys.stderr, flush=True
    )
    for read, capture_dict in ref_data['captures'].items():
        for (cap_seq, cap_pos), info in capture_dict.items():
            print(
                f"{read} capture: {cap_seq} ({cap_pos}, {info['capture_len']}bp, "
                f"max_mm={info['capture_max_mm']}) -> "
                f"{len(info['lookups']['exact'])} gRNAs, len={info['lookups']['seq_len']}",
                file=sys.stderr, flush=True
            )

    print(f"\nLoading library list: {lib_list}", file=sys.stderr, flush=True)
    libraries = load_libraries(lib_list)
    total_pairs = sum(len(read_pairs) for _, read_pairs in libraries)
    print(
        f"Found {len(libraries)} logical libraries from {total_pairs} FASTQ pair(s)",
        file=sys.stderr, flush=True
    )

    if args.workers > 1:
        print(f"Using {args.workers} worker processes (chunk size {args.chunk_size})",
              file=sys.stderr, flush=True)

    for lib_name, read_pairs in libraries:
        read_pairs = [
            (os.path.normpath(r1), os.path.normpath(r2))
            for r1, r2 in read_pairs
        ]
        print(f"\n[{lib_name}] Processing {len(read_pairs)} FASTQ pair(s)",
              file=sys.stderr, flush=True)
        for idx, (r1_path, r2_path) in enumerate(read_pairs, start=1):
            print(
                f"  Pair {idx}: R1={r1_path} | R2={r2_path}",
                file=sys.stderr, flush=True
            )
        gene_counts, raw_records, stats = process_library(
            lib_name, read_pairs, ref_data, args
        )
        write_outputs(lib_name, output_dir, gene_counts, raw_records, stats)
        print_summary(lib_name, stats)

    print("\nAll libraries processed.", file=sys.stderr, flush=True)


if __name__ == '__main__':
    main()
