"""Feature reference loading and capture / protospacer lookup tables."""

import csv
import sys
from collections import defaultdict

from .chemistry import CRISPR_TYPE
from .sequtils import get_bucket_slices, max_mismatch_allowed


def parse_pattern_position(raw_pattern):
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

            capture_seq, capture_pos = parse_pattern_position(raw_pattern)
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

    ref_data['slots'] = assign_slots(capture_groups, ref_data['captures'])
    return ref_data


def revcomp(seq):
    return seq[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def assign_slots(capture_groups, captures):
    """Number the physical slots of the constructs, in order of first appearance.

    Each capture group is one slot, except that two groups whose capture
    sequences are reverse complements, with (BC) on opposite sides, and whose
    feature sequences are the reverse complements of each other for every
    feature, are the same slot read from the two ends of the molecule.
    Sets capture_info['slot'] and returns {slot: [(read, pattern), ...]}.
    """
    slots = {}
    keys = []
    for key, grna_map in capture_groups.items():
        read, capture_seq, capture_pos = key
        features = {(v[1], seq) for seq, v in grna_map.items()}
        slot = None
        for other, other_slot in keys:
            o_read, o_seq, o_pos = other
            o_features = {(v[1], revcomp(seq)) for seq, v in capture_groups[other].items()}
            if o_seq == revcomp(capture_seq) and o_pos != capture_pos and o_features == features:
                slot = other_slot
                break
        if slot is None:
            slot = len(slots) + 1
        keys.append((key, slot))
        pattern = '(BC)' + capture_seq if capture_pos == 'front' else capture_seq + '(BC)'
        slots.setdefault(slot, []).append((read, pattern))
        captures[read][(capture_seq, capture_pos)]['slot'] = slot
    return slots


def set_lookup_max_mm(ref_data, pattern_mm_arg, sequence_mm_arg):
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
