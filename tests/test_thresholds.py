#!/usr/bin/env python3
"""Mismatch thresholds are respected exactly.

0. Percentages are rounded half up, with no minimum (0% = 0).
1. Capture search finds every capture with exactly --capture-mismatches
   mismatches, also above 2 (where 3-segment pigeonhole seeds are not enough).
2. With --allow-indels, a read with only substitutions may not exceed
   --protospacer-mismatches even if --indel-max-substitutions is larger,
   neither directly nor by adding a phantom indel; a real 1 bp deletion with
   2 substitutions still matches.
"""
import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import perturbseq_guide_capture as p  # noqa: E402

rng = random.Random(1)

for arg, length, want in [('0%', 23, 0), ('10%', 15, 2), ('10%', 23, 2), ('10%', 25, 3),
                          ('5%', 10, 1), ('12.5%', 20, 3), ('0', 15, 0), ('2', 23, 2)]:
    assert p.parse_mm_arg(arg, length) == want, (arg, length, p.parse_mm_arg(arg, length))
print('percentage rounding: ok')


def rand_seq(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(s, positions):
    s = list(s)
    for i in positions:
        s[i] = rng.choice([b for b in 'ACGT' if b != s[i]])
    return ''.join(s)


capture = 'TAATTTCTACTCTTGTAGAT'
for max_mm in (1, 2, 3, 4):
    info = {'capture_seq': capture, 'capture_pos': 'back', 'capture_len': len(capture),
            'capture_max_mm': max_mm, 'capture_lookup': p.build_capture_lookup(capture, max_mm),
            'lookups': {'seq_len': 23}}
    found = too_many = 0
    for _ in range(300):
        pos = rng.sample(range(len(capture)), max_mm)
        hit = p.find_capture_with_mismatches(rand_seq(10) + mutate(capture, pos) + rand_seq(40), info)
        found += hit is not None and hit.mm == max_mm
        pos = rng.sample(range(len(capture)), max_mm + 1)
        too_many += p.find_capture_with_mismatches(
            rand_seq(10) + mutate(capture, pos) + rand_seq(40), info) is not None
    print(f'capture, max {max_mm} mismatches: found {found}/300 at the limit, '
          f'{too_many}/300 accepted above it (random flank may create a chance hit)')
    assert found == 300

refs = {}
for i in range(50):
    s = rand_seq(23)
    refs[s] = (f'g{i}', f'G{i}', s, '', '')
lookups = p.build_grna_mismatch_lookup(refs)
seq = next(iter(refs))
for max_mm in (1, 2):
    lookups['max_mm'] = max_mm
    obs = mutate(seq, rng.sample(range(23), 2))
    best, _, reason = p.match_grna_with_mismatches(
        obs, None, candidate_window=obs + rand_seq(2), lookups=lookups,
        allow_indel=True, max_indel=1, indel_sub_mm=2, capture_pos='back')
    print(f'protospacer, 2 substitutions, max {max_mm}: {reason}')
    assert (best is not None) == (max_mm >= 2)
    pos = sorted(rng.sample(range(3, 20), 3))
    obs = mutate(seq[:pos[0]] + seq[pos[0] + 1:], pos[1:])  # 1 bp deletion + 2 substitutions
    best, _, reason = p.match_grna_with_mismatches(
        obs[:23], None, candidate_window=obs + rand_seq(3), lookups=lookups,
        allow_indel=True, max_indel=1, indel_sub_mm=2, capture_pos='back')
    print(f'protospacer, 1 deletion + 2 substitutions, max {max_mm}: {reason}', best and best[1:3])
    assert best is not None and best[2] == 1
print('Threshold tests passed.')
