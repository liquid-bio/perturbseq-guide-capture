"""Mismatch thresholds are applied exactly."""
import random

import pytest

from perturbseq_guide_capture.capture import find_capture_with_mismatches
from perturbseq_guide_capture.matching import match_grna_with_mismatches
from perturbseq_guide_capture.reference import build_capture_lookup, build_grna_mismatch_lookup
from perturbseq_guide_capture.sequtils import parse_mm_arg

CAPTURE = 'TAATTTCTACTCTTGTAGAT'


def rand_seq(rng, n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, s, positions):
    s = list(s)
    for i in positions:
        s[i] = rng.choice([b for b in 'ACGT' if b != s[i]])
    return ''.join(s)


@pytest.mark.parametrize('arg, length, want', [
    ('0%', 23, 0), ('10%', 15, 2), ('10%', 23, 2), ('10%', 25, 3),
    ('5%', 10, 1), ('12.5%', 20, 3), ('0', 15, 0), ('2', 23, 2)])
def test_percentages_round_half_up_without_minimum(arg, length, want):
    assert parse_mm_arg(arg, length) == want


@pytest.mark.parametrize('max_mm', [1, 2, 3, 4])
def test_capture_found_at_the_mismatch_limit(max_mm):
    """Also above 2 mismatches, where 3-segment pigeonhole seeds are not enough."""
    rng = random.Random(max_mm)
    info = {'capture_seq': CAPTURE, 'capture_pos': 'back', 'capture_len': len(CAPTURE),
            'capture_max_mm': max_mm, 'capture_lookup': build_capture_lookup(CAPTURE, max_mm),
            'lookups': {'seq_len': 23}}
    for _ in range(300):
        capture = mutate(rng, CAPTURE, rng.sample(range(len(CAPTURE)), max_mm))
        read = rand_seq(rng, 10) + capture + rand_seq(rng, 40)
        hit = find_capture_with_mismatches(read, info)
        assert hit is not None and hit.mm == max_mm


@pytest.mark.parametrize('max_mm', [1, 2])
def test_substitutions_respect_protospacer_limit(max_mm):
    """A substitution-only read may not exceed --protospacer-mismatches, also not by
    adding a phantom indel; a real 1 bp deletion with 2 substitutions still matches."""
    rng = random.Random(10 + max_mm)
    refs = {}
    for i in range(50):
        s = rand_seq(rng, 23)
        refs[s] = (f'g{i}', f'G{i}', s, '', '')
    lookups = build_grna_mismatch_lookup(refs)
    lookups['max_mm'] = max_mm
    seq = next(iter(refs))
    args = dict(lookups=lookups, allow_indel=True, max_indel=1, indel_sub_mm=2, capture_pos='back')

    obs = mutate(rng, seq, rng.sample(range(23), 2))
    best, _, _ = match_grna_with_mismatches(obs, None, candidate_window=obs + rand_seq(rng, 2), **args)
    assert (best is not None) == (max_mm >= 2)

    pos = sorted(rng.sample(range(3, 20), 3))
    obs = mutate(rng, seq[:pos[0]] + seq[pos[0] + 1:], pos[1:])
    best, _, _ = match_grna_with_mismatches(obs[:23], None, candidate_window=obs + rand_seq(rng, 3), **args)
    assert best is not None and best[2] == 1
