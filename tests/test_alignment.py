"""The capture-anchored indel alignment agrees with exhaustive enumeration of
all alignments with 0 or 1 indel, on random reads with substitutions, indels,
N, and reads that end inside the protospacer."""
import random

import pytest

from perturbseq_guide_capture.matching import anchored_alignment_subs

INF = 10 ** 9


def mismatches(a, b):
    return sum(x != y and y != 'N' for x, y in zip(a, b))


def brute_force(ref, win, capture_pos):
    """Fewest substitutions with 0 and with 1 indel, by enumeration."""
    if capture_pos == 'front':
        ref, win = ref[::-1], win[::-1]
    m = len(ref)
    k0 = mismatches(ref, win[:m]) if len(win) >= m else INF
    k1 = INF
    for q in range(m):                          # reference base q deleted in the read
        if q == m - 1 and len(win) >= m:        # terminal deletion only if the read ends
            continue
        if len(win) >= m - 1:
            k1 = min(k1, mismatches(ref[:q] + ref[q + 1:], win[:m - 1]))
    for q in range(min(len(win), m)):           # read base q inserted, before the last ref base
        w = win[:q] + win[q + 1:]
        if len(w) >= m:
            k1 = min(k1, mismatches(ref, w[:m]))
    return [k0, k1]


def random_case(rng):
    m = rng.choice([15, 23])
    ref = ''.join(rng.choice('ACGT') for _ in range(m))
    capture_pos = rng.choice(['back', 'front'])
    core = list(ref)
    for _ in range(rng.randint(0, 3)):
        op, i = rng.random(), rng.randrange(len(core))
        if op < .5:
            core[i] = rng.choice('ACGT')
        elif op < .7:
            core.insert(i, rng.choice('ACGT'))
        elif op < .9:
            del core[i]
        else:
            core[i] = 'N'
    if rng.random() < .2:                       # read ends inside the protospacer
        core = core[:-rng.randint(1, 2)]
    core = ''.join(core)
    flank = '' if len(core) < m else ''.join(rng.choice('ACGTN') for _ in range(rng.randint(0, 3)))
    win = core + flank if capture_pos == 'back' else flank + core
    return ref, win, capture_pos


@pytest.mark.parametrize('seed', [1, 2])
def test_alignment_matches_brute_force(seed):
    rng = random.Random(seed)
    for _ in range(4000):
        ref, win, capture_pos = random_case(rng)
        dp = anchored_alignment_subs(ref, win, capture_pos, 1)
        dp = [x if x <= len(ref) + len(win) else INF for x in dp]
        assert dp == brute_force(ref, win, capture_pos), (ref, win, capture_pos)
