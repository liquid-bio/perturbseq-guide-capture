#!/usr/bin/env python3
"""The capture-anchored indel alignment agrees with exhaustive enumeration of
all alignments with 0 or 1 indel, on random reads with substitutions, indels,
N and reads that end inside the protospacer."""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import perturbseq_guide_capture as p  # noqa: E402
rng = random.Random(1)
def ham(a, b): return sum(x != y and y != 'N' for x, y in zip(a, b))
def brute(ref, win, pos):
    """Exhaustive alignments with 0 or 1 indel: anchored at the capture side,
    last reference base aligned to a read base unless the read ends first."""
    if pos == 'front': ref, win = ref[::-1], win[::-1]
    m, INF = len(ref), 10**9
    k0 = ham(ref, win[:m]) if len(win) >= m else INF
    k1 = INF
    for q in range(m):                        # reference base q deleted in the read
        if q == m - 1 and len(win) >= m:      # terminal deletion only if the read ends
            continue
        if len(win) >= m - 1: k1 = min(k1, ham(ref[:q] + ref[q+1:], win[:m-1]))
    for q in range(min(len(win), m)):         # read base q inserted, before the last ref base
        w = win[:q] + win[q+1:]
        if len(w) >= m: k1 = min(k1, ham(ref, w[:m]))
    return [k0, k1]
bad = 0
N = 8000
for trial in range(N):
    m = rng.choice([15, 23]); ref = ''.join(rng.choice('ACGT') for _ in range(m)); pos = rng.choice(['back', 'front'])
    core = list(ref)
    for _ in range(rng.randint(0, 3)):
        op = rng.random(); i = rng.randrange(len(core))
        if op < .5: core[i] = rng.choice('ACGT')
        elif op < .7: core.insert(i, rng.choice('ACGT'))
        elif op < .9: del core[i]
        else: core[i] = 'N'
    if rng.random() < .2: core = core[:-rng.randint(1, 2)]    # read ends inside the protospacer
    core = ''.join(core)
    flank = '' if len(core) < m else ''.join(rng.choice('ACGTN') for _ in range(rng.randint(0, 3)))
    win = core + flank if pos == 'back' else flank + core
    dp = [x if x < m + len(win) + 1 else None for x in p.anchored_alignment_subs(ref, win, pos, 1)]
    bf = [x if x < 10**9 else None for x in brute(ref, win, pos)]
    if dp != bf:
        bad += 1
        if bad <= 5: print('MISMATCH', pos, ref, win, dp, bf)
print(f"{N} random cases, {bad} disagreements")
assert bad == 0
print("Alignment test passed.")
