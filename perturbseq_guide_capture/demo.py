#!/usr/bin/env python3
"""Small synthetic demo library with known truth (perturbseq-guide-capture-demo).

Library design mirrors a dual-spacer Cas12a vector: each construct has a
15 bp construct barcode (read on R1 before a capture sequence, and on R2 as
its reverse complement after the reverse-complement capture) and two 23 bp
spacers, each after its own direct repeat on R2.

Reads carry substitutions, 1 bp deletions in spacers, cell-barcode errors and
junk reads. Two kinds of conflicting UMIs test the slot rules (slot 1 =
construct barcode, 2 = spacer 1, 3 = spacer 2):
  barcode A (6 read ends), spacer 1 B, spacer 2 B
      vote -> A, majority -> B, priority 2+3,1 -> B
  barcode A, spacer 1 A (1 read end each), spacer 2 B (3 read ends)
      vote -> B, majority -> A, priority 2+3,1 -> B (no rule, vote)

With translation (3' chemistries) guide reads carry CS1 barcodes that map to
the polyA whitelist through a translation table; without (5', 3' v2) they
carry the polyA barcodes directly. The tests use the expected_*.csv files.

Writes into the output directory:
  feature_reference.csv, libraries.tsv, guides_{1,2}_R{1,2}.fastq.gz,
  cellranger/lib/python/cellranger/barcodes/3M-february-2018_TRU.txt.gz
  cellranger/lib/python/cellranger/barcodes/translation/3M-february-2018_NXT.txt.gz
  expected_vote.csv, expected_majority.csv, expected_priority.csv
"""
import argparse
import csv
import gzip
import os
import random
from collections import Counter


def make_demo(out_dir, umi_length=12, translation=True):
    """Write the demo library into out_dir; return (read pairs, UMIs)."""
    rng = random.Random(7)
    OUT = out_dir
    UMI_LEN = umi_length
    USE_TRANSLATION = translation
    os.makedirs(OUT, exist_ok=True)

    BC_CAPTURE = 'TGGAATTCTCGGGTGCCAAGG'
    DR1 = 'TAATTTCTACTCTTGTAGAT'
    DR2 = 'TAATTTCTACTGTCGTAGAT'
    N_CELLS, N_CONSTRUCTS, R1_LEN, R2_LEN = 60, 24, 150, 90

    def rand_seq(n):
        return ''.join(rng.choice('ACGT') for _ in range(n))

    def revcomp(s):
        return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))

    def substitute(s, k):
        s = list(s)
        for i in rng.sample(range(len(s)), k):
            s[i] = rng.choice([b for b in 'ACGT' if b != s[i]])
        return ''.join(s)

    def noisy(s, spacer=False):
        """Return s with 0, 1 or 2 substitutions, or (spacers only) a 1 bp deletion."""
        x = rng.random()
        if x < 0.15:
            return substitute(s, 1)
        if x < 0.22:
            return substitute(s, 2)
        if spacer and x < 0.27:
            i = rng.randrange(3, len(s) - 3)
            return s[:i] + s[i + 1:]
        return s

    # ---- reference ----
    constructs = []
    for i in range(N_CONSTRUCTS):
        constructs.append({'name': f'Gene{i + 1:02d}', 'target': f'ENSSYN{i + 1:05d}',
                           'bc': rand_seq(15), 'sp1': rand_seq(23), 'sp2': rand_seq(23)})
    with open(os.path.join(OUT, 'feature_reference.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['id', 'name', 'read', 'pattern', 'sequence', 'feature_type',
                    'target_gene_id', 'target_gene_name'])
        for c in constructs:
            common = ['CRISPR Guide Capture', c['target'], c['name']]
            w.writerow([c['name'] + '-BC1', c['name'], 'R1', '(BC)' + BC_CAPTURE, c['bc']] + common)
            w.writerow([c['name'] + '-BC2', c['name'], 'R2', revcomp(BC_CAPTURE) + '(BC)',
                        revcomp(c['bc'])] + common)
            w.writerow([c['name'] + '-1', c['name'], 'R2', DR1 + '(BC)', c['sp1']] + common)
            w.writerow([c['name'] + '-2', c['name'], 'R2', DR2 + '(BC)', c['sp2']] + common)

    # ---- whitelist: polyA barcodes plus CS1 -> polyA translation ----
    tru = sorted({rand_seq(16) for _ in range(400)})
    nxt = sorted({rand_seq(16) for _ in range(len(tru))})[:len(tru)]
    tru = tru[:len(nxt)]
    bc_dir = os.path.join(OUT, 'cellranger', 'lib', 'python', 'cellranger', 'barcodes')
    os.makedirs(os.path.join(bc_dir, 'translation'), exist_ok=True)
    with gzip.open(os.path.join(bc_dir, '3M-february-2018_TRU.txt.gz'), 'wt') as f:
        f.write('\n'.join(tru) + '\n')
    with gzip.open(os.path.join(bc_dir, 'translation', '3M-february-2018_NXT.txt.gz'), 'wt') as f:
        f.write('\n'.join(f'{t}\t{n}' for t, n in zip(tru, nxt)) + '\n')
    nxt_of = dict(zip(tru, nxt)) if USE_TRANSLATION else {t: t for t in tru}

    # ---- reads ----
    def r1_read(cell, umi, bc_seq):
        seq = nxt_of[cell] + umi
        if bc_seq is not None:
            seq += noisy(bc_seq) + BC_CAPTURE
        return (seq + rand_seq(R1_LEN))[:R1_LEN]

    def r2_read(c, slot):
        if slot == 'bc':
            body = revcomp(BC_CAPTURE) + noisy(revcomp(c['bc']))
        else:
            body = (DR1 if slot == 'sp1' else DR2) + noisy(c[slot], spacer=True)
        return (rand_seq(rng.randrange(0, 12)) + body + rand_seq(R2_LEN))[:R2_LEN]

    pairs = []            # (cell_barcode_as_read, umi, r1_seq, r2_seq)
    truth_vote, truth_majority, truth_priority = Counter(), Counter(), Counter()
    cells = rng.sample(tru, N_CELLS)
    for ci, cell in enumerate(cells):
        n_guides = 2 if ci % 5 == 0 else 1
        used = set()
        for c in rng.sample(constructs, n_guides):
            for _ in range(rng.randint(5, 20)):
                umi = rand_seq(UMI_LEN)
                while (cell, umi) in used:
                    umi = rand_seq(UMI_LEN)
                used.add((cell, umi))
                # every molecule gets at least one spacer read so it is always assignable
                slots = ['sp1'] + [rng.choice(['bc', 'sp1', 'sp2']) for _ in range(rng.randint(0, 3))]
                for slot in slots:
                    bc_on_r1 = c['bc'] if rng.random() < 0.3 else None
                    pairs.append((cell, umi, r1_read(cell, umi, bc_on_r1), r2_read(c, slot)))
                for truth in (truth_vote, truth_majority, truth_priority):
                    truth[(cell, c['name'])] += 1
        # chimeric UMIs: barcode of A (6 read ends), both spacers of B (2 read ends)
        if ci % 4 == 0:
            a, b = rng.sample(constructs, 2)
            for _ in range(3):
                umi = rand_seq(UMI_LEN)
                pairs.append((cell, umi, r1_read(cell, umi, a['bc']), r2_read(b, 'sp1')))
                pairs.append((cell, umi, r1_read(cell, umi, a['bc']), r2_read(b, 'sp2')))
                pairs.append((cell, umi, r1_read(cell, umi, a['bc']), r2_read(a, 'bc')))
                pairs.append((cell, umi, r1_read(cell, umi, a['bc']), r2_read(a, 'bc')))
                truth_vote[(cell, a['name'])] += 1
                truth_majority[(cell, b['name'])] += 1
                truth_priority[(cell, b['name'])] += 1
        # split-spacer UMIs: barcode A + spacer 1 A (1 read end each), spacer 2 B (3 read ends)
        if ci % 4 == 1:
            a, b = rng.sample(constructs, 2)
            for _ in range(2):
                umi = rand_seq(UMI_LEN)
                pairs.append((cell, umi, r1_read(cell, umi, a['bc']), r2_read(a, 'sp1')))
                for _ in range(3):
                    pairs.append((cell, umi, r1_read(cell, umi, None), r2_read(b, 'sp2')))
                truth_vote[(cell, b['name'])] += 1
                truth_majority[(cell, a['name'])] += 1
                truth_priority[(cell, b['name'])] += 1

    # junk read pairs and cell-barcode errors (1 mismatch, still correctable)
    for _ in range(300):
        pairs.append((rng.choice(cells), rand_seq(UMI_LEN), rand_seq(R1_LEN), rand_seq(R2_LEN)))
    rng.shuffle(pairs)
    # split into two FASTQ pairs of one library (e.g. two lanes)
    half = len(pairs) // 2
    with open(os.path.join(OUT, 'libraries.tsv'), 'w') as lib:
        lib.write('library_id\tlibrary_type\tfastq_r1\tfastq_r2\n')
        for part, subset in ((1, pairs[:half]), (2, pairs[half:])):
            r1_name, r2_name = f'guides_{part}_R1.fastq.gz', f'guides_{part}_R2.fastq.gz'
            r1_path, r2_path = os.path.join(OUT, r1_name), os.path.join(OUT, r2_name)
            lib.write(f'guides\tCRISPR Guide Capture\t{r1_name}\t{r2_name}\n')
            with gzip.open(r1_path, 'wt') as f1, gzip.open(r2_path, 'wt') as f2:
                for i, (cell, umi, r1, r2) in enumerate(subset):
                    if i % 20 == 0:
                        r1 = substitute(r1[:16], 1) + r1[16:]
                    f1.write(f'@read{part}_{i} 1:N:0\n{r1}\n+\n{"I" * len(r1)}\n')
                    f2.write(f'@read{part}_{i} 2:N:0\n{r2}\n+\n{"I" * len(r2)}\n')
    for fname, truth in [('expected_vote.csv', truth_vote),
                         ('expected_majority.csv', truth_majority),
                         ('expected_priority.csv', truth_priority)]:
        with open(os.path.join(OUT, fname), 'w', newline='') as f:
            w = csv.writer(f)
            w.writerow(["cell_barcode", "feature_name", "count"])
            for (cell, g), n in sorted(truth.items()):
                w.writerow([cell, g, n])
    return len(pairs), sum(truth_vote.values())


def main():
    parser = argparse.ArgumentParser(
        prog='perturbseq-guide-capture-demo',
        description='Write a small synthetic library (3\' v3 layout) to try perturbseq-guide-capture.')
    parser.add_argument('out_dir', help='Directory to write the demo files into')
    parser.add_argument('--umi-length', type=int, default=12, help='UMI length (default: 12)')
    parser.add_argument('--no-translation', action='store_true',
                        help='Guide reads carry polyA barcodes (5\' / 3\' v2 style)')
    args = parser.parse_args()
    n_pairs, n_umis = make_demo(args.out_dir, args.umi_length, not args.no_translation)
    d = args.out_dir
    print(f'Wrote {n_pairs:,} read pairs ({n_umis:,} UMIs) to {d}. Run:\n'
          f'  perturbseq-guide-capture --feature-ref {d}/feature_reference.csv '
          f'--libraries {d}/libraries.tsv --cellranger {d}/cellranger --output-dir {d}/out')


if __name__ == '__main__':
    main()
