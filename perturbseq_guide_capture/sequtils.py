"""Small sequence helpers: Hamming distance, N handling, mismatch thresholds."""

from decimal import Decimal, ROUND_HALF_UP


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
