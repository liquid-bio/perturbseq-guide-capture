"""Cell barcode whitelist, CS1 -> polyA translation and barcode correction
(re-implementation of Cell Ranger's 1MM_multi_Nbase_pseudocounts)."""

from collections import defaultdict

from .chemistry import BARCODE_LENGTH
from .fastq import open_text


def load_barcode_whitelist(whitelist_path, translation_path=None):
    """Load the polyA (gene expression) whitelist and, optionally, the
    CS1 -> polyA translation used by 3' feature barcoding libraries.

    The translation table may list its columns in either order; the column
    that overlaps the whitelist more is taken as the polyA side.
    """
    with open_text(whitelist_path) as f:
        polya = set(f.read().split())
    if translation_path is None:
        return {'polya': polya, 'cs1': None, 'cs1_to_polya': None}

    with open_text(translation_path) as f:
        pairs = [tuple(line.split()[:2]) for line in f if len(line.split()) >= 2]
    col1 = {a for a, _ in pairs}
    col2 = {b for _, b in pairs}
    if len(col2 & polya) > len(col1 & polya):
        cs1_to_polya = {a: b for a, b in pairs}
    else:
        cs1_to_polya = {b: a for a, b in pairs}
    return {'polya': polya, 'cs1': set(cs1_to_polya), 'cs1_to_polya': cs1_to_polya}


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


def count_barcode_priors(read_pairs, source_set):
    """Count exact whitelist hits of R1 cell barcodes across all R1 files."""
    prior_counts = defaultdict(int)
    for r1_path, _ in read_pairs:
        with open_text(r1_path) as f:
            for i, line in enumerate(f):
                if i % 4 == 1:
                    obs = line[:BARCODE_LENGTH].upper()
                    if obs in source_set:
                        prior_counts[obs] += 1
    return prior_counts
