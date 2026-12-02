"""Protospacer matching: substitutions first, then an exact capture-anchored
indel alignment with edlib as a prefilter."""

from .capture import find_capture_with_mismatches
from .sequtils import count_n_bases, expand_n_bases, hamming_distance, max_mismatch_allowed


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


def collect_substitution_candidates(candidate, lookups, max_dist):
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
                for value, mm in collect_substitution_candidates(cand, lookups, max_mm):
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


def match_read_end(read_seq, read_quals, capture_infos, max_n_bases,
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
