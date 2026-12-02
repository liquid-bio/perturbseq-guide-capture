"""Search for capture sequences in a read."""

from collections import defaultdict, namedtuple

from .sequtils import count_n_bases, hamming_distance


CaptureMatch = namedtuple('CaptureMatch', ['pos', 'mm', 'indel', 'grna_start'])


def find_capture_with_mismatches(seq, capture_info, max_n_bases=0,
                                 allow_indel=False, max_indel=1):
    """Search the capture sequence in seq, allowing substitutions only.

    Returns CaptureMatch(pos, mm, indel_count, grna_start) for the position
    with the fewest mismatches that leaves room for the protospacer, or None.
    N in the read matches any base, up to max_n_bases N per capture.
    """
    capture_seq = capture_info['capture_seq']
    capture_pos = capture_info['capture_pos']
    cap_len = capture_info['capture_len']
    max_mm = capture_info['capture_max_mm']
    lookup = capture_info['capture_lookup']
    seq_len = len(seq)
    grna_len = capture_info['lookups']['seq_len']
    min_grna_len = grna_len - max_indel if allow_indel else grna_len

    if seq_len < cap_len:
        return None

    def grna_start_if_room(pos):
        """Protospacer start for a capture at pos, or None if the read is too short."""
        if capture_pos == 'back':
            grna_start = pos + cap_len
            return grna_start if grna_start + min_grna_len <= seq_len else None
        return pos - grna_len if pos >= min_grna_len else None

    # Step 1: exact and 1-mismatch variants, fewest mismatches first.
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
                grna_start = grna_start_if_room(pos)
                if grna_start is not None:
                    return CaptureMatch(pos, mm, 0, grna_start)
                start = pos + 1

    # Step 2: search with >= 2 mismatches. The 3-segment pigeonhole seeds only
    # guarantee a clean segment for <= 2 mismatches, so larger thresholds (or
    # captures shorter than 9 bp) scan every position instead.
    if max_mm >= 2:
        best = None

        def consider(candidate_pos):
            nonlocal best
            window = seq[candidate_pos:candidate_pos + cap_len]
            mm = hamming_distance(window, capture_seq)
            if (mm <= max_mm and (best is None or mm < best[1])
                    and count_n_bases(window) <= max_n_bases):
                grna_start = grna_start_if_room(candidate_pos)
                if grna_start is not None:
                    best = (candidate_pos, mm, grna_start)

        if max_mm > 2 or cap_len < 9:
            for candidate_pos in range(seq_len - cap_len + 1):
                consider(candidate_pos)
        else:
            checked = set()
            for bucket in lookup['buckets']:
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
                            consider(candidate_pos)
                        start = pos + 1
        if best is not None:
            return CaptureMatch(best[0], best[1], 0, best[2])

    # Reads with N and no hit above: scan every position, N matching any base.
    if max_n_bases > 0 and 'N' in seq:
        best = None
        for pos in range(seq_len - cap_len + 1):
            window = seq[pos:pos + cap_len]
            n_count = count_n_bases(window)
            if n_count > max_n_bases:
                continue
            mm = sum(a != b and a != 'N' for a, b in zip(window, capture_seq))
            if mm <= max_mm and (best is None or mm < best[1]):
                grna_start = grna_start_if_room(pos)
                if grna_start is not None:
                    best = (pos, mm, grna_start)
        return None if best is None else CaptureMatch(best[0], best[1], 0, best[2])

    return None
