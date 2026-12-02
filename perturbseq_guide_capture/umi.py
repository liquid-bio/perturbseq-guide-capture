"""Per-(cell, UMI) assignment: read-count vote and spacer priority."""

BARCODE_SLOT = 'barcode'


def vote_umi_feature(gname_dict):
    """Pick the gene_name supported by the most reads.

    On a tie, use the best quality score (mm+indel, mm); if that is also
    tied, return None (the UMI is discarded).
    """
    max_count = max(v[0] for v in gname_dict.values())
    candidates = [(g, v) for g, v in gname_dict.items() if v[0] == max_count]
    if len(candidates) == 1:
        return candidates[0][0]
    candidates.sort(key=lambda x: x[1][1][:2])
    if candidates[1][1][1][:2] == candidates[0][1][1][:2]:
        return None
    return candidates[0][0]


def spacer_consensus(slots):
    """Return construct B if >=2 spacer slots all read only B and the barcode
    slot read some other construct; otherwise None."""
    spacer_sets = [g for s, g in slots.items() if s != BARCODE_SLOT]
    if len(spacer_sets) < 2 or any(len(g) != 1 for g in spacer_sets):
        return None
    spacers = set.union(*spacer_sets)
    if len(spacers) != 1:
        return None
    (b,) = spacers
    if slots.get(BARCODE_SLOT, set()) - {b}:
        return b
    return None


def resolve_umi_conflicts(umi_gene_votes, umi_slots=None, stats=None):
    """Cell Ranger aligned: one (cell, umi) -> one gname by read count vote.

    For each (cell_barcode, UMI), pick the gene_name supported by the most
    reads. On a tie, use the best quality score (mm+indel, mm, ...); if that
    is also tied, discard the UMI.

    If umi_slots is given (--construct-barcode-captures), spacer consensus is checked
    first: when two or more spacer slots agree on one construct and the
    barcode slot points to another, the spacer construct wins without a vote.
    """
    gene_umi_records = {}
    for (cell, umi), gname_dict in umi_gene_votes.items():
        gname = vote_umi_feature(gname_dict)
        if umi_slots is not None:
            spacer_gname = spacer_consensus(umi_slots[(cell, umi)])
            if spacer_gname is not None:
                stats['umis_spacer_priority_applied'] += 1
                if spacer_gname != gname:
                    stats['umis_spacer_priority_changed'] += 1
                gname = spacer_gname
        if gname is not None:
            gene_umi_records[(cell, umi, gname)] = gname_dict[gname][2]
    return gene_umi_records
