"""Per-(cell, UMI) assignment: read-count vote, optionally preceded by a slot rule.

A slot is one physical position of a construct that is read through its own
capture sequence (for example a construct barcode, spacer 1, spacer 2); see
reference.assign_slots. For each UMI, `slots` maps slot number -> set of
feature names read in that slot.
"""

SLOT_RULES = ('majority', 'priority', 'vote')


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


def majority_slot_winner(slots):
    """Return construct B if at least two slots read only B, they are more than
    half of the slots read, and some slot read another construct; else None."""
    support = {}
    for names in slots.values():
        if len(names) == 1:
            (name,) = names
            support[name] = support.get(name, 0) + 1
    for name, n in support.items():
        if n >= 2 and 2 * n > len(slots) and any(names - {name} for names in slots.values()):
            return name
    return None


def priority_slot_winner(slots, tiers):
    """Return construct B if the highest tier with any slot read has all its
    slots read, all reading only B, and some lower slot read another
    construct; else None. tiers: list of sets of slot numbers, highest first."""
    for i, tier in enumerate(tiers):
        read = [slots[s] for s in tier if s in slots]
        if not read:
            continue
        if len(read) < len(tier) or any(len(names) != 1 for names in read):
            return None
        names = set.union(*read)
        if len(names) != 1:
            return None
        (name,) = names
        lower = [slots[s] for t in tiers[i + 1:] for s in t if s in slots]
        return name if any(names - {name} for names in lower) else None
    return None


def resolve_umi_conflicts(umi_gene_votes, umi_slots=None, stats=None,
                          slot_rule='vote', slot_tiers=None):
    """Cell Ranger aligned: one (cell, umi) -> one gname by read count vote.

    For each (cell_barcode, UMI), pick the gene_name supported by the most
    reads. On a tie, use the best quality score (mm+indel, mm, ...); if that
    is also tied, discard the UMI.

    With slot_rule 'majority' or 'priority', the slot rule is checked first
    and, if it gives a construct, that construct wins without a vote.
    """
    gene_umi_records = {}
    for (cell, umi), gname_dict in umi_gene_votes.items():
        gname = vote_umi_feature(gname_dict)
        if slot_rule != 'vote':
            slots = umi_slots[(cell, umi)]
            if slot_rule == 'majority':
                slot_gname = majority_slot_winner(slots)
            else:
                slot_gname = priority_slot_winner(slots, slot_tiers)
            if slot_gname is not None:
                stats['umis_slot_rule_applied'] += 1
                if slot_gname != gname:
                    stats['umis_slot_rule_changed'] += 1
                gname = slot_gname
        if gname is not None:
            gene_umi_records[(cell, umi, gname)] = gname_dict[gname][2]
    return gene_umi_records
