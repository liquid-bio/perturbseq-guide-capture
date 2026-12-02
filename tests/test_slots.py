"""Slot rules on hand-made cases (slot number -> set of constructs read in it)."""
import pytest

from perturbseq_guide_capture.umi import majority_slot_winner, priority_slot_winner

TIERS = [{2, 3}, {1}]   # spacers 2 and 3 above construct barcode 1


@pytest.mark.parametrize('slots, majority, priority', [
    ({1: {'A'}, 2: {'B'}, 3: {'B'}}, 'B', 'B'),           # two spacers outvote the barcode
    ({1: {'A'}, 2: {'A'}, 3: {'B'}}, 'A', None),          # barcode + one spacer; spacers disagree
    ({1: {'A', 'B'}, 2: {'B'}, 3: {'B'}}, 'B', 'B'),      # barcode slot also read A
    ({1: {'A'}, 2: {'B'}}, None, None),                   # 1 vs 1, spacer 3 not read
    ({2: {'B'}, 3: {'B'}}, None, None),                   # no conflict: the vote decides
    ({1: {'A'}, 2: {'B'}, 3: {'C'}}, None, None),         # three different constructs
    ({1: {'A'}, 2: {'B', 'C'}, 3: {'B'}}, None, None),    # a spacer slot read two constructs
    ({1: {'A'}, 2: {'B'}, 3: {'B'}, 4: {'A'}}, None, 'B'),  # 2 vs 2; 4 is in the lowest tier
])
def test_slot_rules(slots, majority, priority):
    assert majority_slot_winner(slots) == majority
    tiers = TIERS + ([{4}] if 4 in slots else [])
    assert priority_slot_winner(slots, tiers) == priority
