import numpy as np

from merger_tree import build_overlap, select_main_pairs


def test_select_main_pairs_tie_breaks_on_merit_then_id() -> None:
    owner = np.array([0, 0, 1, 1])
    other = np.array([2, 1, 3, 4])
    shared = np.array([5, 5, 2, 3])
    merit = np.array([0.4, 0.6, 0.9, 0.2])
    selected = select_main_pairs(owner, other, shared, merit)
    np.testing.assert_array_equal(selected, [1, 3])


def test_overlap_builds_expected_main_progenitor() -> None:
    # Early groups: A={0,1,2}, B={3,4}; late groups: C={0,1,3,4}, D={2}.
    early = np.array([0, 0, 0, 1, 1, -1], dtype=np.int32)
    late = np.array([0, 0, 1, 0, 0, -1], dtype=np.int32)
    rows, mapping, summary = build_overlap(
        early, np.array([3, 2]), late, np.array([4, 1]), 0, 1
    )
    assert len(rows) == 3
    # C ties on shared count, so the smaller progenitor yields higher merit.
    assert mapping["early_index"][0] == 1
    assert mapping["shared"][0] == 2
    assert np.isclose(mapping["merit"][0], 0.5)
    assert mapping["early_index"][1] == 0
    assert summary["late_with_main_progenitor"] == 2
