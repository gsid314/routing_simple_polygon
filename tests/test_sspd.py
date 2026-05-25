import pytest
from polygon_routing.sspd import compute_sspd


def _check_coverage(points, pairs):
    """Every (p, q) with p≠q must be covered by some pair."""
    items = [p[1] for p in points]
    for i, pi in enumerate(items):
        for j, pj in enumerate(items):
            if i == j:
                continue
            covered = any(
                (pi in pair.A_items and pj in pair.B_items) or
                (pj in pair.A_items and pi in pair.B_items)
                for pair in pairs
            )
            if not covered:
                return False, (pi, pj)
    return True, None


def test_empty_and_single():
    assert compute_sspd([], 0.5) == []
    assert compute_sspd([(1.0, 0)], 0.5) == []


def test_two_points_covered():
    pts = [(0.0, 0), (1.0, 1)]
    pairs = compute_sspd(pts, 0.5)
    ok, miss = _check_coverage(pts, pairs)
    assert ok, f"pair ({miss}) not covered"


def test_four_points_coverage():
    pts = [(0.0, 0), (1.0, 1), (5.0, 2), (6.0, 3)]
    pairs = compute_sspd(pts, 0.5)
    ok, miss = _check_coverage(pts, pairs)
    assert ok, f"pair {miss} not covered"


def test_collinear_cluster_coverage():
    # Three tightly clustered + one far outlier
    pts = [(0.0, 0), (0.1, 1), (0.2, 2), (10.0, 3)]
    pairs = compute_sspd(pts, 0.5)
    ok, miss = _check_coverage(pts, pairs)
    assert ok, f"pair {miss} not covered"


def test_pair_count_grows_with_n():
    import random
    random.seed(42)
    pts5  = [(float(i), i) for i in range(5)]
    pts20 = [(float(i), i) for i in range(20)]
    p5  = len(compute_sspd(pts5,  0.5))
    p20 = len(compute_sspd(pts20, 0.5))
    assert p20 >= p5


def test_smaller_epsilon_more_pairs():
    pts = [(float(i), i) for i in range(10)]
    big_eps   = len(compute_sspd(pts, 1.0))
    small_eps = len(compute_sspd(pts, 0.1))
    # Smaller ε → finer decomposition → at least as many pairs
    assert small_eps >= big_eps
