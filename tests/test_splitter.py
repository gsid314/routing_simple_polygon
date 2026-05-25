import pytest
from polygon_routing.splitter import compute_splitter, split_indices


VERTS = [(0,0),(6,0),(6,6),(0,6)]          # square
L_VERTS = [(0,0),(6,0),(6,3),(3,3),(3,6),(0,6)]


def test_splitter_returns_median_x():
    idx = list(range(4))
    s = compute_splitter(idx, VERTS)
    assert s is not None
    # Median of x-coords 0,6,6,0 → sorted [0,0,6,6] → median index 2 → x=6
    # OR median index 1 → x=0 depending on tie-breaking; either is valid
    assert s.x_coord in {0.0, 6.0}


def test_splitter_top_above_vertex():
    idx = list(range(4))
    s = compute_splitter(idx, VERTS)
    assert s is not None
    vx, vy = VERTS[s.vertex_idx]
    assert s.top[1] > vy - 1e-9
    assert abs(s.top[0] - vx) < 1e-9


def test_split_indices_coverage():
    idx = list(range(4))
    s = compute_splitter(idx, VERTS)
    left, right = split_indices(idx, s, VERTS)
    # Every vertex must appear in at least one side
    assert set(left) | set(right) == set(idx)


def test_split_indices_overlap_at_splitter():
    idx = list(range(4))
    s = compute_splitter(idx, VERTS)
    left, right = split_indices(idx, s, VERTS)
    # Splitter vertex appears in both
    assert s.vertex_idx in left
    assert s.vertex_idx in right


def test_splitter_none_for_tiny_polygon():
    s = compute_splitter([0, 1], VERTS)
    assert s is None


def test_l_shape_splitter_balanced():
    idx = list(range(6))
    s = compute_splitter(idx, L_VERTS)
    assert s is not None
    left, right = split_indices(idx, s, L_VERTS)
    # Neither side should have all 6 vertices exclusively
    assert len(set(left) - {s.vertex_idx}) > 0
    assert len(set(right) - {s.vertex_idx}) > 0
