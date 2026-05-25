import math
import pytest
from polygon_routing import build_routing_scheme


SQUARE  = [(0.0,0.0),(6.0,0.0),(6.0,6.0),(0.0,6.0)]
L_SHAPE = [(0.0,0.0),(6.0,0.0),(6.0,3.0),(3.0,3.0),(3.0,6.0),(0.0,6.0)]
COMB    = [
    (0.0,0.0),(8.0,0.0),(8.0,4.0),(6.0,4.0),(6.0,2.0),
    (4.0,2.0),(4.0,4.0),(2.0,4.0),(2.0,2.0),(0.0,2.0),
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def stretch(prep, router, s, t):
    _, _, sr = router.measure_stretch(s, t)
    return sr


def is_valid_path(path, adj):
    """Each consecutive pair must be adjacent in the visibility graph."""
    for i in range(len(path) - 1):
        u, v = path[i], path[i + 1]
        assert v in adj[u], f"Edge {u}→{v} not in visibility graph"


# ---------------------------------------------------------------------------
# Correctness: path validity
# ---------------------------------------------------------------------------

def test_route_same_vertex():
    prep, router = build_routing_scheme(SQUARE)
    assert router.route(0, 0) == [0]


def test_route_square_all_pairs_valid():
    prep, router = build_routing_scheme(SQUARE)
    for s in range(prep.n):
        for t in range(prep.n):
            path = router.route(s, t)
            assert path[0] == s
            assert path[-1] == t
            is_valid_path(path, prep.adj)


def test_route_l_shape_all_pairs_valid():
    prep, router = build_routing_scheme(L_SHAPE)
    for s in range(prep.n):
        for t in range(prep.n):
            path = router.route(s, t)
            assert path[0] == s
            assert path[-1] == t
            is_valid_path(path, prep.adj)


def test_route_comb_all_pairs_valid():
    prep, router = build_routing_scheme(COMB)
    for s in range(prep.n):
        for t in range(prep.n):
            path = router.route(s, t)
            assert path[0] == s
            assert path[-1] == t
            is_valid_path(path, prep.adj)


# ---------------------------------------------------------------------------
# Stretch: all tested pairs should be ≤ (2+ε)·lg n
# ---------------------------------------------------------------------------

def _theoretical_bound(n, eps):
    return (2 + eps) * math.log2(n) if n > 1 else 1.0


def test_stretch_square():
    eps = 0.5
    prep, router = build_routing_scheme(SQUARE, epsilon=eps)
    bound = _theoretical_bound(prep.n, eps)
    for s in range(prep.n):
        for t in range(prep.n):
            if s == t:
                continue
            sr = stretch(prep, router, s, t)
            assert sr <= bound + 1e-6, \
                f"stretch {sr:.3f} > bound {bound:.3f} for {s}→{t}"


def test_stretch_l_shape():
    eps = 0.5
    prep, router = build_routing_scheme(L_SHAPE, epsilon=eps)
    bound = _theoretical_bound(prep.n, eps)
    for s in range(prep.n):
        for t in range(prep.n):
            if s == t:
                continue
            sr = stretch(prep, router, s, t)
            assert sr <= bound + 1e-6, \
                f"stretch {sr:.3f} > bound {bound:.3f} for {s}→{t}"


def test_stretch_comb():
    eps = 0.5
    prep, router = build_routing_scheme(COMB, epsilon=eps)
    bound = _theoretical_bound(prep.n, eps)
    for s in range(prep.n):
        for t in range(prep.n):
            if s == t:
                continue
            sr = stretch(prep, router, s, t)
            assert sr <= bound + 1e-6, \
                f"stretch {sr:.3f} > bound {bound:.3f} for {s}→{t}"


# ---------------------------------------------------------------------------
# measure_stretch return values
# ---------------------------------------------------------------------------

def test_measure_stretch_format():
    prep, router = build_routing_scheme(SQUARE)
    rl, ol, sr = router.measure_stretch(0, 2)
    assert rl >= ol - 1e-9
    assert math.isclose(ol, math.sqrt(72), rel_tol=1e-6)
    assert sr >= 1.0 - 1e-9
