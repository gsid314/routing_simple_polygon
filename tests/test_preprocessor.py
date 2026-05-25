import pytest
from polygon_routing.polygon import SimplePolygon
from polygon_routing.preprocessor import RoutingPreprocessor


SQUARE  = [(0.0,0.0),(6.0,0.0),(6.0,6.0),(0.0,6.0)]
L_SHAPE = [(0.0,0.0),(6.0,0.0),(6.0,3.0),(3.0,3.0),(3.0,6.0),(0.0,6.0)]
COMB    = [
    (0.0,0.0),(8.0,0.0),(8.0,4.0),(6.0,4.0),(6.0,2.0),
    (4.0,2.0),(4.0,4.0),(2.0,4.0),(2.0,2.0),(0.0,2.0),
]


def _prep(verts, eps=0.5):
    poly = SimplePolygon(verts)
    p = RoutingPreprocessor(poly, eps)
    p.preprocess()
    return p


def test_epsilon_validation():
    with pytest.raises(ValueError):
        RoutingPreprocessor(SimplePolygon(SQUARE), epsilon=0)
    with pytest.raises(ValueError):
        RoutingPreprocessor(SimplePolygon(SQUARE), epsilon=-1)


def test_square_tables_populated():
    p = _prep(SQUARE)
    # At least some ρ¹ or ρ² entries must exist
    has_rho1 = any(len(e) > 0 for e in p.tables.rho1)
    has_rho2 = any(len(e) > 0 for e in p.tables.rho2)
    has_direct = any(len(d) > 0 for d in p.tables.direct_next)
    assert has_rho1 or has_direct
    assert has_rho2 or has_direct


def test_l_shape_tables_populated():
    p = _prep(L_SHAPE)
    has_any = any(
        len(p.tables.rho1[v]) > 0 or
        len(p.tables.rho2[v]) > 0 or
        len(p.tables.direct_next[v]) > 0
        for v in range(p.n)
    )
    assert has_any


def test_all_pairs_geo_dist_finite():
    p = _prep(SQUARE)
    for i in range(p.n):
        for j in range(p.n):
            assert p.geo_dist[i][j] < float("inf")


def test_geo_dist_symmetry():
    p = _prep(L_SHAPE)
    for i in range(p.n):
        for j in range(p.n):
            assert abs(p.geo_dist[i][j] - p.geo_dist[j][i]) < 1e-9


def test_geo_dist_triangle_inequality():
    p = _prep(COMB)
    for i in range(p.n):
        for j in range(p.n):
            for k in range(p.n):
                assert p.geo_dist[i][j] <= p.geo_dist[i][k] + p.geo_dist[k][j] + 1e-9
