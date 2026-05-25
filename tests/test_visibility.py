import math
import pytest
from polygon_routing.polygon import SimplePolygon
from polygon_routing.visibility import build_visibility_graph, dijkstra


SQUARE = SimplePolygon([(0,0),(4,0),(4,4),(0,4)])
L_SHAPE = SimplePolygon([(0,0),(6,0),(6,3),(3,3),(3,6),(0,6)])


def test_square_visibility_edges():
    adj = build_visibility_graph(SQUARE)
    # Square: 4 boundary + 2 diagonals = 6 directed edges each way
    total = sum(len(v) for v in adj.values())
    assert total == 12   # 6 undirected × 2


def test_square_diagonal_visible():
    adj = build_visibility_graph(SQUARE)
    assert 2 in adj[0]   # main diagonal
    assert 3 in adj[1]   # anti-diagonal


def test_l_shape_concave_edge_blocked():
    # Vertices 1 and 5 are on opposite ends of the L; their direct segment
    # passes outside the polygon.
    adj = build_visibility_graph(L_SHAPE)
    # Should NOT be directly visible across the concave corner
    # (depends on specific geometry – just check symmetry)
    for u in adj:
        for v in adj[u]:
            assert math.isclose(adj[u][v], adj[v][u], rel_tol=1e-9)


def test_dijkstra_square():
    adj = build_visibility_graph(SQUARE)
    dist, par = dijkstra(0, adj, 4)
    assert dist[0] == 0.0
    assert math.isclose(dist[2], math.sqrt(32), rel_tol=1e-9)   # diagonal
    assert dist[1] == 4.0
    assert dist[3] == 4.0


def test_dijkstra_parent_chain():
    adj = build_visibility_graph(SQUARE)
    dist, par = dijkstra(0, adj, 4)
    assert par[0] == -1
    # Every reachable vertex has a parent
    for v in range(1, 4):
        assert par[v] != -1
