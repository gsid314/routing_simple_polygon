"""
visibility.py
-------------
O(n³) visibility-graph construction and Dijkstra shortest-path tree.

Production note
---------------
Replace build_visibility_graph with the O(n log n) algorithm from
Lee & Preparata (1984) / Guibas et al. (1987) for large polygons.
Replace dijkstra with the linear-time SPT construction from Guibas et al.
(1987) to achieve the preprocessing time stated in Theorem 1 of the paper.
"""

from __future__ import annotations

import heapq
from typing import Dict, List, Tuple

from polygon_routing.geometry import (
    EPS, INF,
    dist,
    point_inside_polygon,
    segments_properly_intersect,
)
from polygon_routing.polygon import SimplePolygon


# ---------------------------------------------------------------------------
# Visibility graph
# ---------------------------------------------------------------------------

def build_visibility_graph(poly: SimplePolygon) -> Dict[int, Dict[int, float]]:
    """
    Build the weighted visibility graph of *poly*.

    Two vertices i, j are adjacent iff the open segment ij:
      1. does not properly cross any boundary edge, and
      2. has its midpoint strictly inside the polygon.

    Returns
    -------
    adj : adj[u][v] = Euclidean distance  (symmetric)
    """
    n = poly.n
    verts = poly.verts
    edges = poly.edges
    adj: Dict[int, Dict[int, float]] = {i: {} for i in range(n)}

    for i in range(n):
        for j in range(i + 1, n):
            p, q = verts[i], verts[j]

            # Boundary edges are always mutually visible
            is_boundary = (j == i + 1) or (i == 0 and j == n - 1)
            if is_boundary:
                d = dist(p, q)
                adj[i][j] = d
                adj[j][i] = d
                continue

            # Check against every non-incident boundary edge
            blocked = any(
                (ei not in (i, j) and ej not in (i, j)) and
                segments_properly_intersect(p, q, verts[ei], verts[ej])
                for ei, ej in edges
            )
            if blocked:
                continue

            # Midpoint must be interior
            mid = ((p[0] + q[0]) / 2.0, (p[1] + q[1]) / 2.0)
            if point_inside_polygon(mid, verts):
                d = dist(p, q)
                adj[i][j] = d
                adj[j][i] = d

    return adj


# ---------------------------------------------------------------------------
# Dijkstra shortest-path tree
# ---------------------------------------------------------------------------

def dijkstra(
    source: int,
    adj: Dict[int, Dict[int, float]],
    n: int,
) -> Tuple[List[float], List[int]]:
    """
    Standard Dijkstra from *source* over *n* vertices.

    Returns
    -------
    dist_arr : dist_arr[v] = geodesic distance from source to v
    parent   : parent[v]   = predecessor of v in the SPT
               (parent[source] = -1)
    """
    dist_arr = [INF] * n
    parent = [-1] * n
    dist_arr[source] = 0.0
    pq: List[Tuple[float, int]] = [(0.0, source)]

    while pq:
        d, u = heapq.heappop(pq)
        if d > dist_arr[u] + EPS:
            continue
        for v, w in adj[u].items():
            nd = d + w
            if nd < dist_arr[v] - EPS:
                dist_arr[v] = nd
                parent[v] = u
                heapq.heappush(pq, (nd, v))

    return dist_arr, parent
