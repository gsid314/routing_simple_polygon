"""
splitter.py
-----------
Balanced vertical splitter computation.

A *splitter* at vertex v is the vertical segment from v upward to the first
point of intersection of the ray x = v.x, y > v.y with the sub-polygon
boundary (§1.1 of the paper).

The splitter choice follows the simplified strategy of Bose et al. (1998):
pick the vertex with the median x-coordinate so that each child sub-polygon
has at most ⌈|sub| / 2⌉ + 1 vertices (satisfies the ≤ 2/3 balance bound
for |sub| ≥ 6).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Tuple

from polygon_routing.geometry import EPS, INF, ray_segment_intersect_y

Point = Tuple[float, float]


@dataclass
class Splitter:
    """
    A vertical segment from *vertex_idx* (bottom) up to *top* (on boundary).

    Attributes
    ----------
    vertex_idx : global index of the bottom vertex in the polygon's vertex list
    top        : (x, y) of the upper endpoint (intersection with boundary)
    x_coord    : x-coordinate shared by both endpoints
    """
    vertex_idx: int
    top: Point
    x_coord: float


def compute_splitter(
    sub_idx: List[int],
    verts: List[Point],
) -> Optional[Splitter]:
    """
    Find a balanced vertical splitter for the sub-polygon defined by
    *sub_idx* (ordered list of global vertex indices, CCW).

    Returns None only when the sub-polygon is degenerate (< 3 vertices).
    """
    if len(sub_idx) < 3:
        return None

    # Median-x vertex
    by_x = sorted(sub_idx, key=lambda i: verts[i][0])
    mid_global = by_x[len(by_x) // 2]
    vx, vy = verts[mid_global]

    # Shoot upward ray; check every boundary edge of the sub-polygon
    best_y: float = INF
    n_sub = len(sub_idx)

    for k in range(n_sub):
        ei = sub_idx[k]
        ej = sub_idx[(k + 1) % n_sub]
        if ei == mid_global or ej == mid_global:
            continue
        y_hit = ray_segment_intersect_y(vx, vy, verts[ei], verts[ej])
        if y_hit is not None and y_hit < best_y:
            best_y = y_hit

    # Fallback: use topmost vertex in sub-polygon
    if best_y == INF:
        best_y = max(verts[i][1] for i in sub_idx)

    return Splitter(vertex_idx=mid_global, top=(vx, best_y), x_coord=vx)


def split_indices(
    sub_idx: List[int],
    splitter: Splitter,
    verts: List[Point],
) -> Tuple[List[int], List[int]]:
    """
    Partition *sub_idx* into left (x ≤ splitter.x_coord) and right
    (x ≥ splitter.x_coord) vertex sets.  The splitter vertex itself
    appears in both sets (it lies on the shared boundary).
    """
    sx = splitter.x_coord
    left  = [i for i in sub_idx if verts[i][0] <= sx + EPS]
    right = [i for i in sub_idx if verts[i][0] >= sx - EPS]
    return left, right
