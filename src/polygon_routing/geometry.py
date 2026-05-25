"""
geometry.py
-----------
Low-level 2-D geometry primitives used throughout the package.
"""

from __future__ import annotations

import math
from typing import Optional, Tuple

EPS = 1e-9
INF = float("inf")

Point = Tuple[float, float]


# ---------------------------------------------------------------------------
# Scalar helpers
# ---------------------------------------------------------------------------

def dist(p: Point, q: Point) -> float:
    """Euclidean distance between two points."""
    return math.hypot(p[0] - q[0], p[1] - q[1])


def cross(o: Point, a: Point, b: Point) -> float:
    """Signed area of triangle o-a-b (positive = CCW)."""
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


# ---------------------------------------------------------------------------
# Segment predicates
# ---------------------------------------------------------------------------

def segments_properly_intersect(p1: Point, p2: Point,
                                 p3: Point, p4: Point) -> bool:
    """
    True iff the *open* segments p1p2 and p3p4 share exactly one interior
    point (endpoints touching does not count).
    """
    d1 = cross(p3, p4, p1)
    d2 = cross(p3, p4, p2)
    d3 = cross(p1, p2, p3)
    d4 = cross(p1, p2, p4)
    return (
        ((d1 > EPS and d2 < -EPS) or (d1 < -EPS and d2 > EPS)) and
        ((d3 > EPS and d4 < -EPS) or (d3 < -EPS and d4 > EPS))
    )


def ray_segment_intersect_y(ray_x: float, ray_y0: float,
                             a: Point, b: Point) -> Optional[float]:
    """
    Y-coordinate at which the upward vertical ray  x = ray_x, y ≥ ray_y0
    first hits segment ab.  Returns None when no such intersection exists.
    """
    ax, ay = a
    bx, by = b
    if abs(bx - ax) < EPS:          # vertical edge – skip
        return None
    t = (ray_x - ax) / (bx - ax)
    if t < -EPS or t > 1.0 + EPS:
        return None
    y_hit = ay + t * (by - ay)
    return y_hit if y_hit > ray_y0 + EPS else None


# ---------------------------------------------------------------------------
# Point-in-polygon
# ---------------------------------------------------------------------------

def point_inside_polygon(pt: Point, verts) -> bool:
    """
    Ray-casting parity test.  Returns True if *pt* is strictly inside the
    simple polygon defined by *verts* (CCW list of points).
    """
    x, y = pt
    n = len(verts)
    inside = False
    j = n - 1
    for i in range(n):
        xi, yi = verts[i]
        xj, yj = verts[j]
        if ((yi > y) != (yj > y)) and (
            x < (xj - xi) * (y - yi) / (yj - yi + EPS) + xi
        ):
            inside = not inside
        j = i
    return inside
