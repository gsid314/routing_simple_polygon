"""
projection.py
-------------
Geodesic projection of a polygon vertex onto a vertical splitter.

The geodesic projection p_ℓ of vertex v onto splitter ℓ is the point on
ℓ that minimises the geodesic distance from v to ℓ inside P (§1.1).

Current implementation
----------------------
Perpendicular clamping: project v's y-coordinate onto [y_bot, y_top].
This is *exact* when the perpendicular foot lies inside P (equivalently,
when the horizontal segment from v to the splitter is interior to P).

Known limitation
----------------
For strongly non-convex polygons the geodesic from v to its foot may detour
around reflex vertices, placing the true projection elsewhere on the splitter.
Replace this module's implementation with de Berg, van Kreveld & Staals
(SoCG 2023) Lemma 11 for full correctness in the general case.
"""

from __future__ import annotations

from typing import List, Tuple

from polygon_routing.splitter import Splitter

Point = Tuple[float, float]


def geodesic_projection_y(
    v_idx: int,
    splitter: Splitter,
    verts: List[Point],
    geo_dist_from_v: List[float],   # reserved for future exact implementation
) -> float:
    """
    Return the y-coordinate of the geodesic projection of vertex *v_idx*
    onto *splitter*.

    Parameters
    ----------
    v_idx           : global vertex index
    splitter        : target splitter ℓ
    verts           : global vertex coordinate list
    geo_dist_from_v : geo_dist_from_v[u] = geodesic distance from v to u
                      (unused in the current approximate implementation;
                       used by the exact version)

    Returns
    -------
    float : y-coordinate in [splitter_y_bot, splitter_y_top]
    """
    y_bot = verts[splitter.vertex_idx][1]
    y_top = splitter.top[1]
    _, vy = verts[v_idx]
    return max(y_bot, min(y_top, vy))
