"""
polygon.py
----------
SimplePolygon: the core input type for the routing scheme.
"""

from __future__ import annotations

from typing import List, Tuple

Point = Tuple[float, float]


class SimplePolygon:
    """
    A simple polygon in the plane.

    Parameters
    ----------
    verts : list of (x, y) in **counter-clockwise** order.
            Vertices are automatically labeled 0 … n-1 (§1.1 of paper:
            "lg n bits required to encode any label").

    Attributes
    ----------
    verts  : the n vertex coordinates
    n      : number of vertices
    edges  : boundary edge list as (i, j) index pairs (CCW)
    """

    def __init__(self, verts: List[Point]) -> None:
        if len(verts) < 3:
            raise ValueError("A polygon requires at least 3 vertices.")
        self.verts: List[Point] = list(verts)
        self.n: int = len(verts)
        self.edges: List[Tuple[int, int]] = [
            (i, (i + 1) % self.n) for i in range(self.n)
        ]

    def __repr__(self) -> str:
        return f"SimplePolygon(n={self.n})"
