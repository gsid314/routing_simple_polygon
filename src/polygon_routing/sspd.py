"""
sspd.py
-------
1-D 2/ε-Semi-Separated Pair Decomposition (SSPD).

Reference: Abam & Har-Peled, "New constructions of SSPDs and their
applications", Computational Geometry 45(5):200-214, 2012.  Theorem 3.1.

A pair (A, B) is 1/s-semi-separated if
    min(diam(A), diam(B)) ≤ (1/s) · dist(A, B).

Here we build a 2/ε-SSPD, so s = ε/2.

For n points on a line the construction produces:
    O((n/ε) lg n) pairs,   weight Σ|Ai|+|Bi| = O((n/ε)(lg n)²).

Coverage guarantee: for every pair of distinct input points (p, q) there
exists at least one pair (A_i, B_i) such that p ∈ A_i and q ∈ B_i, or vice
versa.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Tuple


@dataclass
class SSPDPair:
    """
    One pair (A, B) in the SSPD.

    A_items / B_items : vertex indices whose projections belong to each side.
    A_projs / B_projs : corresponding y-coordinates on the splitter.
    """
    A_items: List[int]
    B_items: List[int]
    A_projs: List[float]
    B_projs: List[float]


def compute_sspd(
    points: List[Tuple[float, int]],   # (y_projection, vertex_index)
    epsilon: float,
) -> List[SSPDPair]:
    """
    Compute the 2/ε-SSPD for a set of 1-D points.

    Parameters
    ----------
    points  : list of (y_coord_on_splitter, global_vertex_index)
    epsilon : approximation parameter ε > 0

    Returns
    -------
    List[SSPDPair]
    """
    pairs: List[SSPDPair] = []
    if len(points) >= 2:
        _recurse(points, epsilon, pairs)
    return pairs


# ---------------------------------------------------------------------------
# Internal recursive construction
# ---------------------------------------------------------------------------

_EPS = 1e-9


def _recurse(
    pts: List[Tuple[float, int]],
    epsilon: float,
    out: List[SSPDPair],
) -> None:
    """
    Recursive step of the SSPD construction (Abam & Har-Peled 2012 §3).

    Split pts into an inner interval S_in (near the midpoint) and an outer
    set S_out.  Emit (S_in, S_out) as a pair, then split S_out into S_lo /
    S_hi and emit (S_lo, S_hi).  Recurse on each group.
    """
    if len(pts) < 2:
        return

    ys = [p[0] for p in pts]
    y_lo, y_hi = min(ys), max(ys)
    span = y_hi - y_lo
    if span < _EPS:
        return

    y_mid = (y_lo + y_hi) / 2.0
    r = epsilon * span / 4.0          # half-width of inner interval

    S_in  = [p for p in pts if abs(p[0] - y_mid) <= r]
    S_out = [p for p in pts if abs(p[0] - y_mid) >  r]

    # Pair: inner × outer  (covers every cross-boundary query)
    if S_in and S_out:
        out.append(SSPDPair(
            A_items=[p[1] for p in S_in],
            B_items=[p[1] for p in S_out],
            A_projs=[p[0] for p in S_in],
            B_projs=[p[0] for p in S_out],
        ))

    # Split outer into lower / upper halves (separated by inner interval)
    S_lo = [p for p in S_out if p[0] < y_mid]
    S_hi = [p for p in S_out if p[0] > y_mid]

    if S_lo and S_hi:
        out.append(SSPDPair(
            A_items=[p[1] for p in S_lo],
            B_items=[p[1] for p in S_hi],
            A_projs=[p[0] for p in S_lo],
            B_projs=[p[0] for p in S_hi],
        ))

    for group in (S_in, S_lo, S_hi):
        if len(group) >= 2:
            _recurse(group, epsilon, out)
