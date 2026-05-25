"""
router.py
---------
Routing phase (§3 of Gaur & Inkulu, JOCO 2025).

The packet header carries:
  - ℓ(q)  : destination label  (lg n bits)
  - ℓ(c)  : current pseudo-destination label  (lg n bits)
  → 2 lg n bits total per packet (Theorem 1).

At each hop v:
  1. If v == dest: done.
  2. If dest ∈ direct_next[v]: forward directly (leaf sub-polygon).
  3. If v == pseudo_dest: look up ρ¹ to choose the next pseudo-destination.
  4. Otherwise: look up ρ² for the next hop toward pseudo_dest.
  5. Fallback: use the precomputed geodesic SPT from v (covers any gap
     caused by the approximate projection; produces a correct path but
     outside the paper's formal stretch guarantee).

Stretch bound: (2 + ε) lg n  (Lemma 2 / Theorem 2).
"""

from __future__ import annotations

from typing import List, Optional, Tuple

from polygon_routing.geometry import EPS
from polygon_routing.preprocessor import RoutingPreprocessor


class Router:
    """
    Routes packets using the precomputed routing tables.

    Parameters
    ----------
    prep : a fully preprocessed RoutingPreprocessor instance
    """

    def __init__(self, prep: RoutingPreprocessor) -> None:
        self.prep   = prep
        self.tables = prep.tables
        self.n      = prep.n

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def route(self, source: int, dest: int) -> List[int]:
        """
        Route a packet from *source* to *dest*.

        Returns the sequence of vertex indices visited (inclusive of both
        endpoints).  The sequence is a geodesic path in P.
        """
        if source == dest:
            return [source]

        path        = [source]
        current     = source
        pseudo_dest = self.tables.lookup_rho1(current, dest)
        max_hops    = self.n * self.n   # safety upper bound

        for _ in range(max_hops):
            if current == dest:
                break

            # ── Direct routing (leaf sub-polygon) ─────────────────────
            if dest in self.tables.direct_next[current]:
                nxt = self.tables.direct_next[current][dest]
                path.append(nxt)
                current = nxt
                continue

            # ── Arrived at pseudo-destination: advance to next ─────────
            if pseudo_dest is not None and current == pseudo_dest:
                pseudo_dest = self.tables.lookup_rho1(current, dest)
                if pseudo_dest is None:
                    # Direct segment to dest if visible
                    if dest in self.prep.adj[current]:
                        path.append(dest)
                    current = dest
                    break

            # ── Advance toward pseudo_dest using ρ² ───────────────────
            target = pseudo_dest if pseudo_dest is not None else dest
            nxt = self.tables.lookup_rho2(current, target)

            # ── Fallback: geodesic SPT from current ───────────────────
            if nxt is None or nxt == current:
                nxt = self._spt_next_hop(current, target)
                if nxt is None:
                    break

            path.append(nxt)
            current = nxt

        return path

    def measure_stretch(
        self, source: int, dest: int
    ) -> Tuple[float, float, float]:
        """
        Compute the stretch of the routing path from *source* to *dest*.

        Returns
        -------
        (routing_length, optimal_geodesic_length, stretch_ratio)
        """
        path = self.route(source, dest)
        verts = self.prep.verts
        routing_len = sum(
            _dist(verts[path[i]], verts[path[i + 1]])
            for i in range(len(path) - 1)
        )
        opt_len = self.prep.geo_dist[source][dest]
        stretch = routing_len / opt_len if opt_len > EPS else 1.0
        return routing_len, opt_len, stretch

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _spt_next_hop(self, current: int, target: int) -> Optional[int]:
        """
        Return the next hop from *current* toward *target* by tracing the
        precomputed geodesic SPT rooted at *current* back from *target*.
        """
        par = self.prep.geo_parent[current]
        trace, prev = target, target
        steps = 0
        while trace != current and trace != -1 and steps < self.n:
            prev  = trace
            trace = par[trace]
            steps += 1
        if trace == current and prev != current:
            return prev
        return None


def _dist(p, q) -> float:
    import math
    return math.hypot(p[0] - q[0], p[1] - q[1])
