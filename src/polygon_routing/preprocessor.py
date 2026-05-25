"""
preprocessor.py
---------------
Main preprocessing algorithm (§2 of Gaur & Inkulu, JOCO 2025).

Steps for each recursion-tree node:
  1. Compute geodesic projections of sub-polygon vertices onto the splitter.
  2. Build a 2/ε-SSPD of those 1-D projections.
  3. For each SSPD pair (A, B):
       a. Identify center c (min geodesic dist to splitter on smaller-diam side).
       b. Partition B into BR1 / BR2 using Properties 3 & 4.
       c. Build shortest-path tree rooted at c.
       d. Populate ρ¹ entries (dest label intervals → center label).
       e. Populate ρ² entries (center label → next hop in SPT).
  4. Recurse on left and right child sub-polygons.
  5. At leaf nodes: store full direct-routing tables.

Complexity (Theorem 1 / Lemma 1):
  Preprocessing  : O( n(1 + 1/ε)(lg n)³ )
  Routing tables : O( n + (n/ε)(lg n)³ ) bits total
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

from polygon_routing.geometry import EPS
from polygon_routing.polygon import SimplePolygon
from polygon_routing.projection import geodesic_projection_y
from polygon_routing.splitter import Splitter, compute_splitter, split_indices
from polygon_routing.sspd import SSPDPair, compute_sspd
from polygon_routing.tables import Rho1Entry, Rho2Entry, RoutingTables
from polygon_routing.visibility import build_visibility_graph, dijkstra

LEAF_THRESHOLD = 4   # sub-polygons with ≤ this many vertices get direct tables


# ---------------------------------------------------------------------------
# Recursion tree
# ---------------------------------------------------------------------------

@dataclass
class RecNode:
    """One node in the splitter recursion tree."""
    sub_idx: List[int]
    splitter: Optional[Splitter]
    level: int
    node_id: int
    left:  Optional["RecNode"] = field(default=None, repr=False)
    right: Optional["RecNode"] = field(default=None, repr=False)

    @property
    def is_leaf(self) -> bool:
        return self.splitter is None or self.left is None


# ---------------------------------------------------------------------------
# Preprocessor
# ---------------------------------------------------------------------------

class RoutingPreprocessor:
    """
    Builds routing tables ρ¹ and ρ² for every vertex of *poly*.

    Parameters
    ----------
    poly    : SimplePolygon  (CCW vertex order)
    epsilon : approximation parameter ε > 0

    After calling preprocess(), routing tables are available via
    self.tables  (a RoutingTables instance).
    """

    def __init__(self, poly: SimplePolygon, epsilon: float = 0.5) -> None:
        if epsilon <= 0:
            raise ValueError("epsilon must be > 0")
        self.poly    = poly
        self.epsilon = epsilon
        self.n       = poly.n
        self.verts   = poly.verts

        # Visibility graph and all-pairs geodesic distances / parent arrays
        self.adj = build_visibility_graph(poly)
        self.geo_dist:   List[List[float]] = []
        self.geo_parent: List[List[int]]   = []
        for i in range(self.n):
            d, p = dijkstra(i, self.adj, self.n)
            self.geo_dist.append(d)
            self.geo_parent.append(p)

        self.tables = RoutingTables(self.n)
        self._tree: Optional[RecNode] = None

    # ------------------------------------------------------------------
    # Public entry point
    # ------------------------------------------------------------------

    def preprocess(self) -> None:
        """Run the complete preprocessing algorithm."""
        self._tree = self._build_tree(list(range(self.n)), level=0, node_id=0)
        self._process_node(self._tree)

    # ------------------------------------------------------------------
    # Recursion-tree construction
    # ------------------------------------------------------------------

    def _build_tree(
        self, sub_idx: List[int], level: int, node_id: int
    ) -> RecNode:
        node = RecNode(
            sub_idx=sub_idx, splitter=None, level=level, node_id=node_id
        )
        if len(sub_idx) <= LEAF_THRESHOLD:
            return node   # leaf

        splitter = compute_splitter(sub_idx, self.verts)
        if splitter is None:
            return node

        left_idx, right_idx = split_indices(sub_idx, splitter, self.verts)

        # Guard: avoid degenerate / non-shrinking recursion
        if (len(left_idx) < 2 or len(right_idx) < 2 or
                len(left_idx) == len(sub_idx) or
                len(right_idx) == len(sub_idx)):
            return node   # treat as leaf

        node.splitter = splitter
        node.left  = self._build_tree(left_idx,  level + 1, 2 * node_id)
        node.right = self._build_tree(right_idx, level + 1, 2 * node_id + 1)
        return node

    # ------------------------------------------------------------------
    # Table computation
    # ------------------------------------------------------------------

    def _process_node(self, node: RecNode) -> None:
        """Recursively populate routing tables for *node* and its subtree."""
        if node.is_leaf:
            self._process_leaf(node.sub_idx)
            return

        splitter  = node.splitter
        left_set  = set(node.left.sub_idx)
        right_set = set(node.right.sub_idx)

        # Step 1 – geodesic projections
        projs: Dict[int, float] = {
            vi: geodesic_projection_y(
                vi, splitter, self.verts, self.geo_dist[vi]
            )
            for vi in node.sub_idx
        }

        # Step 2 – 2/ε-SSPD
        proj_pts = [(projs[vi], vi) for vi in node.sub_idx]
        sspd = compute_sspd(proj_pts, self.epsilon)

        # Steps 3-5 – per pair
        for pair in sspd:
            self._process_pair(pair, splitter, left_set, right_set, node)

        # Recurse
        self._process_node(node.left)
        self._process_node(node.right)

    def _process_pair(
        self,
        pair: SSPDPair,
        splitter: Splitter,
        left_set: Set[int],
        right_set: Set[int],
        node: RecNode,
    ) -> None:
        """
        Process one SSPD pair: find center, build SPT, write ρ¹/ρ² entries.
        Implements §2 from "Using the construction given in Theorem 3.1…"
        to the end of the section.
        """
        diam_A = (max(pair.A_projs) - min(pair.A_projs)) if pair.A_projs else 0.0
        diam_B = (max(pair.B_projs) - min(pair.B_projs)) if pair.B_projs else 0.0

        # Center comes from the smaller-diameter side (§1.1)
        if diam_A <= diam_B:
            cand, dest_items = pair.A_items, pair.B_items
            cand_projs, dest_projs = pair.A_projs, pair.B_projs
        else:
            cand, dest_items = pair.B_items, pair.A_items
            cand_projs, dest_projs = pair.B_projs, pair.A_projs

        if not cand or not dest_items:
            return

        sv = splitter.vertex_idx
        center = min(cand, key=lambda vi: self.geo_dist[vi][sv])
        center_label = center   # label = index (lg n bits)

        # BR1 / BR2 partition (Properties 3 & 4)
        A_lo, A_hi = min(cand_projs), max(cand_projs)
        BR1 = [vi for vi, py in zip(dest_items, dest_projs) if py > A_hi + EPS]
        BR2 = [vi for vi, py in zip(dest_items, dest_projs) if py < A_lo - EPS]

        def _range(lst):
            return (min(lst), max(lst)) if lst else (-1, -1)

        br1_range = _range(BR1)
        br2_range = _range(BR2)

        # Shortest-path tree rooted at center (Guibas et al. 1987 in paper)
        _, spt_parent = dijkstra(center, self.adj, self.n)

        # Source side = the side the center lives on
        center_in_left = center in left_set
        source_side: Set[int] = left_set if center_in_left else right_set
        opp_side: Set[int]    = right_set if center_in_left else left_set

        rho1 = Rho1Entry(
            center_label=center_label,
            br1_range=br1_range,
            br2_range=br2_range,
            splitter_key=(node.level, node.node_id),
        )

        # ρ¹ and ρ² for source-side vertices
        for v in source_side:
            self.tables.rho1[v].append(rho1)
            if v == center:
                continue
            nh = spt_parent[v]
            if nh != -1:
                self.tables.rho2[v].append(
                    Rho2Entry(center_label=center_label, next_hop=nh)
                )

        # T'' pseudo-center construction for opposite-side dest vertices (§2)
        for v in dest_items:
            if v not in opp_side:
                continue
            # Walk SPT path center → v; last node in source_side = pseudo-center v'
            path: List[int] = []
            cur = v
            while cur != -1:
                path.append(cur)
                if cur == center:
                    break
                cur = spt_parent[cur]
            path.reverse()   # center … v

            for idx in range(len(path) - 1):
                u, nxt = path[idx], path[idx + 1]
                if u in source_side and nxt in source_side:
                    existing = any(
                        e.center_label == center_label
                        for e in self.tables.rho2[u]
                    )
                    if not existing:
                        self.tables.rho2[u].append(
                            Rho2Entry(center_label=center_label, next_hop=nxt)
                        )

    def _process_leaf(self, sub_idx: List[int]) -> None:
        """
        Leaf sub-polygon: store the full next-hop table between every vertex pair.
        Takes O(|sub_idx|² · lg n) time; O(lg n) bits per entry (§2 last para).
        """
        for v in sub_idx:
            par = self.geo_parent[v]
            for dest in sub_idx:
                if v == dest:
                    continue
                # Trace SPT from v to dest to extract next hop
                cur, prev = dest, dest
                steps = 0
                while cur != v and cur != -1 and steps < self.n:
                    prev = cur
                    cur  = par[cur]
                    steps += 1
                if cur == v and prev != v:
                    self.tables.direct_next[v][dest] = prev
                elif dest in self.adj[v]:
                    self.tables.direct_next[v][dest] = dest
