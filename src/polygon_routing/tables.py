"""
tables.py
---------
Routing table data structures: ρ¹ and ρ².

ρ¹_v  (Rho1Entry)
    Maps a destination label interval to a center label (pseudo-destination).
    Populated during preprocessing; consulted during routing to decide which
    center c to aim for next.

ρ²_v  (Rho2Entry)
    Maps a center label to the next hop (parent of v in the SPT rooted at
    that center).  Populated during preprocessing; consulted during routing
    to advance toward the current pseudo-destination.

direct_next[v][dest]
    Full next-hop table for leaf sub-polygons (O(1) vertices).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple


@dataclass
class Rho1Entry:
    """
    One entry in ρ¹_v.

    Fields
    ------
    center_label  : label (= index) of center c_ijk
    br1_range     : (lo, hi) inclusive label range for B^R1_ijk
                    (-1, -1) when the set is empty
    br2_range     : (lo, hi) inclusive label range for B^R2_ijk
                    (-1, -1) when the set is empty
    splitter_key  : (level, node_id) – identifies the splitter ℓ_ij
    """
    center_label: int
    br1_range: Tuple[int, int]
    br2_range: Tuple[int, int]
    splitter_key: Tuple[int, int]

    def covers(self, dest_label: int) -> bool:
        """True if *dest_label* falls inside br1_range or br2_range."""
        lo1, hi1 = self.br1_range
        lo2, hi2 = self.br2_range
        return (
            (lo1 != -1 and lo1 <= dest_label <= hi1) or
            (lo2 != -1 and lo2 <= dest_label <= hi2)
        )


@dataclass
class Rho2Entry:
    """
    One entry in ρ²_v.

    Fields
    ------
    center_label : label of the center this entry is associated with
    next_hop     : global vertex index to forward the packet to
    """
    center_label: int
    next_hop: int


class RoutingTables:
    """All routing tables for an n-vertex polygon."""

    def __init__(self, n: int) -> None:
        self.rho1: List[List[Rho1Entry]]  = [[] for _ in range(n)]
        self.rho2: List[List[Rho2Entry]]  = [[] for _ in range(n)]
        # Full direct-routing for leaf sub-polygons
        self.direct_next: List[Dict[int, int]] = [{} for _ in range(n)]

    def lookup_rho1(self, v: int, dest: int) -> int | None:
        """Return center_label if any ρ¹_v entry covers *dest*, else None."""
        for entry in self.rho1[v]:
            if entry.covers(dest):
                return entry.center_label
        return None

    def lookup_rho2(self, v: int, center: int) -> int | None:
        """Return next_hop for *center* from ρ²_v, else None."""
        for entry in self.rho2[v]:
            if entry.center_label == center:
                return entry.next_hop
        return None
