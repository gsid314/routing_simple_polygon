# polygon-routing

Python implementation of the divide-and-conquer preprocessing algorithm for
approximate shortest-path routing in simple polygons.

**Reference**

> Siddharth Gaur and R. Inkulu.  
> *A divide-and-conquer based preprocessing for routing in a simple polygon.*  
> Journal of Combinatorial Optimization (2025) 50:18.  
> <https://doi.org/10.1007/s10878-025-01345-9>

---

## Algorithm overview

Given a simple polygon **P** with *n* vertices, the preprocessing builds compact
routing tables at every vertex so that any data packet can be forwarded to its
destination using only local table lookups.

| Property | Bound |
|---|---|
| Preprocessing time | O( n(1 + 1/ε)(lg n)³ ) |
| Routing table size (total) | O( n + (n/ε)(lg n)³ ) bits |
| Multiplicative stretch | (2 + ε) lg n |
| Packet header size | 2 lg n bits |

### Key ideas

1. **Recursive splitter tree** – vertical splitters (Bose et al. 1998) partition P
   into a balanced binary recursion tree with O(lg n) levels.
2. **Semi-separated pair decomposition (SSPD)** – at each splitter ℓ, a 2/ε-SSPD
   of geodesic projections of vertices onto ℓ is computed (Abam & Har-Peled 2012).
3. **Centers and pseudo-destinations** – for each SSPD pair (A, B) the vertex
   nearest to ℓ on the smaller-diameter side is a *center* c.  During routing a
   packet is forwarded to successive centers until it reaches its destination.
4. **ρ¹ / ρ² tables** – ρ¹ maps destination label intervals to center labels;
   ρ² maps center labels to the next hop in the shortest-path tree rooted at
   that center.

---

## Project layout

```
polygon_routing/
├── src/polygon_routing/
│   ├── __init__.py
│   ├── geometry.py        # primitives: dist, cross, segment intersection, …
│   ├── polygon.py         # SimplePolygon class
│   ├── visibility.py      # O(n³) visibility graph + Dijkstra
│   ├── splitter.py        # balanced vertical splitter (Bose et al. 1998)
│   ├── projection.py      # geodesic projection onto splitter
│   ├── sspd.py            # 1-D 2/ε-SSPD (Abam & Har-Peled 2012)
│   ├── tables.py          # ρ¹ / ρ² routing table data structures
│   ├── preprocessor.py    # main preprocessing algorithm (§2 of paper)
│   └── router.py          # routing phase (§3 of paper)
├── tests/
│   ├── test_geometry.py
│   ├── test_visibility.py
│   ├── test_splitter.py
│   ├── test_sspd.py
│   ├── test_preprocessor.py
│   └── test_router.py
├── examples/
│   └── demo.py
├── pyproject.toml
└── README.md
```

---

## Installation

```bash
pip install -e ".[dev]"
```

## Quick start

```python
from polygon_routing import build_routing_scheme

# Counter-clockwise vertex list
l_shape = [
    (0.0, 0.0), (6.0, 0.0), (6.0, 3.0),
    (3.0, 3.0), (3.0, 6.0), (0.0, 6.0),
]

prep, router = build_routing_scheme(l_shape, epsilon=0.5)

path = router.route(0, 4)                   # [0, 4]
length, optimal, stretch = router.measure_stretch(0, 4)
print(f"stretch = {stretch:.3f}")           # 1.000
```

## Running tests

```bash
pytest -v
```

---

## Implementation notes

| Paper algorithm | This implementation | Complexity |
|---|---|---|
| Polygon cutting (Bose et al. 1998) | Median-x vertex + upward ray | O(n) per splitter |
| Geodesic projection (de Berg et al. 2023 Lemma 11) | Perpendicular clamp on vertical splitter | O(1) – **approximate for non-convex P** |
| Shortest-path tree (Guibas et al. 1987) | Dijkstra on visibility graph | O(n² log n) – replace for production |
| 1-D SSPD (Abam & Har-Peled 2012 Thm 3.1) | Recursive inner/outer interval split | O((n/ε) log n) pairs |

**Known limitation:** the geodesic projection uses perpendicular clamping, which
is exact only when the direct segment from a vertex to its foot is interior to P.
For strongly non-convex polygons, replace `geodesic_projection_y` in
`src/polygon_routing/projection.py` with the full algorithm from de Berg et al.
(2023).  The routing phase includes a geodesic-SPT fallback that produces correct
paths regardless, but outside the paper's stretch guarantee.

---

## License

MIT
