"""
demo.py
-------
End-to-end demonstration of the polygon routing scheme.
Run with:  python examples/demo.py
"""

import math
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from polygon_routing import build_routing_scheme


def _header(title):
    print(f"\n{'='*60}")
    print(f"  {title}")
    print(f"{'='*60}")


def _report(router, prep, pairs):
    bound = (2 + 0.5) * math.log2(prep.n) if prep.n > 1 else 1
    for s, t in pairs:
        path = router.route(s, t)
        rl, ol, sr = router.measure_stretch(s, t)
        print(f"  {s:2d} → {t:2d}  path={path}  "
              f"len={rl:.3f}  opt={ol:.3f}  stretch={sr:.3f}")
    print(f"  (theoretical bound: (2+ε)·lg n = {bound:.2f})")


def demo_square():
    _header("Convex polygon — square  (n=4, ε=0.5)")
    verts = [(0.0,0.0),(6.0,0.0),(6.0,6.0),(0.0,6.0)]
    prep, router = build_routing_scheme(verts, epsilon=0.5)
    print(f"  Visibility edges : {sum(len(v) for v in prep.adj.values())//2}")
    _report(router, prep, [(0,2),(1,3),(0,1)])


def demo_l_shape():
    _header("Non-convex polygon — L-shape  (n=6, ε=0.5)")
    verts = [(0,0),(6,0),(6,3),(3,3),(3,6),(0,6)]
    prep, router = build_routing_scheme(verts, epsilon=0.5)
    print(f"  Visibility edges : {sum(len(v) for v in prep.adj.values())//2}")
    _report(router, prep, [(0,4),(1,5),(0,3),(2,5)])


def demo_comb():
    _header("Non-convex polygon — comb  (n=10, ε=0.5)")
    verts = [
        (0,0),(8,0),(8,4),(6,4),(6,2),
        (4,2),(4,4),(2,4),(2,2),(0,2),
    ]
    prep, router = build_routing_scheme(verts, epsilon=0.5)
    print(f"  Visibility edges : {sum(len(v) for v in prep.adj.values())//2}")
    _report(router, prep, [(0,6),(1,9),(3,7),(0,8),(2,9)])


def demo_epsilon_effect():
    _header("Effect of ε on table size vs stretch  (L-shape, n=6)")
    verts = [(0,0),(6,0),(6,3),(3,3),(3,6),(0,6)]
    for eps in [2.0, 1.0, 0.5, 0.25]:
        prep, router = build_routing_scheme(verts, epsilon=eps)
        total_rho1 = sum(len(e) for e in prep.tables.rho1)
        total_rho2 = sum(len(e) for e in prep.tables.rho2)
        bound = (2 + eps) * math.log2(prep.n)
        print(f"  ε={eps:.2f}  ρ¹ entries={total_rho1:3d}  "
              f"ρ² entries={total_rho2:3d}  stretch_bound={bound:.2f}")


if __name__ == "__main__":
    demo_square()
    demo_l_shape()
    demo_comb()
    demo_epsilon_effect()
    print()
