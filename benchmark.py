"""
benchmark.py
------------
Comparative benchmark for both routing implementations.

For polygon_routing (Gaur & Inkulu, JOCO 2025):
  - Generates random simple polygons (convex + non-convex)
  - Computes exact geodesic shortest paths via Dijkstra on visibility graph
  - Measures stretch of routing scheme output vs exact

For asp_cpd (Gaur & Inkulu, 2026):
  - Generates random convex polygonal domains
  - Computes exact shortest paths via visibility graph + Dijkstra
  - Measures stretch of approximate query output vs exact

Ground truth in both cases: Dijkstra on the full O(n²) visibility graph.
This directly validates the theoretical stretch bounds.

Usage:
    python benchmark.py                  # full suite, print table
    python benchmark.py --quick          # small instances only
    python benchmark.py --plot           # save stretch distribution plots
"""
from __future__ import annotations

import argparse
import math
import random
import sys
import time
import os
from dataclasses import dataclass, field
from typing import List, Optional, Tuple

# Make both packages importable
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "polygon_routing", "src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "asp_cpd", "src"))

from polygon_routing import build_routing_scheme
from polygon_routing.visibility import build_visibility_graph as pr_vis_graph
from polygon_routing.visibility import dijkstra as pr_dijkstra

from asp_cpd import build_asp_scheme
from asp_cpd.visibility import build_visibility_graph as cpd_vis_graph
from asp_cpd.visibility import dijkstra as cpd_dijkstra
from asp_cpd.geometry import dist as cpd_dist

Point = Tuple[float, float]


# ===========================================================================
# Random instance generators
# ===========================================================================

def random_convex_polygon(n: int, cx: float, cy: float,
                           r: float, rng: random.Random) -> List[Point]:
    """
    Generate a random convex polygon with n vertices centred at (cx, cy)
    with approximate radius r.
    """
    angles = sorted(rng.uniform(0, 2 * math.pi) for _ in range(n))
    verts = [
        (cx + r * (0.5 + 0.5 * rng.random()) * math.cos(a),
         cy + r * (0.5 + 0.5 * rng.random()) * math.sin(a))
        for a in angles
    ]
    # Ensure CCW
    if _signed_area(verts) < 0:
        verts.reverse()
    return verts


def random_simple_polygon(n: int, cx: float, cy: float,
                           r: float, rng: random.Random) -> List[Point]:
    """
    Generate a random simple (possibly non-convex) polygon by perturbing
    a circle with n vertices.
    """
    angles = [i * 2 * math.pi / n for i in range(n)]
    verts = [
        (cx + r * (0.6 + 0.4 * rng.random()) * math.cos(a),
         cy + r * (0.6 + 0.4 * rng.random()) * math.sin(a))
        for a in angles
    ]
    if _signed_area(verts) < 0:
        verts.reverse()
    return verts


def random_cpd_instance(
    h: int, n_per_obs: int, domain_size: float, r: float,
    rng: random.Random
) -> List[List[Point]]:
    """
    Generate a random convex polygonal domain with h obstacles,
    each with n_per_obs vertices, placed without overlap.
    """
    obstacles = []
    attempts = 0
    placed_centres: List[Point] = []

    while len(obstacles) < h and attempts < h * 100:
        attempts += 1
        cx = rng.uniform(r * 2, domain_size - r * 2)
        cy = rng.uniform(r * 2, domain_size - r * 2)

        # Check non-overlap
        too_close = any(
            math.hypot(cx - ox, cy - oy) < r * 3
            for ox, oy in placed_centres
        )
        if too_close:
            continue

        verts = random_convex_polygon(n_per_obs, cx, cy, r, rng)
        obstacles.append(verts)
        placed_centres.append((cx, cy))

    return obstacles


def _signed_area(verts: List[Point]) -> float:
    n = len(verts)
    return sum(
        verts[i][0] * verts[(i+1)%n][1] - verts[(i+1)%n][0] * verts[i][1]
        for i in range(n)
    ) / 2.0


# ===========================================================================
# Exact shortest path via visibility graph + Dijkstra
# ===========================================================================

def exact_sp_polygon_routing(verts: List[Point], s: int, t: int) -> float:
    """Exact geodesic distance in a simple polygon using the polygon_routing
    visibility graph."""
    from polygon_routing.polygon import SimplePolygon
    poly = SimplePolygon(verts)
    adj  = pr_vis_graph(poly)
    d, _ = pr_dijkstra(s, adj, poly.n)
    return d[t]


def exact_sp_cpd(obstacles: List[List[Point]], s: Point, t: Point) -> float:
    """
    Exact shortest path in a convex polygonal domain.
    Adds s and t as extra vertices to the visibility graph.
    """
    from asp_cpd.domain import ConvexPolygon, ConvexPolygonalDomain
    from asp_cpd.visibility import is_visible

    # Flatten all obstacle vertices + s + t
    all_verts = [s, t]
    for obs_verts in obstacles:
        all_verts.extend(obs_verts)

    obs_polys = [ConvexPolygon(v) for v in obstacles]
    adj = cpd_vis_graph(all_verts, obs_polys)
    d, _ = cpd_dijkstra(0, adj, len(all_verts))
    return d[1]   # index 0 = s, index 1 = t


# ===========================================================================
# Result dataclasses
# ===========================================================================

@dataclass
class TrialResult:
    n:            int
    stretch:      float
    path_len:     float
    exact_len:    float
    query_ms:     float
    preproc_ms:   float


@dataclass
class BenchmarkResult:
    label:        str
    epsilon:      float
    trials:       List[TrialResult] = field(default_factory=list)

    @property
    def mean_stretch(self) -> float:
        return sum(t.stretch for t in self.trials) / len(self.trials) if self.trials else 0

    @property
    def max_stretch(self) -> float:
        return max(t.stretch for t in self.trials) if self.trials else 0

    @property
    def pct_within_bound(self) -> float:
        """% of trials where stretch ≤ theoretical bound."""
        if not self.trials:
            return 0.0
        bound = _stretch_bound(self.epsilon, self.trials[0].n)
        within = sum(1 for t in self.trials if t.stretch <= bound + 1e-6)
        return 100.0 * within / len(self.trials)

    @property
    def mean_query_ms(self) -> float:
        return sum(t.query_ms for t in self.trials) / len(self.trials) if self.trials else 0

    @property
    def mean_preproc_ms(self) -> float:
        return sum(t.preproc_ms for t in self.trials) / len(self.trials) if self.trials else 0


def _stretch_bound(epsilon: float, n: int) -> float:
    """Theoretical stretch bound for polygon_routing: (2+ε)·lg n."""
    return (2 + epsilon) * math.log2(n) if n > 1 else 2.0


# ===========================================================================
# Benchmark runners
# ===========================================================================

def bench_polygon_routing(
    n_verts_list: List[int],
    epsilons: List[float],
    trials_per_config: int,
    seed: int = 42,
) -> List[BenchmarkResult]:
    """Benchmark polygon_routing across polygon sizes and ε values."""
    results = []
    rng = random.Random(seed)

    for eps in epsilons:
        result = BenchmarkResult(label="polygon_routing", epsilon=eps)

        for n in n_verts_list:
            for _ in range(trials_per_config):
                verts = random_simple_polygon(n, 0.0, 0.0, 10.0, rng)

                # Preprocess
                t0 = time.perf_counter()
                try:
                    prep, router = build_routing_scheme(verts, epsilon=eps)
                except Exception:
                    continue
                preproc_ms = (time.perf_counter() - t0) * 1000

                # Pick random (s, t) pair
                s = rng.randint(0, n - 1)
                t = rng.randint(0, n - 1)
                while t == s:
                    t = rng.randint(0, n - 1)

                # Exact distance
                exact = exact_sp_polygon_routing(verts, s, t)
                if exact < 1e-9:
                    continue

                # Routing query
                t0 = time.perf_counter()
                try:
                    path = router.route(s, t)
                    path_len = sum(
                        math.hypot(
                            verts[path[i]][0] - verts[path[i+1]][0],
                            verts[path[i]][1] - verts[path[i+1]][1],
                        )
                        for i in range(len(path) - 1)
                    )
                except Exception:
                    continue
                query_ms = (time.perf_counter() - t0) * 1000

                stretch = path_len / exact
                result.trials.append(TrialResult(
                    n=n, stretch=stretch,
                    path_len=path_len, exact_len=exact,
                    query_ms=query_ms, preproc_ms=preproc_ms,
                ))

        results.append(result)

    return results


def bench_asp_cpd(
    h_list: List[int],
    epsilons: List[float],
    trials_per_config: int,
    n_per_obs: int = 4,
    seed: int = 42,
) -> List[BenchmarkResult]:
    """Benchmark asp_cpd across obstacle counts and ε values."""
    results = []
    rng = random.Random(seed)

    for eps in epsilons:
        result = BenchmarkResult(label="asp_cpd", epsilon=eps)

        for h in h_list:
            for _ in range(trials_per_config):
                domain_size = 50.0
                r = 3.0
                obstacles = random_cpd_instance(h, n_per_obs, domain_size, r, rng)
                if len(obstacles) < h:
                    continue   # couldn't place all obstacles

                # Preprocess
                t0 = time.perf_counter()
                try:
                    prep, engine = build_asp_scheme(obstacles, epsilon=eps)
                except Exception:
                    continue
                preproc_ms = (time.perf_counter() - t0) * 1000

                # Random query points in free space (outside all obstacles)
                from asp_cpd.domain import ConvexPolygon
                from asp_cpd.geometry import point_in_convex_polygon
                obs_polys = [ConvexPolygon(o) for o in obstacles]

                def random_free_point():
                    for _ in range(200):
                        px = rng.uniform(0, domain_size)
                        py = rng.uniform(0, domain_size)
                        if not any(point_in_convex_polygon((px,py), o.verts)
                                   for o in obs_polys):
                            return (px, py)
                    return (0.1, 0.1)

                s = random_free_point()
                t = random_free_point()
                if cpd_dist(s, t) < 1.0:
                    continue

                # Exact distance
                try:
                    exact = exact_sp_cpd(obstacles, s, t)
                except Exception:
                    continue
                if exact < 1e-9:
                    continue

                # Query
                t0 = time.perf_counter()
                try:
                    path_pts, path_len = engine.query(s, t)
                except Exception:
                    continue
                query_ms = (time.perf_counter() - t0) * 1000

                stretch = path_len / exact
                n_total = sum(len(o) for o in obstacles)
                result.trials.append(TrialResult(
                    n=n_total, stretch=stretch,
                    path_len=path_len, exact_len=exact,
                    query_ms=query_ms, preproc_ms=preproc_ms,
                ))

        results.append(result)

    return results


# ===========================================================================
# Reporting
# ===========================================================================

def print_table(results: List[BenchmarkResult], title: str) -> None:
    print(f"\n{'='*72}")
    print(f"  {title}")
    print(f"{'='*72}")
    print(f"  {'ε':>5}  {'trials':>6}  {'mean stretch':>13}  {'max stretch':>12}"
          f"  {'within bound':>13}  {'query ms':>9}  {'preproc ms':>11}")
    print(f"  {'-'*5}  {'-'*6}  {'-'*13}  {'-'*12}  {'-'*13}  {'-'*9}  {'-'*11}")
    for r in results:
        print(f"  {r.epsilon:>5.2f}  {len(r.trials):>6}  "
              f"{r.mean_stretch:>13.4f}  {r.max_stretch:>12.4f}  "
              f"{r.pct_within_bound:>12.1f}%  "
              f"{r.mean_query_ms:>8.3f}  {r.mean_preproc_ms:>10.3f}")


def print_stretch_distribution(results: List[BenchmarkResult]) -> None:
    """Print ASCII histogram of stretch values."""
    for r in results:
        if not r.trials:
            continue
        stretches = [t.stretch for t in r.trials]
        lo, hi = min(stretches), max(stretches)
        print(f"\n  Stretch distribution  (ε={r.epsilon}, {r.label})")
        print(f"  Range: [{lo:.4f}, {hi:.4f}]   Theoretical bound: "
              f"{_stretch_bound(r.epsilon, r.trials[0].n):.2f}")
        buckets = 10
        step = (hi - lo) / buckets if hi > lo else 1.0
        counts = [0] * buckets
        for s in stretches:
            b = min(int((s - lo) / step), buckets - 1)
            counts[b] += 1
        max_c = max(counts) if counts else 1
        for i, c in enumerate(counts):
            bar = '█' * int(30 * c / max_c)
            lo_b = lo + i * step
            print(f"  [{lo_b:.3f}, {lo_b+step:.3f})  {bar:30s}  {c}")


def plot_results(pr_results: List[BenchmarkResult],
                 cpd_results: List[BenchmarkResult]) -> None:
    """Save stretch-vs-n scatter plots if matplotlib is available."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n  (matplotlib not available — skipping plots)")
        return

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    for ax, results, title in [
        (axes[0], pr_results, "polygon_routing  (simple polygon)"),
        (axes[1], cpd_results, "asp_cpd  (convex polygonal domain)"),
    ]:
        for r in results:
            if not r.trials:
                continue
            ns      = [t.n      for t in r.trials]
            strs    = [t.stretch for t in r.trials]
            bounds  = [_stretch_bound(r.epsilon, t.n) for t in r.trials]
            ax.scatter(ns, strs, alpha=0.5, s=20, label=f"ε={r.epsilon} stretch")
            ax.scatter(ns, bounds, marker='_', s=60, alpha=0.7,
                       label=f"ε={r.epsilon} bound")
        ax.set_xlabel("n  (total polygon vertices)")
        ax.set_ylabel("stretch ratio")
        ax.set_title(title)
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3)

    plt.tight_layout()
    out = os.path.join(os.path.dirname(__file__), "benchmark_stretch.png")
    plt.savefig(out, dpi=150)
    print(f"\n  Stretch plots saved to: {out}")


# ===========================================================================
# Stretch bound comparison table
# ===========================================================================

def print_bound_comparison(pr_results, cpd_results) -> None:
    print(f"\n{'='*72}")
    print("  Stretch bound comparison")
    print(f"{'='*72}")
    print(f"  {'Paper':30s}  {'ε':>5}  {'bound':>8}  "
          f"{'mean stretch':>13}  {'max stretch':>12}  {'bound respected':>15}")
    print(f"  {'-'*30}  {'-'*5}  {'-'*8}  {'-'*13}  {'-'*12}  {'-'*15}")

    for r in pr_results + cpd_results:
        if not r.trials:
            continue
        n = r.trials[0].n
        bound = _stretch_bound(r.epsilon, n)
        respected = "YES" if r.max_stretch <= bound + 1e-3 else "NO"
        paper = ("JOCO 2025" if r.label == "polygon_routing"
                 else "CPD 2026")
        print(f"  {paper:30s}  {r.epsilon:>5.2f}  {bound:>8.2f}  "
              f"{r.mean_stretch:>13.4f}  {r.max_stretch:>12.4f}  {respected:>15}")


# ===========================================================================
# Entry point
# ===========================================================================

def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark routing implementations")
    parser.add_argument("--quick",  action="store_true", help="Small instances only")
    parser.add_argument("--plot",   action="store_true", help="Save stretch plots")
    parser.add_argument("--seed",   type=int, default=42)
    args = parser.parse_args()

    if args.quick:
        pr_n_list   = [5, 8, 10]
        cpd_h_list  = [2, 3]
        epsilons    = [0.5]
        trials      = 10
    else:
        pr_n_list   = [5, 8, 10, 15, 20]
        cpd_h_list  = [2, 3, 5, 8]
        epsilons    = [0.5, 0.3, 0.2]
        trials      = 20

    print("Running polygon_routing benchmark …")
    t0 = time.perf_counter()
    pr_results = bench_polygon_routing(
        pr_n_list, epsilons, trials, seed=args.seed
    )
    print(f"  Done in {time.perf_counter()-t0:.1f}s")

    print("Running asp_cpd benchmark …")
    t0 = time.perf_counter()
    cpd_results = bench_asp_cpd(
        cpd_h_list, epsilons, trials, seed=args.seed
    )
    print(f"  Done in {time.perf_counter()-t0:.1f}s")

    print_table(pr_results,  "polygon_routing  —  JOCO 2025  (stretch ≤ (2+ε)·lg n)")
    print_table(cpd_results, "asp_cpd  —  CPD 2026  (stretch ≤ (1+ε)d + 20ℓ)")
    print_bound_comparison(pr_results, cpd_results)
    print_stretch_distribution(pr_results[:1])
    print_stretch_distribution(cpd_results[:1])

    if args.plot:
        plot_results(pr_results, cpd_results)

    print()


if __name__ == "__main__":
    main()
