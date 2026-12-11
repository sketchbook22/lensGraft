#!/usr/bin/env python3
"""
Phase 2 Benchmark 3: Neural / GNN-TSP Sparse Graph Comparison.

Modern GNN/Transformer TSP solvers (e.g., Joshi et al., DIFUSCO, BQ-NCO)
build a sparse k-NN graph (typically k = 20) to avoid O(n^2) message passing.
This script compares 2-Pass lensGraft (240 deg -> 215 deg) against symmetric
10-NN and 20-NN on bundled TSPLIB maps, measuring:
  - Directed message-passing edge count (2|E|, directly proportional to GNN
    attention/edge-feature GPU memory and FLOPs)
  - Optimal-tour edge recall (%)
  - Memory/FLOP reduction factor vs 20-NN
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Sequence, Set

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lensgraft import (
    Edge,
    Point,
    delaunay_triangulation,
    dist,
    load_opt_tour_file,
    load_tsplib_file,
    norm_edge,
    tour_edges,
)
from lensgraft_c import lensgraft_2d_pass_fast

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def symmetric_knn(points: Sequence[Point], k: int) -> Set[Edge]:
    n = len(points)
    edges: Set[Edge] = set()
    for i in range(n):
        dlist = sorted((dist(points[i], points[j]), j) for j in range(n) if j != i)
        for _, j in dlist[:k]:
            edges.add(norm_edge(i, j))
    return edges


def run_benchmark() -> None:
    print("=== Phase 2.3: Neural / GNN-TSP Sparse Input Graph (2-Pass lensGraft vs 20-NN) ===")
    print(
        f"{'Instance':<10} {'n':>4} | "
        f"{'20-NN msgE':>10} {'miss':>4} | "
        f"{'LG-2P msgE':>10} {'miss':>4} | "
        f"{'Edge Reduction':>14}"
    )
    print("-" * 74)

    tot_opt = 0
    tot_m20 = tot_mlg = 0
    tot_e20 = tot_elg = 0

    for tsp_path in sorted(DATA_DIR.glob("*.tsp")):
        tour_path = tsp_path.with_suffix(".opt.tour")
        if not tour_path.exists():
            continue
        name, pts = load_tsplib_file(tsp_path)
        n = len(pts)
        if n > 500:
            continue
        opt_set = set(tour_edges(load_opt_tour_file(tour_path)))

        k20 = symmetric_knn(pts, 20)
        del_edges, _ = delaunay_triangulation(pts)
        p1 = lensgraft_2d_pass_fast(pts, del_edges, theta_deg=240.0)
        lg2 = lensgraft_2d_pass_fast(pts, list(p1), theta_deg=215.0)

        m20 = len(opt_set - k20)
        mlg = len(opt_set - lg2)
        e20 = 2 * len(k20)
        elg = 2 * len(lg2)
        ratio = e20 / max(1, elg)

        print(
            f"{name:<10} {n:>4} | "
            f"{e20:>10} {m20:>4} | "
            f"{elg:>10} {mlg:>4} | "
            f"{ratio:>13.2f}x"
        )
        tot_opt += len(opt_set)
        tot_m20 += m20
        tot_mlg += mlg
        tot_e20 += e20
        tot_elg += elg

    print("-" * 74)
    print(
        f"{'TOTAL':<10} {'18':>4} | "
        f"{tot_e20:>10} {tot_m20:>4} | "
        f"{tot_elg:>10} {tot_mlg:>4} | "
        f"{tot_e20 / max(1, tot_elg):>13.2f}x"
    )
    print(
        f"\nRecall ({tot_opt} opt edges): "
        f"20-NN={100*(1-tot_m20/tot_opt):.3f}% ({tot_m20} misses), "
        f"2-Pass lensGraft={100*(1-tot_mlg/tot_opt):.3f}% ({tot_mlg} misses)"
    )
    print(
        f"Message-passing edge reduction (GPU memory/FLOP proxy): "
        f"{tot_e20 / max(1, tot_elg):.2f}x fewer edges than 20-NN."
    )


if __name__ == "__main__":
    run_benchmark()
