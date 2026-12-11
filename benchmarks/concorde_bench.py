#!/usr/bin/env python3
"""
Phase 2 Benchmark 1: Concorde Exact TSP (2D) Candidate-Set Harness.

Compares 2-Pass lensGraft (240 deg -> 215 deg) against Quadrant 2-NN and
Quadrant 3-NN on bundled TSPLIB instances, exports Concorde `.edg` candidate
files, and automatically invokes `concorde` if available on PATH.
"""

from __future__ import annotations

import math
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import List, Sequence, Set, Tuple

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

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_DIR = ROOT / "benchmarks" / "concorde_edges"


def quadrant_knn(points: Sequence[Point], k: int = 2) -> Set[Edge]:
    """Symmetric Quadrant k-NN graph (Concorde's classic geometric candidate baseline)."""
    n = len(points)
    edges: Set[Edge] = set()
    for i in range(n):
        px, py = points[i]
        quads: List[List[Tuple[float, int]]] = [[], [], [], []]
        for j in range(n):
            if i == j:
                continue
            dx = points[j][0] - px
            dy = points[j][1] - py
            q = (0 if dx >= 0 else 1) + (0 if dy >= 0 else 2)
            quads[q].append((dx * dx + dy * dy, j))
        for qlist in quads:
            qlist.sort()
            for _, j in qlist[:k]:
                edges.add(norm_edge(i, j))
    return edges


def write_concorde_edge_file(path: Path, points: Sequence[Point], edges: Sequence[Edge]) -> None:
    """Write Concorde-compatible `.edg` file (0-indexed u v int_euc_len)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [f"{len(points)} {len(edges)}"]
    for u, v in sorted(edges):
        w = int(round(dist(points[u], points[v])))
        lines.append(f"{u} {v} {w}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_benchmark() -> None:
    concorde_bin = shutil.which("concorde")
    print("=== Phase 2.1: Concorde Exact TSP (2D) Candidate-Set Benchmark ===")
    print(f"Concorde binary: {concorde_bin or 'NOT INSTALLED (running recall/sparsity + exporting .edg files)'}\n")

    print(
        f"{'Instance':<10} {'n':>4} | "
        f"{'Q2NN deg':>8} {'miss':>4} | "
        f"{'Q3NN deg':>8} {'miss':>4} | "
        f"{'LG-2P deg':>9} {'miss':>4}"
    )
    print("-" * 68)

    tot_opt = 0
    m_q2_tot = m_q3_tot = m_lg_tot = 0
    d_q2_sum = d_q3_sum = d_lg_sum = 0.0
    count = 0

    for tsp_path in sorted(DATA_DIR.glob("*.tsp")):
        tour_path = tsp_path.with_suffix(".opt.tour")
        if not tour_path.exists():
            continue
        name, pts = load_tsplib_file(tsp_path)
        n = len(pts)
        if n > 500:
            continue
        opt_set = set(tour_edges(load_opt_tour_file(tour_path)))

        q2 = quadrant_knn(pts, k=2)
        q3 = quadrant_knn(pts, k=3)
        del_edges, _ = delaunay_triangulation(pts)
        p1 = lensgraft_2d_pass_fast(pts, del_edges, theta_deg=240.0)
        lg2 = lensgraft_2d_pass_fast(pts, list(p1), theta_deg=215.0)

        m_q2 = len(opt_set - q2)
        m_q3 = len(opt_set - q3)
        m_lg = len(opt_set - lg2)
        d_q2 = 2.0 * len(q2) / n
        d_q3 = 2.0 * len(q3) / n
        d_lg = 2.0 * len(lg2) / n

        print(
            f"{name:<10} {n:>4} | "
            f"{d_q2:>8.2f} {m_q2:>4} | "
            f"{d_q3:>8.2f} {m_q3:>4} | "
            f"{d_lg:>9.2f} {m_lg:>4}"
        )

        # Export .edg for a representative instance (e.g. pcb442)
        if name in ("eil101", "pcb442"):
            edg_lg = OUT_DIR / f"{name}_lensgraft2p.edg"
            edg_q2 = OUT_DIR / f"{name}_q2nn.edg"
            write_concorde_edge_file(edg_lg, pts, list(lg2))
            write_concorde_edge_file(edg_q2, pts, list(q2))
            if concorde_bin:
                t0 = time.perf_counter()
                subprocess.run([concorde_bin, "-e", str(edg_lg), str(tsp_path)], check=False)
                dt = time.perf_counter() - t0
                print(f"  -> Concorde ({name}, LG-2P): {dt:.3f}s")

        tot_opt += len(opt_set)
        m_q2_tot += m_q2
        m_q3_tot += m_q3
        m_lg_tot += m_lg
        d_q2_sum += d_q2
        d_q3_sum += d_q3
        d_lg_sum += d_lg
        count += 1

    print("-" * 68)
    print(
        f"{'AVG/TOT':<10} {count:>4} | "
        f"{d_q2_sum/count:>8.2f} {m_q2_tot:>4} | "
        f"{d_q3_sum/count:>8.2f} {m_q3_tot:>4} | "
        f"{d_lg_sum/count:>9.2f} {m_lg_tot:>4}"
    )
    print(
        f"\nRecall ({tot_opt} opt edges): "
        f"Q2NN={100*(1-m_q2_tot/tot_opt):.3f}%, "
        f"Q3NN={100*(1-m_q3_tot/tot_opt):.3f}%, "
        f"2-Pass lensGraft={100*(1-m_lg_tot/tot_opt):.3f}%"
    )
    print(f"Exported Concorde .edg files to: {OUT_DIR}")


if __name__ == "__main__":
    run_benchmark()
