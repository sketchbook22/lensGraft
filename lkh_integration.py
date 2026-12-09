#!/usr/bin/env python3
"""
LKH Integration for Delkin & Delkin + Q2NN:
  1. Exports candidate sets in LKH's official CANDIDATE_FILE format.
  2. Runs LKH across our 18 official TSPLIB maps comparing:
       - LKH built-in ALPHA (alpha-nearness, default)
       - LKH built-in DELAUNAY
       - Delkin (<= 240°) via CANDIDATE_FILE
       - Delkin + Q2NN via CANDIDATE_FILE
  3. Measures BOTH optimality gap (%) and total wallclock time (candidate build + LKH solve).
"""

from __future__ import annotations

import argparse
import math
import re
import subprocess
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

from benchmark_literature import build_quadrant_nn
from lensgraft import (
    Edge,
    Point,
    angle_at,
    delaunay_triangulation,
    dist,
    load_opt_tour_file,
    load_tsplib_file,
    norm_edge,
    segments_properly_intersect,
    tri_edges,
)

DATA_DIR = Path(__file__).parent / "data"


def tsplib_tour_cost(pts: Sequence[Point], tour: Sequence[int], edge_weight_type: str = "EUC_2D") -> int:
    """Exact TSPLIB integer tour cost (EUC_2D uses nint, ATT uses pseudo-Euclidean ceil)."""
    n = len(tour)
    total = 0
    for i in range(n):
        a, b = pts[tour[i]], pts[tour[(i + 1) % n]]
        dx, dy = a[0] - b[0], a[1] - b[1]
        if edge_weight_type == "ATT":
            rij = math.sqrt((dx * dx + dy * dy) / 10.0)
            tij = int(round(rij))
            total += tij + 1 if tij < rij else tij
        else:
            total += int(math.hypot(dx, dy) + 0.5)
    return total


def build_lensgraft_edges(
    pts: Sequence[Point],
    angle_cutoff: float = 240.0,
    prune_angle: Optional[float] = None,
    with_q2nn: bool = False,
) -> Tuple[Set[Edge], Dict[Edge, int]]:
    """
    Build Delkin (<= angle_cutoff) or Delkin + Q2NN (with optional >= prune_angle lens pruning)
    and return (edges, priority_alpha_map). Lower alpha = tried earlier by LKH.
    """
    de, raw = delaunay_triangulation(pts)
    del_set = set(de)
    tris = [(i, j, k) for i, j, k, *_ in raw]
    et: Dict[Edge, List[int]] = defaultdict(list)
    adj: Dict[int, Set[int]] = defaultdict(set)
    for ti, t in enumerate(tris):
        for e in tri_edges(t):
            et[e].append(ti)
    for u, v in del_set:
        adj[u].add(v)
        adj[v].add(u)

    edges: Set[Edge] = set()
    alpha_map: Dict[Edge, int] = {}

    for (a, b), ts in et.items():
        opps = [(set(tris[ti]) - {a, b}).pop() for ti in ts]
        if prune_angle is None or all(angle_at(pts[a], pts[c], pts[b]) < prune_angle for c in opps):
            edges.add((a, b))
            alpha_map[(a, b)] = int(round(dist(pts[a], pts[b])))
        if len(opps) == 2:
            u, v = opps
            if segments_properly_intersect(pts[a], pts[b], pts[u], pts[v]):
                ang_a = angle_at(pts[u], pts[a], pts[v])
                ang_b = angle_at(pts[u], pts[b], pts[v])
                if ang_a + ang_b <= angle_cutoff and (prune_angle is None or (ang_a < prune_angle and ang_b < prune_angle)):
                    e = norm_edge(u, v)
                    edges.add(e)
                    if e not in alpha_map:
                        alpha_map[e] = int(round(dist(pts[u], pts[v]) * 1.15))

    if with_q2nn:
        q2 = build_quadrant_nn(list(pts), 2)
        for e in q2:
            if prune_angle is not None:
                local_c = (adj[e[0]] | adj[e[1]]) - {e[0], e[1]}
                if any(angle_at(pts[e[0]], pts[c], pts[e[1]]) >= prune_angle for c in local_c):
                    continue
            edges.add(e)
            if e not in alpha_map:
                alpha_map[e] = int(round(dist(pts[e[0]], pts[e[1]]) * 1.25))

    return edges, alpha_map


def export_lkh_candidate_file(
    n: int,
    edges: Iterable[Edge],
    alpha_map: Dict[Edge, int],
    out_path: Path,
) -> None:
    """
    Export an undirected edge set in LKH's official CANDIDATE_FILE format:
      <N>
      <i> 0 <deg_i> <nbr1> <alpha1> <nbr2> <alpha2> ...
      ...
      -1
      EOF
    """
    adj: List[List[Tuple[int, int]]] = [[] for _ in range(n)]
    for u, v in edges:
        a = alpha_map.get((u, v), alpha_map.get((v, u), 0))
        adj[u].append((a, v))
        adj[v].append((a, u))

    lines: List[str] = [str(n)]
    for i in range(n):
        adj[i].sort()
        parts = [str(i + 1), "0", str(len(adj[i]))]
        for a, j in adj[i]:
            parts.append(str(j + 1))
            parts.append(str(max(0, int(a))))
        lines.append(" ".join(parts))
    lines.append("-1")
    lines.append("EOF")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def run_lkh(
    lkh_bin: Path,
    tsp_path: Path,
    work_dir: Path,
    mode: str,
    runs: int = 3,
    max_trials: int = 50,
    cand_file: Optional[Path] = None,
) -> Tuple[Optional[int], float]:
    """Run LKH binary and return (best_cost, lkh_wallclock_seconds)."""
    par_path = work_dir / f"{tsp_path.stem}_{mode}.par"
    par_lines = [
        f"PROBLEM_FILE = {tsp_path.resolve()}",
        f"RUNS = {runs}",
        f"MAX_TRIALS = {max_trials}",
        "SEED = 1",
        "TRACE_LEVEL = 0",
    ]
    if cand_file is not None:
        par_lines.append(f"CANDIDATE_FILE = {cand_file.resolve()}")
        par_lines.append("MAX_CANDIDATES = 100")
    elif mode == "alpha":
        par_lines.append("CANDIDATE_SET_TYPE = ALPHA")
        par_lines.append("MAX_CANDIDATES = 5")
    elif mode == "lkh_delaunay":
        par_lines.append("CANDIDATE_SET_TYPE = DELAUNAY")
    par_path.write_text("\n".join(par_lines) + "\n", encoding="utf-8")

    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(lkh_bin), str(par_path)],
        capture_output=True,
        text=True,
        timeout=120,
    )
    elapsed = time.perf_counter() - t0
    m = re.search(r"Cost\.min\s*=\s*(\d+)", proc.stdout)
    best_cost = int(m.group(1)) if m else None
    return best_cost, elapsed


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark Delkin & Delkin+Q2NN inside LKH")
    parser.add_argument("--lkh", required=True, help="Path to compiled LKH binary")
    parser.add_argument("--runs", type=int, default=3, help="LKH runs per instance (default: 3)")
    parser.add_argument("--max-trials", type=int, default=50, help="LKH MAX_TRIALS per run (default: 50)")
    parser.add_argument("--export-dir", default="/tmp/lensgraft_lkh", help="Directory for .cand and .par files")
    args = parser.parse_args()

    lkh_bin = Path(args.lkh).resolve()
    work_dir = Path(args.export_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    maps = []
    for opt_p in sorted(DATA_DIR.glob("*.opt.tour")):
        stem = opt_p.name[:-len(".opt.tour")]
        tsp_p = DATA_DIR / f"{stem}.tsp"
        if not tsp_p.exists() or stem == "gr96":
            continue
        txt = tsp_p.read_text(errors="ignore")
        ewt = "ATT" if "ATT" in txt else ("EUC_2D" if "EUC_2D" in txt else "")
        if not ewt:
            continue
        _, pts = load_tsplib_file(tsp_p)
        opt = load_opt_tour_file(opt_p)
        if len(pts) == len(opt) and len(pts) > 0:
            opt_cost = tsplib_tour_cost(pts, opt, ewt)
            maps.append((len(pts), stem, tsp_p, pts, opt_cost))
    maps.sort()

    modes = ["delkin_240", "delkin_240_160", "delkin_q2nn", "delkin_q2nn_160"]
    tot_time = {m: 0.0 for m in modes}
    tot_gen_time = {m: 0.0 for m in modes}
    gaps = {m: [] for m in modes}
    exact_hits = {m: 0 for m in modes}

    print(f"=== LKH Pruned vs Unpruned Benchmark ({len(maps)} Official TSPLIB Maps, {args.runs} runs/map) ===\n")
    print(f"{'Map':10s} {'n':>4s} {'Opt':>7s} | {'Delkin(240)':>16s} | {'Delkin(240,160)':>16s} | {'Delkin+Q2':>16s} | {'Delkin+Q2(160)':>16s}")

    for n, stem, tsp_p, pts, opt_cost in maps:
        row_strs = {}
        for mode in modes:
            tg0 = time.perf_counter()
            prune = 160.0 if mode.endswith("_160") else None
            with_q2 = "q2nn" in mode
            edges, amap = build_lensgraft_edges(pts, angle_cutoff=240.0, prune_angle=prune, with_q2nn=with_q2)
            cand_path = work_dir / f"{stem}_{mode}.cand"
            export_lkh_candidate_file(n, edges, amap, cand_path)
            gen_s = time.perf_counter() - tg0

            cost, lkh_s = run_lkh(lkh_bin, tsp_p, work_dir, mode, runs=args.runs, max_trials=args.max_trials, cand_file=cand_path)
            tot_s = gen_s + lkh_s
            tot_time[mode] += tot_s
            tot_gen_time[mode] += gen_s
            if cost is not None:
                gap = 100.0 * (cost - opt_cost) / opt_cost
                gaps[mode].append(gap)
                if cost <= opt_cost:
                    exact_hits[mode] += 1
                row_strs[mode] = f"{gap:5.2f}% ({tot_s*1000:5.0f}ms)"
            else:
                row_strs[mode] = f" FAIL ({tot_s*1000:5.0f}ms)"
        print(f"{stem:10s} {n:4d} {opt_cost:7d} | {row_strs['delkin_240']:>16s} | {row_strs['delkin_240_160']:>16s} | {row_strs['delkin_q2nn']:>16s} | {row_strs['delkin_q2nn_160']:>16s}", flush=True)

    print("\n=== Summary Across All 18 TSPLIB Maps ===")
    print(f"{'Method':24s} {'Exact Opt':>10s} {'Avg Gap':>9s} {'Max Gap':>9s} {'Total Wallclock':>16s} {'(Py Gen Time)':>14s}")
    for m, lbl in [
        ("delkin_240", "*Delkin (240)"),
        ("delkin_240_160", "*Delkin (240, prune>=160)"),
        ("delkin_q2nn", "*Delkin + Q2NN"),
        ("delkin_q2nn_160", "*Delkin + Q2NN (prune>=160)"),
    ]:
        avg_g = sum(gaps[m]) / max(1, len(gaps[m]))
        max_g = max(gaps[m]) if gaps[m] else float("nan")
        print(f"{lbl:24s} {exact_hits[m]:6d}/{len(maps):<3d} {avg_g:8.4f}% {max_g:8.4f}% {tot_time[m]:14.2f}s {tot_gen_time[m]:12.2f}s")


if __name__ == "__main__":
    main()
