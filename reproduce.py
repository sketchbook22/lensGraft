#!/usr/bin/env python3
"""
Minimal reproducible benchmark runner for lensGraft (2D TSPLIB, 3D Bipyramid, MWT Greedy).

Usage:
    python3 reproduce.py
"""

from __future__ import annotations

import random
import time
from pathlib import Path

from lensgraft import (
    delaunay_tetrahedralization_3d,
    delaunay_triangulation,
    dist,
    lensgraft_2d,
    lensgraft_2d_pass,
    lensgraft_3d_bipyramid,
    lensgraft_mwt_greedy,
    load_opt_tour_file,
    load_tsplib_file,
    tour_edges,
)
from lensgraft_c import c_core_available, lensgraft_2d_pass_fast

DATA_DIR = Path(__file__).resolve().parent / "data"


def run_2d_tsplib_summary() -> None:
    print("=== 1. 2D TSPLIB Candidate Recall (Bundled Maps in data/) ===")
    tsp_files = sorted(DATA_DIR.glob("*.tsp"))
    tot_edges = 0
    tot_del_miss = 0
    tot_p1_miss = 0
    tot_p2_miss = 0
    deg_del_sum = 0.0
    deg_p1_sum = 0.0
    deg_p2_sum = 0.0
    count = 0

    print(f"{'Instance':<12} {'n':>5} {'DT deg':>7} {'DT miss':>8} {'1P deg':>7} {'1P miss':>8} {'2P deg':>7} {'2P miss':>8}")
    print("-" * 70)
    for tsp_path in tsp_files:
        tour_path = tsp_path.with_suffix(".opt.tour")
        if not tour_path.exists():
            continue
        name, pts = load_tsplib_file(tsp_path)
        n = len(pts)
        # Skip pr1002 in pure-Python Bowyer-Watson if user wants fast summary? No, keep <= 500 fast
        if n > 500:
            continue
        opt_set = set(tour_edges(load_opt_tour_file(tour_path)))

        del_edges, _ = delaunay_triangulation(pts)
        del_set = set(del_edges)
        p1_set = lensgraft_2d_pass_fast(pts, del_edges, theta_deg=240.0)
        p2_set = lensgraft_2d_pass_fast(pts, list(p1_set), theta_deg=215.0)

        m_del = len(opt_set - del_set)
        m_p1 = len(opt_set - p1_set)
        m_p2 = len(opt_set - p2_set)
        d_del = 2.0 * len(del_set) / n
        d_p1 = 2.0 * len(p1_set) / n
        d_p2 = 2.0 * len(p2_set) / n

        print(f"{name:<12} {n:>5} {d_del:>7.2f} {m_del:>8} {d_p1:>7.2f} {m_p1:>8} {d_p2:>7.2f} {m_p2:>8}")
        tot_edges += len(opt_set)
        tot_del_miss += m_del
        tot_p1_miss += m_p1
        tot_p2_miss += m_p2
        deg_del_sum += d_del
        deg_p1_sum += d_p1
        deg_p2_sum += d_p2
        count += 1

    if count > 0:
        print("-" * 70)
        print(
            f"{'TOTAL/AVG':<12} {count:>5} "
            f"{deg_del_sum/count:>7.2f} {tot_del_miss:>8} "
            f"{deg_p1_sum/count:>7.2f} {tot_p1_miss:>8} "
            f"{deg_p2_sum/count:>7.2f} {tot_p2_miss:>8}"
        )
        print(
            f"Recall over {tot_edges} optimal edges: "
            f"DT={100*(1 - tot_del_miss/tot_edges):.3f}%, "
            f"1-Pass={100*(1 - tot_p1_miss/tot_edges):.3f}%, "
            f"2-Pass={100*(1 - tot_p2_miss/tot_edges):.3f}%\n"
        )


def run_3d_bipyramid_summary() -> None:
    print("=== 2. 3D Bipyramid lensGraft Summary (Synthetic n = 35, 10 Uniform Clouds) ===")
    rng = random.Random(2026)
    n = 35
    trials = 10
    del_deg_sum = 0.0
    p1_deg_sum = 0.0
    p2_deg_sum = 0.0
    t0 = time.perf_counter()
    for _ in range(trials):
        pts = [(rng.uniform(0, 100), rng.uniform(0, 100), rng.uniform(0, 100)) for _ in range(n)]
        del_edges, _ = delaunay_tetrahedralization_3d(pts)
        p1 = lensgraft_3d_bipyramid(pts, theta1=100.0, passes=1)
        p2 = lensgraft_3d_bipyramid(pts, theta1=100.0, theta2=85.0, passes=2)
        del_deg_sum += 2.0 * len(del_edges) / n
        p1_deg_sum += 2.0 * len(p1) / n
        p2_deg_sum += 2.0 * len(p2) / n
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    print(
        f"Avg degree: 3D Delaunay={del_deg_sum/trials:.2f}, "
        f"1-Pass(100 deg)={p1_deg_sum/trials:.2f}, "
        f"2-Pass(100->85 deg)={p2_deg_sum/trials:.2f} "
        f"({elapsed_ms/trials:.1f} ms/cloud)\n"
    )


def run_mwt_summary() -> None:
    print("=== 3. MWT lensGraft Greedy vs Plain Delaunay (10 Uniform Maps, n = 30) ===")
    rng = random.Random(99)
    n = 30
    trials = 10
    del_w_tot = 0.0
    lg_w_tot = 0.0
    for _ in range(trials):
        pts = [(rng.uniform(0, 100), rng.uniform(0, 100)) for _ in range(n)]
        del_edges, _ = delaunay_triangulation(pts)
        del_w_tot += sum(dist(pts[u], pts[v]) for u, v in del_edges)
        _, lg_w = lensgraft_mwt_greedy(pts)
        lg_w_tot += lg_w
    impr = 100.0 * (del_w_tot - lg_w_tot) / del_w_tot
    print(
        f"Total weight: Plain Delaunay={del_w_tot:.2f}, "
        f"lensGraft Greedy={lg_w_tot:.2f} (improvement: -{impr:.2f}%)\n"
    )


def run_c_speed_check() -> None:
    print(f"=== 4. C99 Core Status: {'AVAILABLE (liblensgraft.so)' if c_core_available() else 'NOT BUILT (Python fallback)'} ===")
    if not c_core_available():
        return
    rng = random.Random(7)
    pts = [(rng.uniform(0, 1000), rng.uniform(0, 1000)) for _ in range(250)]
    del_edges, _ = delaunay_triangulation(pts)

    t0 = time.perf_counter()
    py_p1 = lensgraft_2d_pass(pts, del_edges, theta_deg=240.0)
    py_p2 = lensgraft_2d_pass(pts, list(py_p1), theta_deg=215.0)
    t_py = (time.perf_counter() - t0) * 1000.0

    t1 = time.perf_counter()
    c_p1 = lensgraft_2d_pass_fast(pts, del_edges, theta_deg=240.0)
    c_p2 = lensgraft_2d_pass_fast(pts, list(c_p1), theta_deg=215.0)
    t_c = (time.perf_counter() - t1) * 1000.0

    assert py_p2 == c_p2
    print(f"n = 250 2-Pass (240->215): Python={t_py:.2f} ms, C99={t_c:.2f} ms ({t_py/max(t_c, 1e-6):.1f}x speedup)\n")


if __name__ == "__main__":
    run_2d_tsplib_summary()
    run_3d_bipyramid_summary()
    run_mwt_summary()
    run_c_speed_check()
