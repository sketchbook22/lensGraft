#!/usr/bin/env python3
"""
Resumable TSPLIB Benchmark for Plain Delaunay vs Delkin (<=240°) vs Delkin+- vs O2D.

Saves progress after every single instance to data/tsplib_results.json so you can
stop at any time and resume without repeating completed maps.
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

from lensgraft import (
    Point,
    angle_at as _angle_at,
    delaunay_triangulation,
    load_opt_tour_file,
    load_tsplib_file,
    norm_edge,
    segments_properly_intersect,
    tour_edges,
    tri_edges as _tri_edges,
)

DATA_DIR = Path(__file__).parent / "data"
RESULTS_PATH = DATA_DIR / "tsplib_results.json"

INSTANCES = [
    "eil51", "berlin52", "st70", "eil76", "pr76",
    "kroA100", "kroC100", "kroD100", "rd100", "eil101", "lin105",
    "ch130", "ch150", "tsp225", "a280", "pcb442",
]


def is_o2d_exact(pts: List[Point], u: int, v: int) -> bool:
    """True iff there exists a circle through pts[u], pts[v] containing <= 1 other point."""
    ax, ay = pts[u]
    bx, by = pts[v]
    mx, my = (ax + bx) / 2.0, (ay + by) / 2.0
    nx, ny = -(by - ay), (bx - ax)
    r0_sq = (ax - mx) ** 2 + (ay - my) ** 2
    events: List[Tuple[float, int]] = []
    always_in = 0
    neg_count = 0
    for i, (wx, wy) in enumerate(pts):
        if i == u or i == v:
            continue
        rx, ry = wx - mx, wy - my
        lhs = rx * rx + ry * ry - r0_sq
        dot = 2.0 * (rx * nx + ry * ny)
        if abs(dot) < 1e-12:
            if lhs < -1e-9:
                always_in += 1
        elif dot > 0:
            events.append((lhs / dot, +1))
        else:
            neg_count += 1
            events.append((lhs / dot, -1))
    events.sort()
    cur = always_in + neg_count
    if cur <= 1:
        return True
    for _, delta in events:
        cur += delta
        if cur <= 1:
            return True
    return False


def evaluate_instance(name: str, pts: List[Point], opt_tour: List[int]) -> Dict[str, object]:
    n = len(pts)
    opt_set = set(tour_edges(opt_tour))

    # 1. Plain Delaunay
    t0 = time.perf_counter()
    de, raw = delaunay_triangulation(pts)
    t_del = time.perf_counter() - t0
    del_set = set(de)

    adj: Dict[int, Set[int]] = defaultdict(set)
    for u, v in del_set:
        adj[u].add(v)
        adj[v].add(u)
    tris = [(i, j, k) for i, j, k, *_ in raw]
    et: Dict[Tuple[int, int], List[int]] = defaultdict(list)
    for ti, t in enumerate(tris):
        for e in _tri_edges(t):
            et[e].append(ti)

    # 2. Delkin (<= 240°) and ADQ
    t1 = time.perf_counter()
    dk_set = set(del_set)
    aq_set = set(del_set)
    flat_quads = set()
    for (a, b), ts in et.items():
        if len(ts) != 2:
            continue
        u = (set(tris[ts[0]]) - {a, b}).pop()
        v = (set(tris[ts[1]]) - {a, b}).pop()
        if segments_properly_intersect(pts[a], pts[b], pts[u], pts[v]):
            e = norm_edge(u, v)
            aq_set.add(e)
            if _angle_at(pts[u], pts[a], pts[v]) + _angle_at(pts[u], pts[b], pts[v]) <= 240.0:
                dk_set.add(e)
            else:
                flat_quads.add(e)
    t_dk_extra = time.perf_counter() - t1

    # 3. 2-hop Delaunay candidate pairs (100% of O2D lies in Delaunay U 2-hop!)
    two_hop = set()
    for c in range(n):
        nb = list(adj[c])
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                e = norm_edge(nb[i], nb[j])
                if e not in del_set:
                    two_hop.add(e)

    # 4. Delkin+-: only run O2D check on 2-hop pairs NOT in ADQ
    t2 = time.perf_counter()
    o2_minus_adq = set()
    for u, v in (two_hop - aq_set):
        if is_o2d_exact(pts, u, v):
            o2_minus_adq.add((u, v))
    dk_pm_set = dk_set | o2_minus_adq
    t_dkpm_extra = time.perf_counter() - t2

    # 5. Full O2D (also check the remaining ADQ - Del pairs)
    t3 = time.perf_counter()
    o2_in_adq = set()
    for u, v in (aq_set - del_set):
        if is_o2d_exact(pts, u, v):
            o2_in_adq.add((u, v))
    o2_set = del_set | o2_minus_adq | o2_in_adq
    t_o2_extra = t_dkpm_extra + (time.perf_counter() - t3)

    return {
        "name": name,
        "n": n,
        "total_possible_edges": n * (n - 1) // 2,
        "delaunay": {
            "edges": len(del_set),
            "missed": len(opt_set - del_set),
            "ms": round(t_del * 1000, 2),
        },
        "delkin_240": {
            "edges": len(dk_set),
            "missed": len(opt_set - dk_set),
            "ms": round((t_del + t_dk_extra) * 1000, 2),
        },
        "adq": {
            "edges": len(aq_set),
            "missed": len(opt_set - aq_set),
        },
        "delkin_pm": {
            "edges": len(dk_pm_set),
            "missed": len(opt_set - dk_pm_set),
            "ms": round((t_del + t_dk_extra + t_dkpm_extra) * 1000, 2),
        },
        "o2d": {
            "edges": len(o2_set),
            "missed": len(opt_set - o2_set),
            "ms": round((t_del + t_o2_extra) * 1000, 2),
        },
    }


def print_summary(results: Dict[str, Dict[str, object]]) -> None:
    print(f"\n{'Instance':10s} {'n':>4s} | {'Del miss(e)':>12s} | {'Delkin240 miss(e)':>17s} {'ms':>7s} | {'Delkin+- miss(e)':>17s} {'ms':>7s} | {'O2D miss(e)':>14s} {'ms':>7s}")
    tot_n = tot_del_m = tot_dk_m = tot_pm_m = tot_o2_m = 0
    tot_del_e = tot_dk_e = tot_pm_e = tot_o2_e = 0
    for name in INSTANCES:
        if name not in results:
            continue
        r = results[name]
        n = r["n"]
        d, dk, pm, o2 = r["delaunay"], r["delkin_240"], r["delkin_pm"], r["o2d"]
        tot_n += n
        tot_del_m += d["missed"]; tot_dk_m += dk["missed"]; tot_pm_m += pm["missed"]; tot_o2_m += o2["missed"]
        tot_del_e += d["edges"]; tot_dk_e += dk["edges"]; tot_pm_e += pm["edges"]; tot_o2_e += o2["edges"]
        print(f"{name:10s} {n:4d} | {d['missed']:3d} ({d['edges']:4d})  | {dk['missed']:3d} ({dk['edges']:4d})       {dk['ms']:7.1f} | {pm['missed']:3d} ({pm['edges']:4d})       {pm['ms']:7.1f} | {o2['missed']:3d} ({o2['edges']:4d})  {o2['ms']:7.1f}")
    if tot_n:
        print("-" * 108)
        print(f"{'TOTAL':10s} {tot_n:4d} | {tot_del_m:3d} ({tot_del_e:5d}) | {tot_dk_m:3d} ({tot_dk_e:5d})               | {tot_pm_m:3d} ({tot_pm_e:5d})               | {tot_o2_m:3d} ({tot_o2_e:5d})")
        print(f"Coverage over {tot_n} real TSPLIB optimal edges:")
        print(f"  Delaunay    : {100*(tot_n-tot_del_m)/tot_n:.3f}% ({tot_del_m} misses)")
        print(f"  Delkin<=240 : {100*(tot_n-tot_dk_m)/tot_n:.3f}% ({tot_dk_m} misses)")
        print(f"  Delkin+-    : {100*(tot_n-tot_pm_m)/tot_n:.3f}% ({tot_pm_m} misses)")
        print(f"  Full O2D    : {100*(tot_n-tot_o2_m)/tot_n:.3f}% ({tot_o2_m} misses)")


def main() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    results: Dict[str, Dict[str, object]] = {}
    if RESULTS_PATH.exists():
        results = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))

    for name in INSTANCES:
        if name in results:
            print(f"[skip] {name} already in {RESULTS_PATH.name}", flush=True)
            continue
        tsp_path = DATA_DIR / f"{name}.tsp"
        opt_path = DATA_DIR / f"{name}.opt.tour"
        if not tsp_path.exists() or not opt_path.exists():
            print(f"[missing] {name} (.tsp or .opt.tour not in data/)", flush=True)
            continue
        _, pts = load_tsplib_file(tsp_path)
        opt = load_opt_tour_file(opt_path)
        if len(pts) != len(opt):
            print(f"[warn] {name}: len(pts)={len(pts)} != len(opt)={len(opt)}", flush=True)
            continue
        print(f"[run ] {name} (n={len(pts)})...", end=" ", flush=True)
        res = evaluate_instance(name, pts, opt)
        results[name] = res
        RESULTS_PATH.write_text(json.dumps(results, indent=2), encoding="utf-8")
        print(f"done: del_miss={res['delaunay']['missed']}, dk240_miss={res['delkin_240']['missed']}, "
              f"dkpm_miss={res['delkin_pm']['missed']}, o2d_miss={res['o2d']['missed']} "
              f"(dk={res['delkin_240']['ms']}ms, pm={res['delkin_pm']['ms']}ms, o2d={res['o2d']['ms']}ms)", flush=True)

    print_summary(results)


if __name__ == "__main__":
    main()
