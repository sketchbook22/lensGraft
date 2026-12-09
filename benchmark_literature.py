#!/usr/bin/env python3
"""
Benchmark Delkin & DelkinPM against classic geometric TSP candidate sets from the literature
across all 16 official TSPLIB maps (2,158 proven-optimal edges):
  - Plain Delaunay (Order-1 Delaunay)
  - Delkin (<= 240°)
  - All Delaunay Quads (ADQ)
  - DelkinPM
  - Order-2 Delaunay (circle holds <= 1 dot)
  - Order-3 Delaunay (circle holds <= 2 dots)
  - Delaunay + 5-NN (Reinelt / LKH hybrid)
  - Quadrant 2-NN & Quadrant 3-NN (Concorde's classic geometric candidate sets)
"""

from __future__ import annotations

import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Set, Tuple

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
    tour_edges,
    tri_edges,
)

DATA_DIR = Path(__file__).parent / "data"
INSTANCES = [
    "eil51", "berlin52", "st70", "eil76", "pr76",
    "kroA100", "kroC100", "kroD100", "rd100", "eil101", "lin105",
    "ch130", "ch150", "tsp225", "a280", "pcb442",
]


def min_circle_points(pts: List[Point], u: int, v: int) -> int:
    """Minimum number of OTHER points strictly inside ANY circle passing through u and v."""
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
    best = cur
    for _, delta in events:
        cur += delta
        if cur < best:
            best = cur
    return best


def build_knn(pts: List[Point], k: int) -> Set[Edge]:
    n = len(pts)
    edges: Set[Edge] = set()
    for i in range(n):
        ds = sorted((dist(pts[i], pts[j]), j) for j in range(n) if j != i)
        for _, j in ds[:k]:
            edges.add(norm_edge(i, j))
    return edges


def build_quadrant_nn(pts: List[Point], k: int) -> Set[Edge]:
    """Concorde's Quadrant Nearest Neighbors: k nearest dots in each of the 4 compass quadrants."""
    n = len(pts)
    edges: Set[Edge] = set()
    for i, (xi, yi) in enumerate(pts):
        quads: List[List[Tuple[float, int]]] = [[], [], [], []]
        for j, (xj, yj) in enumerate(pts):
            if i == j:
                continue
            dx, dy = xj - xi, yj - yi
            q = (0 if dx >= 0 else 1) + (0 if dy >= 0 else 2)
            quads[q].append((dx * dx + dy * dy, j))
        for q_list in quads:
            q_list.sort()
            for _, j in q_list[:k]:
                edges.add(norm_edge(i, j))
    return edges


def main() -> None:
    methods = [
        "Plain Delaunay (O1D)",
        "Delkin (<= 240°)",
        "All Delaunay Quads",
        "Delaunay + 5-NN",
        "Quadrant 2-NN (Concorde)",
        "Order-2 Delaunay (O2D)",
        "DelkinPM",
        "Quadrant 3-NN (Concorde)",
        "Order-3 Delaunay (O3D)",
    ]
    tot_edges = {m: 0 for m in methods}
    tot_miss = {m: 0 for m in methods}
    perfect_maps = {m: 0 for m in methods}
    pcb_ms = {m: 0.0 for m in methods}
    tot_opt = 0

    for name in INSTANCES:
        _, pts = load_tsplib_file(DATA_DIR / f"{name}.tsp")
        opt = load_opt_tour_file(DATA_DIR / f"{name}.opt.tour")
        opt_set = set(tour_edges(opt))
        n = len(pts)
        tot_opt += n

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
        et: Dict[Edge, List[int]] = defaultdict(list)
        for ti, t in enumerate(tris):
            for e in tri_edges(t):
                et[e].append(ti)

        # 2. Delkin (<= 240°) & ADQ
        t1 = time.perf_counter()
        dk_set = set(del_set)
        adq_set = set(del_set)
        for (a, b), ts in et.items():
            if len(ts) != 2:
                continue
            u = (set(tris[ts[0]]) - {a, b}).pop()
            v = (set(tris[ts[1]]) - {a, b}).pop()
            if segments_properly_intersect(pts[a], pts[b], pts[u], pts[v]):
                e = norm_edge(u, v)
                adq_set.add(e)
                if angle_at(pts[u], pts[a], pts[v]) + angle_at(pts[u], pts[b], pts[v]) <= 240.0:
                    dk_set.add(e)
        t_dk = t_del + (time.perf_counter() - t1)

        # 3. 2-hop pairs -> O2D & DelkinPM
        two_hop: Set[Edge] = set()
        for c in range(n):
            nb = list(adj[c])
            for i in range(len(nb)):
                for j in range(i + 1, len(nb)):
                    e = norm_edge(nb[i], nb[j])
                    if e not in del_set:
                        two_hop.add(e)

        t2 = time.perf_counter()
        o2_minus_adq: Set[Edge] = set()
        o3_from_2hop: Set[Edge] = set()
        for u, v in (two_hop - adq_set):
            mc = min_circle_points(pts, u, v)
            if mc <= 1:
                o2_minus_adq.add((u, v))
            if mc <= 2:
                o3_from_2hop.add((u, v))
        dk_pm_set = dk_set | o2_minus_adq
        t_pm = t_dk + (time.perf_counter() - t2)

        t3 = time.perf_counter()
        o2_in_adq: Set[Edge] = set()
        o3_in_adq: Set[Edge] = set()
        for u, v in (adq_set - del_set):
            mc = min_circle_points(pts, u, v)
            if mc <= 1:
                o2_in_adq.add((u, v))
            if mc <= 2:
                o3_in_adq.add((u, v))
        o2_set = del_set | o2_minus_adq | o2_in_adq
        t_o2 = t_del + (time.perf_counter() - t2)

        # 4. Order-3 Delaunay (check 3-hop Delaunay pairs too — all O3D edges have graph dist <= 3 in Delaunay!)
        t4 = time.perf_counter()
        o3_set = set(o2_set) | o3_from_2hop | o3_in_adq
        checked = set(del_set) | two_hop
        three_hop: Set[Edge] = set()
        for u, v in two_hop:
            for w in adj[v]:
                if w != u:
                    e = norm_edge(u, w)
                    if e not in checked:
                        three_hop.add(e)
        for u, v in three_hop:
            if min_circle_points(pts, u, v) <= 2:
                o3_set.add((u, v))
        t_o3 = t_o2 + (time.perf_counter() - t4)

        # 5. Delaunay + 5-NN
        t5 = time.perf_counter()
        del_5nn = del_set | build_knn(pts, 5)
        t_del5 = t_del + (time.perf_counter() - t5)

        # 6. Quadrant 2-NN and Quadrant 3-NN (Concorde)
        t6 = time.perf_counter()
        q2_set = build_quadrant_nn(pts, 2)
        t_q2 = time.perf_counter() - t6

        t7 = time.perf_counter()
        q3_set = build_quadrant_nn(pts, 3)
        t_q3 = time.perf_counter() - t7

        results_map = {
            "Plain Delaunay (O1D)": (del_set, t_del),
            "Delkin (<= 240°)": (dk_set, t_dk),
            "All Delaunay Quads": (adq_set, t_dk),
            "Delaunay + 5-NN": (del_5nn, t_del5),
            "Quadrant 2-NN (Concorde)": (q2_set, t_q2),
            "Order-2 Delaunay (O2D)": (o2_set, t_o2),
            "DelkinPM": (dk_pm_set, t_pm),
            "Quadrant 3-NN (Concorde)": (q3_set, t_q3),
            "Order-3 Delaunay (O3D)": (o3_set, t_o3),
        }
        for m, (s, sec) in results_map.items():
            tot_edges[m] += len(s)
            miss = len(opt_set - s)
            tot_miss[m] += miss
            if miss == 0:
                perfect_maps[m] += 1
            if name == "pcb442":
                pcb_ms[m] = sec * 1000.0

    print(f"=== Literature Candidate Sets on 16 Official TSPLIB Maps ({tot_opt:,} Optimal Edges) ===\n")
    print(f"{'Candidate Set':26s} {'Avg deg':>8s} {'Total edges':>12s} {'Coverage':>9s} {'Misses':>7s} {'Perfect':>9s} {'pcb442 ms':>10s}")
    for m in sorted(methods, key=lambda k: (tot_miss[k], tot_edges[k])):
        avg_deg = 2.0 * tot_edges[m] / tot_opt
        cov = 100.0 * (tot_opt - tot_miss[m]) / tot_opt
        print(f"{m:26s} {avg_deg:8.2f} {tot_edges[m]:12,d} {cov:8.3f}% {tot_miss[m]:7d} {perfect_maps[m]:5d}/16 {pcb_ms[m]:9.1f}ms")


if __name__ == "__main__":
    main()
