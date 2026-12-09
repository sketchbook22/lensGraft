#!/usr/bin/env python3
"""
Standalone zero-dependency Python implementation of:
  - Plain Delaunay triangulation (Bowyer-Watson)
  - Delkin (Delaunay + convex quad flips with opposite angle sum <= theta)
  - All Delaunay Quads (ADQ)
  - DelkinPM (Delkin union local 2-hop Order-2 Delaunay minus ADQ)
  - Exact Order-2 Delaunay (via local 2-hop circle sweep)
  - Exact Held-Karp DP TSP solver (for n <= 16) + TSPLIB loaders
"""

from __future__ import annotations

import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

Point = Tuple[float, float]
Edge = Tuple[int, int]
Tri = Tuple[int, int, int]


def norm_edge(u: int, v: int) -> Edge:
    return (u, v) if u < v else (v, u)


def dist(p1: Point, p2: Point) -> float:
    return math.hypot(p1[0] - p2[0], p1[1] - p2[1])


def tour_length(points: Sequence[Point], tour: Sequence[int]) -> float:
    n = len(tour)
    if n < 2:
        return 0.0
    return sum(dist(points[tour[i]], points[tour[(i + 1) % n]]) for i in range(n))


def tour_edges(tour: Sequence[int]) -> List[Edge]:
    n = len(tour)
    if n < 2:
        return []
    return [norm_edge(tour[i], tour[(i + 1) % n]) for i in range(n)]


def cross(o: Point, a: Point, b: Point) -> float:
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def segments_properly_intersect(p1: Point, p2: Point, p3: Point, p4: Point, eps: float = 1e-9) -> bool:
    c1 = cross(p1, p2, p3)
    c2 = cross(p1, p2, p4)
    c3 = cross(p3, p4, p1)
    c4 = cross(p3, p4, p2)
    return ((c1 > eps and c2 < -eps) or (c1 < -eps and c2 > eps)) and (
        (c3 > eps and c4 < -eps) or (c3 < -eps and c4 > eps)
    )


def angle_at(p_a: Point, p_c: Point, p_b: Point) -> float:
    """Interior angle ∠ACB in degrees."""
    v1x, v1y = p_a[0] - p_c[0], p_a[1] - p_c[1]
    v2x, v2y = p_b[0] - p_c[0], p_b[1] - p_c[1]
    n1, n2 = math.hypot(v1x, v1y), math.hypot(v2x, v2y)
    if n1 < 1e-12 or n2 < 1e-12:
        return 0.0
    return math.degrees(math.acos(max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (n1 * n2)))))


def tri_edges(t: Tri) -> Tuple[Edge, Edge, Edge]:
    i, j, k = t
    return (norm_edge(i, j), norm_edge(j, k), norm_edge(k, i))


def convex_hull_indices(points: Sequence[Point]) -> List[int]:
    n = len(points)
    if n <= 2:
        return list(range(n))
    ordered = sorted(range(n), key=lambda i: (points[i][0], points[i][1]))
    lower: List[int] = []
    for idx in ordered:
        while len(lower) >= 2 and cross(points[lower[-2]], points[lower[-1]], points[idx]) <= 0:
            lower.pop()
        lower.append(idx)
    upper: List[int] = []
    for idx in reversed(ordered):
        while len(upper) >= 2 and cross(points[upper[-2]], points[upper[-1]], points[idx]) <= 0:
            upper.pop()
        upper.append(idx)
    return lower[:-1] + upper[:-1]


def circumcircle(p1: Point, p2: Point, p3: Point) -> Optional[Tuple[float, float, float]]:
    ax, ay = p1
    bx, by = p2
    cx, cy = p3
    d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by))
    if abs(d) < 1e-12:
        return None
    a2 = ax * ax + ay * ay
    b2 = bx * bx + by * by
    c2 = cx * cx + cy * cy
    ux = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / d
    uy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / d
    return (ux, uy, math.hypot(ux - ax, uy - ay))


def delaunay_triangulation(
    points: Sequence[Point],
) -> Tuple[List[Edge], List[Tuple[int, int, int, float, float, float]]]:
    """Bowyer-Watson Delaunay triangulation returning (edges, triangles)."""
    n = len(points)
    if n < 2:
        return [], []
    if n == 2:
        return [(0, 1)], []

    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    dmax = max(max_x - min_x or 1.0, max_y - min_y or 1.0)
    mid_x, mid_y = (min_x + max_x) / 2.0, (min_y + max_y) / 2.0

    st0 = (mid_x - 20.0 * dmax, mid_y - dmax)
    st1 = (mid_x, mid_y + 20.0 * dmax)
    st2 = (mid_x + 20.0 * dmax, mid_y - dmax)
    all_pts = list(points) + [st0, st1, st2]

    cc = circumcircle(st0, st1, st2)
    assert cc is not None
    triangles: List[Tuple[int, int, int, float, float, float]] = [
        (n, n + 1, n + 2, cc[0], cc[1], cc[2] * cc[2])
    ]

    for p_idx in range(n):
        px, py = all_pts[p_idx]
        bad = []
        good = []
        for tri in triangles:
            if (px - tri[3]) ** 2 + (py - tri[4]) ** 2 <= tri[5] + 1e-9:
                bad.append(tri)
            else:
                good.append(tri)
        edge_counts: Dict[Edge, int] = {}
        for tri in bad:
            for e in (norm_edge(tri[0], tri[1]), norm_edge(tri[1], tri[2]), norm_edge(tri[2], tri[0])):
                edge_counts[e] = edge_counts.get(e, 0) + 1
        for e, count in edge_counts.items():
            if count == 1:
                c = circumcircle(all_pts[e[0]], all_pts[e[1]], all_pts[p_idx])
                if c is not None:
                    good.append((e[0], e[1], p_idx, c[0], c[1], c[2] * c[2]))
        triangles = good

    final_tris = []
    edge_set: Set[Edge] = set()
    for i, j, k, cx, cy, r2 in triangles:
        if i >= n or j >= n or k >= n:
            continue
        final_tris.append((i, j, k, cx, cy, math.sqrt(r2)))
        edge_set.add(norm_edge(i, j))
        edge_set.add(norm_edge(j, k))
        edge_set.add(norm_edge(k, i))

    return sorted(edge_set), final_tris


def is_order2_delaunay(points: Sequence[Point], u: int, v: int) -> bool:
    """True iff there exists a circle through points[u] and points[v] containing <= 1 other point."""
    ax, ay = points[u]
    bx, by = points[v]
    mx, my = (ax + bx) / 2.0, (ay + by) / 2.0
    nx, ny = -(by - ay), (bx - ax)
    r0_sq = (ax - mx) ** 2 + (ay - my) ** 2
    events: List[Tuple[float, int]] = []
    always_in = 0
    neg_count = 0
    for i, (wx, wy) in enumerate(points):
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


def solve_exact_held_karp(points: Sequence[Point]) -> List[int]:
    """Exact optimal Euclidean TSP via Held-Karp dynamic programming (n <= 16)."""
    n = len(points)
    if n <= 3:
        return list(range(n))
    dmat = [[dist(points[i], points[j]) for j in range(n)] for i in range(n)]
    full = 1 << (n - 1)
    dp: List[List[float]] = [[math.inf] * (n - 1) for _ in range(full)]
    parent: List[List[int]] = [[-1] * (n - 1) for _ in range(full)]
    for i in range(n - 1):
        dp[1 << i][i] = dmat[0][i + 1]
    for mask in range(1, full):
        for last in range(n - 1):
            if not (mask & (1 << last)):
                continue
            cur_cost = dp[mask][last]
            if cur_cost == math.inf:
                continue
            rem = (~mask) & (full - 1)
            while rem:
                bit = rem & -rem
                nxt = bit.bit_length() - 1
                rem ^= bit
                nmask = mask | bit
                ncost = cur_cost + dmat[last + 1][nxt + 1]
                if ncost < dp[nmask][nxt]:
                    dp[nmask][nxt] = ncost
                    parent[nmask][nxt] = last
    best_last = min(range(n - 1), key=lambda i: dp[full - 1][i] + dmat[i + 1][0])
    rev_path = [best_last + 1]
    mask = full - 1
    cur = best_last
    while parent[mask][cur] != -1:
        prev = parent[mask][cur]
        mask ^= 1 << cur
        cur = prev
        rev_path.append(cur + 1)
    rev_path.append(0)
    rev_path.reverse()
    return rev_path


def analyze_lensgraft(
    points: Sequence[Point],
    known_tour: Optional[Sequence[int]] = None,
    angle_cutoff: float = 240.0,
) -> Dict[str, object]:
    """
    Build Plain Delaunay, Delkin (<= angle_cutoff), All Delaunay Quads, DelkinPM,
    and full Order-2 Delaunay, returning edges, timings, and optimal-tour coverage.
    """
    n = len(points)
    total_possible = n * (n - 1) // 2

    if known_tour and len(known_tour) == n:
        tour = list(known_tour)
        is_optimal = True
    elif n <= 16:
        tour = solve_exact_held_karp(points)
        is_optimal = True
    else:
        tour = list(range(n))
        is_optimal = False

    opt_edges = tour_edges(tour) if is_optimal else []
    opt_set = set(opt_edges)

    # 1. Plain Delaunay
    t0 = time.perf_counter()
    del_edges, raw_tris = delaunay_triangulation(points)
    t_del = time.perf_counter() - t0
    del_set = set(del_edges)

    adj: Dict[int, Set[int]] = defaultdict(set)
    for u, v in del_set:
        adj[u].add(v)
        adj[v].add(u)
    tris: List[Tri] = [(i, j, k) for i, j, k, *_ in raw_tris]
    et: Dict[Edge, List[int]] = defaultdict(list)
    for ti, t in enumerate(tris):
        for e in tri_edges(t):
            et[e].append(ti)

    # 2. Convex Delaunay Quads & Delkin (<= angle_cutoff)
    t1 = time.perf_counter()
    delkin_extras: List[List[object]] = []  # [u, v, angle_sum]
    skipped_quads: List[List[object]] = []  # [u, v, angle_sum]
    dk_set = set(del_set)
    adq_set = set(del_set)
    for (a, b), ts in et.items():
        if len(ts) != 2:
            continue
        u = (set(tris[ts[0]]) - {a, b}).pop()
        v = (set(tris[ts[1]]) - {a, b}).pop()
        if segments_properly_intersect(points[a], points[b], points[u], points[v]):
            e = norm_edge(u, v)
            ang_sum = angle_at(points[u], points[a], points[v]) + angle_at(points[u], points[b], points[v])
            adq_set.add(e)
            if ang_sum <= angle_cutoff:
                dk_set.add(e)
                delkin_extras.append([e[0], e[1], round(ang_sum, 1)])
            else:
                skipped_quads.append([e[0], e[1], round(ang_sum, 1)])
    t_dk_extra = time.perf_counter() - t1

    # 3. Local 2-hop pairs
    two_hop: Set[Edge] = set()
    for c in range(n):
        nb = list(adj[c])
        for i in range(len(nb)):
            for j in range(i + 1, len(nb)):
                e = norm_edge(nb[i], nb[j])
                if e not in del_set:
                    two_hop.add(e)

    # 4. DelkinPM = Delkin union (Order-2 Delaunay minus All Delaunay Quads)
    t2 = time.perf_counter()
    o2_minus_adq: Set[Edge] = set()
    for u, v in (two_hop - adq_set):
        if is_order2_delaunay(points, u, v):
            o2_minus_adq.add((u, v))
    dk_pm_set = dk_set | o2_minus_adq
    t_pm_extra = time.perf_counter() - t2

    # 5. Full Order-2 Delaunay
    t3 = time.perf_counter()
    o2_in_adq: Set[Edge] = set()
    for u, v in (adq_set - del_set):
        if is_order2_delaunay(points, u, v):
            o2_in_adq.add((u, v))
    o2_set = del_set | o2_minus_adq | o2_in_adq
    t_o2_extra = t_pm_extra + (time.perf_counter() - t3)

    non_del_opt = sorted(opt_set - del_set) if is_optimal else []

    def metric_row(edge_set: Set[Edge], ms: float) -> Dict[str, object]:
        missed = len(opt_set - edge_set) if is_optimal else None
        return {
            "edges": len(edge_set),
            "pct_possible": round(100.0 * len(edge_set) / max(1, total_possible), 1),
            "missed": missed,
            "ms": round(ms, 2),
        }

    return {
        "points": [[p[0], p[1]] for p in points],
        "tour": tour,
        "tour_length": round(tour_length(points, tour), 4) if is_optimal else 0.0,
        "is_proven_optimal": is_optimal,
        "angle_cutoff": angle_cutoff,
        "delaunay_edges": [list(e) for e in del_edges],
        "delkin_extras": delkin_extras,
        "skipped_quads": skipped_quads,
        "delkin_pm_extras": [list(e) for e in sorted(o2_minus_adq)],
        "o2d_extras": [list(e) for e in sorted(o2_set - del_set)],
        "non_delaunay_tour_edges": [list(e) for e in non_del_opt],
        "comparison": {
            "total_possible": total_possible,
            "delaunay": metric_row(del_set, t_del * 1000.0),
            "delkin": metric_row(dk_set, (t_del + t_dk_extra) * 1000.0),
            "adq": metric_row(adq_set, (t_del + t_dk_extra) * 1000.0),
            "delkin_pm": metric_row(dk_pm_set, (t_del + t_dk_extra + t_pm_extra) * 1000.0),
            "o2d": metric_row(o2_set, (t_del + t_o2_extra) * 1000.0),
        },
    }


def load_tsplib_file(path: Path) -> Tuple[str, List[Point]]:
    name = path.stem
    points: List[Point] = []
    in_coords = False
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if not line:
            continue
        upper = line.upper()
        if upper.startswith("NAME"):
            parts = line.split(":", 1)
            if len(parts) == 2:
                name = parts[1].strip()
        elif upper.startswith("NODE_COORD_SECTION"):
            in_coords = True
        elif upper.startswith("EOF") or upper.startswith("DISPLAY_DATA_SECTION"):
            break
        elif in_coords:
            parts = line.split()
            if len(parts) >= 3:
                try:
                    points.append((float(parts[1]), float(parts[2])))
                except ValueError:
                    break
    return name, points


def load_opt_tour_file(path: Path) -> List[int]:
    tour: List[int] = []
    in_tour = False
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if not line:
            continue
        upper = line.upper()
        if upper.startswith("TOUR_SECTION"):
            in_tour = True
        elif upper.startswith("EOF") or line == "-1":
            break
        elif in_tour:
            for tok in line.split():
                val = int(tok)
                if val == -1:
                    return tour
                tour.append(val - 1)
    return tour
