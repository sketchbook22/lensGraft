#!/usr/bin/env python3
"""
Standalone zero-dependency Python implementation of lensGraft:
  - 2D Delaunay triangulation (Bowyer-Watson)
  - 2D lensGraft (1-Pass <= 240 deg and 2-Pass 240 deg -> 215 deg)
  - 3D Delaunay tetrahedralization (Bowyer-Watson)
  - 3D Bipyramid lensGraft (1-Pass & 2-Pass angular face-piercing)
  - Minimum-Weight Triangulation (MWT) lensGraft Greedy
  - Exact Held-Karp DP TSP solver (for n <= 16) + TSPLIB loaders
  - Legacy Delkin / ADQ / DelkinPM / Order-2 Delaunay routines (backward compatibility)
"""

from __future__ import annotations

import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

Point = Tuple[float, float]
Point3D = Tuple[float, float, float]
Edge = Tuple[int, int]
Tri = Tuple[int, int, int]
Tet = Tuple[int, int, int, int]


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


# ---------------------------------------------------------------------------
# 2D lensGraft (Triangulation-Free Multi-Pass Common-Neighbor Operator)
# ---------------------------------------------------------------------------


def _segs_properly_intersect_scaled(p1: Point, p2: Point, p3: Point, p4: Point) -> bool:
    """Scale-invariant proper segment intersection test (matches lensgraft_lkh_patch.h)."""
    d12x, d12y = p2[0] - p1[0], p2[1] - p1[1]
    d34x, d34y = p4[0] - p3[0], p4[1] - p3[1]
    len12 = math.hypot(d12x, d12y)
    len34 = math.hypot(d34x, d34y)
    if len12 <= 0.0 or len34 <= 0.0:
        return False
    eps = 1e-12 * len12 * len34

    c1 = d12x * (p3[1] - p1[1]) - d12y * (p3[0] - p1[0])
    c2 = d12x * (p4[1] - p1[1]) - d12y * (p4[0] - p1[0])
    if not ((c1 > eps and c2 < -eps) or (c1 < -eps and c2 > eps)):
        return False

    c3 = d34x * (p1[1] - p3[1]) - d34y * (p1[0] - p3[0])
    c4 = d34x * (p2[1] - p3[1]) - d34y * (p2[0] - p3[0])
    return (c3 > eps and c4 < -eps) or (c3 < -eps and c4 > eps)


def lensgraft_2d_pass(
    points: Sequence[Point],
    edges: Sequence[Edge],
    theta_deg: float,
    deg_cap: int = 40,
) -> Set[Edge]:
    """
    One triangulation-free common-neighbor 2D lensGraft pass on graph (points, edges).

    Snapshots `edges` and adds each non-edge (u, v) for which there exists an
    existing edge (a, b) with a, b in N(u) intersect N(v) such that:
      1. Segments (a, b) and (u, v) properly intersect, and
      2. angle(u, a, v) + angle(u, b, v) <= theta_deg.

    Enforces `deg_cap` on both endpoints and common neighbors (O(n * d^3) worst-case).
    """
    edge_set: Set[Edge] = {norm_edge(u, v) for u, v in edges}
    adj: Dict[int, List[int]] = defaultdict(list)
    for u, v in edge_set:
        adj[u].append(v)
        adj[v].append(u)

    adj_sets: Dict[int, Set[int]] = {u: set(nbs) for u, nbs in adj.items()}
    new_edges: Set[Edge] = set()

    for a, b in edge_set:
        nbs_a = adj[a]
        nbs_b = adj[b]
        if len(nbs_a) > deg_cap or len(nbs_b) > deg_cap:
            continue
        common = [w for w in nbs_a if w != b and w in adj_sets[b] and len(adj[w]) <= deg_cap]
        m = len(common)
        if m < 2:
            continue
        pa, pb = points[a], points[b]
        for i in range(m):
            u = common[i]
            pu = points[u]
            for j in range(i + 1, m):
                v = common[j]
                e = norm_edge(u, v)
                if e in edge_set or e in new_edges:
                    continue
                pv = points[v]
                if not _segs_properly_intersect_scaled(pa, pb, pu, pv):
                    continue
                ang_sum = angle_at(pu, pa, pv) + angle_at(pu, pb, pv)
                if ang_sum <= theta_deg:
                    new_edges.add(e)

    return edge_set | new_edges


def lensgraft_2d(
    points: Sequence[Point],
    passes: Sequence[float] = (240.0, 215.0),
    deg_cap: int = 40,
    base_edges: Optional[Sequence[Edge]] = None,
) -> Set[Edge]:
    """
    Build 2D lensGraft candidate graph (default: Delaunay + 2-Pass 240 deg -> 215 deg).
    """
    if base_edges is None:
        del_edges, _ = delaunay_triangulation(points)
        edge_set: Set[Edge] = set(del_edges)
    else:
        edge_set = {norm_edge(u, v) for u, v in base_edges}

    for theta in passes:
        edge_set = lensgraft_2d_pass(points, list(edge_set), theta_deg=theta, deg_cap=deg_cap)
    return edge_set


# ---------------------------------------------------------------------------
# 3D Bipyramid lensGraft (1-Pass & 2-Pass)
# ---------------------------------------------------------------------------


def dist3d(p1: Point3D, p2: Point3D) -> float:
    return math.sqrt(
        (p1[0] - p2[0]) ** 2 + (p1[1] - p2[1]) ** 2 + (p1[2] - p2[2]) ** 2
    )


def angle_at_3d(p_a: Point3D, p_c: Point3D, p_b: Point3D) -> float:
    """Interior 3D angle ∠ACB in degrees."""
    v1x, v1y, v1z = p_a[0] - p_c[0], p_a[1] - p_c[1], p_a[2] - p_c[2]
    v2x, v2y, v2z = p_b[0] - p_c[0], p_b[1] - p_c[1], p_b[2] - p_c[2]
    n1 = math.sqrt(v1x * v1x + v1y * v1y + v1z * v1z)
    n2 = math.sqrt(v2x * v2x + v2y * v2y + v2z * v2z)
    if n1 < 1e-12 or n2 < 1e-12:
        return 0.0
    cs = (v1x * v2x + v1y * v2y + v1z * v2z) / (n1 * n2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cs))))


def _cross3(a: Point3D, b: Point3D) -> Point3D:
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def _dot3(a: Point3D, b: Point3D) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _sub3(a: Point3D, b: Point3D) -> Point3D:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def segment_pierces_triangle_3d(
    u: Point3D,
    v: Point3D,
    a: Point3D,
    b: Point3D,
    c: Point3D,
    eps: float = 1e-9,
) -> bool:
    """
    True iff open segment (u, v) strictly pierces the interior of triangle (a, b, c).
    Uses Möller-Trumbore ray-triangle intersection with strict interior bounds.
    """
    d = _sub3(v, u)
    e1 = _sub3(b, a)
    e2 = _sub3(c, a)
    pvec = _cross3(d, e2)
    det = _dot3(e1, pvec)
    if abs(det) < 1e-12:
        return False
    inv_det = 1.0 / det
    tvec = _sub3(u, a)
    bary_u = _dot3(tvec, pvec) * inv_det
    if bary_u <= eps or bary_u >= 1.0 - eps:
        return False
    qvec = _cross3(tvec, e1)
    bary_v = _dot3(d, qvec) * inv_det
    if bary_v <= eps or bary_u + bary_v >= 1.0 - eps:
        return False
    t = _dot3(e2, qvec) * inv_det
    return eps < t < 1.0 - eps


def _det3(m: Tuple[Tuple[float, float, float], ...]) -> float:
    return (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )


def circumsphere_3d(
    p0: Point3D, p1: Point3D, p2: Point3D, p3: Point3D
) -> Optional[Tuple[float, float, float, float]]:
    """Return (cx, cy, cz, r_squared) of the circumsphere of tetrahedron (p0, p1, p2, p3)."""
    a = _sub3(p1, p0)
    b = _sub3(p2, p0)
    c = _sub3(p3, p0)
    det = _det3((a, b, c))
    if abs(det) < 1e-12:
        return None
    a2 = _dot3(a, a)
    b2 = _dot3(b, b)
    c2 = _dot3(c, c)
    bc = _cross3(b, c)
    ca = _cross3(c, a)
    ab = _cross3(a, b)
    inv = 1.0 / (2.0 * det)
    ox = (a2 * bc[0] + b2 * ca[0] + c2 * ab[0]) * inv
    oy = (a2 * bc[1] + b2 * ca[1] + c2 * ab[1]) * inv
    oz = (a2 * bc[2] + b2 * ca[2] + c2 * ab[2]) * inv
    return (p0[0] + ox, p0[1] + oy, p0[2] + oz, ox * ox + oy * oy + oz * oz)


def _norm_face(i: int, j: int, k: int) -> Tri:
    if i > j:
        i, j = j, i
    if j > k:
        j, k = k, j
    if i > j:
        i, j = j, i
    return (i, j, k)


def delaunay_tetrahedralization_3d(
    points: Sequence[Point3D],
) -> Tuple[List[Edge], List[Tet]]:
    """
    Pure-Python Bowyer-Watson 3D Delaunay tetrahedralization.
    Returns (sorted_edges, tetrahedra).
    """
    n = len(points)
    if n < 2:
        return [], []
    if n < 4:
        edges = [norm_edge(i, j) for i in range(n) for j in range(i + 1, n)]
        return sorted(edges), []

    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    zs = [p[2] for p in points]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    min_z, max_z = min(zs), max(zs)
    dmax = max(max_x - min_x or 1.0, max_y - min_y or 1.0, max_z - min_z or 1.0)
    mx, my, mz = (min_x + max_x) / 2.0, (min_y + max_y) / 2.0, (min_z + max_z) / 2.0

    # Super-tetrahedron enclosing all points with large margin
    s = 25.0 * dmax
    st0 = (mx - s, my - s, mz - s)
    st1 = (mx + 3.0 * s, my - s, mz - s)
    st2 = (mx - s, my + 3.0 * s, mz - s)
    st3 = (mx - s, my - s, mz + 3.0 * s)
    all_pts = list(points) + [st0, st1, st2, st3]

    cs = circumsphere_3d(st0, st1, st2, st3)
    assert cs is not None
    tets: List[Tuple[int, int, int, int, float, float, float, float]] = [
        (n, n + 1, n + 2, n + 3, cs[0], cs[1], cs[2], cs[3])
    ]

    for p_idx in range(n):
        px, py, pz = all_pts[p_idx]
        bad = []
        good = []
        for tet in tets:
            dx = px - tet[4]
            dy = py - tet[5]
            dz = pz - tet[6]
            if dx * dx + dy * dy + dz * dz <= tet[7] + 1e-9:
                bad.append(tet)
            else:
                good.append(tet)

        face_counts: Dict[Tri, int] = {}
        for tet in bad:
            a, b, c, d = tet[0], tet[1], tet[2], tet[3]
            for f in (
                _norm_face(a, b, c),
                _norm_face(a, b, d),
                _norm_face(a, c, d),
                _norm_face(b, c, d),
            ):
                face_counts[f] = face_counts.get(f, 0) + 1

        for f, count in face_counts.items():
            if count == 1:
                c = circumsphere_3d(all_pts[f[0]], all_pts[f[1]], all_pts[f[2]], all_pts[p_idx])
                if c is not None:
                    good.append((f[0], f[1], f[2], p_idx, c[0], c[1], c[2], c[3]))
        tets = good

    final_tets: List[Tet] = []
    edge_set: Set[Edge] = set()
    for a, b, c, d, *_ in tets:
        if a >= n or b >= n or c >= n or d >= n:
            continue
        final_tets.append((a, b, c, d))
        for u, v in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d)):
            edge_set.add(norm_edge(u, v))

    return sorted(edge_set), final_tets


def lensgraft_3d_pass(
    points: Sequence[Point3D],
    edges: Sequence[Edge],
    theta_deg: float,
    deg_cap: int = 40,
) -> Set[Edge]:
    """
    One graph-based 3D Bipyramid lensGraft pass on (points, edges).

    For any triangle (a, b, c) in the current graph with two common neighbors u, v
    (all within `deg_cap`), grafts (u, v) if segment (u, v) strictly pierces
    triangle (a, b, c) and mean(∠uav, ∠ubv, ∠ucv) <= theta_deg.
    """
    edge_set: Set[Edge] = {norm_edge(u, v) for u, v in edges}
    adj: Dict[int, Set[int]] = defaultdict(set)
    for u, v in edge_set:
        adj[u].add(v)
        adj[v].add(u)

    new_edges: Set[Edge] = set()
    # Enumerate triangles (a < b < c) in the current graph
    for a in sorted(adj.keys()):
        if len(adj[a]) > deg_cap:
            continue
        nbs_a = [x for x in adj[a] if x > a and len(adj[x]) <= deg_cap]
        for b in nbs_a:
            common_ab = adj[a] & adj[b]
            for c in common_ab:
                if c <= b or len(adj[c]) > deg_cap:
                    continue
                poles = [
                    w for w in (common_ab & adj[c])
                    if len(adj[w]) <= deg_cap
                ]
                m = len(poles)
                if m < 2:
                    continue
                pa, pb, pc = points[a], points[b], points[c]
                for i in range(m):
                    u = poles[i]
                    pu = points[u]
                    for j in range(i + 1, m):
                        v = poles[j]
                        e = norm_edge(u, v)
                        if e in edge_set or e in new_edges:
                            continue
                        pv = points[v]
                        if not segment_pierces_triangle_3d(pu, pv, pa, pb, pc):
                            continue
                        mean_ang = (
                            angle_at_3d(pu, pa, pv)
                            + angle_at_3d(pu, pb, pv)
                            + angle_at_3d(pu, pc, pv)
                        ) / 3.0
                        if mean_ang <= theta_deg:
                            new_edges.add(e)

    return edge_set | new_edges


def lensgraft_3d_bipyramid(
    points: Sequence[Point3D],
    theta1: float = 100.0,
    theta2: float = 85.0,
    passes: int = 2,
    deg_cap: int = 40,
) -> Set[Edge]:
    """
    3D Bipyramid lensGraft (TECHNICAL_REPORT.md §1.2):
      - Pass 1 (O(|T|) over shared interior faces of adjacent Delaunay tetrahedra):
        graft (u, v) if segment (u, v) strictly pierces shared triangle (a, b, c)
        and mean(∠uav, ∠ubv, ∠ucv) <= theta1.
      - Pass 2 (optional, when passes >= 2):
        graph-based 3D Bipyramid pass with threshold theta2 on the resulting graph.
    """
    del_edges, tets = delaunay_tetrahedralization_3d(points)
    edge_set: Set[Edge] = set(del_edges)

    if passes < 1:
        return edge_set

    # Pass 1: iterate over interior faces shared by two adjacent tetrahedra
    face_to_poles: Dict[Tri, List[int]] = defaultdict(list)
    for a, b, c, d in tets:
        face_to_poles[_norm_face(a, b, c)].append(d)
        face_to_poles[_norm_face(a, b, d)].append(c)
        face_to_poles[_norm_face(a, c, d)].append(b)
        face_to_poles[_norm_face(b, c, d)].append(a)

    pass1_new: Set[Edge] = set()
    for (a, b, c), poles in face_to_poles.items():
        if len(poles) != 2:
            continue
        u, v = poles[0], poles[1]
        e = norm_edge(u, v)
        if e in edge_set or e in pass1_new:
            continue
        pu, pv = points[u], points[v]
        pa, pb, pc = points[a], points[b], points[c]
        if not segment_pierces_triangle_3d(pu, pv, pa, pb, pc):
            continue
        mean_ang = (
            angle_at_3d(pu, pa, pv)
            + angle_at_3d(pu, pb, pv)
            + angle_at_3d(pu, pc, pv)
        ) / 3.0
        if mean_ang <= theta1:
            pass1_new.add(e)

    edge_set |= pass1_new

    if passes >= 2:
        edge_set = lensgraft_3d_pass(points, list(edge_set), theta_deg=theta2, deg_cap=deg_cap)

    return edge_set


# ---------------------------------------------------------------------------
# Minimum-Weight Triangulation (MWT) — lensGraft Greedy
# ---------------------------------------------------------------------------


def greedy_triangulation(
    points: Sequence[Point],
    candidate_edges: Optional[Sequence[Edge]] = None,
) -> Tuple[List[Edge], float]:
    """
    Greedy non-crossing triangulation of 2D `points`.

    If `candidate_edges` is provided (e.g., from `lensgraft_2d`), restricts
    selection to those edges (always yielding a valid triangulation of size
    3n - 3 - h when candidate_edges is a superset of the Delaunay triangulation).
    Otherwise considers all n*(n-1)/2 pairs (full O(n^2 log n) Greedy).

    Returns (selected_edges, total_weight).
    """
    n = len(points)
    if n < 2:
        return [], 0.0
    if n == 2:
        return [(0, 1)], dist(points[0], points[1])

    hull = convex_hull_indices(points)
    target_edges = 3 * n - 3 - len(hull)

    if candidate_edges is None:
        pool: List[Edge] = [(i, j) for i in range(n) for j in range(i + 1, n)]
    else:
        pool = list({norm_edge(u, v) for u, v in candidate_edges})

    weighted = sorted(
        ((dist(points[u], points[v]), u, v) for u, v in pool),
        key=lambda x: x[0],
    )

    selected: List[Edge] = []
    total_w = 0.0
    for w, u, v in weighted:
        pu, pv = points[u], points[v]
        crosses = False
        for a, b in selected:
            if a == u or a == v or b == u or b == v:
                continue
            if _segs_properly_intersect_scaled(pu, pv, points[a], points[b]):
                crosses = True
                break
        if not crosses:
            selected.append((u, v))
            total_w += w
            if len(selected) == target_edges:
                break

    return selected, total_w


def lensgraft_mwt_greedy(
    points: Sequence[Point],
    passes: Sequence[float] = (240.0, 215.0),
    deg_cap: int = 40,
) -> Tuple[List[Edge], float]:
    """
    MWT lensGraft Greedy (TECHNICAL_REPORT.md §2.3):
    Runs Greedy Triangulation restricted to 2-Pass lensGraft edges.
    """
    cand = lensgraft_2d(points, passes=passes, deg_cap=deg_cap)
    return greedy_triangulation(points, candidate_edges=list(cand))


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

    # 6. 1-Pass & 2-Pass lensGraft (240 deg -> 215 deg)
    t4 = time.perf_counter()
    lg1_set = lensgraft_2d_pass(points, del_edges, theta_deg=angle_cutoff)
    t_lg1 = time.perf_counter() - t4
    t5 = time.perf_counter()
    lg2_set = lensgraft_2d_pass(points, list(lg1_set), theta_deg=215.0)
    t_lg2 = time.perf_counter() - t5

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
        "lensgraft_2pass_extras": [list(e) for e in sorted(lg2_set - del_set)],
        "non_delaunay_tour_edges": [list(e) for e in non_del_opt],
        "comparison": {
            "total_possible": total_possible,
            "delaunay": metric_row(del_set, t_del * 1000.0),
            "lensgraft_1pass": metric_row(lg1_set, (t_del + t_lg1) * 1000.0),
            "lensgraft_2pass": metric_row(lg2_set, (t_del + t_lg1 + t_lg2) * 1000.0),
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
