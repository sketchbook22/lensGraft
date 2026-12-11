#!/usr/bin/env python3
"""
Full External Benchmark Suite Runner (operates on benchmarks/data/, gitignored).

Separate from `reproduce.py` (which runs on the small bundled `data/` folder).
Supports:
  - 2D TSPLIB (.tsp + .opt.tour) in benchmarks/data/tsplib/
  - 3D Stanford (.ply) with ground-truth mesh face-edge recall
  - 3D RCSB PDB (.pdb) with ground-truth sequential C-alpha backbone (i -> i+1) recall
  - Split timers (dt_ms, lg1p_ms, lg2p_ms) + matched-degree k-NN baseline
    (scipy.spatial.KDTree when installed, pure-Python fallback otherwise)
  - 1 untimed warm-up pass + 5-run 20% trimmed mean (or median)

Usage:
    python3 benchmarks/run_full_benchmarks.py
    python3 benchmarks/run_full_benchmarks.py --max-n 1000 --max-n-3d 3000 --runs 5 --stat median
"""

from __future__ import annotations

import argparse
import json
import math
import os
import random
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Set, Tuple, TypeVar

# Enforce strict single-threaded execution for fair timing comparisons
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lensgraft import (
    Edge,
    Point,
    Point3D,
    angle_at_3d,
    delaunay_tetrahedralization_3d,
    delaunay_triangulation,
    dist,
    dist3d,
    load_opt_tour_file,
    load_tsplib_file,
    norm_edge,
    segment_pierces_triangle_3d,
    tour_edges,
)
from lensgraft_c import lensgraft_2d_pass_fast, lensgraft_3d_pass_fast

DATA_ROOT = Path(__file__).resolve().parent / "data"

try:
    from scipy.spatial import Delaunay as _ScipyDelaunay  # type: ignore
    from scipy.spatial import KDTree as _ScipyKDTree  # type: ignore
except ImportError:
    _ScipyDelaunay = None
    _ScipyKDTree = None

T = TypeVar("T")


def _norm_face(i: int, j: int, k: int) -> Tuple[int, int, int]:
    if i > j:
        i, j = j, i
    if j > k:
        j, k = k, j
    if i > j:
        i, j = j, i
    return (i, j, k)


def build_knn_graph(points: Sequence[Sequence[float]], k: int) -> Set[Edge]:
    """Symmetric k-NN graph using scipy.spatial.KDTree (C++) if available, else pure Python."""
    n = len(points)
    k_eff = max(1, min(n - 1, k))
    edges: Set[Edge] = set()
    if _ScipyKDTree is not None:
        tree = _ScipyKDTree(points)
        _, idxs = tree.query(points, k=k_eff + 1, workers=1)
        for i in range(n):
            row = idxs[i]
            for j in row:
                ji = int(j)
                if ji != i:
                    edges.add(norm_edge(i, ji))
        return edges

    dim = len(points[0]) if n > 0 else 2
    for i in range(n):
        pi = points[i]
        if dim == 2:
            dlist = sorted((dist((pi[0], pi[1]), (points[j][0], points[j][1])), j) for j in range(n) if j != i)
        else:
            dlist = sorted(
                (dist3d((pi[0], pi[1], pi[2]), (points[j][0], points[j][1], points[j][2])), j)
                for j in range(n) if j != i
            )
        for _, j in dlist[:k_eff]:
            edges.add(norm_edge(i, j))
    return edges


def build_2d_delaunay(points: Sequence[Point]) -> List[Edge]:
    if _ScipyDelaunay is not None:
        tri = _ScipyDelaunay(points)
        edge_set: Set[Edge] = set()
        for a, b, c in tri.simplices:
            ia, ib, ic = int(a), int(b), int(c)
            edge_set.add(norm_edge(ia, ib))
            edge_set.add(norm_edge(ib, ic))
            edge_set.add(norm_edge(ic, ia))
        return sorted(edge_set)
    del_edges, _ = delaunay_triangulation(points)
    return del_edges


def build_3d_delaunay(points: Sequence[Point3D]) -> Tuple[Set[Edge], List[Tuple[int, int, int, int]]]:
    if _ScipyDelaunay is not None:
        tri = _ScipyDelaunay(points)
        tets = [(int(s[0]), int(s[1]), int(s[2]), int(s[3])) for s in tri.simplices]
        del_set: Set[Edge] = set()
        for a, b, c, d in tets:
            for u, v in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d)):
                del_set.add(norm_edge(u, v))
        return del_set, tets
    del_edges, tets = delaunay_tetrahedralization_3d(points)
    return set(del_edges), tets


def bipyramid_pass1(
    points: Sequence[Point3D],
    del_set: Set[Edge],
    tets: Sequence[Tuple[int, int, int, int]],
    theta1: float = 100.0,
) -> Set[Edge]:
    face_to_poles: Dict[Tuple[int, int, int], List[int]] = defaultdict(list)
    for a, b, c, d in tets:
        face_to_poles[_norm_face(a, b, c)].append(d)
        face_to_poles[_norm_face(a, b, d)].append(c)
        face_to_poles[_norm_face(a, c, d)].append(b)
        face_to_poles[_norm_face(b, c, d)].append(a)

    p1_set = set(del_set)
    for (a, b, c), poles in face_to_poles.items():
        if len(poles) != 2:
            continue
        u, v = poles[0], poles[1]
        e = norm_edge(u, v)
        if e in p1_set:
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
            p1_set.add(e)
    return p1_set


def agg_times(times_ms: List[float], stat: str = "trimmed_mean") -> float:
    s = sorted(times_ms)
    if stat == "trimmed_mean" and len(s) >= 3:
        return sum(s[1:-1]) / (len(s) - 2)
    return statistics.median(s)


def time_fn(fn: Callable[[], T], runs: int = 5, stat: str = "trimmed_mean") -> Tuple[T, float]:
    times_ms: List[float] = []
    result: Optional[T] = None
    for _ in range(max(1, runs)):
        t0 = time.perf_counter()
        result = fn()
        times_ms.append((time.perf_counter() - t0) * 1000.0)
    assert result is not None
    return result, agg_times(times_ms, stat=stat)


def warmup_kernels() -> None:
    """Run 1 untimed warm-up pass on 50 dummy 2D/3D points to eliminate cold-start jitter."""
    rng = random.Random(0)
    pts2 = [(rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0)) for _ in range(50)]
    del2 = build_2d_delaunay(pts2)
    p1 = lensgraft_2d_pass_fast(pts2, del2, theta_deg=240.0)
    lensgraft_2d_pass_fast(pts2, list(p1), theta_deg=215.0)
    build_knn_graph(pts2, 10)

    pts3 = [(rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0)) for _ in range(50)]
    del3, tets3 = build_3d_delaunay(pts3)
    p1_3 = bipyramid_pass1(pts3, del3, tets3, theta1=100.0)
    lensgraft_3d_pass_fast(pts3, list(p1_3), theta_deg=85.0)
    build_knn_graph(pts3, 15)


def load_ply_ascii_with_edges(path: Path) -> Tuple[List[Point3D], Set[Edge]]:
    """Load ASCII .ply vertices and mesh face edges."""
    pts: List[Point3D] = []
    face_edges: Set[Edge] = set()
    vertex_count = 0
    face_count = 0
    in_header = True
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = raw.strip()
            if in_header:
                if line.startswith("element vertex"):
                    vertex_count = int(line.split()[-1])
                elif line.startswith("element face"):
                    face_count = int(line.split()[-1])
                elif line == "end_header":
                    in_header = False
                continue
            parts = line.split()
            if len(pts) < vertex_count:
                if len(parts) >= 3:
                    try:
                        pts.append((float(parts[0]), float(parts[1]), float(parts[2])))
                    except ValueError:
                        return [], set()
            elif face_count > 0:
                if len(parts) >= 4:
                    try:
                        k = int(parts[0])
                        idx = [int(x) for x in parts[1 : 1 + k]]
                        for i in range(k):
                            u, v = idx[i], idx[(i + 1) % k]
                            if u != v:
                                face_edges.add(norm_edge(u, v))
                    except ValueError:
                        pass
                face_count -= 1
                if face_count <= 0:
                    break
    return pts, face_edges


def load_pdb_3d_with_backbone(path: Path) -> Tuple[List[Point3D], Set[Edge]]:
    """Load PDB C-alpha atoms and sequential backbone edges (i -> i+1 within same chain)."""
    pts: List[Point3D] = []
    chains: List[str] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[12:16].strip() != "CA":
            continue
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            chain = line[21:22]
            pts.append((x, y, z))
            chains.append(chain)
        except ValueError:
            continue
    backbone: Set[Edge] = set()
    for i in range(len(pts) - 1):
        if chains[i] == chains[i + 1]:
            backbone.add((i, i + 1))
    return pts, backbone


def subsample_with_edges(
    pts: List[Point3D],
    gt_edges: Set[Edge],
    max_n: int,
    contiguous: bool = False,
) -> Tuple[List[Point3D], Set[Edge]]:
    """Subsample point cloud to max_n (0 = no subsampling) and remap ground-truth edges."""
    if max_n <= 0 or len(pts) <= max_n:
        return pts, gt_edges
    if contiguous:
        keep = list(range(max_n))
    else:
        adj: Dict[int, List[int]] = defaultdict(list)
        for u, v in gt_edges:
            adj[u].append(v)
            adj[v].append(u)
        if adj:
            start = next(iter(adj))
            visited: List[int] = [start]
            seen: Set[int] = {start}
            head = 0
            while len(visited) < max_n and head < len(visited):
                cur = visited[head]
                head += 1
                for nb in adj[cur]:
                    if nb not in seen:
                        seen.add(nb)
                        visited.append(nb)
                        if len(visited) >= max_n:
                            break
            keep = visited
        else:
            rng = random.Random(42)
            keep = rng.sample(range(len(pts)), max_n)

    remap = {old: new for new, old in enumerate(keep)}
    sub_pts = [pts[old] for old in keep]
    sub_edges = {
        norm_edge(remap[u], remap[v])
        for u, v in gt_edges
        if u in remap and v in remap
    }
    return sub_pts, sub_edges


def run_2d_external(max_n: int, runs: int = 5, stat: str = "trimmed_mean") -> List[Dict[str, object]]:
    tsp_dir = DATA_ROOT / "tsplib"
    if not tsp_dir.exists():
        print("No benchmarks/data/tsplib/ found. Run: python3 benchmarks/fetch_data.py --group tsplib")
        return []

    sub_label = "no limit" if max_n <= 0 else f"n <= {max_n}"
    knn_backend = "scipy.KDTree" if _ScipyKDTree is not None else "pure-Python"
    print(f"=== Full External 2D TSPLIB ({sub_label}; {runs}-run {stat}; incremental stage ms; k-NN: {knn_backend}) ===")
    print(
        f"{'Instance':<10} {'n':>5} | "
        f"{'DT deg':>6} {'miss':>4} {'dt_ms':>6} | "
        f"{'LG2P deg':>8} {'miss':>4} {'+p1_ms':>6} {'+p2_ms':>6} {'tot_ms':>6} | "
        f"{'kNN deg':>7} {'miss':>4} {'ms':>6}"
    )
    print("-" * 103)
    rows: List[Dict[str, object]] = []
    for tsp_path in sorted(tsp_dir.glob("*.tsp")):
        tour_path = tsp_path.with_suffix(".opt.tour")
        if not tour_path.exists():
            continue
        name, pts = load_tsplib_file(tsp_path)
        n = len(pts)
        if n == 0 or (max_n > 0 and n > max_n):
            continue

        del_edges, dt_ms = time_fn(lambda: build_2d_delaunay(pts), runs=runs, stat=stat)
        del_set = set(del_edges)
        p1_set, p1_ms = time_fn(lambda: lensgraft_2d_pass_fast(pts, del_edges, theta_deg=240.0), runs=runs, stat=stat)
        p1_list = list(p1_set)
        p2_set, p2_ms = time_fn(lambda: lensgraft_2d_pass_fast(pts, p1_list, theta_deg=215.0), runs=runs, stat=stat)

        d_del = 2.0 * len(del_set) / n
        d_p2 = 2.0 * len(p2_set) / n
        k_match = max(1, min(n - 1, int(round(d_p2))))
        knn_set, knn_ms = time_fn(lambda: build_knn_graph(pts, k_match), runs=runs, stat=stat)
        d_knn = 2.0 * len(knn_set) / n

        opt_set = set(tour_edges(load_opt_tour_file(tour_path)))
        m_del = len(opt_set - del_set)
        m_p2 = len(opt_set - p2_set)
        m_knn = len(opt_set - knn_set)

        tot_ms = dt_ms + p1_ms + p2_ms
        print(
            f"{name:<10} {n:>5} | "
            f"{d_del:>6.2f} {m_del:>4} {dt_ms:>6.1f} | "
            f"{d_p2:>8.2f} {m_p2:>4} {p1_ms:>6.1f} {p2_ms:>6.1f} {tot_ms:>6.1f} | "
            f"{d_knn:>7.2f} {m_knn:>4} {knn_ms:>6.1f}"
        )
        rows.append({
            "name": name, "n": n,
            "dt_deg": round(d_del, 3), "dt_miss": m_del, "dt_ms": round(dt_ms, 2),
            "lg2p_deg": round(d_p2, 3), "lg2p_miss": m_p2,
            "pass1_ms_incremental": round(p1_ms, 2),
            "pass2_ms_incremental": round(p2_ms, 2),
            "total_ms": round(tot_ms, 2),
            "knn_k": k_match, "knn_deg": round(d_knn, 3), "knn_miss": m_knn, "knn_ms": round(knn_ms, 2),
        })
    return rows


def run_3d_external(max_n_3d: int, runs: int = 5, stat: str = "trimmed_mean") -> List[Dict[str, object]]:
    del_backend = "scipy.Delaunay" if _ScipyDelaunay is not None else "pure-Python BW"
    knn_backend = "scipy.KDTree" if _ScipyKDTree is not None else "pure-Python"
    sub_label = "no subsampling" if max_n_3d <= 0 else f"<= {max_n_3d} pts"
    print(f"\n=== Full External 3D Clouds ({sub_label}; {runs}-run {stat}; incremental stage ms; DT: {del_backend}, k-NN: {knn_backend}) ===")
    print(
        f"{'Dataset':<22} {'n':>5} {'GT_E':>6} | "
        f"{'DT3D%':>6} {'dt_ms':>6} | "
        f"{'LG1P%':>6} {'+p1_ms':>6} | "
        f"{'LG2P%':>6} {'deg':>5} {'+p2_ms':>6} {'tot_ms':>6} | "
        f"{'kNN%':>6} {'deg':>5} {'ms':>6}"
    )
    print("-" * 121)

    rows: List[Dict[str, object]] = []
    targets: List[Tuple[Path, str]] = []
    for grp in ("stanford", "pdb"):
        d = DATA_ROOT / grp
        if d.exists():
            for p in sorted(d.iterdir()):
                if p.is_file():
                    targets.append((p, grp))

    for path, grp in targets:
        if grp == "stanford" and path.suffix.lower() == ".ply":
            pts, gt_edges = load_ply_ascii_with_edges(path)
            pts, gt_edges = subsample_with_edges(pts, gt_edges, max_n_3d, contiguous=False)
        elif grp == "pdb" and path.suffix.lower() == ".pdb":
            pts, gt_edges = load_pdb_3d_with_backbone(path)
            pts, gt_edges = subsample_with_edges(pts, gt_edges, max_n_3d, contiguous=True)
        else:
            continue

        n = len(pts)
        if n < 5 or not gt_edges:
            continue

        (del_set, tets), dt_ms = time_fn(lambda: build_3d_delaunay(pts), runs=runs, stat=stat)
        p1_set, p1_ms = time_fn(lambda: bipyramid_pass1(pts, del_set, tets, theta1=100.0), runs=runs, stat=stat)
        p1_list = list(p1_set)
        p2_set, p2_ms = time_fn(lambda: lensgraft_3d_pass_fast(pts, p1_list, theta_deg=85.0), runs=runs, stat=stat)

        d_dt = 2.0 * len(del_set) / n
        d_p1 = 2.0 * len(p1_set) / n
        d_p2 = 2.0 * len(p2_set) / n

        k_match = max(1, min(n - 1, int(round(d_p2))))
        knn_set, knn_ms = time_fn(lambda: build_knn_graph(pts, k_match), runs=runs, stat=stat)
        d_knn = 2.0 * len(knn_set) / n

        gt_n = len(gt_edges)
        r_dt = 100.0 * len(gt_edges & del_set) / gt_n
        r_p1 = 100.0 * len(gt_edges & p1_set) / gt_n
        r_p2 = 100.0 * len(gt_edges & p2_set) / gt_n
        r_knn = 100.0 * len(gt_edges & knn_set) / gt_n

        tot_ms = dt_ms + p1_ms + p2_ms
        label = f"{grp}/{path.name}"[:22]
        print(
            f"{label:<22} {n:>5} {gt_n:>6} | "
            f"{r_dt:>5.2f}% {dt_ms:>6.1f} | "
            f"{r_p1:>5.2f}% {p1_ms:>6.1f} | "
            f"{r_p2:>5.2f}% {d_p2:>5.1f} {p2_ms:>6.1f} {tot_ms:>6.1f} | "
            f"{r_knn:>5.2f}% {d_knn:>5.1f} {knn_ms:>6.1f}"
        )
        rows.append({
            "dataset": f"{grp}/{path.name}",
            "n": n, "gt_edges": gt_n,
            "dt3d_deg": round(d_dt, 3), "dt3d_recall_pct": round(r_dt, 3), "dt_ms": round(dt_ms, 2),
            "lg1p_deg": round(d_p1, 3), "lg1p_recall_pct": round(r_p1, 3), "pass1_ms_incremental": round(p1_ms, 2),
            "lg2p_deg": round(d_p2, 3), "lg2p_recall_pct": round(r_p2, 3), "pass2_ms_incremental": round(p2_ms, 2),
            "total_ms": round(tot_ms, 2),
            "knn_k": k_match, "knn_deg": round(d_knn, 3), "knn_recall_pct": round(r_knn, 3), "knn_ms": round(knn_ms, 2),
        })
    return rows


def main(argv: Optional[Sequence[str]] = None) -> None:
    parser = argparse.ArgumentParser(description="Run full external 2D/3D benchmarks on benchmarks/data/.")
    parser.add_argument("--max-n", type=int, default=0, help="Max 2D TSPLIB size (default: 0 = no limit)")
    parser.add_argument(
        "--max-n-3d",
        type=int,
        default=0,
        help="Max 3D point cloud size via subsampling (default: 0 = no subsampling)",
    )
    parser.add_argument("--runs", type=int, default=5, help="Timed runs per dataset (default: 5)")
    parser.add_argument(
        "--stat",
        choices=["trimmed_mean", "median"],
        default="trimmed_mean",
        help="Timing aggregation: 20%% trimmed mean (drops min & max) or median (default: trimmed_mean)",
    )
    args = parser.parse_args(argv)

    warmup_kernels()
    rows_2d = run_2d_external(args.max_n, runs=args.runs, stat=args.stat)
    rows_3d = run_3d_external(args.max_n_3d, runs=args.runs, stat=args.stat)

    if rows_2d or rows_3d:
        out = DATA_ROOT / "full_benchmark_results.json"
        out.parent.mkdir(parents=True, exist_ok=True)
        payload = {
            "timing_methodology": {
                "threads": 1,
                "stage_timings": "incremental (dt_ms, +pass1_ms, +pass2_ms) plus cumulative total_ms",
                "warmup_runs": 1,
                "warmup_points": 50,
                "timed_runs": args.runs,
                "stat": args.stat,
            },
            "2d_tsplib": rows_2d,
            "3d_clouds": rows_3d,
        }
        out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"\nSaved full benchmark results to: {out}")


if __name__ == "__main__":
    main()
