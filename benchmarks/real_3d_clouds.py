#!/usr/bin/env python3
"""
Phase 2 Benchmark 2: Real-World & Anisotropic 3D Point Clouds.

Supports loading external .xyz / .obj / .ply point clouds and includes three
built-in realistic 3D geometry regimes:
  1. 3D-Printing Layered Toolpath (anisotropic z-layers + curved contours)
  2. Noisy LiDAR Terrain Scan (2.5D undulating heightfield + sensor noise)
  3. Scanned 3D Torus Surface Shell (curved manifold + Gaussian noise)

Compares 3D Delaunay, 3D 12-NN, 3D Octant 2-NN, and 3D Bipyramid lensGraft
(1-Pass <= 100 deg and 2-Pass 100 -> 85 deg).
"""

from __future__ import annotations

import math
import random
import sys
import time
from pathlib import Path
from typing import List, Sequence, Set, Tuple

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from lensgraft import (
    Edge,
    Point3D,
    delaunay_tetrahedralization_3d,
    dist3d,
    lensgraft_3d_bipyramid,
    norm_edge,
)


def knn_3d(points: Sequence[Point3D], k: int = 12) -> Set[Edge]:
    n = len(points)
    edges: Set[Edge] = set()
    for i in range(n):
        dlist = sorted((dist3d(points[i], points[j]), j) for j in range(n) if j != i)
        for _, j in dlist[:k]:
            edges.add(norm_edge(i, j))
    return edges


def octant_knn_3d(points: Sequence[Point3D], k: int = 2) -> Set[Edge]:
    n = len(points)
    edges: Set[Edge] = set()
    for i in range(n):
        px, py, pz = points[i]
        octs: List[List[Tuple[float, int]]] = [[] for _ in range(8)]
        for j in range(n):
            if i == j:
                continue
            dx, dy, dz = points[j][0] - px, points[j][1] - py, points[j][2] - pz
            o = (0 if dx >= 0 else 1) + (0 if dy >= 0 else 2) + (0 if dz >= 0 else 4)
            octs[o].append((dx * dx + dy * dy + dz * dz, j))
        for olist in octs:
            olist.sort()
            for _, j in olist[:k]:
                edges.add(norm_edge(i, j))
    return edges


def gen_3d_printing_toolpath(n: int = 60, seed: int = 1) -> List[Point3D]:
    rng = random.Random(seed)
    pts: List[Point3D] = []
    layers = 5
    per_layer = n // layers
    for lz in range(layers):
        z = lz * 4.0
        for i in range(per_layer):
            ang = 2.0 * math.pi * i / per_layer
            r = 20.0 + 3.0 * math.sin(3.0 * ang)
            pts.append((r * math.cos(ang) + rng.gauss(0, 0.15),
                        r * math.sin(ang) + rng.gauss(0, 0.15),
                        z + rng.gauss(0, 0.05)))
    return pts


def gen_lidar_terrain(n: int = 60, seed: int = 2) -> List[Point3D]:
    rng = random.Random(seed)
    pts: List[Point3D] = []
    for _ in range(n):
        x = rng.uniform(0.0, 100.0)
        y = rng.uniform(0.0, 100.0)
        z = 8.0 * math.sin(x / 18.0) * math.cos(y / 22.0) + rng.gauss(0, 0.6)
        pts.append((x, y, z))
    return pts


def gen_noisy_torus_scan(n: int = 60, seed: int = 3) -> List[Point3D]:
    rng = random.Random(seed)
    pts: List[Point3D] = []
    R, r = 30.0, 10.0
    for _ in range(n):
        u = rng.uniform(0.0, 2.0 * math.pi)
        v = rng.uniform(0.0, 2.0 * math.pi)
        x = (R + r * math.cos(v)) * math.cos(u) + rng.gauss(0, 0.3)
        y = (R + r * math.cos(v)) * math.sin(u) + rng.gauss(0, 0.3)
        z = r * math.sin(v) + rng.gauss(0, 0.3)
        pts.append((x, y, z))
    return pts


def load_xyz_or_obj(path: Path, max_pts: int = 80) -> List[Point3D]:
    pts: List[Point3D] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        parts = line.strip().split()
        if not parts:
            continue
        if parts[0] == "v" and len(parts) >= 4:
            pts.append((float(parts[1]), float(parts[2]), float(parts[3])))
        elif len(parts) >= 3:
            try:
                pts.append((float(parts[0]), float(parts[1]), float(parts[2])))
            except ValueError:
                continue
    if len(pts) > max_pts:
        rng = random.Random(42)
        pts = rng.sample(pts, max_pts)
    return pts


def run_benchmark() -> None:
    print("=== Phase 2.2: Real-World & Anisotropic 3D Point Clouds ===")
    datasets = [
        ("3D-Print Toolpath", gen_3d_printing_toolpath(60)),
        ("Noisy LiDAR Terrain", gen_lidar_terrain(60)),
        ("Noisy Torus Scan", gen_noisy_torus_scan(60)),
    ]
    if len(sys.argv) > 1:
        p = Path(sys.argv[1])
        datasets.append((p.name, load_xyz_or_obj(p)))

    print(
        f"{'Cloud':<20} {'n':>4} | "
        f"{'DT3D deg':>8} | {'12-NN deg':>9} | {'Oct2NN deg':>10} | "
        f"{'LG3D-1P':>8} | {'LG3D-2P':>8} {'ms':>7}"
    )
    print("-" * 86)

    for label, pts in datasets:
        n = len(pts)
        del_edges, _ = delaunay_tetrahedralization_3d(pts)
        k12 = knn_3d(pts, 12)
        oct2 = octant_knn_3d(pts, 2)

        t0 = time.perf_counter()
        p1 = lensgraft_3d_bipyramid(pts, theta1=100.0, passes=1)
        p2 = lensgraft_3d_bipyramid(pts, theta1=100.0, theta2=85.0, passes=2)
        ms = (time.perf_counter() - t0) * 1000.0

        print(
            f"{label:<20} {n:>4} | "
            f"{2*len(del_edges)/n:>8.2f} | {2*len(k12)/n:>9.2f} | {2*len(oct2)/n:>10.2f} | "
            f"{2*len(p1)/n:>8.2f} | {2*len(p2)/n:>8.2f} {ms:>7.1f}"
        )


if __name__ == "__main__":
    run_benchmark()
