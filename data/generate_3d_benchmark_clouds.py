"""Deterministic generator for the 1,000-map (40,000-edge) 3D synthetic benchmark dataset.

Generates 1,000 3D point clouds of size n = 40 (40,000 total tour edges) across 3 regimes:
  - 400 Uniform 3D clouds      (uniform in [0, 10000]^3)
  - 400 Clustered 3D clouds    (4-8 Gaussian clusters in [0, 10000]^3)
  - 200 3D Surface Shell clouds (points sampled on 3D spherical/ellipsoidal shells)

Writes: data/synthetic_3d_40k_clouds.jsonl.gz
Each line is a JSON object: {"id": "uniform_000", "regime": "uniform", "n": 40, "points": [[x,y,z], ...]}
"""

from __future__ import annotations

import gzip
import json
import math
import random
from pathlib import Path
from typing import List, Tuple

Point3D = Tuple[float, float, float]


def gen_uniform(rng: random.Random, n: int = 40, scale: float = 10000.0) -> List[Point3D]:
    return [
        (round(rng.uniform(0.0, scale), 3),
         round(rng.uniform(0.0, scale), 3),
         round(rng.uniform(0.0, scale), 3))
        for _ in range(n)
    ]


def gen_clustered(rng: random.Random, n: int = 40, scale: float = 10000.0) -> List[Point3D]:
    k = rng.randint(4, 8)
    centers = [
        (rng.uniform(0.1 * scale, 0.9 * scale),
         rng.uniform(0.1 * scale, 0.9 * scale),
         rng.uniform(0.1 * scale, 0.9 * scale))
        for _ in range(k)
    ]
    sigma = 0.06 * scale
    pts: List[Point3D] = []
    for i in range(n):
        cx, cy, cz = centers[i % k]
        x = min(scale, max(0.0, rng.gauss(cx, sigma)))
        y = min(scale, max(0.0, rng.gauss(cy, sigma)))
        z = min(scale, max(0.0, rng.gauss(cz, sigma)))
        pts.append((round(x, 3), round(y, 3), round(z, 3)))
    return pts


def gen_surface_shell(rng: random.Random, n: int = 40, scale: float = 10000.0) -> List[Point3D]:
    """Sample points on a 3D ellipsoidal surface shell with slight radial jitter."""
    cx = cy = cz = 0.5 * scale
    rx = rng.uniform(0.28, 0.45) * scale
    ry = rng.uniform(0.28, 0.45) * scale
    rz = rng.uniform(0.28, 0.45) * scale
    pts: List[Point3D] = []
    for _ in range(n):
        # Uniform direction on unit sphere via Gaussian normalization
        gx, gy, gz = rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)
        norm = math.sqrt(gx * gx + gy * gy + gz * gz) or 1.0
        jitter = rng.uniform(0.98, 1.02)
        x = cx + rx * jitter * (gx / norm)
        y = cy + ry * jitter * (gy / norm)
        z = cz + rz * jitter * (gz / norm)
        pts.append((round(x, 3), round(y, 3), round(z, 3)))
    return pts


def main() -> None:
    rng = random.Random(20261127)
    out_path = Path(__file__).parent / "synthetic_3d_40k_clouds.jsonl.gz"

    counts = {"uniform": 400, "clustered": 400, "surface_shell": 200}
    total_maps = 0
    total_pts = 0

    with gzip.open(out_path, "wt", encoding="utf-8") as f:
        for regime, gen_fn in (
            ("uniform", gen_uniform),
            ("clustered", gen_clustered),
            ("surface_shell", gen_surface_shell),
        ):
            for idx in range(counts[regime]):
                pts = gen_fn(rng, n=40)
                rec = {
                    "id": f"{regime}_{idx:03d}",
                    "regime": regime,
                    "n": len(pts),
                    "points": pts,
                }
                f.write(json.dumps(rec, separators=(",", ":")) + "\n")
                total_maps += 1
                total_pts += len(pts)

    size_kb = out_path.stat().st_size / 1024.0
    print(f"Wrote {out_path} ({total_maps} clouds, {total_pts:,} total points/edges, {size_kb:.1f} KB)")


if __name__ == "__main__":
    main()
