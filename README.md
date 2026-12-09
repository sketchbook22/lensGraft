# `lensGraft`

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24992310.svg)](https://doi.org/10.5281/zenodo.24992310)

**Sparse Geometric Triangulation Repair for 2D & 3D Euclidean TSP and Minimum-Weight Triangulation**

`lensGraft` is a concise (~10-line), spatial-index-free geometric candidate-set grafting operator on straight-line Euclidean graphs. Starting from a 2D or 3D Delaunay triangulation, **two passes** of the same local angular test recover 99.92%–100.00% of optimal Euclidean TSP edges and 99.78% of exact Minimum-Weight Triangulation (MWT) edges—lying strictly on the Pareto frontier against pure geometric $O(n \log n)$ baselines (`k-NN`, `Quadrant 2/3-NN`, `Fixed Yao-6/8`, `3D Octant 2-NN`).

---

## Algorithm Overview

### 2D `lensGraft` (Empty-Lens Relaxation)
Starting from a geometric graph $G = (V, E)$ (initially the 2D Delaunay triangulation), one pass with angle threshold $\theta \in (180^\circ, 250^\circ]$ adds each non-edge $(u, v) \notin E$ for which there exists an edge $(a, b) \in E$ with $a, b \in N_G(u) \cap N_G(v)$ such that:
1. Segments $\overline{ab}$ and $\overline{uv}$ properly intersect, and
2. $\angle uav + \angle ubv \le \theta$.

Running **two passes** (`240° → 215°`) automatically bridges 2-crossing *Pentagon Fans* and 3-crossing *Z-corridors* without special-case code. With a vertex degree cap $d$, each pass runs in **$O(n \cdot d^3)$** worst-case time (**$O(n)$** for fixed $d$).

### 3D Bipyramid `lensGraft`
Starting from a 3D Delaunay tetrahedralization $T$, two adjacent tetrahedra $(a, b, c, u)$ and $(a, b, c, v)$ sharing interior triangle $\triangle abc$ form a **3D bipyramid**:
* **Pass 1 ($O(|T|)$ over interior faces; $O(n)$ expected for uniform clouds, $O(n^2)$ worst-case):** Graft $(u, v)$ if segment $\overline{uv}$ strictly pierces $\triangle abc$ and $\frac{1}{3}(\angle uav + \angle ubv + \angle ucv) \le \theta_1$ ($\theta_1 \in [95^\circ, 105^\circ]$).
* **Pass 2 ($O(|E| \cdot d^3)$ with degree cap $d$):** Repeat on the resulting graph with $\theta_2 \in [85^\circ, 95^\circ]$.

---

## Key Verified Results

| Domain / Benchmark | Baseline | `2-Pass lensGraft` | Notes |
| --- | --- | --- | --- |
| **2D TSPLIB (40 official maps, `14,048` opt edges)** | `Plain Delaunay`: 103 misses (`99.27%`)<br>`Quadrant 3-NN`: 17 misses (`99.88%`, 14.71 deg) | **`11` misses (`99.922%`, `10.67` deg)** | Strictly dominates pure geometric baselines on the Pareto frontier |
| **3D Exact Certified Optima (`148` maps, `5,180` exact edges)** | `3D Delaunay`: 15 misses (`99.71%`)<br>`3D Octant 2-NN`: 6 misses (`99.88%`) | **`0 / 5,180` misses (`100.000%`, `13.00–14.12` deg)** | Certified via exact 1-tree Branch-and-Bound |
| **3D 3-Regime Sweep (`40,000` edges: Uniform/Clustered/Surface)** | `3D 12-NN`: 296 misses (`99.26%`)<br>`3D Octant 2-NN`: 79 misses (`99.80%`) | **`11` misses (`99.973%`, `13.57` deg)** at `100°→85°`<br>**`3` misses (`99.993%`, `16.34` deg)** at `105°→95°` | `27×–72×` fewer misses than `k-NN`; `7.2×` fewer than `Octant 2-NN` |
| **3D Native C Speed (`n = 10,000`, Clustered)** | `3D k-d Octant 2-NN`: `105.9 ms` (`22.26` deg) | **`100.3 ms` (`20.32` deg)** (1-Pass)<br>**`296.7 ms` (`21.41` deg)** (2-Pass) | Faster & sparser than `3D k-d Octant 2-NN` |
| **Exact MWT (`200` maps, `6,394` exact edges)** | `Plain Delaunay`: 384 misses (`93.99%`) | **`14` misses (`99.781%`)** | `lensGraft Greedy` runs `11×–17×` faster than Full Greedy at `n = 1,000` |

### Honest Limitations & Negative Results
* **LKH-2.0.9 (`MAX_CANDIDATES = 5`, `SUBGRADIENT = YES`):** Multi-seed validation shows stock LKH's `DELAUNAY` (and `DELAUNAY + 4 QUADRANT` under `SUBGRADIENT = NO`) already matches or beats unranked `lensGraft` in LKH's 2D pipeline. `lensGraft` is best suited for **exact solvers (Concorde), 3D candidate generation, MWT, and sparse geometric/GNN-TSP graphs**.
* **High Dimensions (8D–16D) & Non-Euclidean Road Metrics:** Concentration of orthogonality causes empty-lens graphs to densify; plain `k-NN` wins cleanly in 8D+.
* **LMT-Skeleton:** Do not feed an approximate candidate graph into LMT-Skeleton's deletion cascade.

See [TECHNICAL_REPORT.md](TECHNICAL_REPORT.md) and [FINDINGS_WINS.md](FINDINGS_WINS.md) for full details, proofs, and ablation tables.

---

## Repository Contents

* `lensgraft.py` — Python reference implementation
* `lkh_patch/lensgraft_lkh_patch.h` — Standalone C header (`-Wall -Wextra` clean) for optional LKH integration
* `benchmark_tsplib.py`, `benchmark_literature.py`, `lkh_integration.py` — Reproducible benchmark scripts
* `data/` — Official TSPLIB95 benchmark instances (`.tsp`, `.opt.tour`) and pre-computed `tsplib_results.json`
* `figures/` — Publication-ready Pareto and timing figures (`10_*`–`15_*`, PNG & SVG)
* `TECHNICAL_REPORT.md`, `FINDINGS_WINS.md`, `RESEARCH_CHECKLIST.md` — Full documentation
* `LICENSE` (MIT) & `ATTRIBUTIONS.md` — Licensing and third-party dataset/solver credits

---

## Citation & License

Licensed under the [MIT License](LICENSE). Permanently archived on Zenodo: **[DOI: 10.5281/zenodo.24992310](https://doi.org/10.5281/zenodo.24992310)**. See [CITATION.cff](CITATION.cff) for citation metadata and [ATTRIBUTIONS.md](ATTRIBUTIONS.md) for third-party data and solver credits.
