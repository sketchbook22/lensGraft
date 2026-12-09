# `lensGraft`: Sparse Geometric Triangulation Repair for 2D/3D Euclidean TSP and Minimum-Weight Triangulation

**Technical Summary & Experimental Report**  
*Prepared for external review by TSP solver authors and computational geometers.*

---

## Abstract

We present **`lensGraft`**, a concise (~10-line pseudocode), triangulation-free geometric candidate-set grafting operator on straight-line Euclidean graphs. In 2D, `lensGraft` locally approximates the global asymmetric empty-lens graph ($\Theta(u, v) \le \theta$) by adding crossing diagonals across common-neighbor edges whenever $\angle uav + \angle ubv \le \theta$. In 3D, a matching angular bipyramid heuristic grafts piercing edges across shared triangles whenever $\mathrm{mean}(\angle uav, \angle ubv, \angle ucv) \le \theta$. Running **two passes** of the same local operator (`240° → 215°` in 2D; `100° → 85°` or `105° → 95°` in 3D) automatically repairs multi-crossing Delaunay misses (2-crossing Pentagon Fans and 3-crossing Z-corridors) without special-case geometric enumeration or spatial indices.

Across **40 official TSPLIB instances** (`14,048` exact optimal edges), **150 diverse synthetic 2D maps** (`74,955` edges), **148 provably exact 3D instances** (`5,180` certified optimal edges) + **40,000 3D edges** (Uniform, Clustered, and 3D Surface Shells), and **200 exact Minimum-Weight Triangulation (MWT) instances** (`6,394` edges), `2-Pass lensGraft` lies strictly on the Pareto frontier and dominates all tested pure geometric $O(n \log n)$ baselines at matched or higher degree (`Quadrant 2/3-NN`, `Fixed Yao-6/8`, `Delaunay + Q2NN`, `3D k-NN`, and `3D Octant 2-NN`). We also report honest negative results—including multi-seed LKH-2.0.9 validation showing stock LKH's `SUBGRADIENT = YES` and `DELAUNAY + 4 QUADRANT` already match or beat unranked `lensGraft` under `MAX_CANDIDATES = 5`, plus negative results in 8D–16D Euclidean spaces, non-Euclidean road networks, and LMT-Skeleton deletion cascades.

---

## 1. Formal Definitions & Algorithms

### 1.1 Global Asymmetric Empty-Lens Graph & 2D `lensGraft`
For points $P \subset \mathbb{R}^2$ and distinct $u, v \in P$, let $L$ and $R$ denote the open half-planes strictly to the left and right of directed line $\vec{uv}$. Define the **asymmetric empty-lens intrusion**
$$\Theta(u, v) = \max_{x \in P \cap L} \angle uxv + \max_{y \in P \cap R} \angle uyv$$
with $\max \emptyset = 0$, and assign $\Theta(u, v) = 360^\circ$ if any point lies on the open segment $\overline{uv}$. The **global asymmetric empty-lens graph** $G_\theta = \{(u, v) : \Theta(u, v) \le \theta\}$ ($\theta \in [180^\circ, 360^\circ)$) equals the weak Delaunay graph at $\theta = 180^\circ$ and contrasts with symmetric circle-based $\beta$-skeletons (Kirkpatrick & Radke, 1985) by allowing the empty circle to tilt asymmetrically around intrusion depth rather than Order-$k$ Delaunay's intrusion count.

**`lensGraft` (Local Multi-Pass Approximation):** Starting from a geometric graph $G = (V, E)$ (initially the 2D Delaunay triangulation $DT$), one common-neighbor pass with threshold $\theta \in (180^\circ, 250^\circ]$ snapshots $G$ and adds each non-edge $(u, v) \notin E$ for which there exists $(a, b) \in E$ with $a, b \in N_G(u) \cap N_G(v)$ such that:
1. Segments $\overline{ab}$ and $\overline{uv}$ properly intersect, and
2. $\angle uav + \angle ubv \le \theta$.

Note that `lensGraft` is a fast **local heuristic** approximating $G_\theta$ (not identical to $G_\theta$: separating triangles can create false positives if non-incident common neighbors are tested, and $k \ge 4$-crossing chains can require $> 2$ passes). Running Pass 1 (`≤ 240°`, optionally restricted to convex Delaunay quads, termed `LKH_quad` at `≤ 250°`) followed by Pass 2 (`≤ 215°`) on the resulting graph automatically bridges 2-crossing *Pentagon Fans* (two adjacent triangles sharing a hub) and 3-crossing *Z-corridors* (alternating zigzag bars). With a vertex degree cap ($d \le 40$) enforced on both endpoints and common neighbors as an implementation safeguard, each pass runs in **$O(n \cdot d^3)$** worst-case time ($O(n)$ for fixed $d$).

### 1.2 3D Bipyramid `lensGraft`
Let $T$ be the 3D Delaunay tetrahedralization of $P \subset \mathbb{R}^3$. Two adjacent tetrahedra $(a, b, c, u)$ and $(a, b, c, v)$ sharing interior triangle $\triangle abc$ form a **3D bipyramid**. Unlike 2D, 5-point cosphericality in $\mathbb{R}^3$ is not determined by the mean face angle; instead, motivated by the symmetric-pole case ($\angle uav = \angle ubv = \angle ucv = 90^\circ$), we apply the following **angular 3D bipyramid heuristic**:
- **Pass 1 ($O(|T|)$ over interior faces; $O(n)$ expected for uniform point sets, $O(n^2)$ worst-case):** Graft $(u, v)$ if segment $\overline{uv}$ strictly pierces $\triangle abc$ and
  $$\frac{1}{3}\big(\angle uav + \angle ubv + \angle ucv\big) \le \theta_1 \quad (\theta_1 \in [95^\circ, 105^\circ]).$$
- **Pass 2 ($O(|E| \cdot d^3)$ with degree cap):** On the resulting graph, for any triangle $(a, b, c)$ with two common neighbors $u, v$ where $\overline{uv}$ pierces $\triangle abc$, graft $(u, v)$ if the mean face angle is $\le \theta_2$ ($\theta_2 \in [85^\circ, 95^\circ]$).

---

## 2. Main Verified Results

### 2.1 2D TSP Candidate Recall & Speed (40 Official TSPLIB + Out-of-Sample + Native C LKH)

- **40 Official TSPLIB Instances (`14,048` exact optimal edges, coincident-city edges excluded; avg $n = 351$):**
  - `Plain Delaunay`: `5.86` avg deg, `103` misses (`99.267%`)
  - `Quadrant 2-NN`: `10.13` deg, `54` misses (`99.616%`)
  - `Delaunay + Q2NN`: `10.45` deg, `24` misses (`99.829%`)
  - `Quadrant 3-NN`: `14.71` deg, `17` misses (`99.879%`)
  - **`2-Pass lensGraft (240° → 215°)`**: **`10.67` deg, `11` misses (`99.922%`)** — lies strictly on the Pareto frontier and dominates all pure geometric baselines at matched or higher degree (e.g., `Q3NN` at `14.71` deg).
- **6 Unseen PCB TSPLIB Maps (`fl417, pr439, d493, p654, u724, d1291`; `4,018` exact edges):** `9.79` deg, **`2` misses (`99.950%`)**.
- **150 Diverse Synthetic Maps (`74,955` edges across 5 regimes):** `11.19` deg, **`61` misses (`99.919%`, 92.3% of non-Delaunay edges rescued)**—beating explicit 3-tier special cases (`11.38` deg, `63` misses).
- **Native C Build Times on `n = 10,000` (explicitly labeled by implementation & regime):**
  - Standalone C (`-O3`, Walk-BFS Delaunay + sparse adjacency lists, PCB): `2D Delaunay` **`6.3 ms`**, `2-Pass lensGraft` **`38.3 ms`**.
  - Inside LKH-2.0.10 (`CreateDelaunayCandidateSet.c`, including `AddCandidate` overhead): `LKH DELAUNAY` `60 ms` (`0.06s`), `LKH_1pass (≤ 240°)` / `LKH_quad (≤ 250°)` **`80 ms`** (`0.08s`), `LKH_2pass (240° → 215°)` **`120 ms`** (`0.12s`).
  - Solver-based baselines inside LKH-2.0.10 (`n = 10,000`): `LKH POPMUSIC` **`8,870 ms`** (Uniform) / **`9,100 ms`** (Clustered); `LKH ALPHA` **`~115,000 ms`** ($O(n^2)$).
- **LKH-2.0.9 Tour Quality (Multi-Seed Validation):** See §4.2 below—under multi-seed `SUBGRADIENT = YES` and `DELAUNAY + 4 QUADRANT`, stock LKH already matches or outperforms unranked 2D `lensGraft` under `MAX_CANDIDATES = 5` (retracting an earlier single-seed `SUBGRADIENT = NO` observation).
- **Ranking-Inversion Fix (offline 1-tree $\alpha$-ranking study from `n = 8` minimal gadgets):** On `MAX_CANDIDATES = 5`, `~30%` of decoys crowding out true inter-cluster Delaunay bridges were short grafted intra-cluster chords. Scaling non-Delaunay edges by `1.25α + 0.05d` (where $\alpha$ is 1-tree alpha and $d$ is edge length, plus $1/\sqrt{d}$ normalization) reduced dropped optimal edges by **`-22%` to `-25%`** on 19 TSPLIB (`32 → 24–25`) and **`-44%`** on 200 2-cluster maps (`34 → 19`).

### 2.2 3D Bipyramid `lensGraft` (`35k` & `40k` Edges + `n = 10,000` C Speed)
- **3D Miss Structure (`35,000`-edge 2-regime sweep: 500 Uniform + 500 Clustered, `n = 35`):** `37 / 40` (**92.5%**) of all 3D Delaunay misses pierce a single triangle face (`max mean_face_ang = 104.4°`); `2-Pass (105° → 95°)` hits `1` miss / `35,000` (**`99.997%`**). Minimal irreducible 3D non-Delaunay gadgets shrink to `n = 7`.
- **40,000-Edge 3-Regime Pareto (`400` Uniform + `400` Clustered + `200` 3D Surface Shell, `n = 40`; round-half-up):**
  - `3D Delaunay`: `10.66` deg, `52` misses (`99.870%`)
  - `3D 12-NN`: `14.52` deg, `296` misses (`99.260%`) | `3D Octant 2-NN`: `13.91` deg, `79` misses (`99.803%`)
  - **`*2-Pass 3D Bipyramid (100° → 85°)`**: **`13.57` deg, `11` misses (`99.973%`, `0` uniform misses)** — **`27×` fewer misses** than `3D 12-NN` and **`7.2×` fewer** than `3D Octant 2-NN`.
  - **`*2-Pass 3D Bipyramid (105° → 95°)`**: **`16.34` deg, `3` misses / `40,000` (`99.993%`)** — **`72×` fewer misses** than `3D 14-NN` (`215` misses).
  - **Multi-pass diminishing returns:** Pass 3 (`100°→85°→75°`) rescues only 1 extra edge out of `40,000` while nearly doubling build time (`139.8 ms` → `260.8 ms` at `n = 5,000`); Pass 4 rescues `0`. Thus **2 passes** is the empirical diminishing-returns sweet spot in both 2D and 3D.
- **Native C (`-O3`) Build Speed (`n = 10,000`, Clustered 3D):** Walk-BFS `3D Delaunay` (`72.1 ms`, `15.14` deg) + `1-Pass Bipyramid (≤ 100°)` builds in **`100.3 ms`** (`20.32` deg)—**faster and sparser than `3D k-d tree Octant 2-NN`** (`105.9 ms`, `22.26` deg). `2-Pass (100° → 85°)` builds in **`296.7 ms`** (`21.41` deg).
- **End-to-End `Clustered_1000` 3D Proxy Tours (60-kick Candidate-2-Opt ILS):** `3D Del + 2-Pass Bipyramid` (`29,654.8`) beats `k-d 12-NN` (`-1.71%`), `k-d Octant 2-NN` (`-0.98%`), and `3D Delaunay` (`-0.66%`).

### 2.3 Cross-Domain Transfer to NP-Hard Minimum-Weight Triangulation (MWT)
- **Exact MWT (`200` maps × `n = 14`, 4 regimes = `6,394` provably exact MWT edges):** `Plain Delaunay` gets `93.994%` (`384` misses), while **`2-Pass lensGraft (240° → 215°)`** reaches **`99.781%`** (`14` misses, `96.4%` rescued; 100% exact on `186/200` maps). Running Greedy Triangulation restricted to `2-Pass lensGraft` edges (**`lensGraft Greedy`**, always yielding a valid triangulation since `lensGraft` $\supseteq DT$) lands within **`+0.174%`** of exact MWT (vs. `Plain Delaunay` `+2.285%`, `Delaunay + Flips` `+0.432%`).
- **Large-Scale `n = 1,000` Scaling vs. Exact Diamond Test ($\alpha = \pi/4.6$, Das & Joseph 1989 / Drysdale et al. 2001) & Full $O(n^2 \log n)$ Greedy:** Note that the Diamond Test is a **provable exact superset** (`0` misses), whereas `2-Pass lensGraft` is an approximate heuristic. On Strip/PCB maps, `Diamond Test` grows to **`56.64` deg** (`477.7 ms`), whereas **`2-Pass lensGraft`** stays flat at **`15.30` deg** (`8.5 ms` — **`56×` faster, `3.7×` sparser**). `lensGraft Greedy` finishes **`11×–16.8×` faster** than Full Greedy (`88–94 ms` vs. `969–1,589 ms`), landing within **`+0.006%`** on Clustered and **`+0.31%`** on Uniform.
- **LMT-Skeleton Caveat:** Never feed an approximate candidate graph into LMT-Skeleton's deletion cascade (`14 → 626` misses due to domino elimination).

---

## 3. Dimensional Phase Map & Honest Negative Results
- **2D & 3D:** `Delaunay + 2-Pass lensGraft` is best-in-class among pure geometric $O(n \log n)$ generators.
- **4D (Tipping Point):** `4D Gabriel-Prune (block > 110°)` (`12.30` deg, `78` misses vs `10-NN`'s `87`) and `4D Orthant 1-NN + EmptyLens` (`15.97` deg, `29` misses vs `12-NN`'s `44`) still beat `k-NN` on clustered maps without 4D Delaunay.
- **8D–16D & Non-Euclidean Road Metrics (Negative):** High-D concentration of orthogonality ($\sim 90^\circ$) causes empty-lens/Gabriel graphs to blow up toward the complete graph, while DiskANN/Vamana $\alpha$-RNG prunes too many short TSP edges. Plain `k-NN` wins cleanly in 8D+ and non-Euclidean road metrics.
- **Other Ruled-Out Ideas:** `CorridorSkipGraft` (`0/15` out-of-sample), `2-Hop MST Shortcut Graft` (dominated by `k-NN`), `DiamondGraft` (`98.1%` subset of `lensGraft`; rejects near-square `180°–198°` quads where diagonal ratio $\to \sqrt{2}$), `SoftCarving` as LKH ranker.

---

## 4. Rigorous Validation Results (Exact Certification & Multi-Seed LKH-2.0.9)

To avoid overclaiming prior to external review, we ran three strict follow-up validations:

1. **Exact 1-Tree Branch-and-Bound Certification of 3D Recall (`148 / 150` maps certified = `5,180` 100% provably optimal 3D edges, `n = 35`, Uniform/Clustered/Surface):**
   - Although 80-kick ILS had a `2.22%` edge discrepancy vs. the exact optimum (`130/148` exact), **the 3D Bipyramid recall result held 100%**: on provably exact optima, `3D Delaunay` missed `15` edges (`99.710%`), `3D 12-NN` missed `35` (`99.324%`), `3D Octant 2-NN` missed `6` (`99.884%`), and **`1-Pass (≤ 100°)` (`13.00` deg) & `2-Pass (100° → 85°)` (`14.12` deg) achieved `0 / 5,180` misses (`100.000%` recall)**.
2. **Multi-Seed (`5` seeds) LKH-2.0.9 Benchmark with Default `SUBGRADIENT = YES` & `DELAUNAY + 4 QUADRANT` (Honest Negative Result for LKH 2D Patch):**
   - Under default `SUBGRADIENT = YES` (`clustered_2500`, `pcb_2500`, `clustered_10000`, `pcb_10000`, `pcb_1000`, `clustered_1000`), stock `LKH DELAUNAY` already matches `POPMUSIC` within `0.00%–0.03%`, and `LKH_1pass` / `LKH_2pass` yield **no tour-length improvement** (`+0.000%` to `+0.004%`).
   - Under `SUBGRADIENT = NO` (`5s` budget, `5` seeds on `n = 10,000`), stock LKH's built-in `DELAUNAY + EXTRA_CANDIDATES = 4 QUADRANT` (`0.06s` build) achieves `-6.60%` on `clustered_10000` (`5,156,927`) and `-3.97%` on `pcb_10000` (`5,063,586`), essentially tying `POPMUSIC`—whereas `LKH_1pass` / `LKH_2pass` gave `+0.00%` to `+0.27%` (retracting our earlier single-seed `-3.1%` to `-4.1%` LKH claim).
3. **3D `Clustered_1000` (`EUC_3D`) Inside Real LKH-2.0.9 (`5` maps, `MAX_CANDIDATES = 8`, `SUBGRADIENT = NO`):**
   - Supplying `3D Delaunay` via `CANDIDATE_FILE` beats `3D k-d 12-NN` by **`-3.51%`** (`2,792,181` vs. `2,893,828`) and `3D Octant 2-NN` by **`-2.85%`** (`2,874,073`). Adding untrimmed Bipyramid chords under pure distance truncation (`MAX_CAND = 8`, `SUBGRADIENT = NO`) degrades tour length (`+1.84%`) due to intra-cluster ranking inversions—confirming that `lensGraft`'s primary value is as a **high-recall $O(n \log n)$ geometric candidate generator for exact solvers (Concorde), MWT, and sparse neural/GNN TSP**, rather than an unranked drop-in for LKH's `MAX_CAND = 5–8` truncation.
4. **3D Delaunay worst-case complexity:** Empirically $O(n \log n)$ on tested uniform, clustered, and smooth surface clouds (theoretically $O(n \log n)$ expected for uniform random points, Dwyer 1991), but $O(n^2)$ worst-case on adversarial configurations (e.g., two skew lines).

---

## 5. Artifacts & Figures
- **Permanent LKH-2.0.10 C Patch:** [`lkh_patch/lensgraft_lkh_patch.h`](lkh_patch/lensgraft_lkh_patch.h) *(compile-checked with `-Wall -Wextra`, zero warnings)*
- **Figures (`figures/`):**
  - `10_lensgraft_40tsplib_pareto.{png,svg}` — 40-TSPLIB 2D Pareto frontier
  - `11_lensgraft_infographic.{png,svg}` — 2D `lensGraft` 4-panel overview & LKH C patch
  - `12_lensgraft_timing_comparison.{png,svg}` — 2D native C build speed (`n = 10,000`) & Big-O
  - `13_3tier_vs_2pass_infographic.{png,svg}` — Why 10-line 2-Pass replaced explicit 3-Tier
  - `14_3d_bipyramid_pareto.{png,svg}` — 40,000-edge 3D Pareto frontier
  - `15_3d_bipyramid_infographic.{png,svg}` — 3D Bipyramid 4-panel overview & 2D→16D phase map
