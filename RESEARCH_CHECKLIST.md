# Euclidean TSP Geometry & Grafting Research Checklist

Ordered investigation backlog for sparse candidate-set grafting rules and dot-removal minimal counterexamples.

---

## Checklist

- [x] **1. CorridorSkipGraft** *(Done — Overfit to `pr*` PCB Motif; Not General)*
  - **Goal:** Detect chains of nearly collinear pins bordering a wide-open half-space in $O(n)$ on the Delaunay triangulation and graft start-to-end skip chords—directly targeting the 6–10-crossing PCB corridor skips that account for 75% (6/8) of remaining 40-TSPLIB misses.
  - **In-sample result (4 PCB maps: `pr226`, `pr299`, `pcb1173`, `pr2392`):** Caught 6/6 skips (`7 → 1` miss, `99.976%`) for `+0.49` avg deg.
  - **Out-of-sample reality check (`14,018` unseen edges: 6 unseen PCB TSPLIB maps `fl417/pr439/d493/p654/u724/d1291` + 20 fresh synthetic PCB/corridor maps):** Rescued **0 / 15** unseen misses (`2 → 2` on unseen TSPLIB at `+0.48` deg; `13 → 13` on synthetic at `+0.35` deg), while **`2-Pass (240° → 215°)` alone already hit `99.950%` (only 2 misses / 4,018)** on the 6 unseen PCB TSPLIB maps!
  - **Verdict:** **Drop as a general-purpose pass** — the `176°` pin-row + `140°–150°` leap pattern was overfit to the `pr*` sub-board motif. `2-Pass lensGraft` is cleaner and already generalizes at `99.95%`.

- [x] **2. Minimal Ranking-Inversion Gadgets** *(Done — Discovered 1-Line Ranker Fix!)*
  - **Goal:** Use greedy dot-removal to shrink maps where LKH's 0-iteration 1-tree $\alpha$-ranking (`MAX_CANDIDATES = 5`) ranks 5 decoy edges ahead of an optimal edge down to irreducible `8–12` dot gadgets.
  - **Minimal gadgets:** Found **34** irreducible gadgets across 400 puzzles, shrinking down to **`n = 8` dots** (theoretical min = 7). **100% of the smallest gadgets (`8–9` dots) were 2-cluster bridges**: `94.1%` dropped a true Delaunay edge, with `9.62/10` decoys being shorter intra-cluster edges and **`2.88/10` (~30%) being grafted (non-Delaunay) intra-cluster chords**—directly explaining why `LKH_2pass` lost to `LKH_1pass` on `clustered_10000`.
  - **Fix discovered:** Applying a light **non-Delaunay graft penalty** (`1.25×α + 0.05d`) + **`α / √d`** scaling cut `MAX_CAND = 5` ranking inversions by **-22% to -25% on 19 official TSPLIB maps** (`32 → 24–25` dropped) and **-44% on 200 2-cluster maps** (`34 → 19` dropped).

- [x] **3. Minimal 2-Opt / 3-Opt Trap Gadgets** *(Done — Irreducible Down to `n = 5` and `n = 7`!)*
  - **Goal:** Shrink natural 2-opt and 3-opt local-minimum failures to irreducible `5–10` dot trap gadgets.
  - **2-Opt Traps (90 shrunk traps):** Shrink all the way down to **`n = 5` dots** (`67/90` = 74%, worst gap **`+7.57%`**, avg `+2.63%`)! Every 5-dot trap is a single-vertex relocation (`Or-opt` / 3-opt: `90/90` escaped by 3-opt). **`89/90` (98.9%)** have all escape edges already in Plain Delaunay.
  - **3-Opt Traps (30 shrunk traps):** Shrink all the way down to **`n = 7` dots** (`11/30` = 37%, `n = 8`: `13/30`, worst gap **`+3.91%`**, avg `+1.58%`)! `26/30` (87%) need a `4-opt` move and `4/30` (13%) need `5-opt`. **`29/30` (96.7%)** have all escape edges already in Plain Delaunay.
  - **Takeaway:** 2-opt/3-opt traps are **move-depth bottlenecks**, not missing-edge bottlenecks (`97%–99%` of escape edges are already Delaunay).

- [x] **4. Minimal Fractional Held-Karp LP Gadgets** *(Done — Irreducible Down to the Absolute Min `n = 6`!)*
  - **Goal:** Use dot-removal + exact cutting-plane Subtour Elimination LP to find the smallest 2D Euclidean point sets with a strictly fractional Held-Karp lower bound (integrality gap > 0).
  - **Result:** Built an exact pure-Python 2-phase Simplex + cutting-plane Held-Karp LP solver (`300/300` clean solves).
    - **Smallest 2D Euclidean fractional gadget:** **`n = 6` dots** (the absolute theoretical minimum—for $n \le 5$, the subtour polytope is 100% integral in any metric!).
    - **Exact shape:** Two **nested equilateral triangles** (inner radius 10, outer radius 50) give `HK = 275.8846` vs. `OPT = 279.6007` (**`+1.347%` integrality gap**), with `x = 1.0` on the 3 radial spokes and `x = 0.5` on all 6 triangle edges (an odd 3-spoke cut that no integer tour can cross an odd number of times!).
    - **Rarity & Delaunay link:** `0/260` random/grid `n = 9–10` maps were fractional, while all `23/23` perturbed 3-spoke prisms shrank down to `n = 6`—and **`23/23` (100%)** had every fractional support edge already inside **Plain Delaunay**.

- [x] **5. YaoConeGraft** *(Done — Beats `Q2NN` When Paired With `1-Pass`, Still Loses to `2-Pass lensGraft`)*
  - **Goal:** Adaptive empty-cone grafting (reversing Yao / $\Theta$-graph cone pruning): only query vertices with an empty angular sector $> \phi$ to bridge cluster gaps.
  - **19 TSPLIB (`3,301` edges):** Standalone `Delaunay + YaoCone(≥110°, short3x)` gets `7.08` deg / `15` misses (vs `1-Pass lensGraft` `8.47` deg / `9` misses). `2-Pass + YaoCone` hits **`100.000%` (`0` misses)** at `11.48` deg (`+1.25` deg for the last 2 edges).
  - **15 Clustered Maps (`7,500` edges):** `1-Pass + YaoCone(≥110°)` (`10.70` deg, `7` misses) edges out `Delaunay + Q2NN` (`10.83` deg, `8` misses), but **`2-Pass lensGraft` alone (`11.38` deg, `2` misses, 0 spatial queries)** still wins easily.
  - **10 Hard PCB TSPLIB Maps (`8,108` edges):** `2-Pass` (`10.45` deg, `9` misses) → **`2-Pass + YaoCone(≥110°, short3x)` (`11.88` deg, `5` misses, `99.938%`)** — rescues `4/9` misses (including **`pr2392`: `2 → 0` misses** and `pr299`: `3 → 1`), though it does not always reach 0 misses (`5` left on PCBs, `2` on clustered maps).
  - **Verdict:** Good **max-recall / exact-solver** combo (`2-Pass + YaoCone` hits `0` misses on 19 standard TSPLIB + `0` misses on `pr2392` for `+1.3–1.4` deg), but needs a spatial index (`70–80%` of nodes queried); pure `2-Pass lensGraft` remains the leaner, faster default.
  - **Follow-up (Completed & Stress-Tested on `80,000` Edges: `1,000` maps × `n = 80`, Uniform/Clustered/PCB/Grid):**
    - **Big Win — Zero k-d Tree Needed:** Across all `80,000` edges, **`2-HOP LOCAL Yao(110°, short3x)`** (pure $O(n)$ graph-local 2-hop scan inside empty Delaunay wedges) is **100% bit-for-bit identical** to a global k-d tree cone query (`14.50` deg, `55` misses, `99.931%` vs `2-Pass` `82` misses) — AND beats loosening `2-Pass (245° → 240°)` at the exact same degree (`14.48` deg, `63` misses), rescuing **`13` PCB corridor misses** (`62 → 49`) that `2-Pass` alone cannot reach! `2P(225°) + 2-HOP Yao(110°)` hits **`48` misses / `80,000` (`99.940%`)** at `15.13` deg.
    - **Honest Reality Check on Tighter Gates:** Gating at `gap ≥ 180°, aspect ≥ 6–8` looked great on 19 TSPLIB (`2` misses), but on `80,000` edges it lost `21/27` of YaoCone's PCB rescues (`76` misses at `13.34` deg — beaten by simply loosening `2-Pass` to `240° → 225°`, `71` misses at `13.32` deg). Keep **`gap ≥ 110°`** with **2-hop local search** (no k-d tree, pure $O(n)$) for max-recall PCB/exact-solver mode!

- [x] **6. Steiner Trees / Minimum-Weight Triangulation** *(Done — `lensGraft` Transfers Directly to NP-Hard MWT!)*
  - **Goal:** Apply exact solver + Delaunay + `lensGraft` to Minimum-Weight Triangulation (MWT) and Euclidean Steiner Trees.
  - **Exact MWT (150 random `n = 9` maps, `2,735` MWT edges):** Plain Delaunay misses **`175`** (`93.60%` recall). **`1-Pass lensGraft (≤ 240°)`** cuts misses to **`40`** (`98.54%`), and **`2-Pass lensGraft (240° → 215°)`** cuts misses to **`16`** (**`99.41%` recall — rescuing `90.9%` of all non-Delaunay MWT edges!**).
  - **Angle law holds identically:** Across all 175 non-Delaunay MWT edges, global $\max_L + \max_R$ had **median `191.4°`**, **90th percentile `215.1°`**, and **max `244.6°`** (`0` edges above `245°`!).
  - **Steiner Trees (ESMT):** Direct terminal-to-terminal edges are always in the Euclidean MST ($\subseteq$ Plain Delaunay), so `lensGraft` isn't needed there—MWT is the real cross-domain match.
  - **Follow-up (Completed — Exact MWT + `n = 1,000` Scaling vs. Diamond Test & LMT-Skeleton):**
    - **4-Regime Exact MWT (`200` maps × `n = 14`, Uniform/Clustered/Grid/Strip = `6,394` MWT edges):** `Plain Delaunay` misses `384` (`93.994%`), `1-Pass lensGraft` misses `74` (`98.843%`), **`2-Pass lensGraft (240° → 215°)`** misses only **`14` (`99.781%`, 96.4% rescued, 100% exact on `186/200` maps!)** and `lensGraft Greedy` lands within **`+0.174%`** of provable exact MWT (vs. `Plain Delaunay` `+2.285%` and `Delaunay + Flips` `+0.432%`).
    - **Critical LMT-Skeleton caveat:** Never feed an approximate candidate graph into LMT-Skeleton's deletion cascade — those `14` missing edges trigger a domino cascade (`14 → 626` misses, `90.2%`).
    - **`n = 1,000` Scaling vs. `Diamond Test (π/4.6)` & `Full O(n²) Greedy`:** On **Strip/PCB**, `Diamond Test` explodes with $n$ (`32.5` deg at `n=200` → `42.6` at `n=500` → **`56.64` deg** in `477.7 ms` at `n=1000`), while **`2-Pass lensGraft`** stays flat at **`15.30` deg** in **`8.5 ms`** (**`56×` faster, `3.7×` sparser**). **`lensGraft Greedy`** finishes 100% complete triangulations **`11×–17×` faster** than `Full Greedy` (`~90 ms` vs `969–1,589 ms`), hitting **`+0.006%` of Full Greedy on Clustered** (`6188.1` vs `6187.7`) and **`+0.31%` on Uniform**.

- [x] **7. 2-Hop MST Shortcut Graft** *(Done — Strictly Dominated by Simply Bumping $k$-NN)*
  - **Goal:** Test coordinate-free 2-hop MST $\alpha$-shortcut grafting across 3D, 8D, and non-Euclidean road-network metrics (120 exact Held-Karp `n = 12` maps per regime = `4,320` optimal edges).
  - **Result:** Strictly dominated by simply bumping $k$-NN by +1 in **every single regime**:
    - `3D`: `4-NN` (`5.10` deg, `52` misses) crushes `3-NN + MST-2Hop` (`4.83` deg, `107` misses); `5-NN` (`6.26` deg, `28` misses) obliterates `MST + 2&3-Hop` (`6.17` deg, `194` misses).
    - `8D`: `4-NN` (`5.17` deg, `65` misses) beats `3-NN + MST-2Hop` (`5.40` deg, `110` misses); `5-NN` (`6.27` deg, `29` misses) beats `4-NN + MST-2Hop` (`6.15` deg, `61` misses).
    - `RoadMetric`: `4-NN` (`5.30` deg, `74` misses) beats `3-NN + MST-2Hop` (`5.07` deg, `114` misses).
  - **Verdict:** **Drop.** Because an MST has avg degree ~2, MST-hop shortcuts are too sparse/unstructured to compete with $k$-NN in any dimension.

- [x] **8. 3D Euclidean TSP Non-Delaunay Gadgets** *(Done — Huge 3D Discovery Validated on 35,000 Edges!)*
  - **Goal:** Run 3D Delaunay tetrahedralization + dot-removal + 3D Bipyramid `lensGraft` on 3D point clouds (`1,000` maps × `n = 35` = **`35,000` 3D optimal edges**, half uniform + half 3D clustered).
  - **Result (`40` non-Delaunay 3D misses out of `35,000`):**
    - **`37 / 40` (92.5%)** of all non-Delaunay 3D optimal edges are **1-triangle-piercing 3D Bipyramids** (only `3 / 40` pierce 2 triangles).
    - **Razor-sharp 3D angle law:** Across all 37 bipyramid misses, `mean(∠uav, ∠ubv, ∠ucv)` has **median `87.8°`**, **p90 `98.3°`**, and **max `104.4°`** (`0` misses above `105°`!).
    - **`3D Delaunay alone`**: `10.71` deg, `40` misses (`99.886%`).
    - **`+ 3D Bipyramid (mean ≤ 95°)`**: `12.14` deg (`+1.43`), **`9` misses** (`99.974%`, **77.5% rescued**) — vs `3D 10-NN` (`12.35` deg, **`131` misses** = 14.6× worse!).
    - **`+ 3D Bipyramid (mean ≤ 100°)`**: `12.79` deg (`+2.08`), **`5` misses** (`99.986%`, **87.5% rescued**) — matches `3D 16-NN` (`19.49` deg, `5` misses) with **`-6.70` fewer deg (34% sparser)**!
    - **`+ 3D Bipyramid (mean ≤ 105°)`**: `13.32` deg (`+2.61`), **`3` misses** (`99.991%`, **92.5% rescued**) — vs `3D 12-NN` (`14.74` deg, **`61` misses** = 20× worse!).
    - **`2-Pass 3D Bipyramid (100° → 85°)`**: **`12.95` deg (`+0.16` over 1-Pass!), `3` misses (`99.991%`)** — leaner than `1-Pass ≤ 105°`!
    - **`2-Pass 3D Bipyramid (105° → 95°)`**: **`14.38` deg, `1` miss / `35,000` (`99.997%`, `39/40 = 97.5%` rescued!!)** — 61× fewer misses than `3D 12-NN` (`14.74` deg, `61` misses). Best-in-class pure geometric 3D candidate generator!
    - **Minimal 3D gadgets:** Shrink down to **`n = 7` dots** (1-face bipyramids).

- [x] **9. DiamondGraft & Triangulation-Free 3D/8D/Road-Metric Grafting** *(Done — Good 2D Angle-Free Runner-Up, Dominated by `k-NN` in 8D & Road Metrics)*
  - **Goal:** Test angle-free, coordinate-free `DiamondGraft` ($\frac{|uv|+|ab|}{\max(|ua|+|vb|,|ub|+|va|)} \le r$ with detour filter) and triangulation-free common-neighbor `lensGraft` across **2D TSPLIB**, **3D (`14,000` edges)**, **8D (`14,000` edges)**, and **Non-Euclidean Road Networks (`14,000` edges)**.
  - **2D Official TSPLIB (`19` maps, `3,303` edges):** On `Plain Delaunay` (`5.76` deg, `24` misses), **`Del + 1-Pass Diamond (r ≤ 1.25)`** hits `7.58` deg / `12` misses (`99.637%`), and **`Del + 2-Pass Diamond (1.25 → 1.15)`** hits `10.13` deg / **`5` misses (`99.849%`)** — beating `Q2NN` (`9.88` deg, `16` misses), though still behind `2-Pass lensGraft` (`10.23` deg, `2` misses).
  - **3D Triangulation-Free (`400` maps × `n = 35` = `14,000` edges, 200 uniform + 200 clustered):**
    - `Oct1NN + K22 lensGraft (210°)` (`14.11` deg, `28` misses, `99.800%`) and `Oct1NN + DiamondGraft (r ≤ 1.10)` (`13.54` deg, `36` misses, `99.743%`) both **crush `3D 12-NN`** (`14.68` deg, `93` misses) and roughly tie `3D Octant 2-NN` (`13.64` deg, `27` misses)—with zero triangulation!
    - However, `3D 8-NN + graft` fails (`156` misses) because `8-NN` lacks inter-cluster bridges, and **`3D Delaunay + Piercing Bipyramid lensGraft`** (`13.35` deg, **`2` misses**, `99.986%`; `2-Pass`: **`0` misses**) still wins by **13×** over every triangulation-free 3D method.
  - **8D Euclidean (`14,000` edges):** Strictly dominated by `k-NN` — `8D 12-NN` (`14.92` deg, `79` misses) and `8D 14-NN` (`17.29` deg, `39` misses) crush `8D 8-NN + K22 lensGraft` (`16.76` deg, `161` misses) and `8D 8-NN + DiamondGraft` (`17.26` deg, `157` misses).
  - **Non-Euclidean Road Networks (`14,000` edges):** Strictly dominated by `k-NN` — `Road 6-NN` (`7.42` deg, `403` misses) beats `Road 5-NN + 2-Pass DiamondGraft` (`7.33` deg, `490` misses) and `Road 5-NN + MetricCos lensGraft` (`7.26` deg, `493` misses).
  - **Verdict:** **Core insight confirmed** — `lensGraft` / `DiamondGraft` are *space-filling triangulation repair* operators, not `k-NN` replacements. They shine on 2D/3D Delaunay (and directional `Octant 1-NN`), whereas in 8D and non-Euclidean road graphs, bumping `k-NN` wins cleanly.
  - **Follow-up (Completed — Extra Dimensions 4D, 8D, 16D: `alpha-RNG`, `Gabriel-Prune`, `Orthant-NN` + `lensGraft`, `10,500` edges per dim):**
    - **4D (The Exact Tipping Point):** `4D Gabriel-Prune (block > 110°)` (`12.30` deg, `78` misses, `49` clustered) edges out `4D 10-NN` (`12.36` deg, `87` misses, `80` clustered), and **`4D Orthant 1-NN + EmptyLens (≤ 105°)`** (`15.97` deg, `29` misses, `18` clustered) beats `4D 12-NN` (`14.74` deg, `44` misses, `40` clustered) without needing 4D Delaunay.
    - **8D & 16D (Curse of Dimensionality Wins):** Because high-D vectors concentrate near orthogonality ($\sim 90^\circ$), Gabriel / empty-lens graphs blow up toward the complete graph (`7.8` deg in 4D → `15.4` in 8D → `25.8` in 16D), while DiskANN/Vamana `alpha-RNG` prunes too many short TSP edges (built for long-range ANN routing, not short TSP cycles). Plain **`k-NN`** wins cleanly in 8D+ (`16-NN`: `19.6` deg, `7–16` misses vs `alpha-RNG + EmptyLens`: `19.8–27.7` deg, `28–115` misses).

---

## Findings Log

*(Updated as each item is investigated.)*
