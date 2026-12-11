# External Benchmark Datasets (`benchmarks/data/`)

To keep the Git repository lightweight while supporting full-scale 2D and 3D reproducibility:
- **`data/`** (tracked in Git) retains 19 small/medium TSPLIB instances so `python3 -m unittest` and `python3 reproduce.py` work immediately after cloning.
- **`benchmarks/data/`** (gitignored) stores the full external 2D/3D benchmark suite downloaded via `python3 benchmarks/fetch_data.py`.

---

## 1. TSPLIB95 (2D Euclidean TSP)
- **Source:** Gerhard Reinelt, University of Heidelberg — [TSPLIB95](http://comopt.ifi.uni-heidelberg.de/software/TSPLIB95/) / Waterloo TSP Archive
- **License / Terms:** Academic & research benchmark distribution (cite Reinelt, *ORSA Journal on Computing*, 1991).
- **Standard subset (`--group tsplib`):**
  - Classic / PCB / Circuit: `berlin52`, `eil76`, `kroA100`, `ch150`, `pr226`, `a280`, `pr299`, `fl417`, `pr439`, `d493`, `p654`, `u724`, `pcb1173`, `d1291`, `fl1400`, `u1432`, `fl1577`, `d1655`, `pr2392`, `pcb3038`, `fl3795`
- **Large subset (`--group tsplib --include-large`):**
  - `rl5915`, `rl11849`, `usa13509`, `d18512`, `pla33810`, `pla85900`

---

## 2. Waterloo 3D Star TSP
- **Source:** William Cook, University of Waterloo — [3D Star TSP](https://www.math.uwaterloo.ca/tsp/star/)
- **License / Terms:** Public academic TSP benchmark instances derived from the HYG and ESA Gaia star catalogs.
- **Standard (`--group waterloo`):** `star100.tsp`, `star1k.tsp`, `star10k.tsp`
- **Large (`--group waterloo --include-large`):** `hyg109399.tsp`, `hyg119614.tsp`, `gaia2079471.tsp`

---

## 3. Stanford 3D Scanning Repository
- **Source:** Stanford Computer Graphics Laboratory — [3D Scanning Repository](http://graphics.stanford.edu/data/3Dscanrep/)
- **License / Terms:** Free for research and non-commercial use with attribution to the Stanford Computer Graphics Laboratory.
- **Models (`--group stanford`):**
  - **Stanford Bunny** (`bun_zipper.ply`)
  - **Armadillo** (`Armadillo.ply`)
  - **Dragon** (`dragon_vrip.ply`)
  - **Drill Bit** (`drill_shaft_vrip.ply`)

---

## 4. RCSB Protein Data Bank (PDB — 3D Atomic/C$\alpha$ Clouds)
- **Source:** [RCSB PDB](https://www.rcsb.org/)
- **License / Terms:** CC0 1.0 Public Domain Dedication (PDB archive policy).
- **Structures (`--group pdb`):**
  - `1CRN` — Crambin
  - `4HHB` — Human Hemoglobin
  - `1GFL` — Green Fluorescent Protein (GFP)
  - `6VXX` — SARS-CoV-2 Spike Glycoprotein

---

## 5. NASA 3D Resources (Planetary / Asteroid Meshes)
- **Source:** [NASA 3D Resources](https://github.com/nasa/NASA-3D-Resources)
- **License / Terms:** Public Domain (NASA Media Usage Guidelines; credit NASA/JPL-Caltech).
- **Models (`--group nasa`):**
  - **Asteroid 433 Eros** (`eros.obj`)
  - **Asteroid 101955 Bennu** (`bennu.obj`)

---

## 6. Max Planck Institute for Informatics (MPI-INF)
- **Source:** Max Planck Institute for Informatics — Computer Graphics Group
- **License / Terms:** Academic/research use with attribution to MPI-INF.
- **Models (`--group mpi`):**
  - **Wooden Elk Toy** (`wooden_elk.obj`)

---

## Usage
```bash
# Download standard 2D + 3D external datasets (excluding multi-100k/2M files)
python3 benchmarks/fetch_data.py --group all

# Include large TSPLIB (up to pla85900) and large Star TSP (up to gaia2079471)
python3 benchmarks/fetch_data.py --group all --include-large

# Run the full external benchmark suite (separate from reproduce.py)
PYTHONPATH=. python3 benchmarks/run_full_benchmarks.py --max-n 500
```
