# Attributions & Third-Party Data

## Benchmark Datasets (`data/`)
* **TSPLIB95 (`*.tsp`, `*.opt.tour`):**
  * Source: Gerhard Reinelt, *TSPLIB — A Traveling Salesman Problem Library*, ORSA Journal on Computing, 3(4):376–384, 1991 (University of Heidelberg).
  * Included here strictly for reproducible academic benchmarking of geometric candidate-set recall. All copyright and ownership of the TSPLIB instances remain with their original authors.

## Optional Solver Integration (`lkh_patch/`)
* **LKH (Lin–Kernighan–Helsgaun):**
  * Author: Keld Helsgaun, Roskilde University (`http://webhotel4.ruc.dk/~keld/research/LKH/`).
  * `lkh_patch/lensgraft_lkh_patch.h` is an independent, standalone C header designed to be optionally included alongside LKH's `CreateDelaunayCandidateSet.c`. No LKH source code is redistributed in this repository; LKH itself is licensed separately by its author for academic/non-commercial use.

## Academic References Cited in `TECHNICAL_REPORT.md`
* C. L. Lawson (1977), *Software for $C^1$ surface interpolation* (2D Delaunay local flip condition).
* D. G. Kirkpatrick & J. D. Radke (1985), *A framework for computational morphology* ($\beta$-skeletons).
* G. Das & D. Joseph (1989) / R. L. S. Drysdale et al. (2001), *The Diamond Test for Minimum-Weight Triangulation*.
* R. A. Dwyer (1991), *Higher-dimensional Voronoi diagrams in linear expected time* ($O(n \log n)$ expected 3D Delaunay complexity).
