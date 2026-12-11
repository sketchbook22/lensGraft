#!/usr/bin/env python3
"""
Unit & regression test suite for lensGraft (compatible with pytest and unittest).

Verifies:
  1. 2D 2-Pass lensGraft (240 deg -> 215 deg) Pentagon Fan & Z-corridor recovery
  2. 3D Bipyramid lensGraft (n = 7 gadget + 1-Pass / 2-Pass monotonicity)
  3. MWT lensGraft Greedy (planarity, exact 3n - 3 - h edge count, weight vs Delaunay)
  4. C99 ctypes core exact equivalence with pure-Python 2D & 3D passes
"""

from __future__ import annotations

import math
import random
import unittest
from pathlib import Path

from lensgraft import (
    convex_hull_indices,
    delaunay_tetrahedralization_3d,
    delaunay_triangulation,
    dist,
    lensgraft_2d,
    lensgraft_2d_pass,
    lensgraft_3d_bipyramid,
    lensgraft_3d_pass,
    lensgraft_mwt_greedy,
    load_opt_tour_file,
    load_tsplib_file,
    norm_edge,
    segments_properly_intersect,
    tour_edges,
)
from lensgraft_c import (
    c_core_available,
    lensgraft_2d_pass_fast,
    lensgraft_3d_pass_fast,
)

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


class TestLensGraft2D(unittest.TestCase):
    def test_pentagon_fan_2pass_recovery(self) -> None:
        """
        2-crossing Pentagon Fan: hub (0) connected to fan vertices (1, 2, 3, 4).
        Chord (1, 4) crosses two Delaunay fan edges (0, 2) and (0, 3):
          - Missing from Plain Delaunay
          - Pass 1 (<= 240 deg) grafts intermediate diagonals (1, 3) and (2, 4)
          - Pass 2 (<= 215 deg) rescues the 2-crossing chord (1, 4)
        """
        points = [
            (0.0, -1.5),   # 0: hub
            (-2.0, 0.2),   # 1: left wing
            (-0.5, 2.0),   # 2: inner left
            (0.5, 2.0),    # 3: inner right
            (2.0, 0.2),    # 4: right wing
        ]
        del_edges, _ = delaunay_triangulation(points)
        del_set = set(del_edges)
        self.assertNotIn((1, 4), del_set)

        p1 = lensgraft_2d_pass(points, del_edges, theta_deg=240.0)
        p2 = lensgraft_2d_pass(points, list(p1), theta_deg=215.0)
        self.assertIn((1, 4), p2)

    def test_z_corridor_2pass_recovery(self) -> None:
        """
        3-crossing Z-corridor: alternating zigzag bars between endpoints 0 and 5.
        Edge (0, 5) crosses 3 Delaunay bars; 2-Pass (240 -> 215) bridges it.
        """
        points = [
            (0.0, 0.0),    # 0: left endpoint
            (1.0, 1.8),    # 1: top-left
            (1.5, -1.8),   # 2: bottom-left
            (2.5, 1.8),    # 3: top-right
            (3.0, -1.8),   # 4: bottom-right
            (4.0, 0.0),    # 5: right endpoint
        ]
        del_edges, _ = delaunay_triangulation(points)
        del_set = set(del_edges)
        self.assertNotIn((0, 5), del_set)

        lg2 = lensgraft_2d(points, passes=(240.0, 215.0))
        self.assertIn((0, 5), lg2)

    def test_tsplib_recall_monotonicity(self) -> None:
        """On bundled TSPLIB instance eil51, DT <= 1-Pass <= 2-Pass and misses decrease."""
        tsp_path = DATA_DIR / "eil51.tsp"
        tour_path = DATA_DIR / "eil51.opt.tour"
        if not tsp_path.exists() or not tour_path.exists():
            self.skipTest("eil51 data files not found")

        _, pts = load_tsplib_file(tsp_path)
        opt_set = set(tour_edges(load_opt_tour_file(tour_path)))

        del_edges, _ = delaunay_triangulation(pts)
        del_set = set(del_edges)
        lg1 = lensgraft_2d(pts, passes=(240.0,))
        lg2 = lensgraft_2d(pts, passes=(240.0, 215.0))

        self.assertTrue(del_set.issubset(lg1))
        self.assertTrue(lg1.issubset(lg2))
        self.assertLessEqual(len(opt_set - lg2), len(opt_set - del_set))


class TestLensGraft3D(unittest.TestCase):
    def test_n7_3d_bipyramid_gadget(self) -> None:
        """
        n = 7 3D bipyramid gadget:
        Equilateral equatorial triangle (0, 1, 2) on z = 0 with two poles
        (3, 4) at z = +/-0.85, plus two outer flanking points (5, 6).
        Because the poles are farther apart than the circumradius of the
        equatorial triangle, (3, 4) is NOT in the 3D Delaunay tetrahedralization,
        but segment (3, 4) strictly pierces triangle (0, 1, 2) with mean face
        angle <= 100 deg, so 1-Pass 3D Bipyramid lensGraft recovers (3, 4).
        """
        r = 1.0
        z_pole = 1.08
        points = [
            (r * math.cos(0.0), r * math.sin(0.0), 0.0),                       # 0
            (r * math.cos(2.0 * math.pi / 3.0), r * math.sin(2.0 * math.pi / 3.0), 0.0),  # 1
            (r * math.cos(4.0 * math.pi / 3.0), r * math.sin(4.0 * math.pi / 3.0), 0.0),  # 2
            (0.0, 0.0, z_pole),                                                # 3: north pole
            (0.0, 0.0, -z_pole),                                               # 4: south pole
            (3.0, 0.2, 0.1),                                                   # 5: outer flank
            (-3.0, -0.2, -0.1),                                                # 6: outer flank
        ]
        del_edges, _ = delaunay_tetrahedralization_3d(points)
        del_set = set(del_edges)
        self.assertNotIn((3, 4), del_set)

        lg3_p1 = lensgraft_3d_bipyramid(points, theta1=100.0, passes=1)
        lg3_p2 = lensgraft_3d_bipyramid(points, theta1=100.0, theta2=85.0, passes=2)
        self.assertIn((3, 4), lg3_p1)
        self.assertTrue(del_set.issubset(lg3_p1))
        self.assertTrue(lg3_p1.issubset(lg3_p2))


class TestMWTGreedy(unittest.TestCase):
    def test_mwt_valid_triangulation_and_weight(self) -> None:
        """lensGraft Greedy yields a valid non-crossing triangulation of size 3n - 3 - h."""
        rng = random.Random(42)
        points = [(rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0)) for _ in range(25)]
        hull = convex_hull_indices(points)
        expected_edges = 3 * len(points) - 3 - len(hull)

        tri_edges, mwt_weight = lensgraft_mwt_greedy(points)
        self.assertEqual(len(tri_edges), expected_edges)

        # Verify no two selected edges properly cross
        for i in range(len(tri_edges)):
            u1, v1 = tri_edges[i]
            for j in range(i + 1, len(tri_edges)):
                u2, v2 = tri_edges[j]
                if len({u1, v1, u2, v2}) < 4:
                    continue
                self.assertFalse(
                    segments_properly_intersect(points[u1], points[v1], points[u2], points[v2])
                )

        # Verify total weight <= Plain Delaunay weight on this random cloud
        del_edges, _ = delaunay_triangulation(points)
        del_weight = sum(dist(points[u], points[v]) for u, v in del_edges)
        self.assertLessEqual(mwt_weight, del_weight + 1e-9)


class TestCCoreEquivalence(unittest.TestCase):
    def test_2d_c_matches_python(self) -> None:
        if not c_core_available():
            self.skipTest("C core liblensgraft.so not built")
        rng = random.Random(7)
        pts = [(rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0)) for _ in range(60)]
        del_edges, _ = delaunay_triangulation(pts)

        py_p1 = lensgraft_2d_pass(pts, del_edges, theta_deg=240.0)
        c_p1 = lensgraft_2d_pass_fast(pts, del_edges, theta_deg=240.0)
        self.assertEqual(py_p1, c_p1)

        py_p2 = lensgraft_2d_pass(pts, list(py_p1), theta_deg=215.0)
        c_p2 = lensgraft_2d_pass_fast(pts, list(c_p1), theta_deg=215.0)
        self.assertEqual(py_p2, c_p2)

    def test_3d_c_matches_python(self) -> None:
        if not c_core_available():
            self.skipTest("C core liblensgraft.so not built")
        rng = random.Random(13)
        pts = [
            (rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0), rng.uniform(0.0, 100.0))
            for _ in range(25)
        ]
        del_edges, _ = delaunay_tetrahedralization_3d(pts)

        py_3d = lensgraft_3d_pass(pts, del_edges, theta_deg=100.0)
        c_3d = lensgraft_3d_pass_fast(pts, del_edges, theta_deg=100.0)
        self.assertEqual(py_3d, c_3d)


if __name__ == "__main__":
    unittest.main()
