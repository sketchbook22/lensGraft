#!/usr/bin/env python3
"""
ctypes wrapper for the compiled C99 lensGraft core (csrc/lensgraft_core.c).
Falls back cleanly to pure-Python implementations in lensgraft.py if the
shared library is not built.
"""

from __future__ import annotations

import ctypes
import subprocess
from pathlib import Path
from typing import Optional, Sequence, Set

from lensgraft import (
    Edge,
    Point,
    Point3D,
    lensgraft_2d_pass,
    lensgraft_3d_pass,
    norm_edge,
)

ROOT_DIR = Path(__file__).resolve().parent
CSRC_PATH = ROOT_DIR / "csrc" / "lensgraft_core.c"
LIB_PATH = ROOT_DIR / "csrc" / "liblensgraft.so"

_LIB: Optional[ctypes.CDLL] = None


def build_c_core(cc: str = "gcc") -> Path:
    """Compile csrc/lensgraft_core.c into csrc/liblensgraft.so with -O3."""
    cmd = [
        cc,
        "-O3",
        "-shared",
        "-fPIC",
        "-Wall",
        "-Wextra",
        "-o",
        str(LIB_PATH),
        str(CSRC_PATH),
        "-lm",
    ]
    subprocess.run(cmd, check=True)
    return LIB_PATH


def _load_lib() -> Optional[ctypes.CDLL]:
    global _LIB
    if _LIB is not None:
        return _LIB
    if not LIB_PATH.exists():
        return None
    lib = ctypes.CDLL(str(LIB_PATH))
    lib.lg_2d_pass_c.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_double,
        ctypes.c_int,
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int)),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.lg_2d_pass_c.restype = ctypes.c_int

    lib.lg_3d_pass_c.argtypes = [
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_int),
        ctypes.c_double,
        ctypes.c_int,
        ctypes.POINTER(ctypes.POINTER(ctypes.c_int)),
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.lg_3d_pass_c.restype = ctypes.c_int

    lib.lg_free_edges.argtypes = [ctypes.POINTER(ctypes.c_int)]
    lib.lg_free_edges.restype = None

    _LIB = lib
    return _LIB


def c_core_available() -> bool:
    return _load_lib() is not None


def lensgraft_2d_pass_fast(
    points: Sequence[Point],
    edges: Sequence[Edge],
    theta_deg: float,
    deg_cap: int = 40,
) -> Set[Edge]:
    """Run one 2D lensGraft pass using the C core if available, else pure Python."""
    lib = _load_lib()
    if lib is None:
        return lensgraft_2d_pass(points, edges, theta_deg=theta_deg, deg_cap=deg_cap)

    n = len(points)
    edge_set: Set[Edge] = {norm_edge(u, v) for u, v in edges}
    edge_list = list(edge_set)
    m = len(edge_list)

    pts_arr = (ctypes.c_double * (2 * n))()
    for i, (x, y) in enumerate(points):
        pts_arr[2 * i] = x
        pts_arr[2 * i + 1] = y

    edge_arr = (ctypes.c_int * (2 * m))()
    for i, (u, v) in enumerate(edge_list):
        edge_arr[2 * i] = u
        edge_arr[2 * i + 1] = v

    out_ptr = ctypes.POINTER(ctypes.c_int)()
    out_cnt = ctypes.c_int(0)
    rc = lib.lg_2d_pass_c(
        n, pts_arr, m, edge_arr, float(theta_deg), int(deg_cap),
        ctypes.byref(out_ptr), ctypes.byref(out_cnt),
    )
    if rc != 0:
        raise RuntimeError(f"lg_2d_pass_c failed with code {rc}")

    try:
        for i in range(out_cnt.value):
            edge_set.add(norm_edge(out_ptr[2 * i], out_ptr[2 * i + 1]))
    finally:
        if out_ptr:
            lib.lg_free_edges(out_ptr)
    return edge_set


def lensgraft_3d_pass_fast(
    points: Sequence[Point3D],
    edges: Sequence[Edge],
    theta_deg: float,
    deg_cap: int = 40,
) -> Set[Edge]:
    """Run one 3D Bipyramid lensGraft pass using the C core if available, else pure Python."""
    lib = _load_lib()
    if lib is None:
        return lensgraft_3d_pass(points, edges, theta_deg=theta_deg, deg_cap=deg_cap)

    n = len(points)
    edge_set: Set[Edge] = {norm_edge(u, v) for u, v in edges}
    edge_list = list(edge_set)
    m = len(edge_list)

    pts_arr = (ctypes.c_double * (3 * n))()
    for i, (x, y, z) in enumerate(points):
        pts_arr[3 * i] = x
        pts_arr[3 * i + 1] = y
        pts_arr[3 * i + 2] = z

    edge_arr = (ctypes.c_int * (2 * m))()
    for i, (u, v) in enumerate(edge_list):
        edge_arr[2 * i] = u
        edge_arr[2 * i + 1] = v

    out_ptr = ctypes.POINTER(ctypes.c_int)()
    out_cnt = ctypes.c_int(0)
    rc = lib.lg_3d_pass_c(
        n, pts_arr, m, edge_arr, float(theta_deg), int(deg_cap),
        ctypes.byref(out_ptr), ctypes.byref(out_cnt),
    )
    if rc != 0:
        raise RuntimeError(f"lg_3d_pass_c failed with code {rc}")

    try:
        for i in range(out_cnt.value):
            edge_set.add(norm_edge(out_ptr[2 * i], out_ptr[2 * i + 1]))
    finally:
        if out_ptr:
            lib.lg_free_edges(out_ptr)
    return edge_set
