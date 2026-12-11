#!/usr/bin/env python3
"""
Download external 2D TSPLIB and 3D geometry datasets into benchmarks/data/
(gitignored) while keeping the bundled data/ folder untouched for quick tests.

Usage:
    python3 benchmarks/fetch_data.py --group all
    python3 benchmarks/fetch_data.py --group tsplib
    python3 benchmarks/fetch_data.py --group pdb
    python3 benchmarks/fetch_data.py --group all --include-large
"""

from __future__ import annotations

import argparse
import gzip
import shutil
import tarfile
import urllib.error
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

DATA_ROOT = Path(__file__).resolve().parent / "data"

TSPLIB_MIRRORS: List[str] = [
    "https://raw.githubusercontent.com/mastqe/tsplib/master",
    "https://raw.githubusercontent.com/pdrozdowski/TSPLib.Net/master/TSPLIB95/tsp",
]
WATERLOO_STARS = "https://www.math.uwaterloo.ca/tsp/star"
STANFORD_BASE = "https://graphics.stanford.edu/pub/3Dscanrep"
RCSB_PDB_BASE = "https://files.rcsb.org/download"
NASA_3D_BASE = "https://raw.githubusercontent.com/nasa/NASA-3D-Resources/master/3D%20Models"

# Official TSPLIB instances with verified .opt.tour files
TSPLIB_STANDARD: List[str] = [
    "eil51", "berlin52", "st70", "eil76", "pr76",
    "kroA100", "kroC100", "kroD100", "eil101", "lin105",
    "ch150", "tsp225", "a280", "pcb442", "pr1002", "pr2392",
]
TSPLIB_LARGE: List[str] = [
    "rl5915", "rl11849", "usa13509", "d18512", "pla33810", "pla85900",
]

# Waterloo 3D Star TSP datasets
WATERLOO_3D_STANDARD: Dict[str, str] = {
    "star100.tsp": f"{WATERLOO_STARS}/star100.tsp",
    "star1k.tsp": f"{WATERLOO_STARS}/star1k.tsp",
    "star10k.tsp": f"{WATERLOO_STARS}/star10k.tsp",
}
WATERLOO_3D_LARGE: Dict[str, str] = {
    "hyg109399.tsp": f"{WATERLOO_STARS}/hyg109399.tsp.gz",
    "hyg119614.tsp": f"{WATERLOO_STARS}/hyg119614.tsp.gz",
    "gaia2079471.tsp": f"{WATERLOO_STARS}/gaia2079471.tsp.gz",
}

# Stanford 3D Scanning Repository archives (verified working)
STANFORD_ARCHIVES: Dict[str, Tuple[str, str]] = {
    "bunny": (f"{STANFORD_BASE}/bunny.tar.gz", "bunny/reconstruction/bun_zipper.ply"),
    "armadillo": (f"{STANFORD_BASE}/armadillo/Armadillo.ply.gz", "Armadillo.ply"),
    "dragon": (f"{STANFORD_BASE}/dragon/dragon_recon.tar.gz", "dragon_recon/dragon_vrip.ply"),
}

# RCSB Protein Data Bank (PDB) 3D structures
PDB_IDS: Dict[str, str] = {
    "1CRN": "Crambin",
    "4HHB": "Human Hemoglobin",
    "1GFL": "Green Fluorescent Protein",
    "6VXX": "SARS-CoV-2 Spike",
}

# NASA 3D Resources (OBJ models)
NASA_MODELS: Dict[str, str] = {
    "eros.obj": f"{NASA_3D_BASE}/Eros/eros.obj",
    "bennu.obj": f"{NASA_3D_BASE}/Bennu/bennu.obj",
}

# Max Planck Institute (MPI-INF)
MPI_MODELS: Dict[str, str] = {
    "wooden_elk.obj": "https://resources.mpi-inf.mpg.de/departments/d4/teaching/ws201011/cg/data/elk.obj",
}


def download_file(url: str, dest: Path, timeout: int = 10, quiet: bool = False) -> bool:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        if not quiet:
            print(f"  [skip] {dest.relative_to(DATA_ROOT)} (already exists)")
        return True
    if not quiet:
        print(f"  [get ] {url} -> {dest.relative_to(DATA_ROOT)}")
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "lensGraft-fetch/1.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp, dest.open("wb") as fh:
            shutil.copyfileobj(resp, fh)
        return True
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        if not quiet:
            print(f"  [warn] failed ({exc}): {url}")
        if dest.exists():
            dest.unlink()
        return False


def gunzip_file(gz_path: Path, out_path: Path) -> None:
    if out_path.exists() and out_path.stat().st_size > 0:
        return
    with gzip.open(gz_path, "rb") as src, out_path.open("wb") as dst:
        shutil.copyfileobj(src, dst)


def download_first_working(urls: List[str], dest: Path, timeout: int = 10, quiet: bool = True) -> bool:
    for url in urls:
        if download_file(url, dest, timeout=timeout, quiet=quiet):
            print(f"  [ok  ] {dest.relative_to(DATA_ROOT)}")
            return True
    return False


def fetch_tsplib(include_large: bool = False) -> None:
    print("\n=== Fetching TSPLIB (2D) ===")
    out_dir = DATA_ROOT / "tsplib"
    names = list(TSPLIB_STANDARD) + (list(TSPLIB_LARGE) if include_large else [])
    for name in names:
        tsp_out = out_dir / f"{name}.tsp"
        if tsp_out.exists():
            print(f"  [skip] tsplib/{name}.tsp")
        else:
            plain_urls = [f"{m}/{name}.tsp" for m in TSPLIB_MIRRORS]
            if not download_first_working(plain_urls, tsp_out, timeout=10, quiet=True):
                gz = out_dir / f"{name}.tsp.gz"
                gz_urls = [f"{m}/{name}.tsp.gz" for m in TSPLIB_MIRRORS]
                if download_first_working(gz_urls, gz, timeout=10, quiet=True):
                    gunzip_file(gz, tsp_out)
                    gz.unlink(missing_ok=True)
                else:
                    print(f"  [miss] tsplib/{name}.tsp (not on mirrors)")

        # Optional: fetch .opt.tour if it exists (many TSPLIB instances don't ship one)
        tour_out = out_dir / f"{name}.opt.tour"
        if not tour_out.exists():
            tour_urls = [f"{m}/{name}.opt.tour" for m in TSPLIB_MIRRORS]
            download_first_working(tour_urls, tour_out, timeout=10, quiet=True)


def fetch_waterloo(include_large: bool = False) -> None:
    print("\n=== Fetching Waterloo 3D Star TSP ===")
    out_dir = DATA_ROOT / "waterloo_3d"
    items = dict(WATERLOO_3D_STANDARD)
    if include_large:
        items.update(WATERLOO_3D_LARGE)
    for fname, url in items.items():
        out_path = out_dir / fname
        if url.endswith(".gz"):
            gz_path = out_dir / (fname + ".gz")
            if download_file(url, gz_path):
                gunzip_file(gz_path, out_path)
                gz_path.unlink(missing_ok=True)
        else:
            download_file(url, out_path)


def fetch_stanford() -> None:
    print("\n=== Fetching Stanford 3D Scanning Repository ===")
    out_dir = DATA_ROOT / "stanford"
    for key, (url, member_hint) in STANFORD_ARCHIVES.items():
        if url.endswith(".ply.gz"):
            out_ply = out_dir / member_hint
            if out_ply.exists():
                print(f"  [skip] stanford/{member_hint}")
                continue
            gz_path = out_dir / f"{key}.ply.gz"
            if download_file(url, gz_path):
                gunzip_file(gz_path, out_ply)
                gz_path.unlink(missing_ok=True)
        elif url.endswith(".tar.gz"):
            target_ply = out_dir / Path(member_hint).name
            if target_ply.exists():
                print(f"  [skip] stanford/{target_ply.name}")
                continue
            tar_path = out_dir / f"{key}.tar.gz"
            if download_file(url, tar_path):
                try:
                    with tarfile.open(tar_path, "r:gz") as tf:
                        for m in tf.getmembers():
                            if m.name.endswith(Path(member_hint).name):
                                extracted = tf.extractfile(m)
                                if extracted is not None:
                                    target_ply.write_bytes(extracted.read())
                                    print(f"  [extr] stanford/{target_ply.name}")
                                    break
                except tarfile.TarError as exc:
                    print(f"  [warn] tar extract failed for {key}: {exc}")
                tar_path.unlink(missing_ok=True)


def fetch_pdb() -> None:
    print("\n=== Fetching RCSB Protein Data Bank (PDB) ===")
    out_dir = DATA_ROOT / "pdb"
    for pdb_id, desc in PDB_IDS.items():
        download_file(f"{RCSB_PDB_BASE}/{pdb_id}.pdb", out_dir / f"{pdb_id}.pdb")


def fetch_nasa() -> None:
    print("\n=== Fetching NASA 3D Models ===")
    out_dir = DATA_ROOT / "nasa"
    for fname, url in NASA_MODELS.items():
        download_file(url, out_dir / fname)


def fetch_mpi() -> None:
    print("\n=== Fetching Max Planck Institute 3D Models ===")
    out_dir = DATA_ROOT / "mpi"
    for fname, url in MPI_MODELS.items():
        download_file(url, out_dir / fname)


def main(argv: Optional[List[str]] = None) -> None:
    parser = argparse.ArgumentParser(description="Fetch external 2D/3D benchmark datasets.")
    parser.add_argument(
        "--group",
        choices=["all", "tsplib", "stanford", "pdb"],
        default="all",
        help="Dataset group to download (default: all)",
    )
    parser.add_argument(
        "--include-large",
        action="store_true",
        help="Include large TSPLIB datasets (rl5915..pla85900)",
    )
    args = parser.parse_args(argv)
    DATA_ROOT.mkdir(parents=True, exist_ok=True)

    g = args.group
    if g in ("all", "tsplib"):
        fetch_tsplib(include_large=args.include_large)
    if g in ("all", "stanford"):
        fetch_stanford()
    if g in ("all", "pdb"):
        fetch_pdb()

    print(f"\nDone. External datasets stored under: {DATA_ROOT}")


if __name__ == "__main__":
    main()
