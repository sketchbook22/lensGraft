#!/usr/bin/env python3
"""
Generate LLM-friendly repository index and full-context bundle:
  - llm-injest.txt : Raw GitHub URL of every repository file (main branch)
  - llms-full.txt  : Combined raw text bundle of key docs, source code, tests,
                     benchmarks, and benchmark results.

Usage:
    python3 generate_llm_files.py
"""

from __future__ import annotations

from pathlib import Path
from typing import List

ROOT = Path(__file__).resolve().parent
RAW_BASE_URL = "https://raw.githubusercontent.com/sketchbook22/lensGraft/refs/heads/main"

# Directories and extensions to exclude from repo file listings (including gitignored dirs)
IGNORE_DIRS = {".git", "__pycache__", ".pytest_cache", ".venv", "venv"}
IGNORE_PREFIXES = ("benchmarks/data/", "benchmarks/concorde_edges/")
IGNORE_EXTS = {".pyc", ".pyo", ".so", ".o", ".a"}
GENERATED_OUTPUTS = {"llms-full.txt", "llm-injest.txt"}

# Ordered list of key files included in llms-full.txt
KEY_FILES: List[str] = [
    "README.md",
    "CITATION.cff",
    "TECHNICAL_REPORT.md",
    "FINDINGS_WINS.md",
    "pyproject.toml",
    "lensgraft.py",
    "lensgraft_c.py",
    "csrc/lensgraft_core.c",
    "lkh_patch/lensgraft_lkh_patch.h",
    "reproduce.py",
    "tests/test_lensgraft.py",
    "benchmarks/DATASETS.md",
    "benchmarks/fetch_data.py",
    "benchmarks/run_full_benchmarks.py",
    "benchmarks/generate_phase2_charts.py",
    "benchmarks/concorde_bench.py",
    "benchmarks/real_3d_clouds.py",
    "benchmarks/gnn_tsp_sparse.py",
    "paper/lensgraft_preprint.tex",
    "data/tsplib_results.json",
]


def iter_repo_files(root: Path) -> List[Path]:
    """Return sorted list of repository files, excluding build/vcs artifacts."""
    files: List[Path] = []
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(root)
        if any(part in IGNORE_DIRS for part in rel.parts):
            continue
        if path.suffix in IGNORE_EXTS:
            continue
        rel_posix = rel.as_posix()
        if rel_posix in GENERATED_OUTPUTS or rel_posix.startswith(IGNORE_PREFIXES):
            continue
        files.append(rel)
    return files


def generate_llm_injest(root: Path) -> Path:
    """Write llm-injest.txt with the raw GitHub URL of each file in the repo."""
    files = iter_repo_files(root)
    lines = [f"{RAW_BASE_URL}/{rel.as_posix()}" for rel in files]
    out_path = root / "llm-injest.txt"
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def generate_llms_full(root: Path) -> Path:
    """Write llms-full.txt combining key source files, docs, and benchmark results."""
    sections: List[str] = [
        "# lensGraft — Full LLM Context Bundle",
        f"# Repository: https://github.com/sketchbook22/lensGraft",
        f"# Raw Base URL: {RAW_BASE_URL}",
        "# Zenodo DOI: https://doi.org/10.5281/zenodo.24992310",
        "",
    ]

    included = 0
    for rel_str in KEY_FILES:
        fpath = root / rel_str
        if not fpath.is_file():
            continue
        content = fpath.read_text(encoding="utf-8", errors="replace").rstrip()
        sections.append("=" * 80)
        sections.append(f"FILE: {rel_str}")
        sections.append(f"RAW_URL: {RAW_BASE_URL}/{rel_str}")
        sections.append("=" * 80)
        sections.append(content)
        sections.append("")
        included += 1

    out_path = root / "llms-full.txt"
    out_path.write_text("\n".join(sections) + "\n", encoding="utf-8")
    print(f"Wrote {out_path.name} ({included} files, {out_path.stat().st_size:,} bytes)")
    return out_path


def main() -> None:
    injest_path = generate_llm_injest(ROOT)
    url_count = len(injest_path.read_text(encoding="utf-8").splitlines())
    print(f"Wrote {injest_path.name} ({url_count} URLs)")
    generate_llms_full(ROOT)


if __name__ == "__main__":
    main()
