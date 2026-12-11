#!/usr/bin/env python3
"""
Generate publication-grade SVG benchmark charts from
benchmarks/data/full_benchmark_results.json into figures/:
  - figures/16_external_2d_tsplib_benchmark.svg
  - figures/17_external_3d_real_clouds_benchmark.svg

Zero external dependencies (pure Python SVG generation).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

ROOT = Path(__file__).resolve().parent.parent
RESULTS_PATH = ROOT / "benchmarks" / "data" / "full_benchmark_results.json"
FIG_DIR = ROOT / "figures"


def _esc(text: str) -> str:
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def generate_2d_chart(rows: List[Dict[str, object]], out_path: Path) -> None:
    W, H = 1040, 460
    svg: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>',
        '  .title { font: bold 16px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #111827; }',
        '  .sub { font: 12px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #4b5563; }',
        '  .panel { font: bold 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #1f2937; }',
        '  .lbl { font: 11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #374151; }',
        '  .val { font: bold 10px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #111827; }',
        '</style>',
        '<text x="28" y="32" class="title">2D TSPLIB External Benchmark (16 Official Maps with .opt.tour, n = 51 to 2,392)</text>',
        '<text x="28" y="50" class="sub">Single-threaded | 1 untimed warm-up + 5-run 20% trimmed mean | Incremental stage timings (dt_ms, +pass1_ms, +pass2_ms)</text>',
    ]

    # Left panel: Total missed optimal edges & average degree summary across all 16 maps
    tot_opt = sum(int(r["n"]) for r in rows)
    dt_miss = sum(int(r["dt_miss"]) for r in rows)
    lg_miss = sum(int(r["lg2p_miss"]) for r in rows)
    knn_miss = sum(int(r["knn_miss"]) for r in rows)
    dt_deg = sum(float(r["dt_deg"]) for r in rows) / len(rows)
    lg_deg = sum(float(r["lg2p_deg"]) for r in rows) / len(rows)
    knn_deg = sum(float(r["knn_deg"]) for r in rows) / len(rows)

    lx, ly, lw, lh = 35, 75, 455, 340
    svg.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{lx+16}" y="{ly+24}" class="panel">Total Missed Optimal Edges (out of {tot_opt:,} edges)</text>')

    bars = [
        ("Plain Delaunay", dt_miss, dt_deg, "#94a3b8"),
        ("2-Pass lensGraft", lg_miss, lg_deg, "#2563eb"),
        ("Matched k-NN", knn_miss, knn_deg, "#f59e0b"),
    ]
    max_miss = max(dt_miss, lg_miss, knn_miss, 1)
    base_y = ly + 275
    bar_w = 88
    gap = 45
    start_x = lx + 48
    for i, (label, miss, deg, color) in enumerate(bars):
        bx = start_x + i * (bar_w + gap)
        bh = int(190 * miss / max_miss)
        by = base_y - bh
        rec = 100.0 * (1.0 - miss / tot_opt)
        svg.append(f'<rect x="{bx}" y="{by}" width="{bar_w}" height="{bh}" rx="4" fill="{color}"/>')
        svg.append(f'<text x="{bx + bar_w/2}" y="{by - 6}" text-anchor="middle" class="val">{miss} ({rec:.2f}%)</text>')
        svg.append(f'<text x="{bx + bar_w/2}" y="{base_y + 18}" text-anchor="middle" class="lbl">{_esc(label)}</text>')
        svg.append(f'<text x="{bx + bar_w/2}" y="{base_y + 34}" text-anchor="middle" class="sub">avg {deg:.2f} deg</text>')
    svg.append(f'<line x1="{lx+24}" y1="{base_y}" x2="{lx+lw-24}" y2="{base_y}" stroke="#cbd5e1"/>')

    # Right panel: Incremental build time breakdown on largest 4 instances
    rx, ry, rw, rh = 515, 75, 495, 340
    svg.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{rx+16}" y="{ry+24}" class="panel">Incremental Build Time (ms): DT + Pass 1 + Pass 2 vs. k-NN</text>')

    top4 = sorted(rows, key=lambda r: int(r["n"]))[-4:]
    max_ms = max(
        max(float(r["dt_ms"]) + float(r.get("lg1p_ms", r.get("pass1_ms_incremental", 0.0))) + float(r.get("lg2p_ms", r.get("pass2_ms_incremental", 0.0))), float(r["knn_ms"]))
        for r in top4
    )
    row_h = 56
    bar_max_w = 290
    bar_x0 = rx + 95
    for idx, r in enumerate(top4):
        y0 = ry + 62 + idx * row_h
        dt_ms = float(r["dt_ms"])
        p1_ms = float(r.get("lg1p_ms", r.get("pass1_ms_incremental", 0.0)))
        p2_ms = float(r.get("lg2p_ms", r.get("pass2_ms_incremental", 0.0)))
        knn_ms = float(r["knn_ms"])
        tot_ms = dt_ms + p1_ms + p2_ms

        svg.append(f'<text x="{rx+16}" y="{y0+18}" class="lbl">{_esc(str(r["name"]))} (n={r["n"]})</text>')
        # Stacked DT + P1 + P2 bar
        w_dt = bar_max_w * dt_ms / max_ms
        w_p1 = bar_max_w * p1_ms / max_ms
        w_p2 = bar_max_w * p2_ms / max_ms
        svg.append(f'<rect x="{bar_x0}" y="{y0}" width="{w_dt:.1f}" height="15" fill="#94a3b8"/>')
        svg.append(f'<rect x="{bar_x0 + w_dt:.1f}" y="{y0}" width="{w_p1:.1f}" height="15" fill="#60a5fa"/>')
        svg.append(f'<rect x="{bar_x0 + w_dt + w_p1:.1f}" y="{y0}" width="{w_p2:.1f}" height="15" fill="#2563eb"/>')
        svg.append(f'<text x="{bar_x0 + w_dt + w_p1 + w_p2 + 6:.1f}" y="{y0+11}" class="val">{tot_ms:.1f} ms</text>')

        # Matched k-NN bar
        w_knn = bar_max_w * knn_ms / max_ms
        svg.append(f'<rect x="{bar_x0}" y="{y0+19}" width="{w_knn:.1f}" height="15" fill="#f59e0b"/>')
        svg.append(f'<text x="{bar_x0 + w_knn + 6:.1f}" y="{y0+30}" class="val">{knn_ms:.1f} ms</text>')

    # Legend
    ly_leg = ry + rh - 24
    legend_items = [("#94a3b8", "DT"), ("#60a5fa", "+Pass 1"), ("#2563eb", "+Pass 2"), ("#f59e0b", "scipy.KDTree k-NN")]
    lx_cur = rx + 20
    for col, txt in legend_items:
        svg.append(f'<rect x="{lx_cur}" y="{ly_leg-9}" width="11" height="11" rx="2" fill="{col}"/>')
        svg.append(f'<text x="{lx_cur+15}" y="{ly_leg}" class="lbl">{txt}</text>')
        lx_cur += 110

    svg.append("</svg>")
    out_path.write_text("\n".join(svg) + "\n", encoding="utf-8")


def generate_3d_chart(rows: List[Dict[str, object]], out_path: Path) -> None:
    W, H = 1040, 460
    svg: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>',
        '  .title { font: bold 16px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #111827; }',
        '  .sub { font: 12px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #4b5563; }',
        '  .panel { font: bold 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #1f2937; }',
        '  .lbl { font: 11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #374151; }',
        '  .val { font: bold 10px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #111827; }',
        '</style>',
        '<text x="28" y="32" class="title">Real-World 3D Point Clouds (Full Un-Subsampled Stanford Meshes &amp; RCSB PDB Proteins)</text>',
        '<text x="28" y="50" class="sub">Ground-truth recall: .ply mesh face edges (Bunny 35.9k, Dragon 437.6k) &amp; sequential C-alpha backbone edges (PDB) | 1-thread</text>',
    ]

    # Left panel: Recall (%) on the 3 non-trivial datasets (Bunny, Dragon, 6VXX)
    lx, ly, lw, lh = 35, 75, 480, 340
    svg.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{lx+16}" y="{ly+24}" class="panel">Ground-Truth Edge Recall (%) — Scale from 95% to 100%</text>')

    focus = [r for r in rows if float(r["dt3d_recall_pct"]) < 100.0]
    if not focus:
        focus = rows[:3]
    base_y = ly + 270
    group_w = 130
    bar_w = 24
    for gi, r in enumerate(focus):
        gx = lx + 42 + gi * (group_w + 18)
        vals = [
            (float(r["dt3d_recall_pct"]), "#94a3b8"),
            (float(r["lg1p_recall_pct"]), "#60a5fa"),
            (float(r["lg2p_recall_pct"]), "#2563eb"),
            (float(r["knn_recall_pct"]), "#f59e0b"),
        ]
        for bi, (pct, col) in enumerate(vals):
            clamped = max(95.0, min(100.0, pct))
            bh = int(190 * (clamped - 95.0) / 5.0)
            bx = gx + bi * (bar_w + 4)
            by = base_y - bh
            svg.append(f'<rect x="{bx}" y="{by}" width="{bar_w}" height="{bh}" rx="3" fill="{col}"/>')
            svg.append(f'<text x="{bx + bar_w/2}" y="{by - 4}" text-anchor="middle" class="val">{pct:.2f}</text>')
        short_name = str(r["dataset"]).split("/")[-1].replace(".ply", "").replace(".pdb", "")
        svg.append(f'<text x="{gx + 54}" y="{base_y + 18}" text-anchor="middle" class="lbl">{_esc(short_name)}</text>')
        svg.append(f'<text x="{gx + 54}" y="{base_y + 33}" text-anchor="middle" class="sub">n={int(r["n"]):,}</text>')
    svg.append(f'<line x1="{lx+24}" y1="{base_y}" x2="{lx+lw-24}" y2="{base_y}" stroke="#cbd5e1"/>')

    # Right panel: Average degree across all 6 real 3D datasets
    rx, ry, rw, rh = 535, 75, 475, 340
    svg.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{rx+16}" y="{ry+24}" class="panel">Average Vertex Degree (All 6 Real 3D Datasets)</text>')

    max_deg = max(float(r["knn_deg"]) for r in rows)
    row_h = 42
    bar_x0 = rx + 115
    bar_max_w = 285
    for idx, r in enumerate(rows):
        y0 = ry + 48 + idx * row_h
        short_name = str(r["dataset"]).split("/")[-1].replace(".ply", "").replace(".pdb", "")
        svg.append(f'<text x="{rx+14}" y="{y0+16}" class="lbl">{_esc(short_name)}</text>')
        w_dt = bar_max_w * float(r["dt3d_deg"]) / max_deg
        w_lg1 = bar_max_w * float(r["lg1p_deg"]) / max_deg
        w_lg2 = bar_max_w * float(r["lg2p_deg"]) / max_deg
        w_knn = bar_max_w * float(r["knn_deg"]) / max_deg
        svg.append(f'<rect x="{bar_x0}" y="{y0}" width="{w_lg2:.1f}" height="12" rx="2" fill="#2563eb"/>')
        svg.append(f'<rect x="{bar_x0}" y="{y0}" width="{w_lg1:.1f}" height="12" rx="2" fill="#60a5fa"/>')
        svg.append(f'<rect x="{bar_x0}" y="{y0}" width="{w_dt:.1f}" height="12" rx="2" fill="#94a3b8"/>')
        svg.append(f'<text x="{bar_x0 + w_lg2 + 5:.1f}" y="{y0+10}" class="val">{float(r["lg2p_deg"]):.1f}</text>')

        svg.append(f'<rect x="{bar_x0}" y="{y0+15}" width="{w_knn:.1f}" height="12" rx="2" fill="#f59e0b"/>')
        svg.append(f'<text x="{bar_x0 + w_knn + 5:.1f}" y="{y0+25}" class="val">{float(r["knn_deg"]):.1f}</text>')

    ly_leg = ry + rh - 18
    legend_items = [("#94a3b8", "3D DT"), ("#60a5fa", "LG 1-Pass"), ("#2563eb", "LG 2-Pass"), ("#f59e0b", "Matched k-NN")]
    lx_cur = rx + 18
    for col, txt in legend_items:
        svg.append(f'<rect x="{lx_cur}" y="{ly_leg-9}" width="11" height="11" rx="2" fill="{col}"/>')
        svg.append(f'<text x="{lx_cur+15}" y="{ly_leg}" class="lbl">{txt}</text>')
        lx_cur += 110

    svg.append("</svg>")
    out_path.write_text("\n".join(svg) + "\n", encoding="utf-8")


def generate_pareto_chart(
    rows_2d: List[Dict[str, object]],
    rows_3d: List[Dict[str, object]],
    out_path: Path,
) -> None:
    W, H = 1040, 440
    svg: List[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>',
        '  .title { font: bold 16px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #111827; }',
        '  .sub { font: 12px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #4b5563; }',
        '  .panel { font: bold 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #1f2937; }',
        '  .lbl { font: 11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #374151; }',
        '  .val { font: bold 11px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; fill: #111827; }',
        '</style>',
        '<text x="28" y="32" class="title">Official External Benchmark Pareto Frontier (2D TSPLIB &amp; Real 3D Point Clouds)</text>',
        '<text x="28" y="50" class="sub">Generated directly from benchmarks/data/full_benchmark_results.json | Single-threaded, 5-run 20% trimmed mean</text>',
    ]

    # Left panel: 2D TSPLIB Pareto (Avg Degree vs Optimal Recall %; top-left is better)
    lx, ly, lw, lh = 35, 72, 470, 335
    svg.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{lx+16}" y="{ly+24}" class="panel">2D TSPLIB Pareto (16 Maps, 5,470 Opt Edges) — Top-Left Wins</text>')

    px0, py0, pw, ph = lx + 68, ly + 45, 365, 230
    svg.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" stroke="#94a3b8"/>')
    svg.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" stroke="#94a3b8"/>')
    svg.append(f'<text x="{px0+pw/2}" y="{py0+ph+36}" text-anchor="middle" class="lbl">Average Vertex Degree</text>')
    svg.append(f'<text x="{lx+18}" y="{py0+ph/2}" text-anchor="middle" transform="rotate(-90 {lx+18} {py0+ph/2})" class="lbl">Optimal Recall (%)</text>')

    tot_opt = sum(int(r["n"]) for r in rows_2d)
    dt_deg = sum(float(r["dt_deg"]) for r in rows_2d) / len(rows_2d)
    lg_deg = sum(float(r["lg2p_deg"]) for r in rows_2d) / len(rows_2d)
    knn_deg = sum(float(r["knn_deg"]) for r in rows_2d) / len(rows_2d)
    dt_rec = 100.0 * (1.0 - sum(int(r["dt_miss"]) for r in rows_2d) / tot_opt)
    lg_rec = 100.0 * (1.0 - sum(int(r["lg2p_miss"]) for r in rows_2d) / tot_opt)
    knn_rec = 100.0 * (1.0 - sum(int(r["knn_miss"]) for r in rows_2d) / tot_opt)

    x_min, x_max = 4.5, 13.5
    y_min, y_max = 99.2, 100.0
    for tick in (99.2, 99.4, 99.6, 99.8, 100.0):
        ty = py0 + ph - ph * (tick - y_min) / (y_max - y_min)
        svg.append(f'<line x1="{px0-4}" y1="{ty:.1f}" x2="{px0}" y2="{ty:.1f}" stroke="#94a3b8"/>')
        svg.append(f'<text x="{px0-8}" y="{ty+4:.1f}" text-anchor="end" class="sub">{tick:.1f}%</text>')

    pts_2d = [
        ("Plain DT", dt_deg, dt_rec, "#94a3b8", 10, 4),
        ("2-Pass lensGraft", lg_deg, lg_rec, "#2563eb", -65, -14),
        ("Matched k-NN", knn_deg, knn_rec, "#f59e0b", -125, 18),
    ]
    for name, deg, rec, col, dx, dy in pts_2d:
        cx = px0 + pw * (deg - x_min) / (x_max - x_min)
        cy = py0 + ph - ph * (rec - y_min) / (y_max - y_min)
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="7" fill="{col}" stroke="#ffffff" stroke-width="2"/>')
        svg.append(f'<text x="{cx+dx:.1f}" y="{cy+dy:.1f}" class="val">{name} ({deg:.2f}, {rec:.2f}%)</text>')

    # Right panel: 3D Real-World Pareto on 6VXX (2,916 C-alpha atoms) — Top-Left Wins
    rx, ry, rw, rh = 530, 72, 475, 335
    svg.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" rx="8" fill="#f9fafb" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{rx+16}" y="{ry+24}" class="panel">3D Protein 6VXX Pareto (2,916 C-alpha) — Top-Left Wins</text>')

    rpx0, rpy0, rpw, rph = rx + 68, ry + 45, 370, 230
    svg.append(f'<line x1="{rpx0}" y1="{rpy0+rph}" x2="{rpx0+rpw}" y2="{rpy0+rph}" stroke="#94a3b8"/>')
    svg.append(f'<line x1="{rpx0}" y1="{rpy0}" x2="{rpx0}" y2="{rpy0+rph}" stroke="#94a3b8"/>')
    svg.append(f'<text x="{rpx0+rpw/2}" y="{rpy0+rph+36}" text-anchor="middle" class="lbl">Average Vertex Degree</text>')
    svg.append(f'<text x="{rx+18}" y="{rpy0+rph/2}" text-anchor="middle" transform="rotate(-90 {rx+18} {rpy0+rph/2})" class="lbl">Optimal Recall (%)</text>')

    rx_min, rx_max = 14.0, 26.0
    ry_min, ry_max = 99.3, 100.0
    for tick in (99.4, 99.6, 99.8, 100.0):
        ty = rpy0 + rph - rph * (tick - ry_min) / (ry_max - ry_min)
        svg.append(f'<line x1="{rpx0-4}" y1="{ty:.1f}" x2="{rpx0}" y2="{ty:.1f}" stroke="#94a3b8"/>')
        svg.append(f'<text x="{rpx0-8}" y="{ty+4:.1f}" text-anchor="end" class="sub">{tick:.1f}%</text>')

    row_6vxx = next((r for r in rows_3d if "6VXX" in str(r["dataset"])), rows_3d[-1])
    pts_3d = [
        ("3D DT", float(row_6vxx["dt3d_deg"]), float(row_6vxx["dt3d_recall_pct"]), "#94a3b8", 10, 4),
        ("LG 1-Pass", float(row_6vxx["lg1p_deg"]), float(row_6vxx["lg1p_recall_pct"]), "#60a5fa", -55, -14),
        ("LG 2-Pass", float(row_6vxx["lg2p_deg"]), float(row_6vxx["lg2p_recall_pct"]), "#2563eb", 10, -10),
        ("Matched 21-NN", float(row_6vxx["knn_deg"]), float(row_6vxx["knn_recall_pct"]), "#f59e0b", -95, 18),
    ]
    rx_min, rx_max = 14.0, 26.0
    ry_min, ry_max = 99.3, 100.0
    for name, deg, rec, col, dx, dy in pts_3d:
        cx = rpx0 + rpw * (deg - rx_min) / (rx_max - rx_min)
        cy = rpy0 + rph - rph * (rec - ry_min) / (ry_max - ry_min)
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="7" fill="{col}" stroke="#ffffff" stroke-width="2"/>')
        svg.append(f'<text x="{cx+dx:.1f}" y="{cy+dy:.1f}" class="val">{name} ({deg:.1f}, {rec:.2f}%)</text>')

    svg.append("</svg>")
    out_path.write_text("\n".join(svg) + "\n", encoding="utf-8")


def main() -> None:
    if not RESULTS_PATH.exists():
        raise FileNotFoundError(f"Missing {RESULTS_PATH}. Run benchmarks/run_full_benchmarks.py first.")
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    out_2d = FIG_DIR / "16_external_2d_tsplib_benchmark.svg"
    out_3d = FIG_DIR / "17_external_3d_real_clouds_benchmark.svg"
    out_pareto = FIG_DIR / "18_official_pareto_2d_3d.svg"
    generate_2d_chart(data["2d_tsplib"], out_2d)
    generate_3d_chart(data["3d_clouds"], out_3d)
    generate_pareto_chart(data["2d_tsplib"], data["3d_clouds"], out_pareto)
    print(f"Generated:\n  - {out_2d}\n  - {out_3d}\n  - {out_pareto}")


if __name__ == "__main__":
    main()
