#!/usr/bin/env python3
"""
Generate 3 crisp, dark-themed SVG explanatory graphics for Delkin & Delkin+-
using verified data from explore_non_delaunay.py and data/tsplib_results.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

from lensgraft import angle_at as _angle_at, delaunay_triangulation, norm_edge, solve_exact_held_karp, tour_edges

OUT_DIR = Path(__file__).parent / "figures"
RESULTS_PATH = Path(__file__).parent / "data" / "tsplib_results.json"


def make_fig1_minimal_6dot() -> None:
    pts = [
        (88.36, 48.13),  # 0
        (84.81, 14.23),  # 1
        (61.01, 47.30),  # 2
        (84.73, 61.40),  # 3
        (88.65, 93.85),  # 4 (hull tip)
        (76.98, 50.17),  # 5 (interior)
    ]
    tour = solve_exact_held_karp(pts)
    del_edges, _ = delaunay_triangulation(pts)
    del_set = set(del_edges)
    opt_edges = tour_edges(tour)
    non_del = set(opt_edges) - del_set
    u, v = next(iter(non_del))  # (4, 5)

    # Quad vertices: (4, 2, 5, 3), blocker = (2, 3)
    a, b = 2, 3
    ang_a = _angle_at(pts[u], pts[a], pts[v])
    ang_b = _angle_at(pts[u], pts[b], pts[v])
    ang_sum = ang_a + ang_b

    # Map coordinates into SVG box (left side plot, right side callout card)
    W, H = 920, 560
    xs = [p[0] for p in pts]
    ys = [p[1] for p in pts]
    min_x, max_x = min(xs), max(xs)
    min_y, max_y = min(ys), max(ys)
    pad_l, pad_t, plot_w, plot_h = 80, 95, 420, 410
    scale = min(plot_w / (max_x - min_x), plot_h / (max_y - min_y))
    ox = pad_l + (plot_w - (max_x - min_x) * scale) / 2 - min_x * scale
    oy = pad_t + (plot_h + (max_y - min_y) * scale) / 2 + min_y * scale

    def sx(p): return p[0] * scale + ox
    def sy(p): return oy - p[1] * scale

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #1e293b; stroke: #334155; stroke-width: 1.5; rx: 12; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2 { fill: #38bdf8; font: 700 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; letter-spacing: 0.06em; }',
        '    .body { fill: #e2e8f0; font: 400 13.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .mono { fill: #cbd5e1; font: 600 12.5px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .dotlbl { fill: #f8fafc; font: 700 13px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        '<text x="36" y="42" class="title">The 6-Dot Minimal Non-Delaunay TSP Trap</text>',
        '<text x="36" y="65" class="sub">Shrunk from random 13-dot tours until no single dot can be removed — 6 dots is the exact minimum.</text>',
    ]

    # Highlight the flipped convex quad (4 -> 2 -> 5 -> 3)
    quad_pts = " ".join(f"{sx(pts[i]):.1f},{sy(pts[i]):.1f}" for i in (u, a, v, b))
    parts.append(f'<polygon points="{quad_pts}" fill="rgba(251, 191, 36, 0.14)" stroke="rgba(251, 191, 36, 0.45)" stroke-width="1.5"/>')

    # Draw Delaunay edges
    for i, j in del_edges:
        if norm_edge(i, j) == norm_edge(a, b):
            continue
        parts.append(f'<line x1="{sx(pts[i]):.1f}" y1="{sy(pts[i]):.1f}" x2="{sx(pts[j]):.1f}" y2="{sy(pts[j]):.1f}" stroke="#475569" stroke-width="1.5" stroke-dasharray="5,4"/>')

    # Draw blocking Delaunay edge (2, 3)
    parts.append(f'<line x1="{sx(pts[a]):.1f}" y1="{sy(pts[a]):.1f}" x2="{sx(pts[b]):.1f}" y2="{sy(pts[b]):.1f}" stroke="#38bdf8" stroke-width="2.8" stroke-dasharray="7,5"/>')

    # Draw optimal tour edges
    for i, j in opt_edges:
        if norm_edge(i, j) == norm_edge(u, v):
            continue
        parts.append(f'<line x1="{sx(pts[i]):.1f}" y1="{sy(pts[i]):.1f}" x2="{sx(pts[j]):.1f}" y2="{sy(pts[j]):.1f}" stroke="#4ade80" stroke-width="3.2"/>')

    # Draw non-Delaunay optimal edge (4, 5)
    parts.append(f'<line x1="{sx(pts[u]):.1f}" y1="{sy(pts[u]):.1f}" x2="{sx(pts[v]):.1f}" y2="{sy(pts[v]):.1f}" stroke="#f43f5e" stroke-width="4.2"/>')

    # Label edges on plot
    mx_uv, my_uv = (sx(pts[u]) + sx(pts[v])) / 2, (sy(pts[u]) + sy(pts[v])) / 2
    parts.append(f'<rect x="{mx_uv - 122:.1f}" y="{my_uv - 24:.1f}" width="114" height="22" rx="5" fill="#0f172a" stroke="#f43f5e" stroke-width="1.2"/>')
    parts.append(f'<text x="{mx_uv - 65:.1f}" y="{my_uv - 9:.1f}" text-anchor="middle" fill="#fda4af" font-size="11.5" font-weight="700" font-family="sans-serif">Non-Delaunay!</text>')

    mx_ab, my_ab = (sx(pts[a]) + sx(pts[b])) / 2, (sy(pts[a]) + sy(pts[b])) / 2
    parts.append(f'<text x="{mx_ab - 38:.1f}" y="{my_ab - 8:.1f}" fill="#38bdf8" font-size="11.5" font-weight="700" font-family="sans-serif">Delaunay edge</text>')

    # Draw dots & labels
    offsets = {0: (13, 4), 1: (13, 4), 2: (-22, 4), 3: (13, -4), 4: (13, 4), 5: (-22, 16)}
    for idx, p in enumerate(pts):
        x, y = sx(p), sy(p)
        fill = "#f43f5e" if idx in (u, v) else ("#38bdf8" if idx in (a, b) else "#e2e8f0")
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7.5" fill="{fill}" stroke="#0f172a" stroke-width="2.2"/>')
        dx, dy = offsets[idx]
        parts.append(f'<text x="{x + dx:.1f}" y="{y + dy:.1f}" class="dotlbl">{idx}</text>')

    # Right-side explanation card
    cx, cy = 530, 95
    parts += [
        f'<rect class="card" x="{cx}" y="{cy}" width="354" height="420"/>',
        f'<text x="{cx+20}" y="{cy+32}" class="h2">WHAT MAKES THIS HAPPEN</text>',
        f'<text x="{cx+20}" y="{cy+60}" class="body">• Every minimal non-Delaunay optimal edge</text>',
        f'<text x="{cx+30}" y="{cy+80}" class="body">(40 / 40 tested!) crosses <tspan fill="#38bdf8" font-weight="700">exactly 1</tspan> Delaunay edge.</text>',
        f'<text x="{cx+20}" y="{cy+110}" class="body">• It is just the opposite diagonal of a single</text>',
        f'<text x="{cx+30}" y="{cy+130}" class="body">convex Delaunay quad <tspan fill="#fbbf24" font-weight="700">(4, 2, 5, 3)</tspan>.</text>',
        f'<text x="{cx+20}" y="{cy+160}" class="body">• Opposite angles across the red diagonal:</text>',
        f'<text x="{cx+30}" y="{cy+184}" class="mono">∠4-2-5 = {ang_a:.1f}°   ∠4-3-5 = {ang_b:.1f}°</text>',
        f'<text x="{cx+30}" y="{cy+206}" class="mono" fill="#fbbf24">Sum = {ang_sum:.1f}°  (just past 180°, ≤ 240°!)</text>',
        f'<text x="{cx+20}" y="{cy+238}" class="body">• Dots <tspan font-weight="700">0 &amp; 1</tspan> anchor the bottom of the tour,</text>',
        f'<text x="{cx+30}" y="{cy+258}" class="body">pulling dots 2 &amp; 3 to opposite sides so the</text>',
        f'<text x="{cx+30}" y="{cy+278}" class="body">optimal loop shoots straight across (4, 5).</text>',
        f'<line x1="{cx+20}" y1="{cy+300}" x2="{cx+334}" y2="{cy+300}" stroke="#334155" stroke-width="1"/>',
        f'<text x="{cx+20}" y="{cy+326}" class="h2">LEGEND</text>',
        f'<line x1="{cx+20}" y1="{cy+348}" x2="{cx+54}" y2="{cy+348}" stroke="#f43f5e" stroke-width="4"/>',
        f'<text x="{cx+64}" y="{cy+353}" class="body">Non-Delaunay optimal edge (caught by Delkin)</text>',
        f'<line x1="{cx+20}" y1="{cy+373}" x2="{cx+54}" y2="{cy+373}" stroke="#4ade80" stroke-width="3.2"/>',
        f'<text x="{cx+64}" y="{cy+378}" class="body">Optimal tour edges (in Delaunay)</text>',
        f'<line x1="{cx+20}" y1="{cy+398}" x2="{cx+54}" y2="{cy+398}" stroke="#38bdf8" stroke-width="2.8" stroke-dasharray="6,4"/>',
        f'<text x="{cx+64}" y="{cy+403}" class="body">Blocking Delaunay diagonal (2, 3)</text>',
        '</svg>',
    ]
    (OUT_DIR / "01_minimal_6dot_trap.svg").write_text("\n".join(parts), encoding="utf-8")


def make_fig2_delkin_rule() -> None:
    W, H = 920, 440
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #1e293b; stroke: #334155; stroke-width: 1.5; rx: 12; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2g { fill: #4ade80; font: 700 15px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2r { fill: #f87171; font: 700 15px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .body { fill: #cbd5e1; font: 400 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .mono { fill: #f8fafc; font: 700 13px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        '<text x="36" y="42" class="title">The Delkin Rule: Add Near-Cocircular Quad Flips (≤ 240°)</text>',
        '<text x="36" y="65" class="sub">For every interior Delaunay edge (a, b) forming a convex quad (u, a, v, b), check α = ∠uav + ∠ubv.</text>',
    ]

    # Left panel: KEEP (near-cocircular, ~198°)
    lx, ly = 36, 90
    parts.append(f'<rect class="card" x="{lx}" y="{ly}" width="410" height="318"/>')
    parts.append(f'<text x="{lx+20}" y="{ly+32}" class="h2g">KEEP: Near-Cocircular Quad (α ≤ 240°)</text>')
    # Quad coords inside left card: u top, v bottom, a left, b right (almost on a circle!)
    u1, v1, a1, b1 = (lx + 205, ly + 72), (lx + 205, ly + 236), (lx + 128, ly + 154), (lx + 282, ly + 154)
    # Draw faint circumcircle hint
    parts.append(f'<circle cx="{lx+205}" cy="{ly+154}" r="82" fill="none" stroke="rgba(148,163,184,0.22)" stroke-width="1.5" stroke-dasharray="4,4"/>')
    q1 = f"{u1[0]},{u1[1]} {a1[0]},{a1[1]} {v1[0]},{v1[1]} {b1[0]},{b1[1]}"
    parts.append(f'<polygon points="{q1}" fill="rgba(74, 222, 128, 0.12)" stroke="#64748b" stroke-width="2"/>')
    parts.append(f'<line x1="{a1[0]}" y1="{a1[1]}" x2="{b1[0]}" y2="{b1[1]}" stroke="#38bdf8" stroke-width="2.4" stroke-dasharray="6,4"/>')
    parts.append(f'<line x1="{u1[0]}" y1="{u1[1]}" x2="{v1[0]}" y2="{v1[1]}" stroke="#4ade80" stroke-width="3.6"/>')
    for (x, y), lbl, (dx, dy) in [(u1, "u", (10, -4)), (v1, "v", (10, 12)), (a1, "a", (-18, 4)), (b1, "b", (12, 4))]:
        parts.append(f'<circle cx="{x}" cy="{y}" r="6" fill="#f8fafc" stroke="#0f172a" stroke-width="2"/>')
        parts.append(f'<text x="{x+dx}" y="{y+dy}" class="mono">{lbl}</text>')
    parts.append(f'<text x="{lx+20}" y="{ly+274}" class="mono" fill="#4ade80">α = ∠uav + ∠ubv ≈ 198°  ≤  240°  →  ADD (u, v)</text>')
    parts.append(f'<text x="{lx+20}" y="{ly+296}" class="body">Delaunay barely chose (a, b) — optimal shortcuts live here.</text>')

    # Right panel: SKIP (flat/stretched, ~285°)
    rx, ry = 474, 90
    parts.append(f'<rect class="card" x="{rx}" y="{ry}" width="410" height="318"/>')
    parts.append(f'<text x="{rx+20}" y="{ry+32}" class="h2r">SKIP: Stretched / Flat Quad (α &gt; 240°)</text>')
    u2, v2, a2, b2 = (rx + 48, ry + 154), (rx + 362, ry + 154), (rx + 205, ry + 114), (rx + 205, ry + 194)
    q2 = f"{u2[0]},{u2[1]} {a2[0]},{a2[1]} {v2[0]},{v2[1]} {b2[0]},{b2[1]}"
    parts.append(f'<polygon points="{q2}" fill="rgba(248, 113, 113, 0.10)" stroke="#64748b" stroke-width="2"/>')
    parts.append(f'<line x1="{a2[0]}" y1="{a2[1]}" x2="{b2[0]}" y2="{b2[1]}" stroke="#38bdf8" stroke-width="2.6"/>')
    parts.append(f'<line x1="{u2[0]}" y1="{u2[1]}" x2="{v2[0]}" y2="{v2[1]}" stroke="rgba(248, 113, 113, 0.65)" stroke-width="2.4" stroke-dasharray="6,6"/>')
    # Little X over skipped diagonal
    parts.append(f'<text x="{rx+205}" y="{ry+160}" text-anchor="middle" fill="#f87171" font-size="22" font-weight="800" font-family="sans-serif">✕</text>')
    for (x, y), lbl, (dx, dy) in [(u2, "u", (-18, 4)), (v2, "v", (12, 4)), (a2, "a", (10, -6)), (b2, "b", (10, 14))]:
        parts.append(f'<circle cx="{x}" cy="{y}" r="6" fill="#f8fafc" stroke="#0f172a" stroke-width="2"/>')
        parts.append(f'<text x="{x+dx}" y="{y+dy}" class="mono">{lbl}</text>')
    parts.append(f'<text x="{rx+20}" y="{ry+274}" class="mono" fill="#f87171">α = ∠uav + ∠ubv ≈ 290°  &gt;  240°  →  SKIP (u, v)</text>')
    parts.append(f'<text x="{rx+20}" y="{ry+296}" class="body">0 optimal edges lost across 6,500 random + 2,158 TSPLIB edges.</text>')

    parts.append('</svg>')
    (OUT_DIR / "02_delkin_rule_diagram.svg").write_text("\n".join(parts), encoding="utf-8")


def make_fig3_tsplib_chart() -> None:
    data = json.loads(RESULTS_PATH.read_text(encoding="utf-8"))
    tot_n = sum(r["n"] for r in data.values())
    m_del = sum(r["delaunay"]["missed"] for r in data.values())
    m_dk = sum(r["delkin_240"]["missed"] for r in data.values())
    m_adq = sum(r["adq"]["missed"] for r in data.values())
    m_pm = sum(r["delkin_pm"]["missed"] for r in data.values())
    m_o2 = sum(r["o2d"]["missed"] for r in data.values())
    e_del = sum(r["delaunay"]["edges"] for r in data.values())
    e_dk = sum(r["delkin_240"]["edges"] for r in data.values())
    e_adq = sum(r["adq"]["edges"] for r in data.values())
    e_pm = sum(r["delkin_pm"]["edges"] for r in data.values())
    e_o2 = sum(r["o2d"]["edges"] for r in data.values())

    pcb = data["pcb442"]
    ms_dk = pcb["delkin_240"]["ms"]
    ms_pm = pcb["delkin_pm"]["ms"]
    ms_o2 = pcb["o2d"]["ms"]

    W, H = 980, 520
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #1e293b; stroke: #334155; stroke-width: 1.5; rx: 12; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2 { fill: #38bdf8; font: 700 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; letter-spacing: 0.05em; }',
        '    .lbl { fill: #e2e8f0; font: 600 12.8px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .val { fill: #f8fafc; font: 700 12px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .muted { fill: #94a3b8; font: 400 11.8px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        f'<text x="36" y="42" class="title">Real TSPLIB Benchmarks (16 Maps, {tot_n:,} Optimal Edges)</text>',
        '<text x="36" y="65" class="sub">eil51, berlin52, st70, eil76, pr76, kroA/C/D100, rd100, eil101, lin105, ch130, ch150, tsp225, a280, pcb442</text>',
    ]

    # Left panel: Missed Optimal Edges (lower is better!) — includes All Delaunay Quads
    lx, ly, lw, lh = 36, 90, 465, 395
    parts.append(f'<rect class="card" x="{lx}" y="{ly}" width="{lw}" height="{lh}"/>')
    parts.append(f'<text x="{lx+20}" y="{ly+32}" class="h2">MISSED OPTIMAL EDGES (LOWER IS BETTER)</text>')
    rows_l = [
        ("Plain Delaunay", m_del, e_del, "#94a3b8"),
        ("Delkin (≤ 240°)", m_dk, e_dk, "#38bdf8"),
        ("All Delaunay Quads", m_adq, e_adq, "#c084fc"),
        ("Order-2 Delaunay", m_o2, e_o2, "#fbbf24"),
        ("DelkinPM (hybrid)", m_pm, e_pm, "#4ade80"),
    ]
    bar_x = lx + 162
    max_bar_w = 152
    for idx, (label, miss, edges, col) in enumerate(rows_l):
        y = ly + 64 + idx * 60
        bw = max(8, (miss / m_del) * max_bar_w)
        pct = 100 * (tot_n - miss) / tot_n
        parts.append(f'<text x="{lx+20}" y="{y+18}" class="lbl">{label}</text>')
        parts.append(f'<text x="{lx+20}" y="{y+35}" class="muted">{edges:,} edges</text>')
        parts.append(f'<rect x="{bar_x}" y="{y+4}" width="{bw:.1f}" height="24" rx="5" fill="{col}"/>')
        parts.append(f'<text x="{bar_x + bw + 9:.1f}" y="{y+21}" class="val">{miss} miss ({pct:.2f}%)</text>')

    parts.append(f'<text x="{lx+20}" y="{ly+376}" class="muted">DelkinPM beat Order-2 Delaunay (5 vs 6 misses; 13/16 vs 12/16 perfect).</text>')

    # Right panel: Build Speed on pcb442 (442 cities)
    rx, ry, rw, rh = 525, 90, 419, 395
    parts.append(f'<rect class="card" x="{rx}" y="{ry}" width="{rw}" height="{rh}"/>')
    parts.append(f'<text x="{rx+20}" y="{ry+32}" class="h2">BUILD SPEED ON pcb442 (442 CITIES)</text>')
    rows_r = [
        ("Delkin (≤ 240°)", ms_dk, "0 misses • 13.9× faster!", "#38bdf8"),
        ("DelkinPM", ms_pm, "0 misses • 1.3× faster", "#4ade80"),
        ("Order-2 Delaunay", ms_o2, "0 misses • baseline", "#fbbf24"),
    ]
    r_bar_x = rx + 148
    r_max_w = 168
    for idx, (label, ms, note, col) in enumerate(rows_r):
        y = ry + 78 + idx * 80
        bw = max(10, (ms / ms_o2) * r_max_w)
        parts.append(f'<text x="{rx+20}" y="{y+18}" class="lbl">{label}</text>')
        parts.append(f'<text x="{rx+20}" y="{y+36}" class="muted">{note}</text>')
        parts.append(f'<rect x="{r_bar_x}" y="{y+4}" width="{bw:.1f}" height="26" rx="5" fill="{col}"/>')
        parts.append(f'<text x="{r_bar_x + bw + 9:.1f}" y="{y+22}" class="val">{ms:.1f} ms</text>')

    # Callout box inside right panel
    parts.append(f'<rect x="{rx+20}" y="{ry+316}" width="{rw-40}" height="58" rx="8" fill="rgba(56, 189, 248, 0.12)" stroke="#38bdf8" stroke-width="1.2"/>')
    parts.append(f'<text x="{rx+32}" y="{ry+337}" fill="#e0f2fe" font-size="12.2" font-weight="700" font-family="sans-serif">Delkin (≤ 240°) beat All Delaunay Quads on edge count</text>')
    parts.append(f'<text x="{rx+32}" y="{ry+356}" fill="#bae6fd" font-size="11.8" font-family="sans-serif">(20% fewer edges than Order-2) &amp; caught kroA100/kroD100!</text>')

    parts.append('</svg>')
    (OUT_DIR / "03_tsplib_benchmark_chart.svg").write_text("\n".join(parts), encoding="utf-8")


def make_fig4_delkin_pm() -> None:
    W, H = 980, 585
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #1e293b; stroke: #334155; stroke-width: 1.5; rx: 12; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2b { fill: #38bdf8; font: 700 14.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2g { fill: #4ade80; font: 700 14.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2p { fill: #c084fc; font: 700 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; letter-spacing: 0.04em; }',
        '    .body { fill: #cbd5e1; font: 400 12.6px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .mono { fill: #f8fafc; font: 700 12.4px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        '<text x="36" y="42" class="title">How DelkinPM Works (And Why It Beats Order-2 Delaunay)</text>',
        '<text x="36" y="65" class="sub">Delaunay + near-cocircular quads (≤ 240°), plus only the rare multi-crossing Order-2 Delaunay edges that quads miss.</text>',
    ]

    # Top glossary strip: plain-English definitions of Delaunay, All Delaunay Quads, and Order-2 Delaunay
    gx, gy, gw, gh = 36, 84, 908, 86
    parts.append(f'<rect class="card" x="{gx}" y="{gy}" width="{gw}" height="{gh}"/>')
    parts.append(f'<text x="{gx+18}" y="{gy+24}" class="h2p">QUICK GUIDE — HOW THESE GRAPHS COMPARE TO PLAIN DELAUNAY</text>')
    parts.append(f'<text x="{gx+18}" y="{gy+46}" class="body"><tspan fill="#f8fafc" font-weight="700">Plain Delaunay:</tspan> Connect two dots if a circle through them holds <tspan fill="#38bdf8" font-weight="700">0</tspan> other dots.   <tspan fill="#f8fafc" font-weight="700">All Delaunay Quads:</tspan> Plain Delaunay + the crossing diagonal of every convex 4-dot quad.</text>')
    parts.append(f'<text x="{gx+18}" y="{gy+68}" class="body"><tspan fill="#f8fafc" font-weight="700">Order-2 Delaunay:</tspan> Connect two dots if a circle through them holds <tspan fill="#fbbf24" font-weight="700">≤ 1</tspan> other dot — slower, but catches rare edges crossing <tspan fill="#4ade80" font-weight="700">2+</tspan> Delaunay edges that Quads miss.</text>')

    # Left panel: Step 1 — Delkin (<= 240°)
    lx, ly, lw, lh = 36, 186, 440, 304
    parts.append(f'<rect class="card" x="{lx}" y="{ly}" width="{lw}" height="{lh}"/>')
    parts.append(f'<text x="{lx+20}" y="{ly+30}" class="h2b">STEP 1: Start with Delkin (Quads ≤ 240°)</text>')
    parts.append(f'<text x="{lx+20}" y="{ly+50}" class="body">Skip Order-2 circle tests on ALL Delaunay Quads — just check angle sum.</text>')

    u1, v1 = (lx + 220, ly + 84), (lx + 220, ly + 218)
    a1, b1 = (lx + 152, ly + 150), (lx + 290, ly + 150)
    d_extra = (lx + 172, ly + 114)
    parts.append(f'<circle cx="{lx+220}" cy="{ly+151}" r="68" fill="rgba(56,189,248,0.06)" stroke="rgba(148,163,184,0.35)" stroke-width="1.5" stroke-dasharray="4,4"/>')
    q1 = f"{u1[0]},{u1[1]} {a1[0]},{a1[1]} {v1[0]},{v1[1]} {b1[0]},{b1[1]}"
    parts.append(f'<polygon points="{q1}" fill="rgba(56, 189, 248, 0.12)" stroke="#64748b" stroke-width="1.8"/>')
    parts.append(f'<line x1="{a1[0]}" y1="{a1[1]}" x2="{b1[0]}" y2="{b1[1]}" stroke="#94a3b8" stroke-width="2" stroke-dasharray="5,4"/>')
    parts.append(f'<line x1="{u1[0]}" y1="{u1[1]}" x2="{v1[0]}" y2="{v1[1]}" stroke="#38bdf8" stroke-width="3.6"/>')
    for (x, y), lbl, (dx, dy), col in [
        (u1, "u", (10, -2), "#f8fafc"),
        (v1, "v", (10, 12), "#f8fafc"),
        (a1, "a", (-18, 4), "#fbbf24"),
        (b1, "b", (12, 4), "#f8fafc"),
        (d_extra, "d", (-16, -6), "#fbbf24"),
    ]:
        parts.append(f'<circle cx="{x}" cy="{y}" r="5.8" fill="{col}" stroke="#0f172a" stroke-width="2"/>')
        parts.append(f'<text x="{x+dx}" y="{y+dy}" class="mono">{lbl}</text>')
    parts.append(f'<text x="{lx+20}" y="{ly+256}" class="mono" fill="#38bdf8">Keeps (u, v) even when 2 dots (a, d) sit in circle!</text>')
    parts.append(f'<text x="{lx+20}" y="{ly+278}" class="body">Catches kroA100 &amp; kroD100 edges that Order-2 Delaunay drops.</text>')

    # Right panel: Step 2 — Add only the multi-crossing Order-2 edges that Quads miss
    rx, ry, rw, rh = 504, 186, 440, 304
    parts.append(f'<rect class="card" x="{rx}" y="{ry}" width="{rw}" height="{rh}"/>')
    parts.append(f'<text x="{rx+20}" y="{ry+30}" class="h2g">STEP 2: Add Multi-Crossing Order-2 Edges</text>')
    parts.append(f'<text x="{rx+20}" y="{ry+50}" class="body">Only check 2-hop pairs (u–c–v) NOT in All Delaunay Quads.</text>')

    u2, v2 = (rx + 112, ry + 158), (rx + 328, ry + 158)
    c2 = (rx + 220, ry + 124)
    w1, w2 = (rx + 182, ry + 218), (rx + 262, ry + 218)
    parts.append(f'<circle cx="{rx+220}" cy="{ry+148}" r="108" fill="rgba(74,222,128,0.06)" stroke="rgba(74,222,128,0.45)" stroke-width="1.5" stroke-dasharray="5,4"/>')
    for p_end, dash, col in [(u2, "", "#64748b"), (v2, "", "#64748b"), (w1, "5,4", "#f87171"), (w2, "5,4", "#f87171")]:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        parts.append(f'<line x1="{c2[0]}" y1="{c2[1]}" x2="{p_end[0]}" y2="{p_end[1]}" stroke="{col}" stroke-width="2"{da}/>')
    parts.append(f'<line x1="{u2[0]}" y1="{u2[1]}" x2="{w1[0]}" y2="{w1[1]}" stroke="#475569" stroke-width="1.4"/>')
    parts.append(f'<line x1="{w1[0]}" y1="{w1[1]}" x2="{w2[0]}" y2="{w2[1]}" stroke="#475569" stroke-width="1.4"/>')
    parts.append(f'<line x1="{w2[0]}" y1="{w2[1]}" x2="{v2[0]}" y2="{v2[1]}" stroke="#475569" stroke-width="1.4"/>')
    parts.append(f'<line x1="{u2[0]}" y1="{u2[1]}" x2="{v2[0]}" y2="{v2[1]}" stroke="#4ade80" stroke-width="3.6"/>')
    for (x, y), lbl, (dx, dy), col in [
        (u2, "u", (-18, 4), "#f8fafc"),
        (v2, "v", (12, 4), "#f8fafc"),
        (c2, "c", (10, -6), "#fbbf24"),
        (w1, "w1", (-22, 14), "#94a3b8"),
        (w2, "w2", (10, 14), "#94a3b8"),
    ]:
        parts.append(f'<circle cx="{x}" cy="{y}" r="5.8" fill="{col}" stroke="#0f172a" stroke-width="2"/>')
        parts.append(f'<text x="{x+dx}" y="{y+dy}" class="mono">{lbl}</text>')
    parts.append(f'<text x="{rx+20}" y="{ry+256}" class="mono" fill="#4ade80">Crosses 2 red edges, but circle holds only c → ADD!</text>')
    parts.append(f'<text x="{rx+20}" y="{ry+278}" class="body">These are the exact rare bridges All Delaunay Quads misses.</text>')

    # Bottom summary banner
    bx, by, bw, bh = 36, 506, 908, 62
    parts.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="10" fill="rgba(74, 222, 128, 0.10)" stroke="#4ade80" stroke-width="1.3"/>')
    parts.append(f'<text x="{bx+20}" y="{by+25}" class="mono" fill="#4ade80">DelkinPM  =  Delkin (≤ 240°)   ∪   (Order-2 Delaunay  minus  All Delaunay Quads)</text>')
    parts.append(f'<text x="{bx+20}" y="{by+47}" class="body">Drops flat &gt;240° quads • Keeps ≤240° quads Order-2 drops • Adds multi-crossing Order-2 bridges → Beats Order-2 (99.77% vs 99.72% on TSPLIB) &amp; ~25% faster!</text>')

    parts.append('</svg>')
    (OUT_DIR / "04_delkin_pm_rule.svg").write_text("\n".join(parts), encoding="utf-8")


def make_fig5_pareto_scatter() -> None:
    """
    Clean 2-panel graphic across 18 official 2D TSPLIB maps (3,208 real optimal edges):
      Left : 2D Pareto Frontier Scatter (Average Vertex Degree vs. Missed Optimal Edges)
      Right: Build Speed on pcb442 (442 cities, ms)
    2-color palette: Blue (#38bdf8) = New, Grey (#94a3b8) = Existing.
    """
    BLUE = "#38bdf8"
    GREY = "#94a3b8"

    # (label, avg_deg, misses, pcb_ms, is_new, is_pareto, dx, dy, anchor)
    pts = [
        ("Plain Delaunay",      5.76, 24,  51.0, False, True,   11,   4, "start"),
        ("Delaunay + Q1NN",     6.51, 19, 123.1, False, True,   11,   4, "start"),
        ("Delaunay + 5-NN",     7.44,  9, 134.0, False, True,  -11,  -6, "end"),
        ("*Delkin (≤ 240°)",    8.47, 11,  56.4, True,  False,  11,  -4, "start"),
        ("*Delkin + 5-NN",      9.29,  5, 139.4, True,  True,  -11,  -8, "end"),
        ("All Delaunay Quads",  9.89, 10,  56.4, False, False,  11,  -4, "start"),
        ("Quad 2-NN",           9.90, 15,  72.8, False, False,  11,   4, "start"),
        ("Delaunay + Q2NN",    10.17,  4, 123.8, False, True,  -11,  14, "end"),
        ("*Delkin + Q2NN",     10.98,  3, 129.2, True,  True,   11,  -6, "start"),
        ("Quad 3-NN",          14.31,  4,  72.7, False, False, -11,  -8, "end"),
        ("Delaunay + Q3NN",    14.41,  0, 123.8, False, True,  -11, -10, "end"),
    ]

    W, H = 1180, 560
    pl, pt, pw, ph = 80, 94, 660, 390
    x_min, x_max = 5.2, 15.2
    y_min, y_max = -1.0, 25.5

    def sx(deg: float) -> float:
        return pl + (deg - x_min) / (x_max - x_min) * pw

    def sy(m: float) -> float:
        return pt + ph - (m - y_min) / (y_max - y_min) * ph

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #131c31; stroke: #334155; stroke-width: 1.3; }',
        '    .grid { stroke: rgba(148, 163, 184, 0.13); stroke-width: 1; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13.2px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .h2 { fill: #cbd5e1; font: 700 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; letter-spacing: 0.05em; }',
        '    .axis { fill: #94a3b8; font: 600 11.5px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .axlbl { fill: #cbd5e1; font: 700 12.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .dotlbl { fill: #cbd5e1; font: 500 12px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .dotlbl-new { fill: #38bdf8; font: 700 12.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .barlbl { fill: #cbd5e1; font: 500 12px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .barlbl-new { fill: #38bdf8; font: 700 12px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .barval { fill: #e2e8f0; font: 600 11.5px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .muted { fill: #94a3b8; font: 400 11.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        '<text x="36" y="40" class="title">TSP Candidate Sets: 18 Official TSPLIB Maps (3,208 Optimal Edges)</text>',
        '<text x="36" y="63" class="sub">att48 through pr1002 — comparing average vertex degree, missed optimal edges, and build speed (pcb442).</text>',
        f'<rect class="card" x="{pl}" y="{pt}" width="{pw}" height="{ph}" rx="8"/>',
    ]

    for deg in range(6, 16, 1):
        x = sx(deg)
        parts.append(f'<line class="grid" x1="{x:.1f}" y1="{pt}" x2="{x:.1f}" y2="{pt+ph}"/>')
        parts.append(f'<text x="{x:.1f}" y="{pt+ph+19}" text-anchor="middle" class="axis">{deg}</text>')
    for ym in range(0, 26, 5):
        y = sy(ym)
        parts.append(f'<line class="grid" x1="{pl}" y1="{y:.1f}" x2="{pl+pw}" y2="{y:.1f}"/>')
        parts.append(f'<text x="{pl-11}" y="{y+4:.1f}" text-anchor="end" class="axis">{ym}</text>')

    parts.append(f'<text x="{pl + pw/2:.1f}" y="{pt+ph+44}" text-anchor="middle" class="axlbl">Average Vertex Degree (2 × edges / n — lower is sparser)</text>')
    parts.append(f'<text x="24" y="{pt + ph/2:.1f}" text-anchor="middle" class="axlbl" transform="rotate(-90 24 {pt + ph/2:.1f})">Missed Optimal Edges (of 3,208 — lower is better)</text>')

    parts.append(f'<rect x="{pl+12}" y="{pt+ph-38}" width="154" height="26" rx="6" fill="rgba(56, 189, 248, 0.12)" stroke="rgba(56, 189, 248, 0.45)" stroke-width="1"/>')
    parts.append(f'<text x="{pl+22}" y="{pt+ph-21}" fill="#38bdf8" font-size="11.5" font-weight="700" font-family="sans-serif">↙ Ideal (Sparse &amp; Exact)</text>')

    pareto_pts = sorted([(deg, m) for _, deg, m, _, _, is_p, *_ in pts if is_p])
    poly_str = " ".join(f"{sx(deg):.1f},{sy(m):.1f}" for deg, m in pareto_pts)
    parts.append(f'<polyline points="{poly_str}" fill="none" stroke="rgba(226, 232, 240, 0.40)" stroke-width="2" stroke-dasharray="6,5"/>')

    for label, deg, m, _, is_new, is_p, dx, dy, anchor in pts:
        x, y = sx(deg), sy(m)
        col = BLUE if is_new else GREY
        if is_new:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="11" fill="{BLUE}" opacity="0.22"/>')
        r = 7.0 if is_new else 5.6
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{col}" stroke="#0f172a" stroke-width="2"/>')
        cls = "dotlbl-new" if is_new else "dotlbl"
        parts.append(f'<text x="{x+dx:.1f}" y="{y+dy:.1f}" text-anchor="{anchor}" class="{cls}">{label}</text>')

    lx, ly = pl + pw - 138, pt + 14
    parts.append(f'<rect x="{lx}" y="{ly}" width="124" height="58" rx="8" fill="rgba(15, 23, 42, 0.90)" stroke="#334155" stroke-width="1"/>')
    parts.append(f'<circle cx="{lx+18}" cy="{ly+21}" r="5.5" fill="{BLUE}"/>')
    parts.append(f'<text x="{lx+31}" y="{ly+25}" class="dotlbl-new">New (*)</text>')
    parts.append(f'<circle cx="{lx+18}" cy="{ly+43}" r="5.5" fill="{GREY}"/>')
    parts.append(f'<text x="{lx+31}" y="{ly+47}" class="dotlbl">Existing</text>')

    rx, ry, rw, rh = 768, 94, 376, 390
    parts.append(f'<rect class="card" x="{rx}" y="{ry}" width="{rw}" height="{rh}" rx="8"/>')
    parts.append(f'<text x="{rx+18}" y="{ry+28}" class="h2">BUILD SPEED ON pcb442 (442 CITIES)</text>')
    parts.append(f'<text x="{rx+18}" y="{ry+46}" class="muted">Lower is faster (milliseconds, pure Python)</text>')

    speed_rows = sorted([(lbl, ms, is_new) for lbl, _, _, ms, is_new, *_ in pts], key=lambda item: item[1])
    max_ms = max(r[1] for r in speed_rows)
    bx = rx + 148
    max_bw = 152
    for idx, (lbl, ms, is_new) in enumerate(speed_rows):
        y = ry + 66 + idx * 27
        col = BLUE if is_new else "#64748b"
        bw = max(8.0, (ms / max_ms) * max_bw)
        cls = "barlbl-new" if is_new else "barlbl"
        parts.append(f'<text x="{rx+18}" y="{y+12}" class="{cls}">{lbl}</text>')
        parts.append(f'<rect x="{bx}" y="{y+1}" width="{bw:.1f}" height="15" rx="4" fill="{col}"/>')
        parts.append(f'<text x="{bx + bw + 7:.1f}" y="{y+12.5}" class="barval">{ms:.1f} ms</text>')

    parts.append(f'<text x="{rx+18}" y="{ry+rh-12}" class="muted">For comparison: Order-2 = 805 ms • Order-3 = 2,163 ms</text>')
    parts.append('</svg>')
    (OUT_DIR / "05_pareto_scatter.svg").write_text("\n".join(parts), encoding="utf-8")


def make_fig6_pareto_pruned() -> None:
    """
    2D Pareto Frontier Scatter with >= 160° local lens pruning applied fairly to every method
    across 18 official TSPLIB maps (3,208 real optimal edges), using Average Vertex Degree on X.
    2-color palette: Blue (#38bdf8) = New, Grey (#94a3b8) = Existing.
    """
    BLUE = "#38bdf8"
    GREY = "#94a3b8"

    # (label, avg_deg, misses, is_new, is_pareto, dx, dy, anchor)
    pts = [
        ("Plain Delaunay",       5.64, 24, False, True,   11,   4, "start"),
        ("Delaunay + 5-NN",      6.70,  9, False, True,  -11,  -6, "end"),
        ("*Delkin (≤ 240°)",     8.14, 11, True,  False,  11,  -4, "start"),
        ("*Delkin + 5-NN",       8.44,  5, True,  True,  -11,  -8, "end"),
        ("Quad 2-NN",            8.52, 15, False, False,  11,   4, "start"),
        ("Delaunay + Q2NN",      8.76,  4, False, True,  -11,  14, "end"),
        ("All Delaunay Quads",   8.98, 10, False, False,  11,  -4, "start"),
        ("*Delkin + Q2NN",       9.51,  3, True,  True,   11,  -6, "start"),
        ("Quad 3-NN",           11.08,  4, False, False, -11,  -8, "end"),
        ("Delaunay + Q3NN",     11.16,  0, False, True,  -11, -10, "end"),
    ]

    W, H = 960, 560
    pl, pt, pw, ph = 82, 94, 828, 386
    x_min, x_max = 5.2, 12.0
    y_min, y_max = -1.0, 25.5

    def sx(deg: float) -> float:
        return pl + (deg - x_min) / (x_max - x_min) * pw

    def sy(m: float) -> float:
        return pt + ph - (m - y_min) / (y_max - y_min) * ph

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #131c31; stroke: #334155; stroke-width: 1.3; }',
        '    .grid { stroke: rgba(148, 163, 184, 0.13); stroke-width: 1; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .axis { fill: #94a3b8; font: 600 11.5px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .axlbl { fill: #cbd5e1; font: 700 12.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .dotlbl { fill: #cbd5e1; font: 500 12.2px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .dotlbl-new { fill: #38bdf8; font: 700 12.8px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        '<text x="36" y="40" class="title">Lens-Pruned (≥ 160°) Frontier: 18 Official TSPLIB Maps (3,208 Edges)</text>',
        '<text x="36" y="63" class="sub">All methods pruned with the same ≥ 160° local lens filter (note: 160° was observed on this set — exploratory).</text>',
        f'<rect class="card" x="{pl}" y="{pt}" width="{pw}" height="{ph}" rx="8"/>',
    ]

    for deg in range(6, 13, 1):
        x = sx(deg)
        parts.append(f'<line class="grid" x1="{x:.1f}" y1="{pt}" x2="{x:.1f}" y2="{pt+ph}"/>')
        parts.append(f'<text x="{x:.1f}" y="{pt+ph+19}" text-anchor="middle" class="axis">{deg}</text>')
    for ym in range(0, 26, 5):
        y = sy(ym)
        parts.append(f'<line class="grid" x1="{pl}" y1="{y:.1f}" x2="{pl+pw}" y2="{y:.1f}"/>')
        parts.append(f'<text x="{pl-11}" y="{y+4:.1f}" text-anchor="end" class="axis">{ym}</text>')

    parts.append(f'<text x="{pl + pw/2:.1f}" y="{pt+ph+45}" text-anchor="middle" class="axlbl">Average Vertex Degree After ≥ 160° Lens Pruning (2 × edges / n — lower is sparser)</text>')
    parts.append(f'<text x="24" y="{pt + ph/2:.1f}" text-anchor="middle" class="axlbl" transform="rotate(-90 24 {pt + ph/2:.1f})">Missed Optimal Edges (of 3,208 — lower is better)</text>')

    parts.append(f'<rect x="{pl+14}" y="{pt+ph-38}" width="154" height="26" rx="6" fill="rgba(56, 189, 248, 0.12)" stroke="rgba(56, 189, 248, 0.45)" stroke-width="1"/>')
    parts.append(f'<text x="{pl+24}" y="{pt+ph-21}" fill="#38bdf8" font-size="11.5" font-weight="700" font-family="sans-serif">↙ Ideal (Sparse &amp; Exact)</text>')

    pareto_pts = sorted([(deg, m) for _, deg, m, _, is_p, *_ in pts if is_p])
    poly_str = " ".join(f"{sx(deg):.1f},{sy(m):.1f}" for deg, m in pareto_pts)
    parts.append(f'<polyline points="{poly_str}" fill="none" stroke="rgba(226, 232, 240, 0.40)" stroke-width="2" stroke-dasharray="6,5"/>')

    for label, deg, m, is_new, is_p, dx, dy, anchor in pts:
        x, y = sx(deg), sy(m)
        col = BLUE if is_new else GREY
        if is_new:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="11" fill="{BLUE}" opacity="0.22"/>')
        r = 7.0 if is_new else 5.6
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{col}" stroke="#0f172a" stroke-width="2"/>')
        cls = "dotlbl-new" if is_new else "dotlbl"
        parts.append(f'<text x="{x+dx:.1f}" y="{y+dy:.1f}" text-anchor="{anchor}" class="{cls}">{label}</text>')

    lx, ly = pl + pw - 138, pt + 14
    parts.append(f'<rect x="{lx}" y="{ly}" width="124" height="58" rx="8" fill="rgba(15, 23, 42, 0.90)" stroke="#334155" stroke-width="1"/>')
    parts.append(f'<circle cx="{lx+18}" cy="{ly+21}" r="5.5" fill="{BLUE}"/>')
    parts.append(f'<text x="{lx+31}" y="{ly+25}" class="dotlbl-new">New (*)</text>')
    parts.append(f'<circle cx="{lx+18}" cy="{ly+43}" r="5.5" fill="{GREY}"/>')
    parts.append(f'<text x="{lx+31}" y="{ly+47}" class="dotlbl">Existing</text>')

    parts.append('</svg>')
    (OUT_DIR / "06_pareto_pruned.svg").write_text("\n".join(parts), encoding="utf-8")


def _render_continuous_curve_svg(
    out_name: str,
    title: str,
    subtitle: str,
    curve_label: str,
    curve: list[tuple[int, float, int]],
    milestones: dict[int, tuple[int, int, str]],
) -> None:
    """
    Shared clean 2-color (Blue = New continuous 180°..250° curve, Grey = Existing standards)
    linear Pareto scatter chart across all 18 official TSPLIB maps (3,208 optimal edges).
    """
    BLUE = "#38bdf8"
    GREY = "#94a3b8"

    # Existing standard models from 05_pareto_scatter.svg + LKH Alpha
    existing = [
        ("Plain Delaunay",      5.76, 24,  10,   4, "start"),
        ("Delaunay + Q1NN",     6.51, 19,  10,   4, "start"),
        ("Delaunay + 5-NN",     7.44,  9, -10,  -6, "end"),
        ("All Delaunay Quads",  9.89, 10,  10,  -4, "start"),
        ("Quad 2-NN",           9.90, 15,  10,   4, "start"),
        ("Delaunay + Q2NN",    10.17,  4, -10,  14, "end"),
        ("Quad 3-NN",          14.31,  4, -10,  -8, "end"),
        ("Delaunay + Q3NN",    14.41,  0, -10, -10, "end"),
        ("LKH Alpha (k=5)",     5.77, 12,  10,   4, "start"),
        ("LKH Alpha (k=8)",     8.44,  4, -10,  -8, "end"),
        ("LKH Alpha (k=10)",    9.38,  0, -10, -10, "end"),
    ]

    W, H = 980, 560
    pl, pt, pw, ph = 82, 94, 848, 386
    x_min, x_max = 5.2, 15.2
    y_min, y_max = -1.0, 25.5

    def sx(deg: float) -> float:
        return pl + (deg - x_min) / (x_max - x_min) * pw

    def sy(m: float) -> float:
        return pt + ph - (m - y_min) / (y_max - y_min) * ph

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #0f172a; }',
        '    .card { fill: #131c31; stroke: #334155; stroke-width: 1.3; }',
        '    .grid { stroke: rgba(148, 163, 184, 0.13); stroke-width: 1; }',
        '    .title { fill: #f8fafc; font: 700 22px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .sub { fill: #94a3b8; font: 400 13.2px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .axis { fill: #94a3b8; font: 600 11.5px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .axlbl { fill: #cbd5e1; font: 700 12.5px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '    .lbl-b { fill: #38bdf8; font: 700 11.8px ui-monospace, SFMono-Regular, Menlo, monospace; }',
        '    .lbl-g { fill: #cbd5e1; font: 500 11.8px -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" width="{W}" height="{H}" rx="14"/>',
        f'<text x="36" y="40" class="title">{title}</text>',
        f'<text x="36" y="63" class="sub">{subtitle}</text>',
        f'<rect class="card" x="{pl}" y="{pt}" width="{pw}" height="{ph}" rx="8"/>',
    ]

    for deg in range(6, 16, 1):
        x = sx(deg)
        parts.append(f'<line class="grid" x1="{x:.1f}" y1="{pt}" x2="{x:.1f}" y2="{pt+ph}"/>')
        parts.append(f'<text x="{x:.1f}" y="{pt+ph+19}" text-anchor="middle" class="axis">{deg}</text>')
    for ym in range(0, 26, 5):
        y = sy(ym)
        parts.append(f'<line class="grid" x1="{pl}" y1="{y:.1f}" x2="{pl+pw}" y2="{y:.1f}"/>')
        parts.append(f'<text x="{pl-11}" y="{y+4:.1f}" text-anchor="end" class="axis">{ym}</text>')

    parts.append(f'<text x="{pl + pw/2:.1f}" y="{pt+ph+45}" text-anchor="middle" class="axlbl">Average Vertex Degree (2 × edges / n — lower is sparser)</text>')
    parts.append(f'<text x="24" y="{pt + ph/2:.1f}" text-anchor="middle" class="axlbl" transform="rotate(-90 24 {pt + ph/2:.1f})">Missed Optimal Edges (of 3,208 — lower is better)</text>')

    parts.append(f'<rect x="{pl+14}" y="{pt+ph-38}" width="154" height="26" rx="6" fill="rgba(56, 189, 248, 0.12)" stroke="rgba(56, 189, 248, 0.45)" stroke-width="1"/>')
    parts.append(f'<text x="{pl+24}" y="{pt+ph-21}" fill="#38bdf8" font-size="11.5" font-weight="700" font-family="sans-serif">↙ Ideal (Sparse &amp; Exact)</text>')

    # Plot Existing grey models
    for lbl, d, m, dx, dy, anc in existing:
        x, y = sx(d), sy(m)
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.2" fill="{GREY}" stroke="#0f172a" stroke-width="1.8"/>')
        parts.append(f'<text x="{x+dx:.1f}" y="{y+dy:.1f}" text-anchor="{anc}" class="lbl-g">{lbl}</text>')

    # Continuous Blue Delkin curve (180° -> 250°)
    poly_pts = " ".join(f"{sx(d):.1f},{sy(m):.1f}" for _, d, m in curve)
    parts.append(f'<polyline points="{poly_pts}" fill="none" stroke="{BLUE}" stroke-width="3.6"/>')
    for th, d, m in curve:
        x, y = sx(d), sy(m)
        is_ms = th in milestones
        if is_ms:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="9.5" fill="{BLUE}" opacity="0.20"/>')
        r = 5.6 if is_ms else 3.4
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{BLUE}" stroke="#0f172a" stroke-width="1.6"/>')
        if is_ms:
            dx, dy, anc = milestones[th]
            parts.append(f'<text x="{x+dx:.1f}" y="{y+dy:.1f}" text-anchor="{anc}" class="lbl-b">{th}°</text>')

    # Clean 2-item legend top-right
    lx, ly = pl + pw - 214, pt + 14
    parts.append(f'<rect x="{lx}" y="{ly}" width="200" height="58" rx="8" fill="rgba(15, 23, 42, 0.90)" stroke="#334155" stroke-width="1"/>')
    parts.append(f'<line x1="{lx+12}" y1="{ly+21}" x2="{lx+34}" y2="{ly+21}" stroke="{BLUE}" stroke-width="3.2"/>')
    parts.append(f'<text x="{lx+42}" y="{ly+25}" class="lbl-b">{curve_label}</text>')
    parts.append(f'<circle cx="{lx+23}" cy="{ly+43}" r="5" fill="{GREY}"/>')
    parts.append(f'<text x="{lx+42}" y="{ly+47}" class="lbl-g">Existing</text>')

    parts.append('</svg>')
    (OUT_DIR / out_name).write_text("\n".join(parts), encoding="utf-8")


def make_fig7_continuous_curve() -> None:
    _render_continuous_curve_svg(
        out_name="07_delkin_continuous_curve.svg",
        title="Continuous *Delkin(180°..250°) Curve vs. Existing Models",
        subtitle="18 official TSPLIB maps (3,208 optimal edges) — sweeping quad-flip angle cutoff θ from 180° (Plain Delaunay) to 250°.",
        curve_label="*Delkin(180°..250°)",
        curve=[
            (180, 5.98, 24), (185, 6.26, 22), (190, 6.54, 16), (195, 6.76, 15),
            (200, 7.00, 14), (210, 7.42, 13), (220, 7.77, 12), (230, 8.14, 11),
            (240, 8.47, 11), (250, 8.72, 10),
        ],
        milestones={180: (-10, 14, "end"), 190: (10, -4, "start"), 200: (10, -6, "start"), 220: (8, -10, "start"), 250: (10, 14, "start")},
    )
    _render_continuous_curve_svg(
        out_name="08_delkin_5nn_continuous.svg",
        title="Continuous *Delkin(180°..250°) + 5-NN Curve vs. Existing Models",
        subtitle="18 official TSPLIB maps (3,208 optimal edges) — hits 5 misses by θ = 220° (avg degree 8.79).",
        curve_label="*Delkin + 5-NN (180..250°)",
        curve=[
            (180, 7.55, 9), (185, 7.74, 9), (190, 7.93, 8), (195, 8.08, 8),
            (200, 8.24, 7), (210, 8.54, 6), (220, 8.79, 5), (230, 9.07, 5),
            (240, 9.29, 5), (250, 9.49, 5),
        ],
        milestones={180: (10, -6, "start"), 200: (10, -6, "start"), 220: (4, -12, "start"), 250: (10, 4, "start")},
    )
    _render_continuous_curve_svg(
        out_name="09_delkin_q2nn_continuous.svg",
        title="Continuous *Delkin(180°..250°) + Q2NN Curve vs. Existing Models",
        subtitle="18 official TSPLIB maps (3,208 optimal edges) — hits 3 misses (16/18 perfect) by θ = 220° (avg degree 10.69).",
        curve_label="*Delkin + Q2NN (180..250°)",
        curve=[
            (180, 10.19, 4), (185, 10.25, 4), (190, 10.32, 4), (195, 10.37, 4),
            (200, 10.45, 4), (210, 10.58, 4), (220, 10.69, 3), (230, 10.84, 3),
            (240, 10.98, 3), (250, 11.11, 3),
        ],
        milestones={180: (10, -8, "start"), 220: (0, -12, "middle"), 250: (10, 4, "start")},
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1_minimal_6dot()
    make_fig2_delkin_rule()
    make_fig3_tsplib_chart()
    make_fig4_delkin_pm()
    make_fig5_pareto_scatter()
    make_fig6_pareto_pruned()
    make_fig7_continuous_curve()
    print("Generated 7 SVG graphics in", OUT_DIR)


if __name__ == "__main__":
    main()
