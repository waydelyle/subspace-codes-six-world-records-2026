#!/usr/bin/env python3
"""
Generate a publication-grade 3-panel diagnostic figure for the six verified
constant-dimension subspace code world records using pure Python SVG +
qlmanage/ImageMagick rasterization (zero external Python dependencies).
Strictly zero Unicode em dashes and zero en dashes.
"""
import math
import subprocess
import tempfile
from pathlib import Path

W, H = 1600, 820

# Panel A data: supplementary codewords above LMRD base q^((n-k)*(k-d/2+1))
# (label, base_str, target_kind, old_supp, cond_es_supp, new_supp, target_supp, gain, tag)
# Note: A_2(12,6;4) uses Bayreuth 2019 (66,862 = 2^16 + 1,326) as primary baseline (+27);
# Kurz Dec 21, 2026 Table 7.1 lists 66,839 = 2^16 + 1,303 (+50 secondary).
panel_a = [
    ("A_2(12,6;4)", "2^16", "Seed", 1326, None, 1353, 1353, "+27 (+50 Kurz)", "100% Seed Lift"),
    ("A_2(13,8;6)", "2^21", "Seed", 73, 273, 333, 333, "+260 (+60 ES)", "100% Seed Lift"),
    ("A_2(15,8;5)", "2^20", "Seed", 4135, 4167, 4173, 4173, "+38 (+6 ES)", "100% Seed Lift"),
    ("A_2(14,8;6)", "2^24", "Seed", 1309, 4381, 1881, 5021, "+572", "Uncond. Record"),
    ("A_2(13,6;5)", "2^24", "Ceil", 72696, None, 78375, 97155, "+5,679", "Uncond. Record"),
    ("A_3(10,6;5)", "3^15", "Ceil", 753, None, 1210, 1210, "+457", "100% LMRD Ceil"),
]

# Panel B: SA convergence trajectories (steps_M, E) recorded during solver runs
sa_a2 = [
    (0.0001, 1396), (0.0003, 750), (0.001, 500), (0.0045, 300),
    (0.015, 250), (0.245, 200), (1.44, 150), (4.97, 50),
    (5.87, 20), (6.50, 15), (6.84, 10), (7.53, 5), (7.91, 2), (8.26, 1), (8.33, 0.5),
]
sa_a3 = [
    (0.0001, 4033), (0.0006, 1800), (0.0022, 1200), (0.0047, 1000),
    (0.47, 900), (5.76, 700), (10.18, 500), (12.60, 400),
    (14.64, 300), (17.07, 200), (20.22, 100), (24.99, 30),
    (25.68, 20), (27.25, 10), (31.36, 5), (37.78, 2), (38.20, 1), (40.85, 0.5),
]

# Panel C: A_2(13,6;5) cuckoo packing progress (kick_k, placed)
cuckoo_pts = [
    (0, 69832), (50, 71441), (100, 72824), (150, 74036),
    (200, 75099), (250, 76060), (300, 76903), (350, 77667), (400, 78375),
]

svg = []
svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{W}" viewBox="0 0 {W} {W}">')
svg.append('''
  <defs>
    <style>
      .bg { fill: #f8fafc; }
      .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.5; rx: 10; }
      .title { font-family: Arial, Helvetica, sans-serif; font-size: 24px; font-weight: 700; fill: #0f172a; }
      .subtitle { font-family: Arial, Helvetica, sans-serif; font-size: 13px; fill: #475569; }
      .ptitle { font-family: Arial, Helvetica, sans-serif; font-size: 16px; font-weight: 700; fill: #0f172a; }
      .label { font-family: Arial, Helvetica, sans-serif; font-size: 12.5px; font-weight: 700; fill: #1e293b; }
      .small { font-family: Arial, Helvetica, sans-serif; font-size: 11px; fill: #475569; }
      .val { font-family: Arial, Helvetica, sans-serif; font-size: 11.5px; font-weight: 700; fill: #0f766e; }
      .val_es { font-family: Arial, Helvetica, sans-serif; font-size: 10.5px; font-weight: 700; fill: #b45309; }
      .grid { stroke: #e2e8f0; stroke-width: 1; }
      .axis { stroke: #64748b; stroke-width: 1.5; }
    </style>
  </defs>
''')

svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" class="bg"/>')
svg.append('<text x="36" y="42" class="title">Six Exhaustively Verified Constant-Dimension Subspace Code World Records</text>')
svg.append('<text x="36" y="66" class="subtitle">Baselines audited against Bayreuth Tables (arXiv:1601.02864v3), Kurz (arXiv:2112.11766v4, Table 7.1 &amp; Appendix B Table B.1), Feng-Kurz-Liu (2020), and He et al. (DCC 2026).</text>')

# ================= PANEL A (Left Card) =================
ax, ay, aw, ah = 35, 86, 800, 704
svg.append(f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" class="card"/>')
svg.append(f'<text x="{ax+20}" y="{ay+30}" class="ptitle">A. Supplementary Codewords Above LMRD Base (% of Seed or LMRD Ceiling)</text>')
svg.append(f'<text x="{ax+20}" y="{ay+50}" class="small">Normalized to each row\'s seed size or exact LMRD ceiling. A_2(12,6;4) uses Bayreuth 2019 (66,862) as primary baseline (+27).</text>')

# Legend for Panel A
ly = ay + 72
svg.append(f'<rect x="{ax+20}" y="{ly-10}" width="15" height="11" fill="#94a3b8" rx="2"/>')
svg.append(f'<text x="{ax+41}" y="{ly}" class="small">Prior Unconditional Record</text>')
svg.append(f'<rect x="{ax+202}" y="{ly-10}" width="15" height="11" fill="#0d9488" rx="2"/>')
svg.append(f'<text x="{ax+223}" y="{ly}" class="small">New Verified Record</text>')
svg.append(f'<line x1="{ax+355}" y1="{ly-11}" x2="{ax+355}" y2="{ly+2}" stroke="#d97706" stroke-width="3"/>')
svg.append(f'<text x="{ax+364}" y="{ly}" class="small">Conditional ES Multilevel Bound (Kurz Appendix B, Table B.1)</text>')

# Horizontal bar plot area
bx0, bx1 = ax + 148, ax + 590
bw = bx1 - bx0
by0 = ay + 102
row_h = 91

# Gridlines 0%, 25%, 50%, 75%, 100%
for pct in [0, 25, 50, 75, 100]:
    gx = bx0 + bw * (pct / 100.0)
    svg.append(f'<line x1="{gx:.1f}" y1="{by0}" x2="{gx:.1f}" y2="{by0 + 6*row_h - 14}" class="grid"/>')
    svg.append(f'<text x="{gx:.1f}" y="{by0 + 6*row_h + 5}" text-anchor="middle" class="small">{pct}%</text>')
svg.append(f'<line x1="{bx0}" y1="{by0 + 6*row_h - 14}" x2="{bx1}" y2="{by0 + 6*row_h - 14}" class="axis"/>')

for idx, (param, base_s, kind_s, old_s, es_s, new_s, target_s, gain, tag) in enumerate(panel_a):
    ry = by0 + idx * row_h + 10
    old_w = bw * (old_s / target_s)
    new_w = bw * (new_s / target_s)

    # Parameter label
    svg.append(f'<text x="{bx0-12}" y="{ry+17}" text-anchor="end" class="label">{param}</text>')
    svg.append(f'<text x="{bx0-12}" y="{ry+33}" text-anchor="end" class="small">Base: {base_s}</text>')
    svg.append(f'<text x="{bx0-12}" y="{ry+48}" text-anchor="end" class="small">{kind_s}: +{target_s:,}</text>')

    # Background track
    svg.append(f'<rect x="{bx0}" y="{ry+2}" width="{bw}" height="20" fill="#f1f5f9" rx="3"/>')
    svg.append(f'<rect x="{bx0}" y="{ry+26}" width="{bw}" height="22" fill="#f1f5f9" rx="3"/>')

    # Old record bar
    svg.append(f'<rect x="{bx0}" y="{ry+2}" width="{old_w:.1f}" height="20" fill="#94a3b8" rx="3"/>')
    old_lbl_x = bx0 + old_w + 6
    if es_s is not None:
        es_x_check = bx0 + bw * (es_s / target_s)
        if abs(old_lbl_x - es_x_check) < 12:
            old_lbl_x = es_x_check + 6
    svg.append(f'<text x="{old_lbl_x:.1f}" y="{ry+16}" class="small">+{old_s:,}</text>')

    # New record bar
    bar_col = "#0d9488" if new_s == target_s else "#0284c7"
    svg.append(f'<rect x="{bx0}" y="{ry+26}" width="{new_w:.1f}" height="22" fill="{bar_col}" rx="3"/>')
    svg.append(f'<text x="{bx0+new_w+6:.1f}" y="{ry+41}" class="val">+{new_s:,}</text>')

    # Conditional ES marker if present
    if es_s is not None:
        es_x = bx0 + bw * (es_s / target_s)
        svg.append(f'<line x1="{es_x:.1f}" y1="{ry-2}" x2="{es_x:.1f}" y2="{ry+52}" stroke="#d97706" stroke-width="2.5" stroke-dasharray="4,2"/>')
        svg.append(f'<text x="{es_x:.1f}" y="{ry+65}" text-anchor="middle" class="val_es">ES: +{es_s:,}</text>')

    # Right callout box
    cx = bx1 + 76
    svg.append(f'<text x="{cx}" y="{ry+22}" class="val">{gain}</text>')
    svg.append(f'<text x="{cx}" y="{ry+38}" class="small">{tag}</text>')

svg.append(f'<text x="{ax+20}" y="{ay+ah-16}" class="small">Note: Conditional ES values are maximum sizes of the multilevel class assuming the ES conjecture (not general upper bounds).</text>')

# ================= PANEL B (Top Right: SA Convergence) =================
px, py, pw, ph = 852, 86, 713, 343
svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
svg.append(f'<text x="{px+20}" y="{py+30}" class="ptitle">B. Dual-Functional SA Convergence to Zero Conflicts (E = 0)</text>')
svg.append(f'<text x="{px+20}" y="{py+49}" class="small">Exact L1-cache energy E(x,u,b) reaching E = 0 for A_2(13,8;6) (0.91s) and A_3(10,6;5) (15.48s)</text>')

gx0, gx1 = px + 70, px + pw - 28
gy0, gy1 = py + 72, py + ph - 48
gw, gh = gx1 - gx0, gy1 - gy0

def map_b1(xm, yval):
    x = gx0 + gw * (xm / 42.0)
    ly_min, ly_max = math.log10(0.5), math.log10(5000.0)
    yv = max(0.5, yval)
    y = gy1 - gh * ((math.log10(yv) - ly_min) / (ly_max - ly_min))
    return x, y

for ytick, ylbl in [(0.5, "0 (exact)"), (1, "1"), (10, "10"), (100, "100"), (1000, "1,000"), (4000, "4,000")]:
    _, yy = map_b1(0, ytick)
    svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx1}" y2="{yy:.1f}" class="grid"/>')
    svg.append(f'<text x="{gx0-8}" y="{yy+4:.1f}" text-anchor="end" class="small">{ylbl}</text>')

for xm in [0, 10, 20, 30, 40]:
    xx, _ = map_b1(xm, 1)
    svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy1}" class="grid"/>')
    svg.append(f'<text x="{xx:.1f}" y="{gy1+18}" text-anchor="middle" class="small">{xm}M</text>')

svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy1}" class="axis"/>')
svg.append(f'<line x1="{gx0}" y1="{gy1}" x2="{gx1}" y2="{gy1}" class="axis"/>')
svg.append(f'<text x="{(gx0+gx1)/2:.1f}" y="{gy1+36}" text-anchor="middle" class="small">Simulated Annealing Moves (Millions)</text>')

pts_a2 = " ".join(f"{map_b1(x, y)[0]:.1f},{map_b1(x, y)[1]:.1f}" for x, y in sa_a2)
svg.append(f'<polyline points="{pts_a2}" fill="none" stroke="#0d9488" stroke-width="2.8"/>')
x_end2, y_end2 = map_b1(sa_a2[-1][0], sa_a2[-1][1])
svg.append(f'<circle cx="{x_end2:.1f}" cy="{y_end2:.1f}" r="5" fill="#0d9488"/>')
svg.append(f'<text x="{x_end2+8:.1f}" y="{y_end2-6:.1f}" class="val">A_2(13,8;6): E=0 at 8.33M</text>')

pts_a3 = " ".join(f"{map_b1(x, y)[0]:.1f},{map_b1(x, y)[1]:.1f}" for x, y in sa_a3)
svg.append(f'<polyline points="{pts_a3}" fill="none" stroke="#7c3aed" stroke-width="2.8"/>')
x_end3, y_end3 = map_b1(sa_a3[-1][0], sa_a3[-1][1])
svg.append(f'<circle cx="{x_end3:.1f}" cy="{y_end3:.1f}" r="5" fill="#7c3aed"/>')
svg.append(f'<text x="{x_end3-36:.1f}" y="{y_end3-6:.1f}" text-anchor="end" font-family="Arial, Helvetica, sans-serif" font-size="11.5" font-weight="700" fill="#6d28d9">A_3(10,6;5): E=0 at 40.85M</text>')

svg.append(f'<line x1="{gx1-235}" y1="{gy0+14}" x2="{gx1-210}" y2="{gy0+14}" stroke="#0d9488" stroke-width="3"/>')
svg.append(f'<text x="{gx1-204}" y="{gy0+18}" class="small">A_2(13,8;6): 333/333 (0.91s)</text>')
svg.append(f'<line x1="{gx1-235}" y1="{gy0+32}" x2="{gx1-210}" y2="{gy0+32}" stroke="#7c3aed" stroke-width="3"/>')
svg.append(f'<text x="{gx1-204}" y="{gy0+36}" class="small">A_3(10,6;5): 1,210/1,210 (15.48s)</text>')

# ================= PANEL C (Bottom Right: A_2(13,6;5) Cuckoo Packing) =================
q2x, q2y, q2w, q2h = 852, 447, 713, 343
svg.append(f'<rect x="{q2x}" y="{q2y}" width="{q2w}" height="{q2h}" class="card"/>')
svg.append(f'<text x="{q2x+20}" y="{q2y+30}" class="ptitle">C. A_2(13,6;5) Kick-1 Cuckoo 3-Space Packing Trajectory</text>')
svg.append(f'<text x="{q2x+20}" y="{q2y+49}" class="small">Supplementary 5-spaces added above 2^24 = 16,777,216 LMRD base (surpassing He et al. DCC 2026 baseline 72,696)</text>')

cx0, cx1 = q2x + 75, q2x + q2w - 28
cy0, cy1 = q2y + 72, q2y + q2h - 48
cw, ch = cx1 - cx0, cy1 - cy0

def map_b2(xk, yval):
    x = cx0 + cw * (xk / 410.0)
    y = cy1 - ch * ((yval - 68000.0) / (80000.0 - 68000.0))
    return x, y

for yt in [68000, 70000, 72000, 74000, 76000, 78000, 80000]:
    _, yy = map_b2(0, yt)
    svg.append(f'<line x1="{cx0}" y1="{yy:.1f}" x2="{cx1}" y2="{yy:.1f}" class="grid"/>')
    svg.append(f'<text x="{cx0-8}" y="{yy+4:.1f}" text-anchor="end" class="small">{yt:,}</text>')

for xk in [0, 100, 200, 300, 400]:
    xx, _ = map_b2(xk, 68000)
    svg.append(f'<line x1="{xx:.1f}" y1="{cy0}" x2="{xx:.1f}" y2="{cy1}" class="grid"/>')
    svg.append(f'<text x="{xx:.1f}" y="{cy1+18}" text-anchor="middle" class="small">{xk}k</text>')

svg.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy1}" class="axis"/>')
svg.append(f'<line x1="{cx0}" y1="{cy1}" x2="{cx1}" y2="{cy1}" class="axis"/>')
svg.append(f'<text x="{(cx0+cx1)/2:.1f}" y="{cy1+36}" text-anchor="middle" class="small">Phase B Kick-1 Cuckoo Steps (Thousands)</text>')

_, y_rec = map_b2(0, 72696)
svg.append(f'<line x1="{cx0}" y1="{y_rec:.1f}" x2="{cx1}" y2="{y_rec:.1f}" stroke="#dc2626" stroke-width="2" stroke-dasharray="6,4"/>')
svg.append(f'<text x="{cx1-6}" y="{y_rec-6:.1f}" text-anchor="end" font-family="Arial, Helvetica, sans-serif" font-size="11" font-weight="700" fill="#b91c1c">He et al. (DCC 2026) Record: 2^24 + 72,696 = 16,849,912</text>')

pts_c = " ".join(f"{map_b2(x, y)[0]:.1f},{map_b2(x, y)[1]:.1f}" for x, y in cuckoo_pts)
svg.append(f'<polyline points="{pts_c}" fill="none" stroke="#0284c7" stroke-width="3"/>')
for xk, yv in cuckoo_pts:
    xx, yy = map_b2(xk, yv)
    svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4" fill="#0284c7"/>')

xe, ye = map_b2(400, 78375)
svg.append(f'<text x="{xe-10:.1f}" y="{ye-10:.1f}" text-anchor="end" font-family="Arial, Helvetica, sans-serif" font-size="12" font-weight="700" fill="#0369a1">New Record: 2^24 + 78,375 = 16,855,591 (+5,679)</text>')

svg.append('</svg>')

out_dir = Path(__file__).resolve().parent
png_path = out_dir / "subspace_records_diagnostic.png"

with tempfile.TemporaryDirectory() as tmpdir:
    tmp = Path(tmpdir)
    svg_path = tmp / "subspace_records_diagnostic.svg"
    svg_path.write_text("\n".join(svg), encoding="utf-8")
    subprocess.run(
        ["qlmanage", "-t", "-s", "1600", "-o", str(tmp), str(svg_path)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    raw_png = tmp / "subspace_records_diagnostic.svg.png"
    subprocess.run(
        [
            "magick",
            str(raw_png),
            "-crop",
            f"{W}x{H}+0+0",
            "+repage",
            "+dither",
            "-colors",
            "128",
            "-strip",
            "-define",
            "png:compression-level=9",
            f"PNG8:{png_path}",
        ],
        check=True,
    )

size_bytes = png_path.stat().st_size
print(f"Wrote {png_path} ({size_bytes:,} bytes).")
