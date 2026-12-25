#!/usr/bin/env python3
"""
compose_figs1_draft.py
======================
Draft revision of FigS1 (GluA1A636T_EEG) with strict vector axis & frame alignment.

Does NOT modify scripts/compose_figure_NBD.py, Figures_NBD/FigS1_combined.*,
or Figures/FigS1/*.svg.

Outputs:
  - Figures_NBD/drafts/FigS1_draft.svg
  - Figures_NBD/drafts/FigS1_draft_preview.png (300 DPI via Inkscape)
"""

from __future__ import annotations

import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import compose_figure_NBD as nbd  # noqa: E402

# =============================================================================
# 1. MEASURED SOURCE SVG PLOT-FRAME GEOMETRY (in native SVG pt)
# =============================================================================
SRC_DIR = PROJECT_ROOT / "Figures" / "FigS1"
DRAFT_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
OUT_SVG = DRAFT_DIR / "FigS1_draft.svg"
OUT_PNG = DRAFT_DIR / "FigS1_draft_preview.png"

# Row 1: FigS1a1..a4 (all identical 130x96 outer, plot spine x=[27,122], y=[11,74.5])
A_PLOT_LEFT = 27.0
A_PLOT_RIGHT = 122.0
A_PLOT_TOP = 11.0
A_PLOT_BOTTOM = 74.5
A_PLOT_W = A_PLOT_RIGHT - A_PLOT_LEFT  # 95.0 pt

# Row 2 Left: FigS1b (227x130 outer, plot spine x=[37,223.5], y=[12.5,100])
B_PLOT_LEFT = 37.0
B_PLOT_RIGHT = 223.5
B_PLOT_TOP = 12.5
B_PLOT_BOTTOM = 100.0
B_PLOT_W = B_PLOT_RIGHT - B_PLOT_LEFT  # 186.5 pt

# Row 2 Right: FigS1c (227x130 outer, heatmap spine x=[24,198], cbar=[201.5,206.5],
#              tick labels right=215.786, rotated "t value" label right=226.482, y=[12.5,100])
C_PLOT_LEFT = 24.0
C_HEAT_RIGHT = 198.0
C_CBAR_RIGHT = 206.5
C_TICK_RIGHT = 215.786
C_TEXT_RIGHT = 226.482
C_PLOT_TOP = 12.5
C_PLOT_BOTTOM = 100.0

# =============================================================================
# 2. LAYOUT PARAMETERS (190.00 mm double-column NBD canvas)
# =============================================================================
CANVAS_W = nbd.CANVAS_WIDTH_PT  # 538.583 pt (190.00 mm)
SCALE_A = 1.0
GAP_A = 20.0      # intra-column gap between A1-A2 and A3-A4 plot frames
MID_GAP = 40.0    # inter-column gutter between A2 right edge and A3 left Y-axis
X0 = 47.0         # A1 left Y-axis (gives balanced ~13.1 pt left / ~13.6 pt right outer margins)

SPAN_COL = 2.0 * (A_PLOT_W * SCALE_A) + GAP_A  # 210.0 pt (A1..A2 and A3..A4)
# Identical uniform scale for BOTH B and C -> zero font distortion & 0.000 pt baseline match!
SCALE_BC = SPAN_COL / B_PLOT_W  # 1.126005

ROW1_Y = 16.0
ROW2_Y = 132.0
ROW1_LABEL_Y = 15.0
ROW2_LABEL_Y = 131.0
LABEL_SIZE = nbd.PANEL_LABEL_FONT_SIZE  # 9.0 pt Arial Bold

CANVAS_H = ROW2_Y + 122.09 * SCALE_BC + 8.0  # tight bottom margin


def build_figs1_draft() -> ET.Element:
    svg_root = nbd.create_canvas(CANVAS_H)

    # Column target plot-frame X coordinates
    w_a = A_PLOT_W * SCALE_A
    a1_l, a1_r = X0, X0 + w_a
    a2_l, a2_r = a1_r + GAP_A, a1_r + GAP_A + w_a
    a3_l, a3_r = a2_r + MID_GAP, a2_r + MID_GAP + w_a
    a4_l, a4_r = a3_r + GAP_A, a3_r + GAP_A + w_a

    # --- Panel A (4 equal spectra) ---
    panel_a = ET.SubElement(svg_root, f"{{{nbd.SVG_NS}}}g", {"id": "panel_A"})
    for idx, (fname, target_l) in enumerate(
        [
            ("FigS1a1.svg", a1_l),
            ("FigS1a2.svg", a2_l),
            ("FigS1a3.svg", a3_l),
            ("FigS1a4.svg", a4_l),
        ],
        start=1,
    ):
        tx = target_l - A_PLOT_LEFT * SCALE_A
        sub_g, _, _ = nbd.load_svg_as_group(
            SRC_DIR / fname,
            f"sub_FigS1a{idx}",
            f"FigS1d_A_{idx}",
            strip_bg=True,
        )
        if abs(SCALE_A - 1.0) < 1e-6:
            sub_g.attrib["transform"] = f"translate({tx:.3f}, {ROW1_Y:.3f})"
        else:
            sub_g.attrib["transform"] = f"translate({tx:.3f}, {ROW1_Y:.3f}) scale({SCALE_A:.5f})"
        panel_a.append(sub_g)

    # --- Panel B (All channels forest plot) ---
    bx = a1_l - B_PLOT_LEFT * SCALE_BC
    panel_b = ET.SubElement(
        svg_root,
        f"{{{nbd.SVG_NS}}}g",
        {"id": "panel_B", "transform": f"translate({bx:.3f}, {ROW2_Y:.3f}) scale({SCALE_BC:.5f})"},
    )
    sub_b, _, _ = nbd.load_svg_as_group(SRC_DIR / "FigS1b.svg", "sub_FigS1b", "FigS1d_B", strip_bg=True)
    panel_b.append(sub_b)

    # --- Panel C (Per area heatmap + colorbar) ---
    cx = a3_l - C_PLOT_LEFT * SCALE_BC
    panel_c = ET.SubElement(
        svg_root,
        f"{{{nbd.SVG_NS}}}g",
        {"id": "panel_C", "transform": f"translate({cx:.3f}, {ROW2_Y:.3f}) scale({SCALE_BC:.5f})"},
    )
    sub_c, _, _ = nbd.load_svg_as_group(SRC_DIR / "FigS1c.svg", "sub_FigS1c", "FigS1d_C", strip_bg=True)
    panel_c.append(sub_c)

    # --- Panel Labels (uppercase bold, aligned rows & left margins) ---
    labels_g = ET.SubElement(svg_root, f"{{{nbd.SVG_NS}}}g", {"id": "panel_labels"})
    nbd.add_label(labels_g, "A", 8.0, ROW1_LABEL_Y, size=LABEL_SIZE)
    nbd.add_label(labels_g, "B", 8.0, ROW2_LABEL_Y, size=LABEL_SIZE)
    nbd.add_label(labels_g, "C", 264.0, ROW2_LABEL_Y, size=LABEL_SIZE)

    # --- Alignment Audit Printout ---
    b_l, b_r = bx + B_PLOT_LEFT * SCALE_BC, bx + B_PLOT_RIGHT * SCALE_BC
    c_l = cx + C_PLOT_LEFT * SCALE_BC
    c_cbar_r = cx + C_CBAR_RIGHT * SCALE_BC
    c_tick_r = cx + C_TICK_RIGHT * SCALE_BC
    c_text_r = cx + C_TEXT_RIGHT * SCALE_BC
    b_top, b_bot = ROW2_Y + B_PLOT_TOP * SCALE_BC, ROW2_Y + B_PLOT_BOTTOM * SCALE_BC
    c_top, c_bot = ROW2_Y + C_PLOT_TOP * SCALE_BC, ROW2_Y + C_PLOT_BOTTOM * SCALE_BC

    print("=== FigS1 Draft Layout & Alignment Audit ===")
    print(f"Canvas: {nbd.CANVAS_WIDTH_MM:.2f} mm x {CANVAS_H / nbd.PT_PER_MM:.2f} mm ({CANVAS_W:.3f} x {CANVAS_H:.3f} pt)")
    print(f"Row 1 (scale={SCALE_A:.4f}):")
    print(f"  A1=[{a1_l:.3f}, {a1_r:.3f}]  A2=[{a2_l:.3f}, {a2_r:.3f}]  A3=[{a3_l:.3f}, {a3_r:.3f}]  A4=[{a4_l:.3f}, {a4_r:.3f}]")
    print(f"  Row 1 top={ROW1_Y + A_PLOT_TOP * SCALE_A:.3f} pt, bottom={ROW1_Y + A_PLOT_BOTTOM * SCALE_A:.3f} pt (all identical, delta=0.000 pt)")
    print(f"Row 2 (scale={SCALE_BC:.5f}, identical for B & C):")
    print(f"  B  left Y-axis  = {b_l:.3f} pt  (delta vs A1 = {b_l - a1_l:+.3f} pt)")
    print(f"  B  right X-axis = {b_r:.3f} pt  (delta vs A2 = {b_r - a2_r:+.3f} pt)")
    print(f"  C  left Y-axis  = {c_l:.3f} pt  (delta vs A3 = {c_l - a3_l:+.3f} pt)")
    print(f"  C  cbar right   = {c_cbar_r:.3f} pt  (delta vs A4 = {c_cbar_r - a4_r:+.3f} pt)")
    print(f"  C  tick right   = {c_tick_r:.3f} pt  (delta vs A4 = {c_tick_r - a4_r:+.3f} pt)")
    print(f"  C  't val' r    = {c_text_r:.3f} pt  (delta vs A4 = {c_text_r - a4_r:+.3f} pt)")
    print(f"  Row 2 top: B={b_top:.3f}, C={c_top:.3f} (delta={c_top - b_top:+.3f} pt)")
    print(f"  Row 2 bot: B={b_bot:.3f}, C={c_bot:.3f} (delta={c_bot - b_bot:+.3f} pt)")
    print(f"  Outer margins: left={bx + 6.90 * SCALE_BC:.2f} pt (B label), right={CANVAS_W - c_text_r:.2f} pt (C 't value')")
    return svg_root


def build() -> tuple[ET.Element, dict]:
    svg_root = build_figs1_draft()
    h_mm = CANVAS_H / nbd.PT_PER_MM
    meta = {
        "figure": "FigS1",
        "width_mm": round(nbd.CANVAS_WIDTH_MM, 2),
        "height_mm": round(h_mm, 2),
        "height_pt": round(CANVAS_H, 2),
        "within_240mm": h_mm <= nbd.MAX_HEIGHT_MM,
    }
    return svg_root, meta


def main() -> int:
    DRAFT_DIR.mkdir(parents=True, exist_ok=True)
    svg_root = build_figs1_draft()
    ET.ElementTree(svg_root).write(OUT_SVG, encoding="utf-8", xml_declaration=True)
    subprocess.run(
        [nbd.INKSCAPE_BIN, str(OUT_SVG), "--export-type=png", f"--export-dpi={nbd.EXPORT_DPI}", "-o", str(OUT_PNG)],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    print(f"Saved: {OUT_SVG}")
    print(f"Saved: {OUT_PNG}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
