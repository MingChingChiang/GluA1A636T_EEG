#!/usr/bin/env python3
"""
compose_fig2_draft.py
=====================
Draft pure-vector composer for Fig2 (GluA1A636T_EEG, Neurobiology of Disease).

Non-collision rules:
- Does NOT modify scripts/compose_figure_NBD.py, Figures_NBD/Fig2_combined.*,
  or Figures/Fig2/*.svg.
- Outputs:
    Figures_NBD/drafts/Fig2_draft.svg
    Figures_NBD/drafts/Fig2_draft_preview.png (300 DPI via Inkscape)

Revisions implemented:
1. Exact 0.00 pt plot-frame axis alignment across all 4 rows:
   - Left Y-axis:  A1 = B = D1 = E = X_L1
   - Right edge:   A2 = B = D2 = E = X_R1
   - Left Y-axis:  A3 = C = D3 = F = X_L2
   - Plot right:   C (heatmap) = F (plot frame) = X_PLOT_R2
   - Far right:    A4 = C (colorbar + "t value") = D4 = F (WT/Het legend) = X_R2
   - X-axis baselines aligned horizontally within every row.
2. Panel A4 legend: remove "(n=5)" and "(n=7)" -> "WT" and "Het".
3. Panel E (Genotype effect): italicize "q" in all six q-value labels
   (q=0.56 x5, q=0.29) using real SVG <text>/<tspan font-style="italic">q</tspan>.
4. Panel F (Post-Pre change): capitalize "P" in "Pre" for both the title
   ("Post – Pre change") and Y-axis label ("Post – Pre (log₁₀ power)").
5. Add clean pure-vector WT / Het legend in the colorbar column to the right
   of Panel F, matching Panel F's exact blue/magenta dot colors.
"""

from __future__ import annotations

import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Tuple

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

from compose_figure_NBD import (  # noqa: E402
    CANVAS_WIDTH_MM,
    CANVAS_WIDTH_PT,
    EXPORT_DPI,
    INKSCAPE_BIN,
    PANEL_LABEL_FONT_FAMILY,
    PANEL_LABEL_FONT_SIZE,
    PT_PER_MM,
    SVG_NS,
    add_label,
    create_canvas,
    load_svg_as_group,
)

FIG2_DIR = PROJECT_ROOT / "Figures" / "Fig2"
OUT_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
OUT_SVG = OUT_DIR / "Fig2_draft.svg"
OUT_PNG = OUT_DIR / "Fig2_draft_preview.png"

# =============================================================================
# 1. NATIVE PLOT-FRAME MEASUREMENTS (verified from Figures/Fig2/*.svg XML)
# =============================================================================
# Fig2a1..a4 & Fig2d1..d4 (130 x 96 pt)
PSD_X0, PSD_X1 = 27.0, 122.0   # plot width = 95.0 pt
PSD_Y0, PSD_Y1 = 11.0, 74.5    # plot height = 63.5 pt (baseline y = 74.5)
PSD_H = 96.0

# Fig2b, Fig2e, Fig2f (227 x 130 pt)
WIDE_X0, WIDE_X1 = 37.0, 223.5  # plot width = 186.5 pt
WIDE_Y0, WIDE_Y1 = 12.5, 100.0  # plot height = 87.5 pt (baseline y = 100.0)
WIDE_H = 130.0

# Fig2c heatmap + colorbar (227 x 130 pt)
CMAP_X0, CMAP_X1 = 24.0, 198.0  # heatmap plot width = 174.0 pt
CMAP_CB_RIGHT_BOX = 206.50      # right border of colorbar box (aligned to A4/D4/F right!)
CMAP_Y0, CMAP_Y1 = 12.5, 100.0  # heatmap height = 87.5 pt (baseline y = 100.0)
CMAP_TOTAL_W = CMAP_CB_RIGHT_BOX - CMAP_X0  # 182.50 pt

# =============================================================================
# 2. TARGET COMPOSITE GRID (190.00 mm = 538.583 pt wide)
# =============================================================================
X_L1 = 44.00
W_COL = 210.00
X_R1 = X_L1 + W_COL            # 254.00 pt
GUTTER = 40.00
X_L2 = X_R1 + GUTTER           # 294.00 pt
X_R2 = X_L2 + W_COL            # 504.00 pt (colorbar ticks + "t value" sit cleanly in right margin)

# Uniform scales derived purely from exact anchor widths
S_PSD = 0.91                   # 4 panels in rows A & D (nearly uniform gaps: 37.1 / 40.0 / 37.1 pt)
PSD_PLOT_W = (PSD_X1 - PSD_X0) * S_PSD   # 86.45 pt
PSD_GAP_INNER = W_COL - 2.0 * PSD_PLOT_W # 37.10 pt

S_BE = W_COL / (WIDE_X1 - WIDE_X0)               # 1.12601 (matches S_F identically!)
S_C = W_COL / CMAP_TOTAL_W                       # 1.15068 (colorbar box right edge = X_R2!)
X_PLOT_R2 = X_R2                                 # F right plot edge = C colorbar box right edge = A4/D4 right edge!
S_F = W_COL / (WIDE_X1 - WIDE_X0)                # 1.12601 (1:1 undistorted, identical to B & E!)

# Vertical rhythm (baseline-aligned within each row)
MARGIN_TOP = 10.0
ROW_GAP_1_2 = 16.0
ROW_GAP_2_3 = 18.0
ROW_GAP_3_4 = 16.0
MARGIN_BOTTOM = 10.0

# Panel label X coordinates
LABEL_X_LEFT = 8.0
LABEL_X_RIGHT = 264.0

# Colors extracted from Fig2f.svg
COLOR_WT = "#0073b3"   # rgb(0, 115, 179)
COLOR_HET = "#cc0099"  # rgb(204, 0, 153)


# =============================================================================
# 3. PURE-VECTOR XML POST-PROCESSING
# =============================================================================
def _parse_translate(tr: str) -> Tuple[float, float] | None:
    m = re.search(r"translate\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)", tr)
    if not m:
        return None
    return float(m.group(1)), float(m.group(2))


def patch_fig2c_lift_title(g: ET.Element, dy: float = -3.3) -> None:
    """Lift 'Per area' title in Fig2c upward so it clears the heatmap's top tick marks."""
    moved = 0
    for el in g.iter():
        tr = el.attrib.get("transform", "")
        st = el.attrib.get("style", "")
        pt = _parse_translate(tr)
        if (
            pt is not None
            and abs(pt[0] - 111.0001) < 0.5
            and abs(pt[1] - 11.625) < 0.5
            and "font-size:7px" in st
        ):
            el.attrib["transform"] = f"translate({pt[0]:.4f},{pt[1] + dy:.4f})"
            moved += 1
    if moved != 1:
        raise RuntimeError(f"Expected to lift 1 'Per area' title in Fig2c, moved {moved}")


def patch_fig2a4_legend(g: ET.Element) -> None:
    """Remove '(n=5)' and '(n=7)' from WT / Mut legend in Panel A4."""
    for el in g.iter():
        if el.tag.endswith("text") and el.text:
            if "WT" in el.text and "n=" in el.text:
                el.text = "WT"
            elif ("Mut" in el.text or "Het" in el.text) and "n=" in el.text:
                el.text = "Mut"


def patch_fig2e_italic_q(g: ET.Element) -> None:
    """Replace outlined q-value glyph paths in Fig2e with real SVG <text> having italic q."""
    q_values = [
        (52.54, "0.56"),
        (83.62, "0.56"),
        (114.71, "0.56"),
        (145.79, "0.56"),
        (176.88, "0.56"),
        (207.96, "0.29"),
    ]
    removed = 0
    for parent in list(g.iter()):
        for ch in list(parent):
            tr = ch.attrib.get("transform", "")
            st = ch.attrib.get("style", "")
            pt = _parse_translate(tr)
            if pt is not None and abs(pt[1] - 19.50) < 0.25 and "font-size:6.5px" in st:
                parent.remove(ch)
                removed += 1

    if removed != 6:
        raise RuntimeError(f"Expected to replace 6 q-value labels in Fig2e, removed {removed}")

    q_group = ET.SubElement(g, f"{{{SVG_NS}}}g", {"id": "fig2e_q_labels_italic"})
    for qx, qval in q_values:
        txt = ET.SubElement(
            q_group,
            f"{{{SVG_NS}}}text",
            {
                "x": f"{qx:.2f}",
                "y": "21.60",
                "text-anchor": "middle",
                "font-family": PANEL_LABEL_FONT_FAMILY,
                "font-size": "6.5",
                "font-weight": "normal",
                "fill": "#000000",
                "stroke": "none",
            },
        )
        t_q = ET.SubElement(txt, f"{{{SVG_NS}}}tspan", {"font-style": "italic"})
        t_q.text = "q"
        t_rest = ET.SubElement(txt, f"{{{SVG_NS}}}tspan")
        t_rest.text = f"={qval}"


def patch_fig2f_capitalize_pre(g: ET.Element) -> None:
    """Replace outlined title and Y-axis label in Fig2f with crisp vector text using 'Pre'."""
    removed_title = 0
    removed_ylabel = 0
    for parent in list(g.iter()):
        for ch in list(parent):
            tr = ch.attrib.get("transform", "")
            st = ch.attrib.get("style", "")
            pt = _parse_translate(tr)
            if pt is None:
                continue
            # Title "Post – pre change" at translate(130.25, 11.62)
            if abs(pt[0] - 130.25) < 0.5 and abs(pt[1] - 11.62) < 0.5 and "font-size:7px" in st:
                parent.remove(ch)
                removed_title += 1
            # Rotated Y-axis label parts: "post – pre (log", "10", " power)"
            elif (
                "rotate(-90)" in tr
                and (
                    (abs(pt[0] - 8.0) < 0.5 and abs(pt[1] - 94.0) < 0.5)
                    or (abs(pt[0] - 11.0) < 0.5 and abs(pt[1] - 49.0) < 0.5)
                    or (abs(pt[0] - 8.0) < 0.5 and abs(pt[1] - 42.0) < 0.5)
                )
            ):
                parent.remove(ch)
                removed_ylabel += 1

    if removed_title != 1 or removed_ylabel != 3:
        raise RuntimeError(
            f"Unexpected Fig2f removals: title={removed_title} (exp 1), ylabel={removed_ylabel} (exp 3)"
        )

    lbl_g = ET.SubElement(g, f"{{{SVG_NS}}}g", {"id": "fig2f_patched_labels"})

    # Bold centered title
    title = ET.SubElement(
        lbl_g,
        f"{{{SVG_NS}}}text",
        {
            "x": "130.25",
            "y": "9.80",
            "text-anchor": "middle",
            "font-family": PANEL_LABEL_FONT_FAMILY,
            "font-size": "7.0",
            "font-weight": "bold",
            "fill": "#000000",
            "stroke": "none",
        },
    )
    title.text = "Post \u2013 Pre change"

    # Rotated Y-axis label centered on plot vertical midpoint (y = 56.25)
    ylabel = ET.SubElement(
        lbl_g,
        f"{{{SVG_NS}}}text",
        {
            "x": "9.00",
            "y": "56.25",
            "transform": "rotate(-90 9.00 56.25)",
            "text-anchor": "middle",
            "font-family": PANEL_LABEL_FONT_FAMILY,
            "font-size": "7.0",
            "font-weight": "normal",
            "fill": "#262626",
            "stroke": "none",
        },
    )
    t1 = ET.SubElement(ylabel, f"{{{SVG_NS}}}tspan")
    t1.text = "Post \u2013 Pre (log"
    t2 = ET.SubElement(ylabel, f"{{{SVG_NS}}}tspan", {"dy": "1.6", "font-size": "5.2"})
    t2.text = "10"
    t3 = ET.SubElement(ylabel, f"{{{SVG_NS}}}tspan", {"dy": "-1.6", "dx": "1.1"})
    t3.text = "\u00a0power)"


def add_fig2f_legend(parent: ET.Element, x_left: float, y_center: float) -> None:
    """Add crisp pure-vector WT / Mut legend in the colorbar column to the right of Panel F."""
    lg = ET.SubElement(parent, f"{{{SVG_NS}}}g", {"id": "panel_F_legend"})
    items = [
        ("WT", COLOR_WT, -6.5),
        ("Mut", COLOR_HET, 6.5),
    ]
    for label, color, dy in items:
        cy = y_center + dy
        # Tiny vertical error-bar tick + filled circle (matches Fig2e legend motif)
        ET.SubElement(
            lg,
            f"{{{SVG_NS}}}line",
            {
                "x1": f"{x_left + 2.2:.2f}",
                "y1": f"{cy - 3.6:.2f}",
                "x2": f"{x_left + 2.2:.2f}",
                "y2": f"{cy + 3.6:.2f}",
                "stroke": color,
                "stroke-width": "0.85",
            },
        )
        ET.SubElement(
            lg,
            f"{{{SVG_NS}}}circle",
            {
                "cx": f"{x_left + 2.2:.2f}",
                "cy": f"{cy:.2f}",
                "r": "2.05",
                "fill": color,
                "stroke": "none",
            },
        )
        txt = ET.SubElement(
            lg,
            f"{{{SVG_NS}}}text",
            {
                "x": f"{x_left + 6.8:.2f}",
                "y": f"{cy + 2.25:.2f}",
                "font-family": PANEL_LABEL_FONT_FAMILY,
                "font-size": "6.8",
                "fill": "#000000",
            },
        )
        txt.text = label


# =============================================================================
# 4. COMPOSE DRAFT FIGURE
# =============================================================================
def build_fig2_draft() -> Tuple[ET.Element, Dict]:
    # Compute vertical row positions from exact baselines
    y_row1_top = MARGIN_TOP + 6.0
    y_row1_bottom = y_row1_top + PSD_H * S_PSD

    # Row 2: B (scale S_BE) & C (scale S_C) share exact X-axis baseline
    row2_plot_top_h = max(WIDE_Y0 * S_BE, CMAP_Y0 * S_C)
    row2_below_base_h = max((WIDE_H - WIDE_Y1) * S_BE, (WIDE_H - CMAP_Y1) * S_C)
    y_row2_base = y_row1_bottom + ROW_GAP_1_2 + row2_plot_top_h + max(
        (WIDE_Y1 - WIDE_Y0) * S_BE, (CMAP_Y1 - CMAP_Y0) * S_C
    )
    y_row2_b = y_row2_base - WIDE_Y1 * S_BE
    y_row2_c = y_row2_base - CMAP_Y1 * S_C
    y_row2_label = min(y_row2_b, y_row2_c) + 4.0
    y_row2_bottom = y_row2_base + row2_below_base_h

    # Row 3: D1..D4 (scale S_PSD)
    y_row3_top = y_row2_bottom + ROW_GAP_2_3
    y_row3_bottom = y_row3_top + PSD_H * S_PSD

    # Row 4: E (scale S_BE) & F (scale S_F) share exact X-axis baseline
    row4_plot_top_h = max(WIDE_Y0 * S_BE, WIDE_Y0 * S_F)
    row4_below_base_h = max((WIDE_H - WIDE_Y1) * S_BE, (WIDE_H - WIDE_Y1) * S_F)
    y_row4_base = y_row3_bottom + ROW_GAP_3_4 + row4_plot_top_h + max(
        (WIDE_Y1 - WIDE_Y0) * S_BE, (WIDE_Y1 - WIDE_Y0) * S_F
    )
    y_row4_e = y_row4_base - WIDE_Y1 * S_BE
    y_row4_f = y_row4_base - WIDE_Y1 * S_F
    y_row4_label = min(y_row4_e, y_row4_f) + 4.0
    y_row4_bottom = y_row4_base + row4_below_base_h

    total_h_pt = y_row4_bottom + MARGIN_BOTTOM
    svg_root = create_canvas(total_h_pt)

    # ---- Row 1: Panel A (A1..A4) ----
    psd_xs = [
        X_L1,
        X_L1 + PSD_PLOT_W + PSD_GAP_INNER,
        X_L2,
        X_L2 + PSD_PLOT_W + PSD_GAP_INNER,
    ]
    panel_a = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_A"})
    for idx, x_axis_left in enumerate(psd_xs, start=1):
        fn = f"Fig2a{idx}.svg"
        sub_g, _, _ = load_svg_as_group(FIG2_DIR / fn, f"sub_Fig2a{idx}", f"fig2d_A_{idx}")
        if idx == 4:
            patch_fig2a4_legend(sub_g)
        tx = x_axis_left - PSD_X0 * S_PSD
        sub_g.attrib["transform"] = f"translate({tx:.3f}, {y_row1_top:.3f}) scale({S_PSD:.5f})"
        panel_a.append(sub_g)

    # ---- Row 2: Panel B (left) & Panel C (right) ----
    panel_b = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_B"})
    sub_b, _, _ = load_svg_as_group(FIG2_DIR / "Fig2b.svg", "sub_Fig2b", "fig2d_B")
    tx_b = X_L1 - WIDE_X0 * S_BE
    sub_b.attrib["transform"] = f"translate({tx_b:.3f}, {y_row2_b:.3f}) scale({S_BE:.5f})"
    panel_b.append(sub_b)

    panel_c = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_C"})
    sub_c, _, _ = load_svg_as_group(FIG2_DIR / "Fig2c.svg", "sub_Fig2c", "fig2d_C")
    patch_fig2c_lift_title(sub_c, dy=-3.3)
    tx_c = X_L2 - CMAP_X0 * S_C
    sub_c.attrib["transform"] = f"translate({tx_c:.3f}, {y_row2_c:.3f}) scale({S_C:.5f})"
    panel_c.append(sub_c)

    # ---- Row 3: Panel D (D1..D4) ----
    panel_d = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_D"})
    for idx, x_axis_left in enumerate(psd_xs, start=1):
        fn = f"Fig2d{idx}.svg"
        sub_g, _, _ = load_svg_as_group(FIG2_DIR / fn, f"sub_Fig2d{idx}", f"fig2d_D_{idx}")
        tx = x_axis_left - PSD_X0 * S_PSD
        sub_g.attrib["transform"] = f"translate({tx:.3f}, {y_row3_top:.3f}) scale({S_PSD:.5f})"
        panel_d.append(sub_g)

    # ---- Row 4: Panel E (left) & Panel F (right + WT/Het legend) ----
    panel_e = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_E"})
    sub_e, _, _ = load_svg_as_group(FIG2_DIR / "Fig2e.svg", "sub_Fig2e", "fig2d_E")
    patch_fig2e_italic_q(sub_e)
    tx_e = X_L1 - WIDE_X0 * S_BE
    sub_e.attrib["transform"] = f"translate({tx_e:.3f}, {y_row4_e:.3f}) scale({S_BE:.5f})"
    panel_e.append(sub_e)

    panel_f = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_F"})
    sub_f, _, _ = load_svg_as_group(FIG2_DIR / "Fig2f.svg", "sub_Fig2f", "fig2d_F")
    patch_fig2f_capitalize_pre(sub_f)
    tx_f = X_L2 - WIDE_X0 * S_F
    sub_f.attrib["transform"] = f"translate({tx_f:.3f}, {y_row4_f:.3f}) scale({S_F:.5f})"
    panel_f.append(sub_f)

    # Place WT / Het legend cleanly inside Panel F at northeast (top-right) corner
    f_plot_top_y = y_row4_f + WIDE_Y0 * S_F
    add_fig2f_legend(panel_f, x_left=X_R2 - 27.0, y_center=f_plot_top_y + 16.0)

    # ---- Uppercase Bold Panel Labels (A–F) ----
    labels_g = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "panel_labels"})
    for lbl, lx, ly in [
        ("A", LABEL_X_LEFT, y_row1_top + 4.0),
        ("B", LABEL_X_LEFT, y_row2_label),
        ("C", LABEL_X_RIGHT, y_row2_label),
        ("D", LABEL_X_LEFT, y_row3_top + 4.0),
        ("E", LABEL_X_LEFT, y_row4_label),
        ("F", LABEL_X_RIGHT, y_row4_label),
    ]:
        add_label(labels_g, lbl, lx, ly, size=PANEL_LABEL_FONT_SIZE + 1.0)

    meta = {
        "width_mm": round(CANVAS_WIDTH_MM, 2),
        "height_mm": round(total_h_pt / PT_PER_MM, 2),
        "width_pt": round(CANVAS_WIDTH_PT, 2),
        "height_pt": round(total_h_pt, 2),
        "anchors": {
            "X_L1_A1_B_D1_E": round(X_L1, 2),
            "X_R1_A2_B_D2_E": round(X_R1, 2),
            "X_L2_A3_C_D3_F": round(X_L2, 2),
            "X_PLOT_R2_C_F": round(X_PLOT_R2, 2),
            "X_R2_A4_Ccb_D4_Fleg": round(X_R2, 2),
            "Y_BASE_ROW1": round(y_row1_top + PSD_Y1 * S_PSD, 2),
            "Y_BASE_ROW2": round(y_row2_base, 2),
            "Y_BASE_ROW3": round(y_row3_top + PSD_Y1 * S_PSD, 2),
            "Y_BASE_ROW4": round(y_row4_base, 2),
        },
        "scales": {
            "S_PSD": round(S_PSD, 5),
            "S_BE": round(S_BE, 5),
            "S_C": round(S_C, 5),
            "S_F": round(S_F, 5),
        },
    }
    return svg_root, meta


def build() -> Tuple[ET.Element, Dict]:
    svg_root, meta = build_fig2_draft()
    meta["figure"] = "Fig2"
    meta["within_240mm"] = meta["height_mm"] <= 240.0
    return svg_root, meta


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    svg_root, meta = build_fig2_draft()
    tree = ET.ElementTree(svg_root)
    ET.indent(tree, space="  ")
    tree.write(OUT_SVG, encoding="utf-8", xml_declaration=True)
    print(f"Wrote {OUT_SVG}")
    print(f"Canvas: {meta['width_mm']} x {meta['height_mm']} mm ({meta['width_pt']} x {meta['height_pt']} pt)")
    print(f"Anchors: {meta['anchors']}")
    print(f"Scales:  {meta['scales']}")

    # Render 300-DPI PNG preview via Inkscape
    cmd = [
        INKSCAPE_BIN,
        str(OUT_SVG),
        "--export-type=png",
        f"--export-dpi={EXPORT_DPI}",
        "-o",
        str(OUT_PNG),
    ]
    subprocess.run(cmd, check=True)
    print(f"Rendered {OUT_PNG} ({EXPORT_DPI} DPI)")


if __name__ == "__main__":
    main()
