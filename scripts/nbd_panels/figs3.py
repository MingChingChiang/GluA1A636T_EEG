#!/usr/bin/env python3
"""
compose_figs3_draft.py
======================
Draft revision of FigS3 (wPLI matrices + inlaid 4-node connectivity diamonds)
for Neurobiology of Disease (190.00 mm wide, <= 240.00 mm tall).

Changes vs. current FigS3_combined.svg:
1. Enlarges all 18 wPLI matrix tiles from TILE_SCALE = 0.89 -> 1.02 (+14.6% linear,
   +31.3% area) and spreads the 3x6 grid horizontally across the full 190.00 mm
   canvas (eliminating the large empty side margins).
2. Enlarges the inlaid 4-node connectivity diamond in each matrix's empty
   upper-right triangle from D_SCALE = 0.41 -> 0.45 (centered cleanly at
   (83.0, 43.0) with zero overlap against colored cells, titles, or colorbar).
   Combined effective diamond scale increases from 0.365 -> 0.459 (+25.8% linear,
   +58.2% area).
3. Uses inked-bound positioning (from FigS3a1/a5/a6 SVG geometry) so vertical and
   horizontal spacing is crisp and fills ~238 mm height (3/4 to 4/5 of an A4 page).
4. Pure vector preservation; outputs to Figures_NBD/drafts/ only.
"""

from __future__ import annotations

import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import compose_figure_NBD as nbd  # noqa: E402

DRAFT_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
DRAFT_SVG = DRAFT_DIR / "FigS3_draft.svg"
DRAFT_PNG = DRAFT_DIR / "FigS3_draft_preview.png"

# Native matrix plot box inside FigS3a1..c6 SVGs: x in [21.5, 103.5], y in [23, 105]
MATRIX_X0 = 21.5
MATRIX_X1 = 103.5
MATRIX_W_NATIVE = MATRIX_X1 - MATRIX_X0  # 82.0 pt

# Horizontal stretch for each 4x4 wPLI matrix (pure vector, zero glyph/circle distortion)
MATRIX_X_STRETCH = 1.20
MATRIX_DX = MATRIX_W_NATIVE * (MATRIX_X_STRETCH - 1.0)  # +16.40 pt per native tile

# Inked bounding box inside the 142 x 128 native FigS3 matrix SVG
# (measured via inkscape --query-all across FigS3a1/a5/a6.svg, extended by MATRIX_DX)
INK_MIN_X = 6.49
INK_MAX_X = 146.26 + MATRIX_DX
INK_MIN_Y = 14.62
INK_MAX_Y = 112.38
INK_W = INK_MAX_X - INK_MIN_X  # 156.17 pt at MATRIX_X_STRETCH=1.20
INK_H = INK_MAX_Y - INK_MIN_Y  # 97.76 pt

# Layout parameters (tuned for 190.00 mm x 238.23 mm <= 239.5 mm)
TILE_SCALE = 1.02
COL_GAP = 16.0          # gap between inked tile columns (pt)
IN_ROW_GAP = 6.0        # gap between row 1 and row 2 within a modality block (pt)
BLOCK_GAP = 8.0         # gap between modality blocks A/B and B/C (pt)
HEADER_TO_INK_GAP = 11.0  # block top -> inked top of row 1 (label baseline at +8.0 pt)
MARGIN_Y = 5.0

# Inlaid 4-node connectivity diamond (0.9x of prior D_SCALE=0.45 -> 0.405)
# Native diamond center = (76.25, 63.5), half-size including circle = 44.92
# Empty upper-right space after stretch: x in [70.7, 119.9], y in [23.0, 64.0]
D_SCALE = 0.405
D_CENTER_X = 95.3
D_CENTER_Y = 43.0
D_TX = D_CENTER_X - 76.25 * D_SCALE
D_TY = D_CENTER_Y - 63.5 * D_SCALE


def stretch_matrix_group_x(mat_g: ET.Element, x_stretch: float = MATRIX_X_STRETCH) -> None:
    """Widen a native FigS3 wPLI matrix group horizontally without distorting text/glyphs."""
    dx = MATRIX_W_NATIVE * (x_stretch - 1.0)
    if abs(dx) < 1e-9:
        return

    def _map_x(x: float) -> float:
        return MATRIX_X0 + (x - MATRIX_X0) * x_stretch

    trans_re = re.compile(r"^translate\(\s*([+-]?\d+(?:\.\d+)?)\s*,\s*([+-]?\d+(?:\.\d+)?)\s*\)(.*)$")
    mat_re = re.compile(
        r"^matrix\(\s*([+-]?\d+(?:\.\d+)?)\s*,\s*([+-]?\d+(?:\.\d+)?)\s*,\s*"
        r"([+-]?\d+(?:\.\d+)?)\s*,\s*([+-]?\d+(?:\.\d+)?)\s*,\s*"
        r"([+-]?\d+(?:\.\d+)?)\s*,\s*([+-]?\d+(?:\.\d+)?)\s*\)$"
    )
    svg_tag = f"{{{nbd.SVG_NS}}}"

    for node in mat_g.iter():
        tag = node.tag
        if tag == f"{svg_tag}g" and "transform" in node.attrib:
            tr = node.attrib["transform"].strip()
            mm = mat_re.match(tr)
            if mm:
                a, b, c, d, e, f = (float(mm.group(i)) for i in range(1, 7))
                if abs(e - MATRIX_X0) < 0.1 and abs(f - 23.0) < 0.1:
                    # 4x4 heatmap matrix image: stretch horizontally from x=21.5
                    node.attrib["transform"] = f"matrix({a * x_stretch:.6f},{b:g},{c:g},{d:g},{e:g},{f:g})"
                elif e >= 107.0:
                    # Colorbar gradient image: shift right by dx (width preserved)
                    node.attrib["transform"] = f"matrix({a:g},{b:g},{c:g},{d:g},{e + dx:.4f},{f:g})"
                continue

            tm = trans_re.match(tr)
            if tm:
                x, y, rest = float(tm.group(1)), float(tm.group(2)), tm.group(3)
                if "rotate" in rest and x >= 107.0:
                    # Colorbar rotated Y-label
                    node.attrib["transform"] = f"translate({x + dx:.4f},{y:g}){rest}"
                elif abs(y - 20.0) < 0.1:
                    # Frequency-band title: keep centered over widened matrix
                    node.attrib["transform"] = f"translate({x + dx / 2.0:.4f},{y:g}){rest}"
                elif x >= 107.0:
                    # Colorbar tick labels
                    node.attrib["transform"] = f"translate({x + dx:.4f},{y:g}){rest}"
                elif x > MATRIX_X0 + 0.5 and x < MATRIX_X1 - 0.5:
                    # X-axis tick labels (y=106.3) and cell significance asterisks
                    node.attrib["transform"] = f"translate({_map_x(x):.4f},{y:g}){rest}"
                # Y-axis tick labels (x=20.2) stay untouched
        elif tag == f"{svg_tag}line":
            x1 = float(node.attrib.get("x1", "0"))
            x2 = float(node.attrib.get("x2", "0"))
            if x1 >= 107.0 and x2 >= 107.0:
                # Colorbar frame & ticks: shift right by dx
                node.attrib["x1"] = f"{x1 + dx:.4f}"
                node.attrib["x2"] = f"{x2 + dx:.4f}"
            elif abs(x1 - MATRIX_X0) < 0.1 and abs(x2 - MATRIX_X1) < 0.1:
                # Matrix X-axis bottom spine: widen to new right edge
                node.attrib["x2"] = f"{MATRIX_X1 + dx:.4f}"
        elif tag == f"{svg_tag}path":
            d_str = node.attrib.get("d", "")
            if d_str.startswith("M21.5 105 L103.5 105 L103.5 23 L21.5 23 Z"):
                nx1 = f"{MATRIX_X1 + dx:.4f}"
                node.attrib["d"] = f"M21.5 105 L{nx1} 105 L{nx1} 23 L21.5 23 Z"


def compose_figs3_draft() -> tuple[ET.Element, dict]:
    s3_dir = nbd.CLAUDE_FIG_DIR / "FigS3"
    net_dir = s3_dir / "network_views"
    blocks = [
        ("A", "Auditory", [(s3_dir / f"FigS3a{i}.svg", net_dir / f"FigS3net_a{i}.svg") for i in range(1, 7)]),
        ("B", "Visual", [(s3_dir / f"FigS3b{i}.svg", net_dir / f"FigS3net_b{i}.svg") for i in range(1, 7)]),
        ("C", "Between-stimuli", [(s3_dir / f"FigS3c{i}.svg", net_dir / f"FigS3net_c{i}.svg") for i in range(1, 7)]),
    ]

    scaled_w = INK_W * TILE_SCALE
    scaled_h = INK_H * TILE_SCALE

    block_w = 3 * scaled_w + 2 * COL_GAP
    ink_start_x = (nbd.CANVAS_WIDTH_PT - block_w) / 2.0
    block_h = HEADER_TO_INK_GAP + 2 * scaled_h + IN_ROW_GAP
    total_h_pt = MARGIN_Y + 3 * block_h + 2 * BLOCK_GAP + MARGIN_Y

    svg_root = nbd.create_canvas(total_h_pt)
    labels_g = ET.Element(f"{{{nbd.SVG_NS}}}g", {"id": "panel_labels"})
    cur_y = MARGIN_Y

    panel_coords = []
    for lbl, title, pairs in blocks:
        panel_id = f"panel_{lbl}_{title.lower().replace('-', '_')}"
        pg = ET.SubElement(
            svg_root,
            f"{{{nbd.SVG_NS}}}g",
            {"id": panel_id, "transform": f"translate({ink_start_x:.3f}, {cur_y:.3f})"},
        )
        for idx, (mat_p, dia_p) in enumerate(pairs):
            r, c = divmod(idx, 3)
            ink_dx = c * (scaled_w + COL_GAP)
            ink_dy = HEADER_TO_INK_GAP + r * (scaled_h + IN_ROW_GAP)
            # Offset so the inked top-left lands exactly at (ink_dx, ink_dy)
            dx = ink_dx - INK_MIN_X * TILE_SCALE
            dy = ink_dy - INK_MIN_Y * TILE_SCALE
            tile_g = ET.SubElement(
                pg,
                f"{{{nbd.SVG_NS}}}g",
                {
                    "id": f"tile_{lbl}_{idx + 1}",
                    "transform": f"translate({dx:.3f}, {dy:.3f}) scale({TILE_SCALE:.4f})",
                },
            )
            mat_g, _, _ = nbd.load_svg_as_group(
                mat_p, f"mat_{lbl}_{idx + 1}", f"s3dm_{lbl}_{idx + 1}", strip_bg=True
            )
            stretch_matrix_group_x(mat_g, MATRIX_X_STRETCH)
            dia_g, _, _ = nbd.load_svg_as_group(
                dia_p,
                f"dia_{lbl}_{idx + 1}",
                f"s3dd_{lbl}_{idx + 1}",
                strip_bg=True,
                is_wpli_diamond=True,
            )
            dia_g.attrib["transform"] = f"translate({D_TX:.3f}, {D_TY:.3f}) scale({D_SCALE:.4f})"
            tile_g.append(mat_g)
            tile_g.append(dia_g)

        label_x = max(8.0, ink_start_x - 12.0)
        nbd.add_label(labels_g, lbl, label_x, cur_y + 8.0, text=f"{lbl}   {title}", size=9.0)
        panel_coords.append(
            {
                "panel": lbl,
                "title": title,
                "ink_x_pt": round(ink_start_x, 2),
                "y_pt": round(cur_y, 2),
                "block_w_pt": round(block_w, 2),
                "block_h_pt": round(block_h, 2),
            }
        )
        cur_y += block_h + BLOCK_GAP

    svg_root.append(labels_g)

    meta = {
        "figure": "FigS3_draft",
        "width_mm": round(nbd.CANVAS_WIDTH_MM, 2),
        "height_mm": round(total_h_pt / nbd.PT_PER_MM, 2),
        "height_pt": round(total_h_pt, 2),
        "within_240mm": (total_h_pt / nbd.PT_PER_MM) <= nbd.MAX_HEIGHT_MM,
        "matrix_x_stretch": MATRIX_X_STRETCH,
        "matrix_dx_native_pt": round(MATRIX_DX, 2),
        "tile_scale": TILE_SCALE,
        "diamond_scale_local": D_SCALE,
        "diamond_scale_effective": round(TILE_SCALE * D_SCALE, 4),
        "diamond_center_native": [D_CENTER_X, D_CENTER_Y],
        "col_gap_pt": COL_GAP,
        "in_row_gap_pt": IN_ROW_GAP,
        "block_gap_pt": BLOCK_GAP,
        "side_margin_pt": round(ink_start_x, 2),
        "panels": panel_coords,
    }
    return svg_root, meta


def build() -> tuple[ET.Element, dict]:
    svg_root, meta = compose_figs3_draft()
    meta["figure"] = "FigS3"
    return svg_root, meta


def main() -> None:
    DRAFT_DIR.mkdir(parents=True, exist_ok=True)
    svg_root, meta = compose_figs3_draft()
    ET.indent(svg_root, space="  ")
    ET.ElementTree(svg_root).write(DRAFT_SVG, encoding="utf-8", xml_declaration=True)
    print(f"Wrote {DRAFT_SVG}")
    print(f"Dimensions: {meta['width_mm']:.2f} mm x {meta['height_mm']:.2f} mm (within 240mm: {meta['within_240mm']})")
    print(
        f"Tile scale: {meta['tile_scale']} | Diamond local: {meta['diamond_scale_local']} "
        f"| Diamond effective: {meta['diamond_scale_effective']} | Side margin: {meta['side_margin_pt']} pt"
    )
    for p in meta["panels"]:
        print(f"  Panel {p['panel']} ({p['title']}): x={p['ink_x_pt']}, y={p['y_pt']}, w={p['block_w_pt']}, h={p['block_h_pt']}")

    subprocess.run(
        [
            nbd.INKSCAPE_BIN,
            str(DRAFT_SVG),
            "--export-type=png",
            f"--export-dpi={nbd.EXPORT_DPI}",
            "-o",
            str(DRAFT_PNG),
        ],
        check=True,
    )
    print(f"Rendered {DRAFT_PNG}")


if __name__ == "__main__":
    main()
