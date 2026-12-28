#!/usr/bin/env python3
"""
compose_figure_NBD.py
=====================
Publication-grade pure-vector SVG figure composition pipeline for
Neurobiology of Disease (Elsevier).

Specifications applied:
- Double-column full width: 190.00 mm (538.583 pt at 72 pt/in), height <= 240 mm.
- 100% vector preservation (zero rasterization of SVG inputs), automatic XML ID
  namespacing per panel, transparent sub-SVGs (full-canvas white rects stripped),
  and Inkscape-friendly top-level <g id="panel_a"> groups.
- 0.00 pt X-axis & Y-axis alignment across columns and rows.
- 9 pt Arial Bold lowercase panel labels (a, b, c, ...) aligned vertically.
- FigS3 (wPLI) inlays the 4-node connectivity diamond directly inside the empty
  upper-right triangle of each lower-triangle wPLI matrix (a Auditory, b Visual, c Between-stimuli).
- Outputs Figure_1..Figure_5 & FigS1..FigS3 (.svg, embedded-font .pdf, 300 DPI .png)
  to Neurobiology_of_Disease/Output/ (and syncs Composed_Figures_NBD/).

Usage:
    python3 compose_figure_NBD.py
    python3 compose_figure_NBD.py --only Fig2 Fig3 FigS3
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# =============================================================================
# 1. GLOBAL CONFIGURATION (Neurobiology of Disease — Elsevier)
# =============================================================================
PT_PER_MM = 72.0 / 25.4
CANVAS_WIDTH_MM = 190.0
MAX_HEIGHT_MM = 240.0
CANVAS_WIDTH_PT = CANVAS_WIDTH_MM * PT_PER_MM  # 538.583 pt

MARGIN_LEFT = 6.0
MARGIN_RIGHT = 6.0
MARGIN_TOP = 6.0
MARGIN_BOTTOM = 6.0
INNER_WIDTH = CANVAS_WIDTH_PT - MARGIN_LEFT - MARGIN_RIGHT  # 526.583 pt

PANEL_LABEL_FONT_FAMILY = "Arial, Helvetica, sans-serif"
PANEL_LABEL_FONT_SIZE = 9.0
PANEL_LABEL_DY = 9.0

PROJECT_ROOT = Path(__file__).resolve().parent.parent
WORKSPACE_DIR = PROJECT_ROOT
CLAUDE_FIG_DIR = PROJECT_ROOT / "Figures"
USER_FIG1_SVG = PROJECT_ROOT / "Figures" / "Fig1" / "Fig1_panelD_source.svg"

OUTPUT_DIR = PROJECT_ROOT / "Figures_NBD"
SYNC_DIR = None
INKSCAPE_BIN = "/Applications/Inkscape.app/Contents/MacOS/inkscape"
EXPORT_DPI = 300

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)


# =============================================================================
# 2. PURE-VECTOR XML UTILITIES
# =============================================================================
def parse_length(val: Optional[str]) -> float:
    if not val:
        return 0.0
    m = re.match(r"^\s*([0-9]+(?:\.[0-9]+)?)\s*([a-z%]*)\s*$", val)
    if not m:
        return 0.0
    num, unit = float(m.group(1)), m.group(2)
    if unit == "mm":
        return num * PT_PER_MM
    if unit == "cm":
        return num * 10.0 * PT_PER_MM
    if unit == "in":
        return num * 72.0
    return num


def get_svg_dimensions(svg_path: Path) -> Tuple[float, float]:
    root = ET.parse(svg_path).getroot()
    vb = root.attrib.get("viewBox")
    if vb:
        parts = [float(x) for x in re.split(r"[\s,]+", vb.strip())]
        if len(parts) == 4:
            return parts[2], parts[3]
    return parse_length(root.attrib.get("width")), parse_length(root.attrib.get("height"))


def namespace_svg_ids(elem: ET.Element, prefix: str) -> None:
    id_map: Dict[str, str] = {}
    for node in elem.iter():
        if "id" in node.attrib:
            old_id = node.attrib["id"]
            new_id = f"{prefix}_{old_id}"
            id_map[old_id] = new_id
            node.attrib["id"] = new_id
    if not id_map:
        return
    url_pat = re.compile(r"url\(#([^)]+)\)")
    for node in elem.iter():
        for attr, val in list(node.attrib.items()):
            if not isinstance(val, str):
                continue
            new_val = val
            if "url(#" in new_val:
                new_val = url_pat.sub(lambda m: f"url(#{id_map.get(m.group(1), m.group(1))})", new_val)
            if attr in ("href", f"{{{XLINK_NS}}}href") and new_val.startswith("#"):
                ref = new_val[1:]
                if ref in id_map:
                    new_val = f"#{id_map[ref]}"
            if new_val != val:
                node.attrib[attr] = new_val


def strip_full_canvas_bg_rects(elem: ET.Element, w: float, h: float) -> None:
    for parent in elem.iter():
        for ch in list(parent):
            if ch.tag.endswith("rect"):
                try:
                    rx, ry = float(ch.attrib.get("x", "0")), float(ch.attrib.get("y", "0"))
                    rw, rh = float(ch.attrib.get("width", "0")), float(ch.attrib.get("height", "0"))
                except ValueError:
                    continue
                if abs(rx) < 0.5 and abs(ry) < 0.5 and abs(rw - w) < 1.5 and abs(rh - h) < 1.5:
                    parent.remove(ch)


def strip_diamond_title_and_bg(elem: ET.Element) -> None:
    pat = re.compile(r"translate\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)")
    for parent in elem.iter():
        for ch in list(parent):
            tr = ch.attrib.get("transform", "")
            m = pat.search(tr)
            if m and float(m.group(2)) < 14.0:
                parent.remove(ch)
                continue
            if ch.tag.endswith("path"):
                d = ch.attrib.get("d", "")
                if "127.75" in d and "24.75" in d:
                    parent.remove(ch)


def strip_pink_censor_band(elem: ET.Element) -> None:
    """Remove the redundant 100-110 ms pink censoring strip (rgb(230,77,77)) in FigS2d."""
    for parent in elem.iter():
        for ch in list(parent):
            st = ch.attrib.get("style", "")
            if "rgb(230,77,77)" in st:
                parent.remove(ch)


def strip_median_peak_markers(elem: ET.Element) -> None:
    """Remove WT/Het median-peak markers and their legend entries in FigS2a/b."""
    tr_pat = re.compile(r"translate\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)")
    for parent in elem.iter():
        children = list(parent)
        to_remove = set()
        for i, ch in enumerate(children):
            tr = ch.attrib.get("transform", "")
            st = ch.attrib.get("style", "")
            # Marker pair: fill + white-edge stroke at identical translate(x, y)
            if tr.startswith("translate(") and i + 1 < len(children):
                nxt = children[i + 1]
                if nxt.attrib.get("transform", "") == tr and "fill:white" in nxt.attrib.get("style", ""):
                    to_remove.add(i)
                    to_remove.add(i + 1)
            # Legend text in FigS2b4 ("WT median peak", "Het median peak"): font-size:6px at x~74.7, y~77.5/85
            if "font-size:6px" in st and "rgb(51,51,51)" not in st:
                m = tr_pat.search(tr)
                if m and float(m.group(1)) > 65.0 and 70.0 <= float(m.group(2)) <= 92.0:
                    to_remove.add(i)
        for idx in sorted(to_remove, reverse=True):
            parent.remove(children[idx])


def load_svg_as_group(
    svg_path: Path,
    group_id: str,
    prefix: str,
    strip_bg: bool = True,
    is_wpli_diamond: bool = False,
    strip_pink_band: bool = False,
    strip_peak_markers: bool = False,
) -> Tuple[ET.Element, float, float]:
    root = ET.parse(svg_path).getroot()
    w, h = get_svg_dimensions(svg_path)
    wrapper = ET.Element(f"{{{SVG_NS}}}g", {"id": group_id})
    for k in ("style", "fill", "stroke", "stroke-width", "font-family", "font-size"):
        if k in root.attrib:
            wrapper.attrib[k] = root.attrib[k]
    for child in list(root):
        tag = child.tag.split("}")[-1]
        if tag in ("namedview", "metadata"):
            continue
        wrapper.append(child)
    if strip_bg:
        strip_full_canvas_bg_rects(wrapper, w, h)
    if is_wpli_diamond:
        strip_diamond_title_and_bg(wrapper)
    if strip_pink_band:
        strip_pink_censor_band(wrapper)
    if strip_peak_markers:
        strip_median_peak_markers(wrapper)
    namespace_svg_ids(wrapper, prefix)
    return wrapper, w, h


def create_canvas(height_pt: float) -> ET.Element:
    height_mm = height_pt / PT_PER_MM
    root = ET.Element(
        f"{{{SVG_NS}}}svg",
        {
            "version": "1.1",
            "width": f"{CANVAS_WIDTH_MM:.2f}mm",
            "height": f"{height_mm:.2f}mm",
            "viewBox": f"0 0 {CANVAS_WIDTH_PT:.3f} {height_pt:.3f}",
        },
    )
    ET.SubElement(
        root,
        f"{{{SVG_NS}}}rect",
        {
            "id": "canvas_background",
            "x": "0",
            "y": "0",
            "width": f"{CANVAS_WIDTH_PT:.3f}",
            "height": f"{height_pt:.3f}",
            "fill": "#ffffff",
            "stroke": "none",
        },
    )
    return root


def add_label(parent: ET.Element, lbl: str, x: float, y: float, text: Optional[str] = None, size: float = PANEL_LABEL_FONT_SIZE) -> None:
    t = ET.SubElement(
        parent,
        f"{{{SVG_NS}}}text",
        {
            "id": f"label_{lbl}",
            "x": f"{x:.2f}",
            "y": f"{y:.2f}",
            "font-family": PANEL_LABEL_FONT_FAMILY,
            "font-size": f"{size:.1f}",
            "font-weight": "bold",
            "fill": "#000000",
        },
    )
    t.text = text if text is not None else lbl


# =============================================================================
# 3. DECLARATIVE PANEL ENGINE (For Standard Multi-Row Figures)
# =============================================================================
@dataclass
class GridPanelSpec:
    label: str
    files: List[str]
    cols: int = 1
    scale: float = 1.0
    sub_hgap: float = 4.0
    sub_vgap: float = 4.0
    top_pad: float = 10.0
    left_pad: float = 0.0
    row_labels: Optional[List[Tuple[str, str]]] = None
    sub_x_offsets: Optional[List[float]] = None
    sub_y_offsets: Optional[List[float]] = None
    x_override: Optional[float] = None
    y_offset: float = 0.0
    label_x: Optional[float] = None
    show_label: bool = True


@dataclass
class RowSpec:
    panels: List[GridPanelSpec]
    hgap: float = 12.0
    vgap_after: float = 10.0
    align_x: str = "center"


@dataclass
class FigureSpec:
    name: str
    source_folder: str
    rows: List[RowSpec]


def measure_panel(fig_dir: Path, panel: GridPanelSpec) -> Tuple[float, float, List[Tuple[Path, float, float]]]:
    items = []
    for fn in panel.files:
        fp = fig_dir / fn
        if not fp.exists():
            raise FileNotFoundError(f"Missing SVG: {fp}")
        w, h = get_svg_dimensions(fp)
        items.append((fp, w * panel.scale, h * panel.scale))

    cols = max(1, panel.cols)
    n_rows = (len(items) + cols - 1) // cols
    col_w = [0.0] * cols
    row_h = [0.0] * n_rows
    for idx, (_, sw, sh) in enumerate(items):
        r, c = divmod(idx, cols)
        col_w[c] = max(col_w[c], sw)
        row_h[r] = max(row_h[r], sh)

    if panel.sub_x_offsets is not None:
        if len(panel.sub_x_offsets) == len(items):
            gw = max(panel.sub_x_offsets[i] + items[i][1] for i in range(len(items)))
        else:
            gw = max(panel.sub_x_offsets[i % cols] + items[i][1] for i in range(len(items)))
        pw = gw
    else:
        pw = panel.left_pad + sum(col_w) + panel.sub_hgap * max(0, cols - 1)

    if panel.sub_y_offsets is not None and len(panel.sub_y_offsets) == len(items):
        ph = max(panel.sub_y_offsets[i] + items[i][2] for i in range(len(items)))
    else:
        ph = panel.top_pad + sum(row_h) + panel.sub_vgap * max(0, n_rows - 1)

    return pw, ph, items


def compose_standard_figure(spec: FigureSpec) -> Tuple[ET.Element, Dict]:
    fig_dir = CLAUDE_FIG_DIR / spec.source_folder
    measured = []
    cur_y = MARGIN_TOP
    for row in spec.rows:
        r_panels = []
        r_h = 0.0
        for p in row.panels:
            pw, ph, items = measure_panel(fig_dir, p)
            r_panels.append((p, pw, ph, items))
            r_h = max(r_h, p.y_offset + ph)
        measured.append((row, r_panels, cur_y, r_h))
        cur_y += r_h + row.vgap_after

    total_h = cur_y + MARGIN_BOTTOM
    svg_root = create_canvas(total_h)
    labels_g = ET.Element(f"{{{SVG_NS}}}g", {"id": "panel_labels"})
    coords = []

    for row, r_panels, row_y, _ in measured:
        row_w = sum(pw for _, pw, _, _ in r_panels) + row.hgap * max(0, len(r_panels) - 1)
        cur_x = MARGIN_LEFT + max(0.0, (INNER_WIDTH - row_w) / 2.0) if row.align_x == "center" else MARGIN_LEFT

        for panel, pw, ph, items in r_panels:
            px = panel.x_override if panel.x_override is not None else cur_x
            py = row_y + panel.y_offset
            pid = f"panel_{panel.label}"
            pg = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": pid, "transform": f"translate({px:.3f}, {py:.3f})"})

            cols = max(1, panel.cols)
            n_rows = (len(items) + cols - 1) // cols
            col_w = [0.0] * cols
            row_h = [0.0] * n_rows
            for idx, (_, sw, sh) in enumerate(items):
                r, c = divmod(idx, cols)
                col_w[c] = max(col_w[c], sw)
                row_h[r] = max(row_h[r], sh)

            if panel.sub_x_offsets is not None and len(panel.sub_x_offsets) != len(items):
                col_x = list(panel.sub_x_offsets[:cols])
            else:
                col_x = [panel.left_pad]
                for c in range(1, cols):
                    col_x.append(col_x[-1] + col_w[c - 1] + panel.sub_hgap)
            sub_y = [panel.top_pad]
            for r in range(1, n_rows):
                sub_y.append(sub_y[-1] + row_h[r - 1] + panel.sub_vgap)

            if panel.row_labels:
                for r, (rtxt, rcol) in enumerate(panel.row_labels[:n_rows]):
                    rt = ET.SubElement(
                        pg,
                        f"{{{SVG_NS}}}text",
                        {
                            "x": f"{panel.left_pad - 4.0:.2f}",
                            "y": f"{sub_y[r] + row_h[r] / 2.0 + 2.5:.2f}",
                            "text-anchor": "end",
                            "font-family": PANEL_LABEL_FONT_FAMILY,
                            "font-size": "8.0",
                            "font-weight": "bold",
                            "fill": rcol,
                        },
                    )
                    rt.text = rtxt

            for idx, (fp, _, _) in enumerate(items):
                r, c = divmod(idx, cols)
                dx = panel.sub_x_offsets[idx] if (panel.sub_x_offsets is not None and len(panel.sub_x_offsets) == len(items)) else col_x[c]
                dy = panel.sub_y_offsets[idx] if (panel.sub_y_offsets is not None and len(panel.sub_y_offsets) == len(items)) else sub_y[r]
                sub_g, _, _ = load_svg_as_group(
                    fp,
                    f"sub_{fp.stem}",
                    f"{spec.name}_{panel.label}_{fp.stem}",
                )
                if abs(panel.scale - 1.0) < 1e-6:
                    sub_g.attrib["transform"] = f"translate({dx:.3f}, {dy:.3f})"
                else:
                    sub_g.attrib["transform"] = f"translate({dx:.3f}, {dy:.3f}) scale({panel.scale:.5f})"
                pg.append(sub_g)

            if panel.show_label:
                lx = panel.label_x if panel.label_x is not None else px
                add_label(labels_g, panel.label, lx, py + PANEL_LABEL_DY)

            coords.append({
                "panel": panel.label,
                "x_pt": round(px, 2),
                "y_pt": round(py, 2),
                "w_pt": round(pw, 2),
                "h_pt": round(ph, 2),
                "scale": panel.scale,
            })
            if panel.x_override is None:
                cur_x += pw + row.hgap

    svg_root.append(labels_g)

    # Optional shared rotated Y-axis labels for FigS2 a & b (editable in Inkscape)
    if spec.name == "FigS2":
        shared_g = ET.SubElement(svg_root, f"{{{SVG_NS}}}g", {"id": "shared_ylabels"})
        for tag, lx, ly in [("A", 15.5, 108.0), ("B", 279.5, 108.0)]:
            yt = ET.SubElement(
                shared_g,
                f"{{{SVG_NS}}}text",
                {
                    "id": f"shared_ylabel_{tag}",
                    "x": f"{lx:.1f}",
                    "y": f"{ly:.1f}",
                    "transform": f"rotate(-90 {lx:.1f} {ly:.1f})",
                    "text-anchor": "middle",
                    "font-family": PANEL_LABEL_FONT_FAMILY,
                    "font-size": "7.5",
                    "fill": "#000000",
                },
            )
            yt.text = "Amplitude (µV)"

    meta = {
        "figure": spec.name,
        "width_mm": round(CANVAS_WIDTH_MM, 2),
        "height_mm": round(total_h / PT_PER_MM, 2),
        "within_240mm": (total_h / PT_PER_MM) <= MAX_HEIGHT_MM,
        "panels": coords,
    }
    return svg_root, meta


# =============================================================================
# 4. SPECIALIZED COMPOSERS (Fig1 user-edited & FigS3 inlaid-diamond wPLI)
# =============================================================================
def compose_fig1() -> Tuple[ET.Element, Dict]:
    """Compose Fig1 from updated pure-vector Fig1a-c.svg + panel D (g124) from Fig1_combined.svg."""
    fig1abc_svg = WORKSPACE_DIR / "Figures" / "Fig1" / "Fig1a-c.svg"
    w_abc, _ = get_svg_dimensions(fig1abc_svg)
    scale_abc = CANVAS_WIDTH_PT / w_abc

    w_d, _ = get_svg_dimensions(USER_FIG1_SVG)
    scale_d = CANVAS_WIDTH_PT / w_d
    # In Fig1_combined.svg, panel D (g124) starts around y=195 and ends around y=290.
    # Fig1a-c.svg content occupies y=0..480 (scaled -> 0..269.3 pt); place D at y=282 pt.
    d_target_y = 282.0
    d_ty = d_target_y - 195.0 * scale_d
    total_h_pt = d_target_y + 98.0 * scale_d + 6.0

    svg_root = create_canvas(total_h_pt)

    # 1) Panels A-C from Fig1a-c.svg, stripping white background & inline title paths
    # Slightly scale Fig1a-c (0.96182x) so Panel C's rightmost Post-Stim resting
    # box border (x2 = 506.577 pt) aligns strictly (0.00 pt) with Panel D's
    # vertical 100 uV scale bar line (line119 x2 = 506.577 pt), leaving full
    # unclipped room (11.90 pt margin) for the 100 uV text label inside 190 mm.
    abc_align_factor = 506.577 / 526.684
    scale_abc_aligned = scale_abc * abc_align_factor
    g_abc, _, _ = load_svg_as_group(fig1abc_svg, "panel_ABC", "nbd_fig1abc", strip_bg=True)
    strip_suffixes = ("_path1", "_path3", "_path5", "_path22", "_path24")
    for parent in list(g_abc.iter()):
        for child in list(parent):
            cid = child.get("id") or ""
            if any(cid.endswith(s) for s in strip_suffixes):
                parent.remove(child)
    g_abc.attrib["transform"] = f"translate(0.000, 4.000) scale({scale_abc_aligned:.6f})"
    svg_root.append(g_abc)

    # 2) Panel D (WT/Het raw traces) from USER_FIG1_SVG (keep only g124)
    g_d, _, _ = load_svg_as_group(USER_FIG1_SVG, "panel_D", "nbd_fig1d", strip_bg=True)
    for child in list(g_d):
        cid = child.get("id") or ""
        if not cid.endswith("_g124"):
            g_d.remove(child)
    # Pure translate keeps traces, scale bars, and text undistorted.
    # Panel D's vertical 100 uV scale bar line (x2 = 506.577 pt) aligns 0.00 pt
    # with Panel C's Post-Stim resting box right border (x2 = 506.577 pt), and
    # WT (28.63 pt) / Mut (27.41 pt) align neatly under Panel A's SSC (27.98 pt).
    d_tx = 10.825
    g_d.attrib["transform"] = f"translate({d_tx:.3f}, {d_ty:.3f}) scale({scale_d:.6f})"
    svg_root.append(g_d)

    # 3) Uniform uppercase panel labels A, B, C, D
    labels_g = ET.Element(f"{{{SVG_NS}}}g", {"id": "panel_labels"})
    for lbl, lx, ly in [("A", 10.0, 18.0), ("B", 176.0, 18.0), ("C", 176.0, 166.0), ("D", 10.0, 286.0)]:
        add_label(labels_g, lbl, lx, ly)
    svg_root.append(labels_g)

    meta = {
        "figure": "Fig1",
        "width_mm": round(CANVAS_WIDTH_MM, 2),
        "height_mm": round(total_h_pt / PT_PER_MM, 2),
        "within_240mm": (total_h_pt / PT_PER_MM) <= MAX_HEIGHT_MM,
        "source_abc": str(fig1abc_svg),
        "source_d": str(USER_FIG1_SVG),
    }
    return svg_root, meta


def compose_figS3_inlaid() -> Tuple[ET.Element, Dict]:
    """Compose FigS3 (wPLI) with 4-node connectivity diamonds inlaid in each matrix upper-right."""
    TILE_SCALE = 0.89
    TILE_W, TILE_H = 142.0 * TILE_SCALE, 128.0 * TILE_SCALE
    COL_GAP = 14.0
    ROW_GAP_IN = -14.0
    BLOCK_GAP = 4.0
    TOP_PAD = 5.0
    MARGIN_Y = 6.0

    # 0.41x diamond centered cleanly in upper-right empty triangle of 82x82 matrix
    D_SCALE = 0.41
    D_TX = 82.5 - 76.25 * D_SCALE
    D_TY = 42.5 - 63.5 * D_SCALE

    s3_dir = CLAUDE_FIG_DIR / "FigS3"
    net_dir = s3_dir / "network_views"
    blocks = [
        ("A", "Auditory", [(s3_dir / f"FigS3a{i}.svg", net_dir / f"FigS3net_a{i}.svg") for i in range(1, 7)]),
        ("B", "Visual",   [(s3_dir / f"FigS3b{i}.svg", net_dir / f"FigS3net_b{i}.svg") for i in range(1, 7)]),
        ("C", "Between-stimuli", [(s3_dir / f"FigS3c{i}.svg", net_dir / f"FigS3net_c{i}.svg") for i in range(1, 7)]),
    ]

    block_w = 3 * TILE_W + 2 * COL_GAP
    start_x = (CANVAS_WIDTH_PT - block_w) / 2.0
    block_h = TOP_PAD + 2 * TILE_H + ROW_GAP_IN
    total_h_pt = MARGIN_Y + 3 * block_h + 2 * BLOCK_GAP + MARGIN_Y

    svg_root = create_canvas(total_h_pt)
    labels_g = ET.Element(f"{{{SVG_NS}}}g", {"id": "panel_labels"})
    cur_y = MARGIN_Y

    for lbl, title, pairs in blocks:
        pg = ET.SubElement(
            svg_root,
            f"{{{SVG_NS}}}g",
            {"id": f"panel_{lbl}_{title.lower().replace('-', '_')}", "transform": f"translate({start_x:.3f}, {cur_y:.3f})"},
        )
        for idx, (mat_p, dia_p) in enumerate(pairs):
            r, c = divmod(idx, 3)
            dx = c * (TILE_W + COL_GAP)
            dy = TOP_PAD + r * (TILE_H + ROW_GAP_IN)
            tile_g = ET.SubElement(
                pg,
                f"{{{SVG_NS}}}g",
                {"id": f"tile_{lbl}_{idx+1}", "transform": f"translate({dx:.3f}, {dy:.3f}) scale({TILE_SCALE:.4f})"},
            )
            mat_g, _, _ = load_svg_as_group(mat_p, f"mat_{lbl}_{idx+1}", f"s3m_{lbl}_{idx+1}", strip_bg=True)
            dia_g, _, _ = load_svg_as_group(dia_p, f"dia_{lbl}_{idx+1}", f"s3d_{lbl}_{idx+1}", strip_bg=True, is_wpli_diamond=True)
            dia_g.attrib["transform"] = f"translate({D_TX:.3f}, {D_TY:.3f}) scale({D_SCALE:.4f})"
            tile_g.append(mat_g)
            tile_g.append(dia_g)

        add_label(labels_g, lbl, start_x - 20.0, cur_y + 10.0, text=f"{lbl}   {title}")
        cur_y += block_h + BLOCK_GAP

    svg_root.append(labels_g)

    meta = {
        "figure": "FigS3",
        "width_mm": round(CANVAS_WIDTH_MM, 2),
        "height_mm": round(total_h_pt / PT_PER_MM, 2),
        "within_240mm": (total_h_pt / PT_PER_MM) <= MAX_HEIGHT_MM,
        "layout": "3 x (2x3) inlaid-diamond wPLI (A Auditory, B Visual, C Between-stimuli)",
    }
    return svg_root, meta


# =============================================================================
# 5. LAYOUT DEFINITIONS FOR Fig2, Fig3, Fig4, Fig5, FigS1, FigS2
# =============================================================================
STANDARD_SPECS: Dict[str, FigureSpec] = {
    # -------------------------------------------------------------------------
    # Fig 2: PSD (1.0x full native scale, exact Y-axis & X-axis alignment!)
    # -------------------------------------------------------------------------
    "Fig2": FigureSpec(
        name="Fig2",
        source_folder="Fig2",
        rows=[
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="A",
                        files=["Fig2a1.svg", "Fig2a2.svg", "Fig2a3.svg", "Fig2a4.svg"],
                        cols=4,
                        scale=1.0,
                        sub_hgap=2.0,
                        top_pad=10.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=8.0,
                align_x="center",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="B",
                        files=["Fig2b.svg"],
                        scale=1.0,
                        top_pad=10.0,
                        # b Y-axis = 16.0 + 37.0 = 53.0 pt
                        x_override=16.0,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="C",
                        files=["Fig2c.svg"],
                        scale=1.0,
                        top_pad=10.0,
                        # c Y-axis = 294.0 + 24.0 = 318.0 pt (matches f!)
                        x_override=294.0,
                        label_x=276.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=14.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="D",
                        files=["Fig2d1.svg", "Fig2d2.svg", "Fig2d3.svg", "Fig2d4.svg"],
                        cols=4,
                        scale=1.0,
                        sub_hgap=2.0,
                        top_pad=10.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=8.0,
                align_x="center",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="E",
                        files=["Fig2e.svg"],
                        scale=1.0,
                        top_pad=10.0,
                        # e Y-axis = 16.0 + 37.0 = 53.0 pt (exact match with b!)
                        x_override=16.0,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="F",
                        files=["Fig2f.svg"],
                        scale=1.0,
                        top_pad=10.0,
                        # f Y-axis = 281.0 + 37.0 = 318.0 pt (exact match with c!)
                        x_override=281.0,
                        label_x=276.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    ),

    # -------------------------------------------------------------------------
    # Fig 3: AEP (left: a, c, e) | VEP (right: b, d, f) — exact Y-axis alignment!
    # -------------------------------------------------------------------------
    "Fig3": FigureSpec(
        name="Fig3",
        source_folder="Fig3",
        rows=[
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="A",
                        files=["Fig3a1.svg", "Fig3a2.svg", "Fig3a3.svg", "Fig3a4.svg"],
                        cols=2,
                        scale=0.94,
                        # Left Y-axis aligned with c & e at x = 55.6 pt: 55.6 - 35.5*0.94 = 22.23
                        sub_x_offsets=[0.0, 108.0, 0.0, 108.0],
                        sub_vgap=-4.0,
                        top_pad=8.0,
                        x_override=22.23,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="B",
                        files=["Fig3b1.svg", "Fig3b2.svg", "Fig3b3.svg", "Fig3b4.svg"],
                        cols=2,
                        scale=0.94,
                        # Right Y-axis aligned with d & f at x = 284.1 pt: 284.1 - 35.5*0.94 = 250.73
                        sub_x_offsets=[0.0, 134.0, 0.0, 134.0],
                        sub_vgap=-4.0,
                        top_pad=8.0,
                        x_override=250.73,
                        label_x=236.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=8.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="C",
                        files=["Fig3c.svg"],
                        scale=0.96,
                        top_pad=8.0,
                        # Y-axis = 9.04 + 48.5*0.96 = 55.60 pt
                        x_override=9.04,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="D",
                        files=["Fig3d.svg"],
                        scale=0.96,
                        top_pad=8.0,
                        # Y-axis = 238.02 + 48.0*0.96 = 284.10 pt; right edge = 238.02 + 293.76 = 531.78
                        x_override=238.02,
                        label_x=236.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=6.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="E",
                        files=["Fig3e.svg"],
                        scale=0.96,
                        top_pad=8.0,
                        x_override=9.04,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="F",
                        files=["Fig3f.svg"],
                        scale=0.96,
                        top_pad=8.0,
                        x_override=238.02,
                        label_x=236.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    ),

    # -------------------------------------------------------------------------
    # Fig 4: ERSP — a (TF map), b (AC left / VC right Tukey boxplot), c (heatmap)
    #        All 3 rows share IDENTICAL inner plot-box width (130.5 pt) & Y-axes!
    # -------------------------------------------------------------------------
    "Fig4": FigureSpec(
        name="Fig4",
        source_folder="Fig4",
        rows=[
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="A",
                        files=["Fig4a1.svg", "Fig4a2.svg"],
                        cols=2,
                        scale=1.0,
                        # Col1 x=21.29 -> Y-axis=75.29; Col2 x=276.29 -> Y-axis=330.29
                        sub_x_offsets=[21.29, 276.29],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=-12.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="B",
                        files=["Fig4b3.svg", "Fig4b8.svg"],  # Left: Sound AC, Right: Light VC
                        cols=2,
                        scale=1.0235,  # 130.5 / 127.5 -> exact same plot-box width as a & c!
                        # 75.29 - 37*1.0235 = 37.42; 330.29 - 37*1.0235 = 292.42
                        sub_x_offsets=[37.42, 292.42],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=-10.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="C",
                        files=["Fig4c1.svg", "Fig4c2.svg"],
                        cols=2,
                        scale=1.0,
                        sub_x_offsets=[21.29, 276.29],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    ),

    # -------------------------------------------------------------------------
    # Fig 5: PLV/ITC — a (TF), b (AC left / VC right boxplot), c (heatmap), d+e
    #        All 4 rows share IDENTICAL inner plot-box width & 0.00 pt Y-axes!
    # -------------------------------------------------------------------------
    "Fig5": FigureSpec(
        name="Fig5",
        source_folder="Fig5",
        rows=[
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="A",
                        files=["Fig5a1.svg", "Fig5a2.svg"],
                        cols=2,
                        scale=0.94,
                        # Col1 x=34.75 -> Y-axis=85.51; Col2 x=277.29 -> Y-axis=328.05
                        sub_x_offsets=[34.75, 277.29],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=-14.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="B",
                        files=["Fig5b3.svg", "Fig5b8.svg"],  # Left: Sound AC, Right: Light VC
                        cols=2,
                        scale=0.9621,  # 0.94 * (130.5 / 127.5) -> exact same plot-box width!
                        # 85.51 - 37*0.9621 = 49.91; 328.05 - 37*0.9621 = 292.45
                        sub_x_offsets=[49.91, 292.45],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=-12.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="C",
                        files=["Fig5c1.svg", "Fig5c2.svg"],
                        cols=2,
                        scale=0.94,
                        sub_x_offsets=[34.75, 277.29],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=-14.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="D",
                        files=["Fig5d.svg"],
                        scale=0.94,
                        top_pad=0.0,
                        x_override=34.75,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="E",
                        files=["Fig5e.svg"],
                        scale=0.94,
                        top_pad=0.0,
                        x_override=277.29,
                        label_x=274.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    ),

    # -------------------------------------------------------------------------
    # Fig S1: All-animal post-stim PSD (a, b, c) — exact 1.0x native scale!
    # -------------------------------------------------------------------------
    "FigS1": FigureSpec(
        name="FigS1",
        source_folder="FigS1",
        rows=[
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="A",
                        files=["FigS1a1.svg", "FigS1a2.svg", "FigS1a3.svg", "FigS1a4.svg"],
                        cols=4,
                        scale=1.0,
                        sub_hgap=2.0,
                        top_pad=10.0,
                        label_x=8.0,
                    ),
                ],
                vgap_after=10.0,
                align_x="center",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="B",
                        files=["FigS1b.svg"],
                        scale=1.0,
                        top_pad=10.0,
                        x_override=16.0,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="C",
                        files=["FigS1c.svg"],
                        scale=1.0,
                        top_pad=10.0,
                        x_override=294.0,
                        label_x=276.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    ),

    # -------------------------------------------------------------------------
    # Fig S2: Traditional peak detection — Fig3-style 2-col x 3-row layout!
    #         Row 1: a (AEP 2x2, left) | b (VEP 2x2, right)
    #         Row 2: c (AEP forest, left) | d (VEP forest, right)
    #         Row 3: e (P2 boxplot 2x2, left) | f (bar graph, right)
    # -------------------------------------------------------------------------
    "FigS2": FigureSpec(
        name="FigS2",
        source_folder="FigS2",
        rows=[
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="A",
                        files=["FigS2a1.svg", "FigS2a2.svg", "FigS2a3.svg", "FigS2a4.svg"],
                        cols=2,
                        scale=0.84,
                        sub_hgap=4.0,
                        sub_vgap=4.0,
                        top_pad=8.0,
                        x_override=20.0,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="B",
                        files=["FigS2b1.svg", "FigS2b2.svg", "FigS2b3.svg", "FigS2b4.svg"],
                        cols=2,
                        scale=0.84,
                        sub_hgap=4.0,
                        sub_vgap=4.0,
                        top_pad=8.0,
                        x_override=284.0,
                        label_x=270.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=4.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="C",
                        files=["FigS2c1.svg"],
                        scale=0.85,
                        top_pad=8.0,
                        x_override=32.0,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="D",
                        files=["FigS2c2.svg"],
                        scale=0.85,
                        top_pad=8.0,
                        x_override=296.0,
                        label_x=270.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=4.0,
                align_x="left",
            ),
            RowSpec(
                panels=[
                    GridPanelSpec(
                        label="E",
                        files=["FigS2d1.svg", "FigS2d2.svg", "FigS2d3.svg", "FigS2d4.svg"],
                        cols=2,
                        scale=0.79,
                        sub_hgap=12.0,
                        sub_vgap=4.0,
                        top_pad=8.0,
                        x_override=30.0,
                        label_x=8.0,
                    ),
                    GridPanelSpec(
                        label="F",
                        files=["FigS2e.svg"],
                        scale=0.96,
                        top_pad=8.0,
                        x_override=286.0,
                        y_offset=4.0,
                        label_x=270.0,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    ),
}



# =============================================================================
# 5b. POST-PROCESSING (vector-only fixes applied after composition)
#     Every fix edits/adds native SVG elements; nothing is rasterized.
# =============================================================================
# --- tweakable parameters ----------------------------------------------------
FIG4A_TREND_DASH = "4,3"          # dash pattern for 0.05 <= p < 0.10 trend contours
FIG4A_P050_TRANSLATE = (150.5, 38.5)  # new local (x, y) of "p = 0.050" (old 175.22, 34.95)
FIG5A_HEADERS = ("Auditory stimulation, auditory cortex", "Visual stimulation, visual cortex")
FIG5A_TITLE_NEW = "Mut - WT phase consistency"
FIG2D_POST_DASH = "4,2.5"         # dash pattern for post-stim PSD traces
FIG2D_POST_STROKES = ("rgb(140,192,221)", "rgb(232,140,209)")
S3_ROW_C_OLD, S3_ROW_C_NEW = "Basal", "Between-stimuli"


def _svg(tag: str) -> str:
    return f"{{{SVG_NS}}}{tag}"


def _find_group_suffix(root: ET.Element, suffix: str) -> Optional[ET.Element]:
    for g in root.iter(_svg("g")):
        if (g.get("id") or "").endswith(suffix):
            return g
    return None


def _translate_xy(g: ET.Element) -> Optional[Tuple[float, float]]:
    m = re.match(r"\s*translate\(\s*(-?[\d.]+)[ ,]+(-?[\d.]+)\s*\)\s*$", g.get("transform") or "")
    return (float(m.group(1)), float(m.group(2))) if m else None


def _find_translated(parent: ET.Element, x: float, y: float, tol: float = 0.05):
    for g in parent.iter(_svg("g")):
        t = _translate_xy(g)
        if t and abs(t[0] - x) < tol and abs(t[1] - y) < tol:
            return g
    return None


def postfix_fig4a(root: ET.Element) -> List[str]:
    """Fig 4a left: move 'p = 0.050' off the 100 Hz border; dash the trend contours."""
    done: List[str] = []
    a1 = _find_group_suffix(root, "Fig4_A_Fig4a1_sub_Fig4a1")
    if a1 is None:
        return done
    txt = _find_translated(a1, 175.2243, 34.949)
    if txt is not None:
        txt.set("transform", f"translate({FIG4A_P050_TRANSLATE[0]:.4f},{FIG4A_P050_TRANSLATE[1]:.4f})")
        txt.set("id", "fig4a_p050_label")
        done.append("p=0.050 moved")
    # contour group = direct <g> with stroke-width 0.8 holding fill:none paths (both are trend clusters)
    for g in a1.iter(_svg("g")):
        if "stroke-width:0.8;" in (g.get("style") or "").replace(" ", "") or "stroke-width: 0.8;" in (g.get("style") or ""):
            paths = [c for c in g if c.tag == _svg("path") and "fill:none" in (c.get("style") or "").replace(" ", "")]
            for p in paths:
                p.set("stroke-dasharray", FIG4A_TREND_DASH)
            if paths:
                done.append(f"{len(paths)} trend contours dashed")
    return done


def postfix_fig5a(root: ET.Element) -> List[str]:
    """Fig 5a: add bold column headers (as in Fig 4a) and rename 'phase locking' -> 'phase consistency'."""
    done: List[str] = []
    for suffix, header, tag in (("Fig5_A_Fig5a1_sub_Fig5a1", FIG5A_HEADERS[0], "L"),
                                ("Fig5_A_Fig5a2_sub_Fig5a2", FIG5A_HEADERS[1], "R")):
        g = _find_group_suffix(root, suffix)
        if g is None or any(e.get("id") == f"fig5a_header_{tag}" for e in g.iter(_svg("text"))):
            continue
        old = _find_translated(g, 119.25, 21.051, tol=0.02)
        if old is None:
            continue
        cx, cy = _translate_xy(old)
        parent = next(p for p in g.iter() if old in list(p))
        idx = list(parent).index(old)
        parent.remove(old)
        common = {"font-family": "Arial, Helvetica, sans-serif", "font-size": "7.7", "fill": "#000000",
                  "text-anchor": "middle", "style": "stroke:none;"}
        t_new = ET.Element(_svg("text"), {"id": f"fig5a_title_{tag}", "x": f"{cx - 0.45:.3f}", "y": f"{cy:.3f}", **common})
        t_new.text = FIG5A_TITLE_NEW
        t_hdr = ET.Element(_svg("text"), {"id": f"fig5a_header_{tag}", "x": f"{cx - 0.45:.3f}", "y": f"{cy - 9.0:.3f}",
                                          **{**common, "font-weight": "bold"}})
        t_hdr.text = header
        parent.insert(idx, t_new)
        parent.insert(idx, t_hdr)
        done.append(f"{tag}: header + title")
    return done


def postfix_figS3(root: ET.Element) -> List[str]:
    done: List[str] = []
    for t in root.iter(_svg("text")):
        if t.text and t.text.strip().endswith(S3_ROW_C_OLD) and t.text.strip().upper().startswith("C"):
            t.text = t.text.replace(S3_ROW_C_OLD, S3_ROW_C_NEW)
            done.append("row C title renamed")
    return done


def postfix_fig2d(root: ET.Element) -> List[str]:
    """Fig 2d: make post-stim traces (and legend swatches) unmistakably dashed."""
    done: List[str] = []
    pd = next((g for g in root.iter(_svg("g")) if g.get("id") == "panel_D"), None)
    if pd is None:
        return done
    n = 0
    for g in pd.iter(_svg("g")):
        st = (g.get("style") or "").replace(" ", "")
        if any(f"stroke:{c}".replace(" ", "") in st for c in FIG2D_POST_STROKES):
            g.set("style", re.sub(r"stroke-dasharray:[^;]+;", f"stroke-dasharray:{FIG2D_POST_DASH};", g.get("style")))
            n += 1
    if n:
        done.append(f"{n} post-stim groups dashed ({FIG2D_POST_DASH})")
    return done


POSTFIXES = {"Fig2": postfix_fig2d, "Fig4": postfix_fig4a, "Fig5": postfix_fig5a, "FigS3": postfix_figS3}


def apply_postfixes(name: str, root: ET.Element) -> None:
    fn = POSTFIXES.get(name)
    if fn:
        res = fn(root)
        print(f"[NBD] post-fix {name}: {', '.join(res) if res else 'nothing matched'}")


# =============================================================================
# 6. EXPORT & CLI ENTRYPOINT
# =============================================================================
def export_figure(name: str, svg_root: ET.Element, render: bool = True) -> Tuple[Path, Optional[Path], Optional[Path]]:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    if SYNC_DIR is not None:
        SYNC_DIR.mkdir(parents=True, exist_ok=True)

    # NBD logical naming in Output/ + Composed_Figures_NBD/
    out_svg = OUTPUT_DIR / f"{name}_combined.svg"
    ET.ElementTree(svg_root).write(out_svg, encoding="utf-8", xml_declaration=True)

    png_p, pdf_p = None, None
    if render:
        png_p = out_svg.with_name(f"{name}_combined_preview.png")
        pdf_p = out_svg.with_suffix(".pdf")
        subprocess.run(
            [INKSCAPE_BIN, str(out_svg), "--export-type=png", f"--export-dpi={EXPORT_DPI}", "-o", str(png_p)],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        subprocess.run(
            [INKSCAPE_BIN, str(out_svg), "--export-type=pdf", "-o", str(pdf_p)],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )

    if SYNC_DIR is not None:
        shutil.copy2(out_svg, SYNC_DIR / out_svg.name)
        if png_p and png_p.exists():
            shutil.copy2(png_p, SYNC_DIR / png_p.name)
        if pdf_p and pdf_p.exists():
            shutil.copy2(pdf_p, SYNC_DIR / pdf_p.name)
    return out_svg, png_p, pdf_p


def _build_from_panel_module(name: str) -> Tuple[ET.Element, dict]:
    import importlib
    scripts_dir = str(Path(__file__).resolve().parent)
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    mod = importlib.import_module(f"nbd_panels.{name.lower()}")
    svg_root, meta = mod.build()
    meta["figure"] = name
    meta.setdefault("within_240mm", meta["height_mm"] <= MAX_HEIGHT_MM)
    return svg_root, meta


def main() -> int:
    all_names = ["Fig1", "Fig2", "Fig3", "Fig4", "Fig5", "FigS1", "FigS2", "FigS3"]
    panel_modules = {"Fig2", "Fig3", "Fig4", "Fig5", "FigS1", "FigS2", "FigS3"}
    parser = argparse.ArgumentParser(description="Compose Neurobiology of Disease 190 mm figures.")
    parser.add_argument("--only", nargs="+", choices=all_names)
    parser.add_argument("--no-render", action="store_true")
    parser.add_argument("--patch-existing", action="store_true",
                        help="Apply post-fixes to the existing Output/<name>_combined.svg instead of recomposing "
                             "(use when Claude/Figures sources are unavailable; fixes are re-runnable).")
    args = parser.parse_args()

    targets = args.only if args.only else all_names
    manifest_path = OUTPUT_DIR / "layout_manifest.json"
    existing_by_fig: Dict[str, dict] = {}
    if args.only and manifest_path.exists():
        try:
            for item in json.loads(manifest_path.read_text(encoding="utf-8")):
                if isinstance(item, dict) and "figure" in item:
                    existing_by_fig[item["figure"]] = item
        except Exception:
            pass

    new_by_fig: Dict[str, dict] = {}

    for name in targets:
        if args.patch_existing:
            root = ET.parse(OUTPUT_DIR / f"{name}_combined.svg").getroot()
            vb = [float(v) for v in root.get("viewBox").split()]
            meta = {"figure": name, "width_mm": round(CANVAS_WIDTH_MM, 2), "height_mm": round(vb[3] / PT_PER_MM, 2),
                    "within_240mm": vb[3] / PT_PER_MM <= MAX_HEIGHT_MM, "patched_existing": True}
            apply_postfixes(name, root)
        elif name == "Fig1":
            root, meta = compose_fig1()
            apply_postfixes(name, root)
        elif name in panel_modules:
            root, meta = _build_from_panel_module(name)
        elif name == "FigS3":
            root, meta = compose_figS3_inlaid()
            apply_postfixes(name, root)
        else:
            root, meta = compose_standard_figure(STANDARD_SPECS[name])
            apply_postfixes(name, root)

        status = "OK" if meta["within_240mm"] else "EXCEEDS 240mm"
        print(f"[NBD] {name:6s} -> {meta['width_mm']:6.2f} x {meta['height_mm']:6.2f} mm [{status}]")
        out_svg, png_p, pdf_p = export_figure(name, root, render=not args.no_render)
        meta["svg_path"] = str(out_svg)
        if png_p:
            meta["png_path"] = str(png_p)
        if pdf_p:
            meta["pdf_path"] = str(pdf_p)
        new_by_fig[name] = meta

    merged = {**existing_by_fig, **new_by_fig}
    summary = [merged[n] for n in all_names if n in merged]

    for d in [d for d in (OUTPUT_DIR, SYNC_DIR) if d is not None]:
        (d / "layout_manifest.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved layout manifest to {OUTPUT_DIR}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
