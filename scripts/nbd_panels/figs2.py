#!/usr/bin/env python3
"""
compose_figs2_draft.py
======================
Draft composer for FigS2 (GluA1A636T_EEG, NBD 190.00 mm width).
Does NOT modify scripts/compose_figure_NBD.py, Figures/FigS2/*.svg,
or Figures_NBD/FigS2_combined.*.

Key revisions (Round 1 + Round 2):
1. Equal-height middle row (Panels C & D):
   Pure-vector piecewise Y-rescaling of FigS2c1.svg (AEP peak latency forest plot)
   from height=198 pt (plot frame y=[11.0, 179.5], h=168.5) to height=255 pt
   (plot frame y=[11.0, 236.5], h=225.5) matching FigS2c2.svg EXACTLY (0.00 pt).
2. Universal Column Grid-Lock (0.00 pt exact left Y-axis & right plot-frame):
   - Left column (A, C, E):  plot frame x = [ 46.00, 242.00] pt (W = 196.00 pt)
   - Right column (B, D, F): plot frame x = [316.00, 512.00] pt (W = 196.00 pt)
3. Panel letters B, D, F moved rightward closer to right-column plots (x=282.0 pt,
   and E/F share the exact same Y baseline).
4. Panel F (censoring bar plot):
   - Y-axis range rescaled accurately from 0-70 to 0-60 in pure vector SVG
     (ticks 0, 10, 20, 30, 40, 50, 60; exact bar heights from fractions
     1/39, 4/39, 20/37, 19/37, 3/39; zero text/bar distortion; WT/Het legend
     cleanly in top-left empty space clear of 20/37).
   - Plot frame top edge matches Panel E's top sub-row (PFC/SSC) top border
     AND bottom X-axis baseline matches Panel E's bottom sub-row (AC/VC) baseline
     (0.00 pt exact!).
5. Outputs:
   - Figures_NBD/drafts/subpanels/FigS2/FigS2c1.svg
   - Figures_NBD/drafts/subpanels/FigS2/FigS2c2.svg
   - Figures_NBD/drafts/subpanels/FigS2/FigS2e.svg
   - Figures_NBD/drafts/FigS2_draft.svg
   - Figures_NBD/drafts/FigS2_draft_preview.png (300 DPI via Inkscape)
"""

from __future__ import annotations

import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Callable, Optional, Tuple

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import compose_figure_NBD as cfn  # noqa: E402

DRAFT_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
DRAFT_SUBPANELS_DIR = DRAFT_DIR / "subpanels" / "FigS2"
SRC_FIG_DIR = PROJECT_ROOT / "Figures" / "FigS2"

OUT_SVG = DRAFT_DIR / "FigS2_draft.svg"
OUT_PNG = DRAFT_DIR / "FigS2_draft_preview.png"

SVG_NS = cfn.SVG_NS
INKSCAPE_BIN = cfn.INKSCAPE_BIN
EXPORT_DPI = cfn.EXPORT_DPI

# Universal column grid-lock coordinates (pt)
LEFT_COL_X0 = 46.00
LEFT_COL_X1 = 242.00
RIGHT_COL_X0 = 316.00
RIGHT_COL_X1 = 512.00
COL_PLOT_W = LEFT_COL_X1 - LEFT_COL_X0  # 196.00 pt

# Panel label X positions (snug against each column)
LEFT_LABEL_X = 8.0
RIGHT_LABEL_X = 282.0  # shifted closer to right-column plots (from 272.0)

# Uniform scales
WAVE_SCALE = 0.77
FOREST_SCALE = 0.85
P2_SCALE = 0.84
BAR_SCALE = COL_PLOT_W / 203.5  # 0.963145 -> exact 196.00 pt plot frame width

# Forest plot geometry (native MATLAB Batik SVGs)
FOREST_OLD_W = 227.0
FOREST_PLOT_X0 = 16.0
FOREST_PLOT_X1_OLD = 223.0
FOREST_PLOT_W_NEW = COL_PLOT_W / FOREST_SCALE  # 230.5882 pt
FOREST_PLOT_X1_NEW = FOREST_PLOT_X0 + FOREST_PLOT_W_NEW  # 246.5882 pt
FOREST_NEW_W = FOREST_OLD_W + (FOREST_PLOT_X1_NEW - FOREST_PLOT_X1_OLD)

PLOT_Y_TOP = 11.0
FOREST_Y_BOT_TARGET = 236.5
FOREST_H_TARGET = 255.0

# Panel E vertical plot-block height (relative to Row 3 top, with top_pad=8, sub_vgap=4)
E_TOP_REL = 8.0 + 11.0 * P2_SCALE
E_BOT_REL = 8.0 + (128.0 * P2_SCALE + 4.0) + 118.5 * P2_SCALE
E_BLOCK_H = E_BOT_REL - E_TOP_REL  # 201.82 pt

# Panel F (FigS2e.svg) target vertical plot-frame geometry (matches Panel E exactly!)
F_PLOT_H_NEW = E_BLOCK_H / BAR_SCALE  # 209.5427 pt
F_Y_TOP = 11.0
F_Y_BOT_NEW = F_Y_TOP + F_PLOT_H_NEW  # 220.5427 pt
F_NEW_H = F_Y_BOT_NEW + (204.0 - 194.5)  # 230.0427 pt

TRANSLATE_RE = re.compile(r"translate\(\s*(-?\d+(?:\.\d+)?)\s*[, ]\s*(-?\d+(?:\.\d+)?)\s*\)")


def make_piecewise_map(lo: float, hi_old: float, hi_new: float) -> Callable[[float], float]:
    """Piecewise linear map: fixed below lo, stretched in [lo, hi_old], shifted above hi_old."""
    s = (hi_new - lo) / (hi_old - lo)
    shift = hi_new - hi_old

    def _m(v: float) -> float:
        if v < lo:
            return v
        if v <= hi_old + 0.01:
            return lo + (v - lo) * s
        return v + shift

    return _m


def rescale_forest_svg_preserve_glyphs(
    src_svg: Path,
    dst_svg: Path,
    old_h: float,
    new_h: float,
    y_bot_old: float,
    y_bot_new: float,
) -> Tuple[float, float]:
    """
    Pure-vector X/Y piecewise rescaling of a MATLAB Batik forest-plot SVG.
    Tracks cumulative parent translate(tx, ty) transforms so every circle marker,
    errorbar cap, stroke width, and text glyph remains at strict 1:1 aspect ratio.
    """
    dst_svg.parent.mkdir(parents=True, exist_ok=True)
    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")

    map_x = make_piecewise_map(FOREST_PLOT_X0, FOREST_PLOT_X1_OLD, FOREST_PLOT_X1_NEW)
    map_y = make_piecewise_map(PLOT_Y_TOP, y_bot_old, y_bot_new)

    tree = ET.parse(src_svg)
    root = tree.getroot()
    root.attrib["width"] = f"{FOREST_NEW_W:.4f}"
    root.attrib["height"] = f"{new_h:.4f}"

    def walk(el: ET.Element, old_px: float, old_py: float, new_px: float, new_py: float) -> None:
        tag = el.tag.split("}")[-1]
        if tag in ("font", "glyph", "missing-glyph", "font-face"):
            return

        cur_old_px, cur_old_py = old_px, old_py
        cur_new_px, cur_new_py = new_px, new_py

        tr = el.attrib.get("transform")
        if tr:
            m = TRANSLATE_RE.search(tr)
            if m:
                tx, ty = float(m.group(1)), float(m.group(2))
                cur_old_px = old_px + tx
                cur_old_py = old_py + ty
                is_axis_center = (
                    abs(cur_old_px - 119.5001) < 0.05
                    and (cur_old_py < PLOT_Y_TOP or cur_old_py > y_bot_old)
                )
                cur_new_px = (FOREST_PLOT_X0 + FOREST_PLOT_X1_NEW) / 2.0 if is_axis_center else map_x(cur_old_px)
                cur_new_py = map_y(cur_old_py)
                el.attrib["transform"] = TRANSLATE_RE.sub(
                    f"translate({cur_new_px - new_px:.4f},{cur_new_py - new_py:.4f})", tr, count=1
                )

        if tag == "rect":
            try:
                rw = float(el.attrib.get("width", "0"))
                rh = float(el.attrib.get("height", "0"))
                if abs(rw - FOREST_OLD_W) < 0.5:
                    el.attrib["width"] = f"{FOREST_NEW_W:.4f}"
                if abs(rh - old_h) < 0.5:
                    el.attrib["height"] = f"{new_h:.4f}"
            except ValueError:
                pass
        elif tag == "path":
            d = el.attrib.get("d", "").strip()
            if d == f"M0 0 L{int(FOREST_OLD_W)} 0 L{int(FOREST_OLD_W)} {int(old_h)} L0 {int(old_h)} L0 0 Z":
                el.attrib["d"] = (
                    f"M0 0 L{FOREST_NEW_W:.4f} 0 L{FOREST_NEW_W:.4f} {new_h:.4f} "
                    f"L0 {new_h:.4f} L0 0 Z"
                )
            elif d == f"M16 {y_bot_old:g} L223 {y_bot_old:g} L223 11 L16 11 Z":
                el.attrib["d"] = (
                    f"M{FOREST_PLOT_X0:.4f} {y_bot_new:.4f} "
                    f"L{FOREST_PLOT_X1_NEW:.4f} {y_bot_new:.4f} "
                    f"L{FOREST_PLOT_X1_NEW:.4f} {PLOT_Y_TOP:.4f} "
                    f"L{FOREST_PLOT_X0:.4f} {PLOT_Y_TOP:.4f} Z"
                )
        elif tag == "line":
            x1_old = cur_old_px + float(el.attrib["x1"])
            x2_old = cur_old_px + float(el.attrib["x2"])
            y1_old = cur_old_py + float(el.attrib["y1"])
            y2_old = cur_old_py + float(el.attrib["y2"])
            el.attrib["x1"] = f"{map_x(x1_old) - cur_new_px:.4f}"
            el.attrib["x2"] = f"{map_x(x2_old) - cur_new_px:.4f}"
            el.attrib["y1"] = f"{map_y(y1_old) - cur_new_py:.4f}"
            el.attrib["y2"] = f"{map_y(y2_old) - cur_new_py:.4f}"

        for ch in el:
            walk(ch, cur_old_px, cur_old_py, cur_new_px, cur_new_py)

    walk(root, 0.0, 0.0, 0.0, 0.0)
    tree.write(dst_svg, encoding="utf-8", xml_declaration=True)
    return FOREST_NEW_W, new_h


def y_pct_to_svg(pct: float) -> float:
    """Map percentage value in [0, 60] to exact SVG Y coordinate inside FigS2e.svg."""
    return F_Y_BOT_NEW - (pct / 60.0) * F_PLOT_H_NEW


def rescale_bar_svg_0_to_60(src_svg: Path, dst_svg: Path) -> Tuple[float, float]:
    """
    Pure-vector rewrite of FigS2e.svg:
      - Canvas height extended so plot frame matches Panel E's exact top & bottom
        borders at BAR_SCALE (0.00 pt error).
      - Y-axis changed from 0-70 to 0-60 (ticks 0, 10, 20, 30, 40, 50, 60).
      - Bars recomputed accurately from exact fractions:
          WT:  1/39, 4/39, 1/39, 3/39
          Het: 1/37, 20/37, 19/37, 19/37
      - Value labels positioned cleanly above each bar top (zero distortion).
      - WT/Het legend kept cleanly in upper-left empty space (no overlap with 20/37).
    """
    dst_svg.parent.mkdir(parents=True, exist_ok=True)
    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")

    tree = ET.parse(src_svg)
    root = tree.getroot()
    root.attrib["height"] = f"{F_NEW_H:.4f}"

    wt_fracs = [1 / 39, 4 / 39, 1 / 39, 3 / 39]
    het_fracs = [1 / 37, 20 / 37, 19 / 37, 19 / 37]
    wt_xs = [(40.2122, 51.9245), (91.4532, 103.1655), (142.6942, 154.4065), (193.9352, 205.6475)]
    het_xs = [(54.8525, 66.5648), (106.0935, 117.8057), (157.3345, 169.0468), (208.5755, 220.2878)]

    def build_bars_d(fracs, xpairs) -> str:
        parts = []
        for f, (x0, x1) in zip(fracs, xpairs):
            yt = y_pct_to_svg(f * 100.0)
            parts.append(f"M{x0:.4f} {F_Y_BOT_NEW:.4f} L{x0:.4f} {yt:.4f} L{x1:.4f} {yt:.4f} L{x1:.4f} {F_Y_BOT_NEW:.4f} Z")
        return " ".join(parts)

    # Map original bar-value label text + approximate X center -> exact fraction
    bar_label_pct = {
        (45.96, "1/39"): 100 * 1 / 39,
        (60.82, "1/37"): 100 * 1 / 37,
        (97.20, "4/39"): 100 * 4 / 39,
        (112.06, "20/37"): 100 * 20 / 37,
        (148.44, "1/39"): 100 * 1 / 39,
        (163.30, "19/37"): 100 * 19 / 37,
        (199.68, "3/39"): 100 * 3 / 39,
        (214.54, "19/37"): 100 * 19 / 37,
    }

    old_ytick_vals = {
        194.5: 0,
        168.2857: 10,
        142.0714: 20,
        115.8571: 30,
        89.6429: 40,
        63.4286: 50,
        37.2143: 60,
        11.0: 70,
    }

    def match_ytick(yval: float):
        for oy, val in old_ytick_vals.items():
            if abs(yval - oy) < 0.05:
                return val
        return None

    def shift_y_bot(yval: float) -> float:
        return yval + (F_Y_BOT_NEW - 194.5)

    for parent in list(root.iter()):
        for ch in list(parent):
            tag = ch.tag.split("}")[-1]
            if tag == "rect":
                try:
                    rh = float(ch.attrib.get("height", "0"))
                    if abs(rh - 204.0) < 0.5:
                        ch.attrib["height"] = f"{F_NEW_H:.4f}"
                except ValueError:
                    pass
            elif tag == "path":
                d = ch.attrib.get("d", "").strip()
                if d == "M0 0 L232 0 L232 204 L0 204 L0 0 Z":
                    ch.attrib["d"] = f"M0 0 L232 0 L232 {F_NEW_H:.4f} L0 {F_NEW_H:.4f} L0 0 Z"
                elif d == "M28.5 194.5 L232 194.5 L232 11 L28.5 11 Z":
                    ch.attrib["d"] = f"M28.5 {F_Y_BOT_NEW:.4f} L232 {F_Y_BOT_NEW:.4f} L232 {F_Y_TOP:.4f} L28.5 {F_Y_TOP:.4f} Z"
                elif d.startswith("M51.9245 194.5"):
                    # WT bars
                    ch.attrib["d"] = build_bars_d(wt_fracs, wt_xs)
                elif d.startswith("M66.5648 194.5"):
                    # Het bars
                    ch.attrib["d"] = build_bars_d(het_fracs, het_xs)
            elif tag == "line":
                x1, x2 = float(ch.attrib["x1"]), float(ch.attrib["x2"])
                y1, y2 = float(ch.attrib["y1"]), float(ch.attrib["y2"])
                # Left Y-axis spine
                if abs(x1 - 28.5) < 0.05 and abs(x2 - 28.5) < 0.05 and abs(y1 - 194.5) < 0.05 and abs(y2 - 11.0) < 0.05:
                    ch.attrib["y1"] = f"{F_Y_BOT_NEW:.4f}"
                    ch.attrib["y2"] = f"{F_Y_TOP:.4f}"
                # Y-axis tick marks
                elif abs(x1 - 28.5) < 0.05 and abs(x2 - 30.535) < 0.05 and abs(y1 - y2) < 0.05:
                    tv = match_ytick(y1)
                    if tv == 70:
                        parent.remove(ch)
                    elif tv is not None:
                        ny = y_pct_to_svg(tv)
                        ch.attrib["y1"] = f"{ny:.4f}"
                        ch.attrib["y2"] = f"{ny:.4f}"
                # Bottom X-axis spine
                elif abs(y1 - 194.5) < 0.05 and abs(y2 - 194.5) < 0.05 and abs(x2 - x1) > 100:
                    ny = F_Y_BOT_NEW
                    ch.attrib["y1"] = f"{ny:.4f}"
                    ch.attrib["y2"] = f"{ny:.4f}"
                # X-axis tick marks
                elif abs(y1 - 194.5) < 0.05 and abs(y2 - 192.465) < 0.05:
                    ch.attrib["y1"] = f"{F_Y_BOT_NEW:.4f}"
                    ch.attrib["y2"] = f"{F_Y_BOT_NEW - 2.035:.4f}"
            elif tag == "g" and "transform" in ch.attrib:
                tr = ch.attrib["transform"]
                m = TRANSLATE_RE.search(tr)
                if not m:
                    continue
                tx, ty = float(m.group(1)), float(m.group(2))
                txt_el = ch.find(f"{{{SVG_NS}}}text")
                txt = txt_el.text.strip() if (txt_el is not None and txt_el.text) else ""

                # Y-axis tick labels (x=27.1)
                if abs(tx - 27.1) < 0.05 and txt in ("0", "10", "20", "30", "40", "50", "60", "70"):
                    if txt == "70":
                        parent.remove(ch)
                    else:
                        ny = y_pct_to_svg(float(txt))
                        ch.attrib["transform"] = f"translate({tx:.4f},{ny:.4f})"
                # X-axis category labels (PFC, SSC, AC, VC)
                elif abs(ty - 195.9) < 0.05:
                    ch.attrib["transform"] = f"translate({tx:.4f},{shift_y_bot(ty):.4f})"
                # Rotated Y-axis label (center vertically on new plot frame)
                elif abs(tx - 18.1) < 0.05 and "rotate(-90)" in tr:
                    cy = (F_Y_TOP + F_Y_BOT_NEW) / 2.0
                    ch.attrib["transform"] = f"translate({tx:.4f},{cy:.4f}) rotate(-90)"
                # Bar value labels
                else:
                    matched = False
                    for (lx, ltxt), pct in bar_label_pct.items():
                        if txt == ltxt and abs(tx - lx) < 0.2:
                            ny = y_pct_to_svg(pct) - 6.5
                            ch.attrib["transform"] = f"translate({tx:.4f},{ny:.4f})"
                            matched = True
                            break
                    if not matched:
                        pass

    tree.write(dst_svg, encoding="utf-8", xml_declaration=True)
    return 232.0, F_NEW_H


def rescale_wave_path_y(d: str, map_y: Callable[[float], float]) -> str:
    """Remap all Y coordinates in a MATLAB M/L polyline waveform path."""
    tokens = re.findall(r"[MLZ]|-?\d+(?:\.\d+)?", d)
    out = []
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        if tok in ("M", "L"):
            x = float(tokens[i + 1])
            y = float(tokens[i + 2])
            out.append(f"{tok}{x:.4f} {map_y(y):.4f}")
            i += 3
        elif tok == "Z":
            out.append("Z")
            i += 1
        else:
            i += 1
    return " ".join(out)


def add_trace_legend_ne(root: ET.Element, x_line0: float, x_line1: float, y_wt: float, y_het: float) -> None:
    """Add a crisp pure-vector WT/Mut trace legend inside the northeast corner."""
    # Find the main drawing <g> (last child of root)
    main_g = list(root)[-1]
    x_txt = x_line1 + 2.5
    for label, col, y in (("WT", "rgb(0,115,179)", y_wt), ("Mut", "rgb(204,0,153)", y_het)):
        ET.SubElement(
            main_g,
            f"{{{SVG_NS}}}line",
            {
                "x1": f"{x_line0:.2f}",
                "x2": f"{x_line1:.2f}",
                "y1": f"{y:.2f}",
                "y2": f"{y:.2f}",
                "fill": "none",
                "stroke": col,
                "stroke-width": "1.1",
                "stroke-linecap": "butt",
            },
        )
        t = ET.SubElement(
            main_g,
            f"{{{SVG_NS}}}text",
            {
                "x": f"{x_txt:.2f}",
                "y": f"{y + 2.0:.2f}",
                "font-family": "Arial, Helvetica, sans-serif",
                "font-size": "6",
                "fill": "rgb(38,38,38)",
                "stroke": "none",
            },
        )
        t.text = label


def rescale_wave_svg_ylim(
    src_svg: Path,
    dst_svg: Path,
    old_lo: float,
    old_hi: float,
    new_lo: float,
    new_hi: float,
    new_ticks: Tuple[int, ...],
    strip_legend: bool = False,
    add_legend: bool = False,
    legend_x: Tuple[float, float] = (86.0, 106.0),
    legend_y: Tuple[float, float] = (18.5, 26.0),
) -> None:
    """
    Pure-vector Y-axis limit rescaling for FigS2 AEP/VEP grand-average traces.
    Mathematically remaps every waveform vertex, component label position, and
    Y-tick mark/label while keeping all text glyphs at strict 1:1 aspect ratio.
    """
    dst_svg.parent.mkdir(parents=True, exist_ok=True)
    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", "http://www.w3.org/1999/xlink")

    y_top, y_bot = 11.0, 94.5
    h_plot = y_bot - y_top  # 83.5

    def map_y(y: float) -> float:
        val = old_hi - (y - y_top) / h_plot * (old_hi - old_lo)
        return y_top + (new_hi - val) / (new_hi - new_lo) * h_plot

    def val_to_y(val: float) -> float:
        return y_top + (new_hi - val) / (new_hi - new_lo) * h_plot

    tree = ET.parse(src_svg)
    root = tree.getroot()
    tick_x_right = None
    tick_group = None
    label_parent = None
    label_insert_idx = 0

    for parent in list(root.iter()):
        children = list(parent)
        to_remove = []
        for idx, ch in enumerate(children):
            tag = ch.tag.split("}")[-1]
            st = ch.attrib.get("style", "")
            # Strip original legend in VEP VC (FigS2b4)
            if strip_legend:
                if tag == "g" and "transform" in ch.attrib:
                    tr = ch.attrib["transform"]
                    if any(t in tr for t in ("translate(109.5,77.5)", "translate(109.5,85)", "translate(110.5,77.5)", "translate(110.5,85)")):
                        to_remove.append(ch)
                        continue
                if tag == "line":
                    x1, x2 = ch.attrib.get("x1", ""), ch.attrib.get("x2", "")
                    y1, y2 = ch.attrib.get("y1", ""), ch.attrib.get("y2", "")
                    if x1 in ("76.5", "77.5") and x2 in ("106.5", "107.5") and y1 == y2 and y1 in ("77.5", "85"):
                        to_remove.append(ch)
                        continue

            # Waveform polyline paths (blue WT & magenta Het)
            if tag == "path" and ("rgb(0,115,179)" in parent.attrib.get("style", "") or "rgb(204,0,153)" in parent.attrib.get("style", "")):
                d = ch.attrib.get("d", "")
                if d.startswith("M") and "L" in d:
                    ch.attrib["d"] = rescale_wave_path_y(d, map_y)

            # Old Y-axis tick marks (short horizontal ticks at x1=12)
            elif tag == "line":
                x1, x2 = float(ch.attrib.get("x1", "-1")), float(ch.attrib.get("x2", "-1"))
                y1, y2 = float(ch.attrib.get("y1", "-1")), float(ch.attrib.get("y2", "-1"))
                if abs(x1 - 12.0) < 0.05 and 12.5 < x2 < 14.0 and abs(y1 - y2) < 0.05:
                    tick_x_right = x2
                    tick_group = parent
                    to_remove.append(ch)

            # Old Y-axis tick labels (translate(10.6, ...)) & component labels (N0/P1/N1/P2/N2/OFF)
            elif tag == "g" and "transform" in ch.attrib:
                m = TRANSLATE_RE.search(ch.attrib["transform"])
                if not m:
                    continue
                tx, ty = float(m.group(1)), float(m.group(2))
                txt_el = ch.find(f"{{{SVG_NS}}}text")
                txt = txt_el.text.strip() if (txt_el is not None and txt_el.text) else ""
                if abs(tx - 10.6) < 0.05 and re.match(r"^-?\d+$", txt):
                    if label_parent is None:
                        label_parent = parent
                        label_insert_idx = idx
                    to_remove.append(ch)
                elif txt in ("N0", "P1", "N1", "P2", "N2", "OFF") and "font-size:6px" in st:
                    ch.attrib["transform"] = f"translate({tx:.4f},{map_y(ty):.4f})"

        for ch in to_remove:
            parent.remove(ch)

    # Insert new Y-tick marks
    if tick_group is not None and tick_x_right is not None:
        for tv in new_ticks:
            ny = val_to_y(tv)
            ET.SubElement(
                tick_group,
                f"{{{SVG_NS}}}line",
                {
                    "x1": "12",
                    "x2": f"{tick_x_right:.2f}",
                    "y1": f"{ny:.4f}",
                    "y2": f"{ny:.4f}",
                    "style": "fill:none;",
                },
            )

    # Insert new Y-tick labels (right-aligned cleanly to x=10.6)
    if label_parent is not None:
        for k, tv in enumerate(new_ticks):
            ny = val_to_y(tv)
            g = ET.Element(
                f"{{{SVG_NS}}}g",
                {
                    "transform": f"translate(10.6,{ny:.4f})",
                    "style": "font-size:7px; fill:rgb(38,38,38); text-rendering:geometricPrecision; image-rendering:optimizeQuality; color-rendering:optimizeQuality; font-family:'Arial'; stroke:rgb(38,38,38); color-interpolation:linearRGB;",
                },
            )
            t = ET.SubElement(
                g,
                f"{{{SVG_NS}}}text",
                {
                    "x": "0",
                    "y": "2.5",
                    "text-anchor": "end",
                    "style": "stroke:none;",
                },
            )
            t.text = str(tv)
            label_parent.insert(label_insert_idx + k, g)

    if add_legend:
        add_trace_legend_ne(root, legend_x[0], legend_x[1], legend_y[0], legend_y[1])

    tree.write(dst_svg, encoding="utf-8", xml_declaration=True)


def compose_figs2_draft(subpanels_dir: Optional[Path] = None) -> Tuple[ET.Element, dict]:
    """Compose FigS2 with 0.00 pt exact column, middle-row, and bottom-row alignment."""
    active_subpanels = subpanels_dir if subpanels_dir is not None else DRAFT_SUBPANELS_DIR
    # Panel A (AEP 2x2): native plot x=[12, 122] inside w=128, h=113
    a_sub1_x = LEFT_COL_X0 - 12.0 * WAVE_SCALE
    a_sub2_x = LEFT_COL_X1 - 122.0 * WAVE_SCALE

    # Panel B (VEP 2x2): native plot x=[12, 128] inside w=128, h=113
    b_sub1_x = RIGHT_COL_X0 - 12.0 * WAVE_SCALE
    b_sub2_x = RIGHT_COL_X1 - 128.0 * WAVE_SCALE

    # Panel C (AEP forest) & D (VEP forest): plot x=[16, 246.5882], scale=0.85
    c_x = LEFT_COL_X0 - FOREST_PLOT_X0 * FOREST_SCALE
    d_x = RIGHT_COL_X0 - FOREST_PLOT_X0 * FOREST_SCALE

    # Panel E (P2 2x2): native plot x=[23.5, 113] inside w=113, h=128
    e_sub1_x = LEFT_COL_X0 - 23.5 * P2_SCALE
    e_sub2_x = LEFT_COL_X1 - 113.0 * P2_SCALE

    # Panel F (bar plot): native plot x=[28.5, 232], y=[11.0, 220.5427]
    f_x = RIGHT_COL_X0 - 28.5 * BAR_SCALE
    f_y_offset = E_TOP_REL - (8.0 + F_Y_TOP * BAR_SCALE)  # exact top AND bottom match!

    spec = cfn.FigureSpec(
        name="FigS2",
        source_folder="FigS2",
        rows=[
            cfn.RowSpec(
                panels=[
                    cfn.GridPanelSpec(
                        label="A",
                        files=["FigS2a1.svg", "FigS2a2.svg", "FigS2a3.svg", "FigS2a4.svg"],
                        cols=2,
                        scale=WAVE_SCALE,
                        sub_x_offsets=[a_sub1_x, a_sub2_x],
                        sub_vgap=4.0,
                        top_pad=8.0,
                        x_override=0.0,
                        label_x=LEFT_LABEL_X,
                    ),
                    cfn.GridPanelSpec(
                        label="B",
                        files=["FigS2b1.svg", "FigS2b2.svg", "FigS2b3.svg", "FigS2b4.svg"],
                        cols=2,
                        scale=WAVE_SCALE,
                        sub_x_offsets=[b_sub1_x, b_sub2_x],
                        sub_vgap=4.0,
                        top_pad=8.0,
                        x_override=0.0,
                        label_x=RIGHT_LABEL_X,
                    ),
                ],
                hgap=0.0,
                vgap_after=4.0,
                align_x="left",
            ),
            cfn.RowSpec(
                panels=[
                    cfn.GridPanelSpec(
                        label="C",
                        files=["FigS2c1.svg"],
                        scale=FOREST_SCALE,
                        top_pad=8.0,
                        x_override=c_x,
                        label_x=LEFT_LABEL_X,
                    ),
                    cfn.GridPanelSpec(
                        label="D",
                        files=["FigS2c2.svg"],
                        scale=FOREST_SCALE,
                        top_pad=8.0,
                        x_override=d_x,
                        label_x=RIGHT_LABEL_X,
                    ),
                ],
                hgap=0.0,
                vgap_after=4.0,
                align_x="left",
            ),
            cfn.RowSpec(
                panels=[
                    cfn.GridPanelSpec(
                        label="E",
                        files=["FigS2d1.svg", "FigS2d2.svg", "FigS2d3.svg", "FigS2d4.svg"],
                        cols=2,
                        scale=P2_SCALE,
                        sub_x_offsets=[e_sub1_x, e_sub2_x],
                        sub_vgap=4.0,
                        top_pad=8.0,
                        x_override=0.0,
                        label_x=LEFT_LABEL_X,
                    ),
                    cfn.GridPanelSpec(
                        label="F",
                        files=["FigS2e.svg"],
                        scale=BAR_SCALE,
                        top_pad=8.0,
                        x_override=f_x,
                        y_offset=f_y_offset,
                        label_x=RIGHT_LABEL_X,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    )

    def resolve_path(fn: str) -> Path:
        if fn in (
            "FigS2a1.svg", "FigS2a2.svg", "FigS2a3.svg", "FigS2a4.svg",
            "FigS2b1.svg", "FigS2b2.svg", "FigS2b3.svg", "FigS2b4.svg",
            "FigS2c1.svg", "FigS2c2.svg", "FigS2e.svg",
        ):
            return active_subpanels / fn
        return SRC_FIG_DIR / fn

    measured = []
    cur_y = cfn.MARGIN_TOP
    for row in spec.rows:
        r_panels = []
        r_h = 0.0
        for p in row.panels:
            items = []
            for fn in p.files:
                fp = resolve_path(fn)
                w, h = cfn.get_svg_dimensions(fp)
                items.append((fp, w * p.scale, h * p.scale))

            cols = max(1, p.cols)
            n_rows = (len(items) + cols - 1) // cols
            col_w = [0.0] * cols
            row_h = [0.0] * n_rows
            for idx, (_, sw, sh) in enumerate(items):
                r, c = divmod(idx, cols)
                col_w[c] = max(col_w[c], sw)
                row_h[r] = max(row_h[r], sh)

            if p.sub_x_offsets is not None:
                pw = max(p.sub_x_offsets[i % cols] + items[i][1] for i in range(len(items)))
            else:
                pw = p.left_pad + sum(col_w) + p.sub_hgap * max(0, cols - 1)
            ph = p.top_pad + sum(row_h) + p.sub_vgap * max(0, n_rows - 1)
            r_panels.append((p, pw, ph, items))
            r_h = max(r_h, p.y_offset + ph)

        measured.append((row, r_panels, cur_y, r_h))
        cur_y += r_h + row.vgap_after

    total_h = cur_y + cfn.MARGIN_BOTTOM
    svg_root = cfn.create_canvas(total_h)
    labels_g = ET.Element(f"{{{SVG_NS}}}g", {"id": "panel_labels"})
    coords = []

    for row, r_panels, row_y, _ in measured:
        for panel, pw, ph, items in r_panels:
            px = panel.x_override if panel.x_override is not None else cfn.MARGIN_LEFT
            py = row_y + panel.y_offset
            pg = ET.SubElement(
                svg_root,
                f"{{{SVG_NS}}}g",
                {"id": f"panel_{panel.label}", "transform": f"translate({px:.3f}, {py:.3f})"},
            )

            cols = max(1, panel.cols)
            n_rows = (len(items) + cols - 1) // cols
            col_w = [0.0] * cols
            row_h = [0.0] * n_rows
            for idx, (_, sw, sh) in enumerate(items):
                r, c = divmod(idx, cols)
                col_w[c] = max(col_w[c], sw)
                row_h[r] = max(row_h[r], sh)

            if panel.sub_x_offsets is not None:
                col_x = list(panel.sub_x_offsets[:cols])
            else:
                col_x = [panel.left_pad]
                for c in range(1, cols):
                    col_x.append(col_x[-1] + col_w[c - 1] + panel.sub_hgap)
            sub_y = [panel.top_pad]
            for r in range(1, n_rows):
                sub_y.append(sub_y[-1] + row_h[r - 1] + panel.sub_vgap)

            for idx, (fp, _, _) in enumerate(items):
                r, c = divmod(idx, cols)
                dx, dy = col_x[c], sub_y[r]
                sub_g, _, _ = cfn.load_svg_as_group(
                    fp,
                    f"sub_{fp.stem}",
                    f"FigS2_{panel.label}_{fp.stem}",
                )
                if abs(panel.scale - 1.0) < 1e-6:
                    sub_g.attrib["transform"] = f"translate({dx:.3f}, {dy:.3f})"
                else:
                    sub_g.attrib["transform"] = f"translate({dx:.3f}, {dy:.3f}) scale({panel.scale:.5f})"
                pg.append(sub_g)

            if panel.show_label:
                lx = panel.label_x if panel.label_x is not None else px
                # Align E and F panel letters at the exact same row_y baseline!
                ly = row_y + cfn.PANEL_LABEL_DY
                cfn.add_label(labels_g, panel.label, lx, ly)

            coords.append({
                "label": panel.label,
                "x": round(px, 2),
                "y": round(py, 2),
                "w": round(pw, 2),
                "h": round(ph, 2),
                "scale": round(panel.scale, 5),
                "label_xy": [lx, round(ly, 2)],
                "plot_x": [LEFT_COL_X0, LEFT_COL_X1] if panel.label in ("A", "C", "E") else [RIGHT_COL_X0, RIGHT_COL_X1],
            })

    svg_root.append(labels_g)
    meta = {
        "figure": "FigS2_draft",
        "width_mm": round(cfn.CANVAS_WIDTH_MM, 2),
        "height_mm": round(total_h / cfn.PT_PER_MM, 2),
        "height_pt": round(total_h, 2),
        "within_240mm": (total_h / cfn.PT_PER_MM) <= cfn.MAX_HEIGHT_MM,
        "panels": coords,
    }
    return svg_root, meta


def _prepare_subpanels(subpanels_dir: Path) -> None:
    subpanels_dir.mkdir(parents=True, exist_ok=True)
    nw1, nh1 = rescale_forest_svg_preserve_glyphs(
        SRC_FIG_DIR / "FigS2c1.svg",
        subpanels_dir / "FigS2c1.svg",
        old_h=198.0,
        new_h=FOREST_H_TARGET,
        y_bot_old=179.5,
        y_bot_new=FOREST_Y_BOT_TARGET,
    )
    nw2, nh2 = rescale_forest_svg_preserve_glyphs(
        SRC_FIG_DIR / "FigS2c2.svg",
        subpanels_dir / "FigS2c2.svg",
        old_h=255.0,
        new_h=FOREST_H_TARGET,
        y_bot_old=236.5,
        y_bot_new=FOREST_Y_BOT_TARGET,
    )
    fw, fh = rescale_bar_svg_0_to_60(
        SRC_FIG_DIR / "FigS2e.svg",
        subpanels_dir / "FigS2e.svg",
    )
    for fn in ("FigS2a1.svg", "FigS2a2.svg", "FigS2a3.svg", "FigS2a4.svg"):
        rescale_wave_svg_ylim(
            SRC_FIG_DIR / fn,
            subpanels_dir / fn,
            old_lo=-20.0,
            old_hi=80.0,
            new_lo=-30.0,
            new_hi=80.0,
            new_ticks=(-20, 0, 20, 40, 60, 80),
            add_legend=(fn == "FigS2a2.svg"),
            legend_x=(89.0, 106.0),
            legend_y=(18.5, 26.0),
        )
    for fn in ("FigS2b1.svg", "FigS2b2.svg", "FigS2b3.svg", "FigS2b4.svg"):
        rescale_wave_svg_ylim(
            SRC_FIG_DIR / fn,
            subpanels_dir / fn,
            old_lo=-40.0,
            old_hi=40.0,
            new_lo=-50.0,
            new_hi=50.0,
            new_ticks=(-50, -25, 0, 25, 50),
            strip_legend=(fn == "FigS2b4.svg"),
            add_legend=(fn == "FigS2b2.svg"),
            legend_x=(95.0, 112.0),
            legend_y=(18.5, 26.0),
        )
    print("[FigS2] Rescaled AEP ([-30,80], legend in A2 SSC) & VEP ([-50,50], legend moved to B2 SSC)")
    print(f"[FigS2] FigS2c1: {nw1:.2f}x{nh1:.2f} | FigS2c2: {nw2:.2f}x{nh2:.2f} | FigS2e (0-60): {fw:.2f}x{fh:.2f}")


def build() -> Tuple[ET.Element, dict]:
    with tempfile.TemporaryDirectory(prefix="figs2_subpanels_") as tmp:
        subpanels_dir = Path(tmp)
        _prepare_subpanels(subpanels_dir)
        svg_root, meta = compose_figs2_draft(subpanels_dir=subpanels_dir)
    meta["figure"] = "FigS2"
    return svg_root, meta


def main() -> int:
    DRAFT_DIR.mkdir(parents=True, exist_ok=True)
    svg_root, meta = build()
    ET.ElementTree(svg_root).write(OUT_SVG, encoding="utf-8", xml_declaration=True)
    print(f"[FigS2 draft] Saved {OUT_SVG}: {meta['width_mm']:.2f} x {meta['height_mm']:.2f} mm (within 240mm: {meta['within_240mm']})")
    for p in meta["panels"]:
        print(
            f"  Panel {p['label']}: plot_x={p['plot_x']}, label_xy={p['label_xy']}, "
            f"y={p['y']:6.2f}, h={p['h']:6.2f}, scale={p['scale']}"
        )

    subprocess.run(
        [INKSCAPE_BIN, str(OUT_SVG), "--export-type=png", f"--export-dpi={EXPORT_DPI}", "-o", str(OUT_PNG)],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    print(f"[FigS2 draft] Rendered 300-DPI preview: {OUT_PNG}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
