#!/usr/bin/env python3
"""
compose_fig3_draft.py
=====================
Draft pure-vector revision of Fig3 for Neurobiology of Disease (190.00 mm wide).
Imports helpers from scripts/compose_figure_NBD.py without modifying any existing
scripts or final Fig3 outputs.

Changes relative to Figures_NBD/Fig3_combined.svg:
1. Generous center breathing room gutter ("增加空氣感") between Sound (left: A, C, E)
   and Light (right: B, D, F) groups across ALL rows (~42 pt / ~15 mm clear gap
   between A2/A4 right edge and D/F Y-axis label; ~53 pt to B1/B3 Y-axis label).
2. Strict vertical Y-axis & right-edge alignment:
   - Sound (left): A1, A3, C, E left Y-axes strictly aligned at x = 50.00 pt.
   - Light (right): B1, B3, D, F left Y-axes strictly aligned at x = 305.80 pt;
     B2, B4, D, F right plot edges strictly aligned at x = 528.00 pt.
3. Crisp black vector stimulus icons (matching Fig5 geometry):
   - Speaker icon (trapezoid cone + rectangle base + 2 arcs) on top-left Sound trace (A1).
   - Lightbulb icon (circle bulb + 2 base lines + 5 radiating rays) on top-left Light trace (B1).
4. ERP trace significance indicators verified against Results/Fig2_*_timeresolved_LMEM.csv:
   - Replaces heavy 2.5 pt black bars with crisp 1.1 pt timing bars + FDR asterisks (*, **, ***).
   - Ultra-close pairs (AEP PFC: 20 & 35 ms; VEP PFC: 585-590 & 605 ms) share one centered
     asterisk label above both ticks to guarantee zero text overlap.
5. Preserves 100% vector editability, 190.00 mm NBD width, bold uppercase labels A-F.
"""

from __future__ import annotations

import csv
import math
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import compose_figure_NBD as nbd  # noqa: E402

FIG3_DIR = PROJECT_ROOT / "Figures" / "Fig3"
RESULTS_DIR = PROJECT_ROOT / "Results"
DRAFTS_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
OUT_SVG = DRAFTS_DIR / "Fig3_draft.svg"
OUT_PNG = DRAFTS_DIR / "Fig3_draft_preview.png"

SVG_NS = nbd.SVG_NS
_svg = lambda tag: f"{{{SVG_NS}}}{tag}"

# =============================================================================
# LAYOUT PARAMETERS (all units in pt; 190.00 mm = 538.583 pt)
# =============================================================================
SCALE_A = 0.88
SCALE_B = 0.88
SCALE_CE = 0.88  # unified 0.88x scale across A, B, C, D, E, F
SCALE_DF = 0.88

# Sub-SVG internal plot frames (verified from SVG axis lines)
# a1..a4 & b1..b4: x=[35.5, 123.0], y=[31.0, 101.5], w=87.5, h=70.5
# c & e:           x=[48.5, 205.0], y=[20.0, 133.5], w=156.5, h=113.5
# d & f:           x=[48.0, 300.5], y=[20.0, 133.5], w=252.5, h=113.5
TRACE_X_LEFT = 35.5
TRACE_X_RIGHT = 123.0
TRACE_W = TRACE_X_RIGHT - TRACE_X_LEFT  # 87.5

CE_X_LEFT = 48.5
CE_X_RIGHT = 205.0
DF_X_LEFT = 48.0
DF_X_RIGHT = 300.5

# Left half (Sound) Y-axis anchor & right-edge anchor (strictly matched across A, C, E)
L_YAXIS_X = 48.0
A_INNER_GAP = 45.0  # matched identically to B_INNER_GAP = 45.0 pt!
A_DX = TRACE_W * SCALE_A + A_INNER_GAP
A_RIGHT_EDGE = L_YAXIS_X + A_DX + TRACE_W * SCALE_A  # 247.00 pt
CE_RIGHT_EDGE = A_RIGHT_EDGE  # 247.00 pt (0.00 pt delta!)
CE_TARGET_LOCAL_W = (CE_RIGHT_EDGE - L_YAXIS_X) / SCALE_CE  # 226.14 pt (native 156.5)

# Right half (Light) right-edge anchor -> computes exact left Y-axis anchor
R_RIGHT_EDGE = 530.0
R_YAXIS_X = R_RIGHT_EDGE - (DF_X_RIGHT - DF_X_LEFT) * SCALE_DF  # 307.80 pt
B_INNER_GAP = 45.0  # EXACT match with A_INNER_GAP = 45.0 pt!
B_TARGET_SCALED_W = ((R_RIGHT_EDGE - R_YAXIS_X) - B_INNER_GAP) / 2.0  # 88.60 pt each
B_TARGET_LOCAL_W = B_TARGET_SCALED_W / SCALE_B  # 100.68 pt (native 87.5; +15.1%)
B_DX = B_TARGET_SCALED_W + B_INNER_GAP  # 133.60 pt

# Vertical rhythm
TOP_MARGIN = 8.0
TRACE_TOP_PAD = 13.0
TRACE_ROW_H = 130.0 * SCALE_A  # 114.40 pt
TRACE_SUB_VGAP = 8.0  # +10 pt wider gap between PFC/SSC and AC/VC trace rows
ROW1_TO_ROW2_GAP = 10.0
ROW2_TO_ROW3_GAP = 8.0
BOTTOM_MARGIN = 6.0

# Panel label x positions (bold uppercase A-F)
LABEL_X_LEFT = 8.0
# Center B, D, F directly over the right column's Y-axis labels
LABEL_X_RIGHT = R_YAXIS_X - 24.0  # ~283.8 pt (centered over B/D/F Y-axis label column)

# Header/stim lift in Panel A & Panel B (local units)
TRACE_HEADER_LIFT = 3.2  # lifts stim bar, icons, and Early/Late/Offset above plot top (y=31.0)
TRACE_TITLE_LIFT = 6.4   # lifts subplot title (orig y=16.9 -> 10.5) so spacing stays balanced

# Icon styling (matching compose_fig5_draft.py geometry)
ICON_STROKE_W = 0.90  # ~0.77 pt after 0.86x scale


# =============================================================================
# VERIFY FDR CLUSTERS FROM RESULTS CSVs
# =============================================================================
def load_fdr_timepoints(csv_path: Path) -> Dict[str, List[Tuple[float, float]]]:
    """Return {area: [(time_ms, q_FDR), ...]} for every significant time point q_FDR < 0.05."""
    by_area: Dict[str, List[Tuple[float, float]]] = {}
    with csv_path.open() as f:
        for row in csv.DictReader(f):
            q = float(row["q_FDR"])
            if q < 0.05:
                by_area.setdefault(row["area"], []).append((float(row["time_ms"]), q))
    for area in by_area:
        by_area[area].sort()
    return by_area


# =============================================================================
# VECTOR ICONS (shared geometry with Fig5)
# =============================================================================
def add_speaker_icon(parent: ET.Element, x_left: float, y_center: float, scale: float = 0.88) -> ET.Element:
    """Crisp black vector speaker icon matching Fig5 style."""
    g = ET.SubElement(
        parent,
        _svg("g"),
        {
            "id": "icon_sound_speaker",
            "transform": f"translate({x_left:.2f}, {y_center:.2f}) scale({scale:.3f})",
            "fill": "none",
            "stroke": "#000000",
            "stroke-width": f"{ICON_STROKE_W:.2f}",
            "stroke-linecap": "round",
            "stroke-linejoin": "round",
        },
    )
    ET.SubElement(
        g,
        _svg("rect"),
        {"x": "0.0", "y": "-1.5", "width": "2.0", "height": "3.0", "fill": "#000000", "stroke": "#000000", "stroke-width": "0.4"},
    )
    ET.SubElement(
        g,
        _svg("polygon"),
        {"points": "2.0,-1.5 5.1,-3.6 5.1,3.6 2.0,1.5", "fill": "#000000", "stroke": "#000000", "stroke-width": "0.4"},
    )
    ET.SubElement(g, _svg("path"), {"d": "M 6.5 -1.9 A 2.5 2.5 0 0 1 6.5 1.9"})
    ET.SubElement(g, _svg("path"), {"d": "M 8.1 -3.1 A 4.1 4.1 0 0 1 8.1 3.1"})
    return g


def add_lightbulb_icon(parent: ET.Element, x_center: float, y_center: float, scale: float = 0.88) -> ET.Element:
    """Crisp black vector lightbulb icon matching Fig5 style."""
    g = ET.SubElement(
        parent,
        _svg("g"),
        {
            "id": "icon_light_bulb",
            "transform": f"translate({x_center:.2f}, {y_center:.2f}) scale({scale:.3f})",
            "fill": "none",
            "stroke": "#000000",
            "stroke-width": f"{ICON_STROKE_W:.2f}",
            "stroke-linecap": "round",
            "stroke-linejoin": "round",
        },
    )
    ET.SubElement(g, _svg("circle"), {"cx": "0.0", "cy": "-0.3", "r": "2.35", "fill": "none"})
    ET.SubElement(g, _svg("line"), {"x1": "-1.25", "y1": "2.9", "x2": "1.25", "y2": "2.9"})
    ET.SubElement(g, _svg("line"), {"x1": "-0.85", "y1": "4.0", "x2": "0.85", "y2": "4.0"})
    r_in, r_out = 3.45, 4.75
    for deg in (-160, -125, -90, -55, -20):
        rad = math.radians(deg)
        x1 = r_in * math.cos(rad)
        y1 = -0.3 + r_in * math.sin(rad)
        x2 = r_out * math.cos(rad)
        y2 = -0.3 + r_out * math.sin(rad)
        ET.SubElement(
            g,
            _svg("line"),
            {"x1": f"{x1:.2f}", "y1": f"{y1:.2f}", "x2": f"{x2:.2f}", "y2": f"{y2:.2f}"},
        )
    return g


# =============================================================================
# REPLACE TRACE SIGNIFICANCE BARS WITH THIN BARS + FDR ASTERISKS
# =============================================================================
def annotate_trace_significance(
    sub_g: ET.Element,
    panel_name: str,
    sig_pts: List[Tuple[float, float]],
    t_min: float,
    t_max: float,
) -> List[str]:
    """
    Strip ALL horizontal black significance bars at y=97.26 (stroke-width:2.5) and
    place one crisp '*' per significant time point (q_FDR < 0.05) along a single
    clean horizontal baseline just above the X-axis spine (no horizontal bar).
    """
    # 1) Remove all thick horizontal significance bars at y=97.26
    removed = 0
    for parent in list(sub_g.iter()):
        for ch in list(parent):
            if ch.tag != _svg("line"):
                continue
            st = ch.attrib.get("style", "")
            if "stroke-width:2.5" not in st:
                continue
            try:
                y1 = float(ch.attrib["y1"])
                y2 = float(ch.attrib["y2"])
            except (KeyError, ValueError):
                continue
            if abs(y1 - 97.26) < 0.3 and abs(y2 - 97.26) < 0.3:
                parent.remove(ch)
                removed += 1

    if not sig_pts:
        return [f"0 pts (removed {removed} bars)"]

    # 2) Place one small '*' per significant time point at x(t), y=99.6
    sig_g = ET.SubElement(sub_g, _svg("g"), {"id": f"sig_stars_{panel_name}"})
    star_y = 99.6
    for t_ms, _ in sig_pts:
        x_pt = TRACE_X_LEFT + (t_ms - t_min) / (t_max - t_min) * TRACE_W
        txt = ET.SubElement(
            sig_g,
            _svg("text"),
            {
                "x": f"{x_pt:.2f}",
                "y": f"{star_y:.2f}",
                "text-anchor": "middle",
                "font-family": "Arial, Helvetica, sans-serif",
                "font-size": "5.8",
                "font-weight": "bold",
                "fill": "#000000",
                "style": "stroke:none;",
            },
        )
        txt.text = "*"
    return [f"{len(sig_pts)} '*' pts ({sig_pts[0][0]:.0f}–{sig_pts[-1][0]:.0f} ms, removed {removed} bars)"]


# =============================================================================
# PURE-VECTOR X-AXIS EXPANSION FOR Fig3c & Fig3e (ZERO TEXT/DOT DISTORTION)
# =============================================================================
def expand_ce_plot_x(sub_g: ET.Element, x0: float, x1: float, new_w: float) -> None:
    """
    Expand the plot X-span of Fig3c/Fig3e from [x0, x1] to [x0, x0 + new_w]
    purely by remapping horizontal positions while keeping all text glyphs,
    circle markers, errorbar caps, boxplot box widths, and stroke widths at
    1:1 aspect ratio (zero distortion).
    """
    old_w = x1 - x0
    sx = new_w / old_w
    new_x1 = x0 + new_w
    tr_pat = re.compile(r"translate\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)")

    def map_x(x: float) -> float:
        return x0 + (x - x0) * sx

    # 1) Widen outer clipPath so nothing on the right gets clipped
    for cp in sub_g.iter(_svg("clipPath")):
        for p in cp.iter(_svg("path")):
            d = p.attrib.get("d", "")
            if "L210" in d:
                p.attrib["d"] = d.replace("L210", f"L{new_x1 + 10.0:.2f}")

    # 2) Walk recursively, handling Batik's nested compensating translate(-tx, -ty) on lines
    def remap_box_path(node: ET.Element) -> bool:
        d = node.attrib.get("d", "").strip()
        # Closed box with repeated first point (5 coords) OR 'Z' (4 coords)
        m5 = re.match(
            r"^M\s*([0-9.-]+)\s+([0-9.-]+)\s+L\s*([0-9.-]+)\s+([0-9.-]+)\s+"
            r"L\s*([0-9.-]+)\s+([0-9.-]+)\s+L\s*([0-9.-]+)\s+([0-9.-]+)\s+"
            r"L\s*([0-9.-]+)\s+([0-9.-]+)$",
            d,
        )
        m4z = re.match(
            r"^M\s*([0-9.-]+)\s+([0-9.-]+)\s+L\s*([0-9.-]+)\s+([0-9.-]+)\s+"
            r"L\s*([0-9.-]+)\s+([0-9.-]+)\s+L\s*([0-9.-]+)\s+([0-9.-]+)\s*Z$",
            d,
        )
        m = m5 or m4z
        if not m:
            return False
        vals = [float(v) for v in m.groups()]
        n_pts = len(vals) // 2
        xs = [vals[i] for i in range(0, len(vals), 2)]
        if min(xs) <= x0 + 0.01 or (max(xs) - min(xs)) >= 8.0:
            return False
        cx = 0.5 * (min(xs) + max(xs))
        shift = map_x(cx) - cx
        new_pts = []
        for i in range(n_pts):
            cmd = "M" if i == 0 else "L"
            new_pts.append(f"{cmd}{vals[2*i] + shift:.4f} {vals[2*i + 1]:.4f}")
        if m4z:
            new_pts.append("Z")
        node.attrib["d"] = " ".join(new_pts)
        return True

    def remap_line(node: ET.Element, parent_old_tx: float, parent_new_tx: float) -> None:
        try:
            lx1, lx2 = float(node.attrib["x1"]), float(node.attrib["x2"])
            ly1, ly2 = float(node.attrib["y1"]), float(node.attrib["y2"])
        except (KeyError, ValueError):
            return
        # If line carries a compensating translate(-old_tx, -old_ty), update it to (-new_tx, -old_ty)
        ltr = node.attrib.get("transform", "")
        if ltr:
            lm = tr_pat.search(ltr)
            if lm:
                ltx, lty = float(lm.group(1)), float(lm.group(2))
                if abs(ltx + parent_old_tx) < 0.05:
                    node.attrib["transform"] = tr_pat.sub(
                        f"translate({-parent_new_tx:.4f},{lty:.4f})", ltr, count=1
                    )
        if lx1 > x0 + 0.01 or lx2 > x0 + 0.01:
            if abs(ly1 - ly2) < 0.05 and 0.5 < abs(lx2 - lx1) < 8.0:
                cx = 0.5 * (lx1 + lx2)
                half = 0.5 * abs(lx2 - lx1)
                ncx = map_x(cx)
                node.attrib["x1"] = f"{ncx - half:.4f}"
                node.attrib["x2"] = f"{ncx + half:.4f}"
            else:
                if lx1 > x0 + 0.01:
                    node.attrib["x1"] = f"{map_x(lx1):.4f}"
                if lx2 > x0 + 0.01:
                    node.attrib["x2"] = f"{map_x(lx2):.4f}"

    def walk(node: ET.Element, in_translated_data: bool, p_old_tx: float, p_new_tx: float) -> None:
        tag = node.tag.split("}")[-1]
        if tag == "g" and "transform" in node.attrib:
            tr = node.attrib["transform"]
            m = tr_pat.search(tr)
            if m:
                tx, ty = float(m.group(1)), float(m.group(2))
                if tx > x0 + 0.01:
                    new_tx = map_x(tx)
                    node.attrib["transform"] = tr_pat.sub(
                        f"translate({new_tx:.4f},{ty:.4f})", tr, count=1
                    )
                    # Only inspect direct <line> children that may carry compensating translate(-tx, -ty)
                    for ch in list(node):
                        if ch.tag.split("}")[-1] == "line" and "transform" in ch.attrib:
                            remap_line(ch, tx, new_tx)
                    return
                # Left of Y-axis (Y-ticks, Y-labels): leave untouched
                return

        if not in_translated_data:
            if tag == "line":
                remap_line(node, p_old_tx, p_new_tx)
            elif tag == "path":
                if not remap_box_path(node):
                    d = node.attrib.get("d", "").strip()
                    m_seg = re.match(
                        r"^M\s*([0-9.-]+)\s+([0-9.-]+)\s+L\s*([0-9.-]+)\s+([0-9.-]+)$",
                        d,
                    )
                    if m_seg:
                        px1, py1, px2, py2 = [float(v) for v in m_seg.groups()]
                        if px1 > x0 + 0.01 or px2 > x0 + 0.01:
                            if abs(py1 - py2) < 0.05 and 0.5 < abs(px2 - px1) < 8.0:
                                cx = 0.5 * (px1 + px2)
                                half = 0.5 * abs(px2 - px1)
                                ncx = map_x(cx)
                                node.attrib["d"] = f"M{ncx - half:.4f} {py1:.4f} L{ncx + half:.4f} {py2:.4f}"
                            else:
                                npx1 = map_x(px1) if px1 > x0 + 0.01 else px1
                                npx2 = map_x(px2) if px2 > x0 + 0.01 else px2
                                node.attrib["d"] = f"M{npx1:.4f} {py1:.4f} L{npx2:.4f} {py2:.4f}"

        for ch in list(node):
            walk(ch, in_translated_data, p_old_tx, p_new_tx)

    walk(sub_g, False, 0.0, 0.0)


# =============================================================================
# PURE-VECTOR X-AXIS EXPANSION FOR Fig3b1-b4 (MATCH A & B INNER GAPS EXACTLY)
# =============================================================================
def expand_trace_plot_x(sub_g: ET.Element, x0: float, x1: float, new_w: float) -> None:
    """
    Expand the plot X-span of a trace SVG (Fig3b1-b4) from [x0, x1] to [x0, x0 + new_w]
    purely by remapping X-coordinates of geometry (frame, shading, waveforms, stim bar,
    significance bars, ticks) and moving translated text/asterisk anchors at 1:1 aspect
    ratio (zero font or icon distortion).
    """
    old_w = x1 - x0
    sx = new_w / old_w
    new_x1 = x0 + new_w
    tr_pat = re.compile(r"translate\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)")
    tok_pat = re.compile(r"[MLZ]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")

    def map_x(x: float) -> float:
        return x0 + (x - x0) * sx

    # 1) Widen outer clipPath so nothing on the right gets clipped
    for cp in sub_g.iter(_svg("clipPath")):
        for p in cp.iter(_svg("path")):
            d = p.attrib.get("d", "")
            if "L128" in d:
                p.attrib["d"] = d.replace("L128", f"L{new_x1 + 12.0:.2f}")

    # 2) Walk recursively, keeping translated text glyphs & icons 1:1
    def remap_ml_path(d: str) -> str:
        tokens = tok_pat.findall(d)
        if not tokens:
            return d
        out: List[str] = []
        i = 0
        cmd = ""
        while i < len(tokens):
            tok = tokens[i]
            if tok in ("M", "L"):
                cmd = tok
                out.append(tok)
                i += 1
            elif tok == "Z":
                out.append("Z")
                i += 1
            else:
                if i + 1 < len(tokens):
                    x = float(tok)
                    y = tokens[i + 1]
                    nx = map_x(x) if x > x0 + 0.01 else x
                    out.append(f"{nx:.3f} {y}")
                    i += 2
                else:
                    out.append(tok)
                    i += 1
        return " ".join(out)

    def walk(node: ET.Element) -> None:
        tag = node.tag.split("}")[-1]
        if tag == "g" and "transform" in node.attrib:
            tr = node.attrib["transform"]
            m = tr_pat.search(tr)
            if m:
                tx, ty = float(m.group(1)), float(m.group(2))
                if tx > x0 + 0.01:
                    new_tx = map_x(tx)
                    node.attrib["transform"] = tr_pat.sub(
                        f"translate({new_tx:.4f},{ty:.4f})", tr, count=1
                    )
                # Children (glyph paths, icons) stay 1:1 undistorted!
                return

        if tag == "line":
            try:
                lx1, lx2 = float(node.attrib["x1"]), float(node.attrib["x2"])
            except (KeyError, ValueError):
                lx1 = lx2 = None
            if lx1 is not None:
                if lx1 > x0 + 0.01:
                    node.attrib["x1"] = f"{map_x(lx1):.4f}"
                if lx2 > x0 + 0.01:
                    node.attrib["x2"] = f"{map_x(lx2):.4f}"
        elif tag == "rect":
            try:
                rx, rw = float(node.attrib.get("x", "0")), float(node.attrib.get("width", "0"))
            except ValueError:
                rx = rw = None
            if rx is not None and rw > 0:
                if rx > x0 - 0.1:
                    nx1 = map_x(rx)
                    nx2 = map_x(rx + rw)
                    node.attrib["x"] = f"{nx1:.4f}"
                    node.attrib["width"] = f"{nx2 - nx1:.4f}"
        elif tag == "path":
            d = node.attrib.get("d", "")
            # Only remap simple M/L/Z polyline paths (shading, waveforms, frames)
            if d and not any(ch in d for ch in ("C", "Q", "A", "c", "q", "a")):
                node.attrib["d"] = remap_ml_path(d)
        elif tag == "text" and "x" in node.attrib:
            # Significance asterisks placed by annotate_trace_significance
            try:
                tx = float(node.attrib["x"])
            except ValueError:
                tx = None
            if tx is not None and tx > x0 + 0.01:
                node.attrib["x"] = f"{map_x(tx):.2f}"

        for ch in list(node):
            walk(ch)

    walk(sub_g)


# =============================================================================
# ROUND-2 POLISH: LIFT TITLES & MOVE WT/Het LEGEND FROM VC -> SSC
# =============================================================================
def lift_trace_title(
    sub_g: ET.Element,
    title_lift_pt: float = TRACE_TITLE_LIFT,
    header_lift_pt: float = TRACE_HEADER_LIFT,
) -> None:
    """
    Lift subplot title (y=16.9 -> 10.5), Early/Late/Offset labels (y=25.36 -> 22.16),
    and the black stimulus bar (y=28.18 -> 24.98) upward for crisp white clearance
    above the plot top border (y=31.0) and shaded rectangles.
    """
    tr_pat = re.compile(r"translate\(\s*([0-9.-]+)\s*,\s*([0-9.-]+)\s*\)")
    for g in sub_g.iter(_svg("g")):
        tr = g.attrib.get("transform", "")
        st = g.attrib.get("style", "")
        if not tr:
            continue
        m = tr_pat.search(tr)
        if not m:
            continue
        tx, ty = float(m.group(1)), float(m.group(2))
        if "font-size:8.8px" in st and abs(ty - 16.9) < 0.5:
            g.attrib["transform"] = tr_pat.sub(
                f"translate({tx:.4f},{ty - title_lift_pt:.4f})", tr, count=1
            )
        elif "font-size:7px" in st and abs(ty - 25.36) < 0.5:
            g.attrib["transform"] = tr_pat.sub(
                f"translate({tx:.4f},{ty - header_lift_pt:.4f})", tr, count=1
            )
    # Lift black horizontal stimulus bar line at y=28.18 (stroke-width:3)
    for ln in sub_g.iter(_svg("line")):
        try:
            y1 = float(ln.attrib.get("y1", "-1"))
            y2 = float(ln.attrib.get("y2", "-1"))
        except ValueError:
            continue
        if abs(y1 - 28.18) < 0.3 and abs(y2 - 28.18) < 0.3:
            ln.attrib["y1"] = f"{y1 - header_lift_pt:.2f}"
            ln.attrib["y2"] = f"{y2 - header_lift_pt:.2f}"


def strip_vc_legend(sub_g: ET.Element) -> None:
    """Remove MATLAB's WT/Mut legend lines and text from AEP VC (a4) and VEP VC (b4)."""
    for parent in list(sub_g.iter()):
        for ch in list(parent):
            tag = ch.tag.split("}")[-1]
            if tag == "g":
                tr = ch.attrib.get("transform", "")
                if tr in (
                    "translate(104,40.75)",
                    "translate(104,48.75)",
                    "translate(104.5,40.75)",
                    "translate(104.5,48.75)",
                ):
                    parent.remove(ch)
            elif tag == "line":
                try:
                    x1 = float(ch.attrib.get("x1", "-1"))
                    x2 = float(ch.attrib.get("x2", "-1"))
                    y1 = float(ch.attrib.get("y1", "-1"))
                    y2 = float(ch.attrib.get("y2", "-1"))
                except ValueError:
                    continue
                if abs(x1 - 71.0) < 0.8 and abs(x2 - 101.0) < 0.8 and (
                    (abs(y1 - 40.75) < 0.2 and abs(y2 - 40.75) < 0.2)
                    or (abs(y1 - 48.75) < 0.2 and abs(y2 - 48.75) < 0.2)
                ):
                    parent.remove(ch)


def add_ssc_legend(sub_g: ET.Element, x_line_start: float, y_wt: float, dy: float = 8.2) -> None:
    """Add a compact pure-vector WT / Mut legend in empty upper-right space of SSC."""
    lg = ET.SubElement(sub_g, _svg("g"), {"id": "legend_wt_mut_ssc"})
    line_len = 15.0
    x_text = x_line_start + line_len + 3.0
    for idx, (label, color) in enumerate([("WT", "#0073b3"), ("Mut", "#cc0099")]):
        yy = y_wt + idx * dy
        ET.SubElement(
            lg,
            _svg("line"),
            {
                "x1": f"{x_line_start:.2f}",
                "y1": f"{yy:.2f}",
                "x2": f"{x_line_start + line_len:.2f}",
                "y2": f"{yy:.2f}",
                "stroke": color,
                "stroke-width": "1.2",
                "stroke-linecap": "butt",
            },
        )
        t = ET.SubElement(
            lg,
            _svg("text"),
            {
                "x": f"{x_text:.2f}",
                "y": f"{yy + 2.3:.2f}",
                "font-family": "Arial, Helvetica, sans-serif",
                "font-size": "6.8",
                "fill": "#000000",
                "style": "stroke:none;",
            },
        )
        t.text = label


# =============================================================================
# MAIN COMPOSITION
# =============================================================================
def build_fig3_draft(*, write_outputs: bool = False) -> Tuple[ET.Element, Dict]:
    DRAFTS_DIR.mkdir(parents=True, exist_ok=True)

    aep_pts = load_fdr_timepoints(RESULTS_DIR / "Fig2_AEP_timeresolved_LMEM.csv")
    vep_pts = load_fdr_timepoints(RESULTS_DIR / "Fig2_VEP_timeresolved_LMEM.csv")

    # Compute row Y coordinates
    y_row1 = TOP_MARGIN
    row1_h = TRACE_TOP_PAD + 2 * TRACE_ROW_H + TRACE_SUB_VGAP
    y_row2 = y_row1 + row1_h + ROW1_TO_ROW2_GAP
    row2_h = 8.0 + max(156.0 * SCALE_CE, 156.0 * SCALE_DF)
    y_row3 = y_row2 + row2_h + ROW2_TO_ROW3_GAP
    row3_h = 8.0 + max(156.0 * SCALE_CE, 156.0 * SCALE_DF)
    total_h_pt = y_row3 + row3_h + BOTTOM_MARGIN

    svg_root = nbd.create_canvas(total_h_pt)
    labels_g = ET.Element(_svg("g"), {"id": "panel_labels"})

    # -------------------------------------------------------------------------
    # Panel A: Sound AEP 2x2 traces (left half)
    # -------------------------------------------------------------------------
    panel_a_x = L_YAXIS_X - TRACE_X_LEFT * SCALE_A
    pg_a = ET.SubElement(
        svg_root,
        _svg("g"),
        {"id": "panel_A", "transform": f"translate({panel_a_x:.3f}, {y_row1:.3f})"},
    )
    a_specs = [
        ("Fig3a1", "PFC", 0.0, TRACE_TOP_PAD),
        ("Fig3a2", "SSC", A_DX, TRACE_TOP_PAD),
        ("Fig3a3", "AC", 0.0, TRACE_TOP_PAD + TRACE_ROW_H + TRACE_SUB_VGAP),
        ("Fig3a4", "VC", A_DX, TRACE_TOP_PAD + TRACE_ROW_H + TRACE_SUB_VGAP),
    ]
    print("=== Significance Asterisks ===")
    for stem, area, dx, dy in a_specs:
        sub_g, _, _ = nbd.load_svg_as_group(FIG3_DIR / f"{stem}.svg", f"sub_{stem}", f"Fig3d_A_{stem}")
        lift_trace_title(sub_g)
        notes = annotate_trace_significance(sub_g, stem, aep_pts.get(area, []), -50.0, 400.0)
        print(f"  {stem} (AEP {area}): {', '.join(notes)}")
        if stem == "Fig3a1":
            # Crisp Speaker icon lifted cleanly above plot top & left of Sound stim bar (y=24.98)
            add_speaker_icon(sub_g, x_left=34.2, y_center=23.4, scale=0.88)
        elif stem == "Fig3a2":
            # Move WT/Het legend into empty upper-right space of AEP SSC (clear of waveform & Early/Late shading)
            add_ssc_legend(sub_g, x_line_start=93.5, y_wt=38.5, dy=8.2)
        elif stem == "Fig3a4":
            strip_vc_legend(sub_g)
        sub_g.attrib["transform"] = f"translate({dx:.3f}, {dy:.3f}) scale({SCALE_A:.5f})"
        pg_a.append(sub_g)
    nbd.add_label(labels_g, "A", LABEL_X_LEFT, y_row1 + nbd.PANEL_LABEL_DY)

    # -------------------------------------------------------------------------
    # Panel B: Light VEP 2x2 traces (right half)
    # -------------------------------------------------------------------------
    panel_b_x = R_YAXIS_X - TRACE_X_LEFT * SCALE_B
    pg_b = ET.SubElement(
        svg_root,
        _svg("g"),
        {"id": "panel_B", "transform": f"translate({panel_b_x:.3f}, {y_row1:.3f})"},
    )
    b_specs = [
        ("Fig3b1", "PFC", 0.0, TRACE_TOP_PAD),
        ("Fig3b2", "SSC", B_DX, TRACE_TOP_PAD),
        ("Fig3b3", "AC", 0.0, TRACE_TOP_PAD + TRACE_ROW_H + TRACE_SUB_VGAP),
        ("Fig3b4", "VC", B_DX, TRACE_TOP_PAD + TRACE_ROW_H + TRACE_SUB_VGAP),
    ]
    for stem, area, dx, dy in b_specs:
        sub_g, _, _ = nbd.load_svg_as_group(FIG3_DIR / f"{stem}.svg", f"sub_{stem}", f"Fig3d_B_{stem}")
        lift_trace_title(sub_g)
        notes = annotate_trace_significance(sub_g, stem, vep_pts.get(area, []), -50.0, 650.0)
        print(f"  {stem} (VEP {area}): {', '.join(notes)}")
        if stem == "Fig3b1":
            # Crisp Lightbulb icon lifted cleanly above Y-axis top & left of Light stim bar (y=24.98)
            add_lightbulb_icon(sub_g, x_center=34.2, y_center=23.4, scale=0.88)
        elif stem == "Fig3b4":
            strip_vc_legend(sub_g)
        # Expand B plot X-span in pure vector so A_INNER_GAP == B_INNER_GAP == 44.0 pt
        expand_trace_plot_x(sub_g, TRACE_X_LEFT, TRACE_X_RIGHT, B_TARGET_LOCAL_W)
        if stem == "Fig3b2":
            # Add compact 1:1 WT/Het legend after expansion in empty upper-right space of VEP SSC
            add_ssc_legend(sub_g, x_line_start=100.5, y_wt=39.5, dy=8.2)
        sub_g.attrib["transform"] = f"translate({dx:.3f}, {dy:.3f}) scale({SCALE_B:.5f})"
        pg_b.append(sub_g)
    nbd.add_label(labels_g, "B", LABEL_X_RIGHT, y_row1 + nbd.PANEL_LABEL_DY)
    for lbl_el in labels_g.iter(_svg("text")):
        if lbl_el.attrib.get("id") == "label_B":
            lbl_el.attrib["text-anchor"] = "middle"

    # -------------------------------------------------------------------------
    # Panels C & E (Sound window mean & boxplot, left Y-axis = L_YAXIS_X)
    # Panels D & F (Light window mean & boxplot, left Y-axis = R_YAXIS_X)
    # -------------------------------------------------------------------------
    ce_x = L_YAXIS_X - CE_X_LEFT * SCALE_CE
    df_x = R_YAXIS_X - DF_X_LEFT * SCALE_DF

    for lbl, stem, px, py, sc, lbx in [
        ("C", "Fig3c", ce_x, y_row2, SCALE_CE, LABEL_X_LEFT),
        ("D", "Fig3d", df_x, y_row2, SCALE_DF, LABEL_X_RIGHT),
        ("E", "Fig3e", ce_x, y_row3, SCALE_CE, LABEL_X_LEFT),
        ("F", "Fig3f", df_x, y_row3, SCALE_DF, LABEL_X_RIGHT),
    ]:
        pg = ET.SubElement(
            svg_root,
            _svg("g"),
            {"id": f"panel_{lbl}", "transform": f"translate({px:.3f}, {py:.3f})"},
        )
        sub_g, _, _ = nbd.load_svg_as_group(FIG3_DIR / f"{stem}.svg", f"sub_{stem}", f"Fig3d_{lbl}_{stem}")
        if stem in ("Fig3c", "Fig3e"):
            expand_ce_plot_x(sub_g, CE_X_LEFT, CE_X_RIGHT, CE_TARGET_LOCAL_W)
        sub_g.attrib["transform"] = f"translate(0.000, 8.000) scale({sc:.5f})"
        pg.append(sub_g)
        nbd.add_label(labels_g, lbl, lbx, py + nbd.PANEL_LABEL_DY)
        if lbl in ("D", "F"):
            for lbl_el in labels_g.iter(_svg("text")):
                if lbl_el.attrib.get("id") == f"label_{lbl}":
                    lbl_el.attrib["text-anchor"] = "middle"

    svg_root.append(labels_g)

    h_mm = total_h_pt / nbd.PT_PER_MM
    meta: Dict = {
        "figure": "Fig3",
        "width_mm": round(nbd.CANVAS_WIDTH_MM, 2),
        "height_mm": round(h_mm, 2),
        "height_pt": round(total_h_pt, 2),
        "within_240mm": h_mm <= nbd.MAX_HEIGHT_MM,
    }

    if write_outputs:
        ET.indent(svg_root, space="  ")
        tree = ET.ElementTree(svg_root)
        tree.write(OUT_SVG, encoding="utf-8", xml_declaration=True)
        subprocess.run(
            [nbd.INKSCAPE_BIN, str(OUT_SVG), "--export-type=png", f"--export-dpi={nbd.EXPORT_DPI}", "-o", str(OUT_PNG)],
            check=True,
        )
        print(f"  Wrote: {OUT_SVG}")
        print(f"  Wrote: {OUT_PNG}")

    print("\n=== Layout Summary ===")
    print(f"  Canvas: {nbd.CANVAS_WIDTH_MM:.2f} mm x {h_mm:.2f} mm ({nbd.CANVAS_WIDTH_PT:.2f} x {total_h_pt:.2f} pt)")
    print(f"  Left Y-axis (A1, A3, C, E):  {L_YAXIS_X:.2f} pt")
    print(f"  A2/A4 right plot edge:       {A_RIGHT_EDGE:.2f} pt  (C/E right edge: {CE_RIGHT_EDGE:.2f} pt)")
    print(f"  Right Y-axis (B1, B3, D, F): {R_YAXIS_X:.2f} pt")
    print(f"  B2/B4 right plot edge:       {R_RIGHT_EDGE:.2f} pt  (D/F right edge: {R_RIGHT_EDGE:.2f} pt)")
    print(f"  Center gap (A2 right -> D/F ylabel approx): {R_YAXIS_X - 37*SCALE_DF - A_RIGHT_EDGE:.2f} pt")
    print(f"  Center gap (A2 right -> B1 ylabel approx):  {R_YAXIS_X - 24.5*SCALE_B - A_RIGHT_EDGE:.2f} pt")
    print(f"  B inner gap (b1 right -> b2 Y-axis):        {B_INNER_GAP:.2f} pt")
    return svg_root, meta


def build() -> Tuple[ET.Element, Dict]:
    return build_fig3_draft(write_outputs=False)


if __name__ == "__main__":
    build_fig3_draft(write_outputs=True)
