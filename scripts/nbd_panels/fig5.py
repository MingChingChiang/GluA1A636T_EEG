#!/usr/bin/env python3
"""
compose_fig5_draft.py
=====================
Round-2 draft pure-vector revision of Fig5 for Neurobiology of Disease (190.00 mm wide).
Imports helpers from scripts/compose_figure_NBD.py without modifying any existing
scripts, source SVGs, or final Fig5 outputs.

Changes vs. Figures_NBD/Fig5_combined.svg:
1. Simplified Panel A & B titles (matching Fig4):
   - Panel A: 'Auditory Cortex' (left) and 'Visual Cortex' (right), keeping
     subtitle 'Het - WT phase consistency'.
   - Panel B: 'Auditory Cortex' (left) and 'Visual Cortex' (right) (instead of AC/VC).
2. Balanced symmetric 190.00 mm layout with narrowed left-right column gap,
   slightly larger uniform scale (1.00x), and panel letters A-E brought closer
   to their plots (total height <= 240 mm).
3. Pure-vector X-axis expansion on Panel B (Fig5b3/b8) and Panels D & E (Fig5d/e)
   so their right plot borders align strictly to Panel A & C's colorbar right edge,
   while left Y-axes remain strictly aligned across all 4 rows (0.00 pt drift).
   Tracks cumulative Batik translate() transforms so circles, text glyphs,
   asterisks, and stroke widths stay 1:1 undistorted.
4. Bold target-area x-axis tick labels:
   - Panel D (Fig5d): 'AC' in Arial Bold
   - Panel E (Fig5e): 'VC' in Arial Bold
5. Crisp solid black vector stimulus icons in Panel A (matching Fig3/Fig4):
   - Top-left (Fig5a1, Sound): Speaker icon left of stimulus bar
   - Top-right (Fig5a2, Light): Lightbulb icon left of stimulus bar
"""

from __future__ import annotations

import math
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Tuple

PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_DIR = PROJECT_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS_DIR))

import compose_figure_NBD as nbd  # noqa: E402

DRAFTS_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
OUT_SVG = DRAFTS_DIR / "Fig5_draft.svg"
OUT_PNG = DRAFTS_DIR / "Fig5_draft_preview.png"

_svg = nbd._svg

# =============================================================================
# LAYOUT PARAMETERS (Round-2, 190.00 mm = 538.583 pt wide, <= 240 mm tall)
# =============================================================================
SCALE = 1.14
# Left & right Y-axis spine x-coordinates on final canvas (tight symmetric margins & center gap!)
LEFT_Y_AXIS = 58.00
RIGHT_Y_AXIS = 318.00

# Panel A & C local plot frame: x=[54.0, 184.5] (w=130.5), colorbar right: x=198.5 (span=144.5)
AC_X0 = 54.0
TARGET_SPAN = 198.5 - AC_X0  # 144.5 raw units -> exact alignment with colorbar right edge!

# Panel B local plot frame: x=[37.0, 164.5] (w=127.5)
B_X0, B_X1 = 37.0, 164.5

# Panel D & E local plot frame: x=[54.0, 184.5] (w=130.5)
DE_X0, DE_X1 = 54.0, 184.5

# Panel letter X positions (snug against left/right columns)
LABEL_X_LEFT = 8.0
LABEL_X_RIGHT = 278.0

# Panel A header/subtitle lift (local SVG units) for crisp icon clearance
FIG5A_HEADER_LIFT = 4.8
FIG5A_HEADERS = ("Auditory Cortex", "Visual Cortex")
FIG5A_SUBTITLE = "Mut - WT phase consistency"

# Stimulus icon positions (local Fig5a1/Fig5a2 coords)
SPEAKER_ICON_POS = (71.5, 23.2)
LIGHTBULB_ICON_POS = (74.8, 23.2)
ICON_STROKE_W = 0.80


# =============================================================================
# PURE-VECTOR X-AXIS EXPANSION (cumulative-transform-aware, zero distortion)
# =============================================================================
_TR_RE = re.compile(r"translate\(\s*(-?[\d.]+)(?:[\s,]+(-?[\d.]+))?\s*\)")
_NUM_PAIR_RE = re.compile(r"([MLQCTSZmlqctsz])|(-?\d*\.?\d+(?:[eE][-+]?\d+)?)")


def _parse_translate(tr: str) -> Tuple[Optional[Tuple[float, float]], str]:
    """Return ((tx, ty), remaining_transform) if transform starts with translate()."""
    if not tr:
        return None, ""
    m = _TR_RE.match(tr.strip())
    if not m:
        return None, tr
    tx = float(m.group(1))
    ty = float(m.group(2)) if m.group(2) is not None else 0.0
    rest = tr.strip()[m.end():].strip()
    return (tx, ty), rest


def _map_x(x: float, x0: float, rx: float) -> float:
    return x0 + (x - x0) * rx if x > x0 + 1e-6 else x


def _rewrite_path_x(d: str, cum_tx: float, x0: float, rx: float) -> str:
    """Rewrite absolute M/L/Q/C path coordinates horizontally via _map_x (in world space)."""
    tokens = []
    for m in _NUM_PAIR_RE.finditer(d):
        if m.group(1):
            tokens.append(m.group(1))
        else:
            tokens.append(float(m.group(2)))

    out: List[str] = []
    i = 0
    cmd = ""
    while i < len(tokens):
        tok = tokens[i]
        if isinstance(tok, str):
            cmd = tok
            out.append(cmd)
            i += 1
            continue
        if cmd in ("M", "L", "T"):
            x, y = tokens[i], tokens[i + 1]
            nx = _map_x(x + cum_tx, x0, rx) - cum_tx
            out.append(f"{nx:.4f} {y:.4f}")
            i += 2
        elif cmd == "Q":
            x1, y1, x2, y2 = tokens[i : i + 4]
            nx1 = _map_x(x1 + cum_tx, x0, rx) - cum_tx
            nx2 = _map_x(x2 + cum_tx, x0, rx) - cum_tx
            out.append(f"{nx1:.4f} {y1:.4f} {nx2:.4f} {y2:.4f}")
            i += 4
        elif cmd == "C":
            x1, y1, x2, y2, x3, y3 = tokens[i : i + 6]
            nx1 = _map_x(x1 + cum_tx, x0, rx) - cum_tx
            nx2 = _map_x(x2 + cum_tx, x0, rx) - cum_tx
            nx3 = _map_x(x3 + cum_tx, x0, rx) - cum_tx
            out.append(f"{nx1:.4f} {y1:.4f} {nx2:.4f} {y2:.4f} {nx3:.4f} {y3:.4f}")
            i += 6
        else:
            # Fallback: emit untouched token
            out.append(f"{tok:.4f}")
            i += 1
    return " ".join(out)


def _expand_node(elem: ET.Element, cum_tx: float, x0: float, rx: float, in_clip: bool = False) -> None:
    tag = elem.tag.split("}")[-1]
    tr_str = elem.get("transform", "")
    tr_xy, tr_rest = _parse_translate(tr_str)

    # Rotated or non-translate text/glyph groups (e.g., x-tick labels, asterisks):
    # shift the group's translate anchor ONLY so glyphs stay 1:1 undistorted!
    if tr_xy is not None and tr_rest:
        tx, ty = tr_xy
        new_tx = _map_x(tx + cum_tx, x0, rx) - cum_tx
        elem.set("transform", f"translate({new_tx:.4f},{ty:.4f}) {tr_rest}")
        return

    # Pure translate group: check if it wraps a glyph path (single child path whose
    # bbox is small/text-like) vs. container group holding plot geometry.
    if tr_xy is not None and not tr_rest:
        tx, ty = tr_xy
        if tag == "g":
            # Single-child glyph/title/star group: shift anchor only, don't stretch glyphs
            children = list(elem)
            if (
                len(children) == 1
                and children[0].tag.split("}")[-1] in ("path", "text")
                and "font-family" in (elem.get("style") or "")
            ):
                new_tx = _map_x(tx + cum_tx, x0, rx) - cum_tx
                elem.set("transform", f"translate({new_tx:.4f},{ty:.4f})")
                return
            # Otherwise propagate cumulative translation to children
            for ch in children:
                _expand_node(ch, cum_tx + tx, x0, rx, in_clip=in_clip)
            return
        # Non-group element with translate (e.g. <circle transform="translate(x,y)">)
        new_tx = _map_x(tx + cum_tx, x0, rx) - cum_tx
        elem.set("transform", f"translate({new_tx:.4f},{ty:.4f})")
        return

    # Geometry primitives (no transform)
    if tag == "clipPath":
        for ch in list(elem):
            _expand_node(ch, cum_tx, x0, rx, in_clip=True)
        return
    if tag == "line":
        x1 = float(elem.get("x1", "0"))
        x2 = float(elem.get("x2", "0"))
        nx1 = _map_x(x1 + cum_tx, x0, rx) - cum_tx
        nx2 = _map_x(x2 + cum_tx, x0, rx) - cum_tx
        elem.set("x1", f"{nx1:.4f}")
        elem.set("x2", f"{nx2:.4f}")
        return
    if tag == "rect":
        rx_attr = float(elem.get("x", "0"))
        rw_attr = float(elem.get("width", "0"))
        if in_clip or rw_attr < 200:
            # Skip full-canvas white bg rect (width >= 200)
            nx0 = _map_x(rx_attr + cum_tx, x0, rx) - cum_tx
            nx1 = _map_x(rx_attr + rw_attr + cum_tx, x0, rx) - cum_tx
            elem.set("x", f"{nx0:.4f}")
            elem.set("width", f"{nx1 - nx0:.4f}")
        return
    if tag == "circle":
        cx = float(elem.get("cx", "0"))
        ncx = _map_x(cx + cum_tx, x0, rx) - cum_tx
        elem.set("cx", f"{ncx:.4f}")
        return
    if tag == "path":
        d = elem.get("d", "")
        if d:
            elem.set("d", _rewrite_path_x(d, cum_tx, x0, rx))
        return

    # Recurse through container elements
    for ch in list(elem):
        _expand_node(ch, cum_tx, x0, rx, in_clip=in_clip)


def expand_plot_x(panel_g: ET.Element, x0: float, x1: float, target_w: float) -> float:
    """Expand a MATLAB Batik SVG group horizontally from [x0, x1] to [x0, x0+target_w]."""
    rx = target_w / (x1 - x0)
    for ch in list(panel_g):
        _expand_node(ch, 0.0, x0, rx)
    return rx


# =============================================================================
# PANEL-SPECIFIC VECTOR POLISH (Titles, Icons, Bold AC/VC)
# =============================================================================
def _split_subpaths(d: str) -> List[str]:
    return [s.strip() for s in re.split(r"(?=M)", d) if s.strip()]


def bold_target_tick_labels(root: ET.Element) -> List[str]:
    """Replace 'AC' (Panel D) and 'VC' (Panel E) Batik path prefixes with Arial Bold <text>."""
    changes: List[str] = []
    specs: List[Tuple[str, str, List[Tuple[float, float, int]]]] = [
        ("Fig5_D_Fig5d_sub_Fig5d", "AC", [(112.0, 166.0, 3), (126.0, 168.0, 3)]),
        ("Fig5_E_Fig5e_sub_Fig5e", "VC", [(144.0, 166.0, 2), (158.0, 168.0, 2)]),
    ]
    for suffix, label_txt, targets in specs:
        panel_g = nbd._find_group_suffix(root, suffix)
        if panel_g is None:
            continue
        for orig_x, orig_y, n_prefix in targets:
            # Match by Y coordinate + closest expanded X (since X was expanded!)
            rx = TARGET_SPAN / (DE_X1 - DE_X0)
            exp_x = _map_x(orig_x, DE_X0, rx)
            best_g = None
            best_err = 999.0
            for g in panel_g.iter(_svg("g")):
                tr = g.get("transform", "")
                if "rotate(-45)" not in tr:
                    continue
                xy, _ = _parse_translate(tr)
                if xy and abs(xy[1] - orig_y) < 0.5:
                    err = abs(xy[0] - exp_x)
                    if err < best_err and err < 1.5:
                        best_err = err
                        best_g = g
            if best_g is None:
                continue
            paths = [c for c in list(best_g) if c.tag == _svg("path")]
            if not paths:
                continue
            orig_path = paths[0]
            sps = _split_subpaths(orig_path.get("d", ""))
            if len(sps) <= n_prefix:
                continue
            orig_path.set("d", " ".join(sps[n_prefix:]))
            bold_el = ET.Element(
                _svg("text"),
                {
                    "id": f"bold_{label_txt}_{int(orig_x)}_{int(orig_y)}",
                    "x": "9.6",
                    "y": "0",
                    "text-anchor": "end",
                    "font-family": "Arial, Helvetica, sans-serif",
                    "font-size": "6.5",
                    "font-weight": "bold",
                    "fill": "#000000",
                    "style": "stroke:none;",
                },
            )
            bold_el.text = label_txt
            best_g.insert(0, bold_el)
            changes.append(f"{label_txt} bolded (orig {orig_x:.0f},{orig_y:.0f})")
    return changes


def replace_panel_b_titles(root: ET.Element) -> List[str]:
    """Replace 'AC' / 'VC' titles in Panel B with 'Auditory Cortex' / 'Visual Cortex'."""
    changes: List[str] = []
    center_x = B_X0 + TARGET_SPAN / 2.0
    for suffix, new_title, tag in (
        ("Fig5_B_Fig5b3_sub_Fig5b3", "Auditory Cortex", "L"),
        ("Fig5_B_Fig5b8_sub_Fig5b8", "Visual Cortex", "R"),
    ):
        g = nbd._find_group_suffix(root, suffix)
        if g is None:
            continue
        # Remove original Batik title group (y ~ 15.56)
        removed = False
        for parent in list(g.iter()):
            for ch in list(parent):
                tr = ch.get("transform", "")
                xy, rest = _parse_translate(tr)
                if xy and not rest and abs(xy[1] - 15.5625) < 0.5:
                    parent.remove(ch)
                    removed = True
        t_el = ET.SubElement(
            g,
            _svg("text"),
            {
                "id": f"fig5b_title_{tag}",
                "x": f"{center_x:.3f}",
                "y": "14.200",
                "text-anchor": "middle",
                "font-family": "Arial, Helvetica, sans-serif",
                "font-size": "7.7",
                "font-weight": "bold",
                "fill": "#000000",
                "style": "stroke:none;",
            },
        )
        t_el.text = new_title
        changes.append(f"Panel B {tag}: '{new_title}' (removed_old={removed})")
    return changes


def add_speaker_icon(parent: ET.Element, x_left: float, y_center: float) -> ET.Element:
    """Solid black vector speaker icon matching Fig3/Fig4."""
    g = ET.SubElement(
        parent,
        _svg("g"),
        {
            "id": "icon_sound_speaker",
            "transform": f"translate({x_left:.2f}, {y_center:.2f})",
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


def add_lightbulb_icon(parent: ET.Element, x_center: float, y_center: float) -> ET.Element:
    """Crisp black vector lightbulb icon matching Fig3/Fig4."""
    g = ET.SubElement(
        parent,
        _svg("g"),
        {
            "id": "icon_light_bulb",
            "transform": f"translate({x_center:.2f}, {y_center:.2f})",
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
        ET.SubElement(
            g,
            _svg("line"),
            {
                "x1": f"{r_in * math.cos(rad):.2f}",
                "y1": f"{-0.3 + r_in * math.sin(rad):.2f}",
                "x2": f"{r_out * math.cos(rad):.2f}",
                "y2": f"{-0.3 + r_out * math.sin(rad):.2f}",
            },
        )
    return g


def patch_fig5a_headers_and_icons(root: ET.Element) -> List[str]:
    """Update Panel A main titles to Auditory/Visual Cortex, lift for icon clearance, add icons."""
    done: List[str] = []
    for tag, hdr_txt in (("L", FIG5A_HEADERS[0]), ("R", FIG5A_HEADERS[1])):
        hdr = next((e for e in root.iter(_svg("text")) if e.get("id") == f"fig5a_header_{tag}"), None)
        sub = next((e for e in root.iter(_svg("text")) if e.get("id") == f"fig5a_title_{tag}"), None)
        if hdr is not None:
            hdr.text = hdr_txt
            hdr.set("y", f"{float(hdr.get('y', '0')) - FIG5A_HEADER_LIFT:.3f}")
        if sub is not None:
            sub.text = FIG5A_SUBTITLE
            sub.set("y", f"{float(sub.get('y', '0')) - FIG5A_HEADER_LIFT:.3f}")
    done.append(f"Panel A headers -> {FIG5A_HEADERS}, lifted by {FIG5A_HEADER_LIFT:.1f} pt")

    a1 = nbd._find_group_suffix(root, "Fig5_A_Fig5a1_sub_Fig5a1")
    if a1 is not None:
        add_speaker_icon(a1, *SPEAKER_ICON_POS)
        done.append(f"Speaker icon added at {SPEAKER_ICON_POS}")

    a2 = nbd._find_group_suffix(root, "Fig5_A_Fig5a2_sub_Fig5a2")
    if a2 is not None:
        add_lightbulb_icon(a2, *LIGHTBULB_ICON_POS)
        done.append(f"Lightbulb icon added at {LIGHTBULB_ICON_POS}")

    return done


def build_fig5_spec() -> nbd.FigureSpec:
    ac_left_x = LEFT_Y_AXIS - AC_X0 * SCALE      # 18.00
    ac_right_x = RIGHT_Y_AXIS - AC_X0 * SCALE    # 268.00
    b_left_x = LEFT_Y_AXIS - B_X0 * SCALE        # 35.00
    b_right_x = RIGHT_Y_AXIS - B_X0 * SCALE      # 285.00

    return nbd.FigureSpec(
        name="Fig5",
        source_folder="Fig5",
        rows=[
            nbd.RowSpec(
                panels=[
                    nbd.GridPanelSpec(
                        label="A",
                        files=["Fig5a1.svg", "Fig5a2.svg"],
                        cols=2,
                        scale=SCALE,
                        sub_x_offsets=[ac_left_x, ac_right_x],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=LABEL_X_LEFT,
                    ),
                ],
                vgap_after=-36.0,
                align_x="left",
            ),
            nbd.RowSpec(
                panels=[
                    nbd.GridPanelSpec(
                        label="B",
                        files=["Fig5b3.svg", "Fig5b8.svg"],
                        cols=2,
                        scale=SCALE,
                        sub_x_offsets=[b_left_x, b_right_x],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=LABEL_X_LEFT,
                    ),
                ],
                vgap_after=-48.0,
                align_x="left",
            ),
            nbd.RowSpec(
                panels=[
                    nbd.GridPanelSpec(
                        label="C",
                        files=["Fig5c1.svg", "Fig5c2.svg"],
                        cols=2,
                        scale=SCALE,
                        sub_x_offsets=[ac_left_x, ac_right_x],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=LABEL_X_LEFT,
                    ),
                ],
                vgap_after=-41.0,
                align_x="left",
            ),
            nbd.RowSpec(
                panels=[
                    nbd.GridPanelSpec(
                        label="D",
                        files=["Fig5d.svg"],
                        scale=SCALE,
                        top_pad=0.0,
                        x_override=ac_left_x,
                        label_x=LABEL_X_LEFT,
                    ),
                    nbd.GridPanelSpec(
                        label="E",
                        files=["Fig5e.svg"],
                        scale=SCALE,
                        top_pad=0.0,
                        x_override=ac_right_x,
                        label_x=LABEL_X_RIGHT,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    )


def tighten_gamma_kerning(root: ET.Element) -> List[str]:
    """Pull mwb_cmmi10 'γ' glyphs back so X-axis expansion doesn't widen 'low-γ' / 'high-γ'."""
    changes: List[str] = []
    # Panel B (horizontal labels at y=114): 'low-' (123) -> 'γ' (135), 'high-' (141) -> 'γ' (156)
    rx_b = TARGET_SPAN / (B_X1 - B_X0)
    for suffix in ("Fig5_B_Fig5b3_sub_Fig5b3", "Fig5_B_Fig5b8_sub_Fig5b8"):
        g = nbd._find_group_suffix(root, suffix)
        if g is None:
            continue
        for ox_pref, ox_gam in ((123.0, 135.0), (141.0, 156.0)):
            target_x = _map_x(ox_gam, B_X0, rx_b)
            pull = (ox_gam - ox_pref) * (rx_b - 1.0)
            for node in g.iter(_svg("g")):
                xy, rest = _parse_translate(node.get("transform", ""))
                if xy and not rest and abs(xy[1] - 114.0) < 0.5 and abs(xy[0] - target_x) < 0.8:
                    node.set("transform", f"translate({xy[0] - pull:.4f},{xy[1]:.4f})")
        changes.append(f"{suffix}: tightened 2 γ glyphs")

    # Panels D & E (rotated -45 labels): each 'mwb_cmmi10' γ immediately follows its Arial prefix
    rx_de = TARGET_SPAN / (DE_X1 - DE_X0)
    for suffix in ("Fig5_D_Fig5d_sub_Fig5d", "Fig5_E_Fig5e_sub_Fig5e"):
        g = nbd._find_group_suffix(root, suffix)
        if g is None:
            continue
        count = 0
        for parent in g.iter():
            children = list(parent)
            for i in range(1, len(children)):
                prev, cur = children[i - 1], children[i]
                if (
                    cur.tag == _svg("g")
                    and "mwb_cmmi10" in (cur.get("style") or "")
                    and "rotate(-45)" in (cur.get("transform") or "")
                    and "rotate(-45)" in (prev.get("transform") or "")
                ):
                    xy_p, _ = _parse_translate(prev.get("transform", ""))
                    xy_c, rest_c = _parse_translate(cur.get("transform", ""))
                    if xy_p and xy_c:
                        orig_dx = (xy_c[0] - xy_p[0]) / rx_de
                        pull = orig_dx * (rx_de - 1.0)
                        cur.set("transform", f"translate({xy_c[0] - pull:.4f},{xy_c[1]:.4f}) {rest_c}")
                        count += 1
        changes.append(f"{suffix}: tightened {count} γ glyphs")
    return changes


def build() -> Tuple[ET.Element, Dict]:
    spec = build_fig5_spec()
    root, meta = nbd.compose_standard_figure(spec)
    nbd.apply_postfixes("Fig5", root)

    # 1) Pure-vector X-axis expansion on B, D, E -> right border locks to A/C colorbar right edge
    expand_targets = [
        ("Fig5_B_Fig5b3_sub_Fig5b3", B_X0, B_X1),
        ("Fig5_B_Fig5b8_sub_Fig5b8", B_X0, B_X1),
        ("Fig5_D_Fig5d_sub_Fig5d", DE_X0, DE_X1),
        ("Fig5_E_Fig5e_sub_Fig5e", DE_X0, DE_X1),
    ]
    for suffix, x0, x1 in expand_targets:
        g = nbd._find_group_suffix(root, suffix)
        if g is not None:
            rx = expand_plot_x(g, x0, x1, TARGET_SPAN)
            print(f"[Fig5] expanded {suffix}: [{x0},{x1}] -> width {TARGET_SPAN:.2f} (rx={rx:.4f})")

    # 1b) Keep 'low-γ' and 'high-γ' kerning tight after X-axis expansion
    print("[Fig5] gamma kerning:", "; ".join(tighten_gamma_kerning(root)))

    # 2) Panel A titles & icons
    print("[Fig5] headers/icons:", "; ".join(patch_fig5a_headers_and_icons(root)))

    # 3) Panel B simplified titles ('Auditory Cortex' / 'Visual Cortex')
    print("[Fig5] Panel B titles:", "; ".join(replace_panel_b_titles(root)))

    # 4) Bold AC (Panel D) & VC (Panel E) x-axis tick labels
    print("[Fig5] bold ticks:", "; ".join(bold_target_tick_labels(root)))
    return root, meta


def main() -> int:
    DRAFTS_DIR.mkdir(parents=True, exist_ok=True)
    root, meta = build()

    # Save SVG & export 300-DPI PNG
    ET.ElementTree(root).write(OUT_SVG, encoding="utf-8", xml_declaration=True)
    subprocess.run(
        [
            nbd.INKSCAPE_BIN,
            str(OUT_SVG),
            "--export-type=png",
            f"--export-dpi={nbd.EXPORT_DPI}",
            "-o",
            str(OUT_PNG),
        ],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )

    print(
        f"[Fig5 draft] {meta['width_mm']:.2f} x {meta['height_mm']:.2f} mm "
        f"[within_240mm={meta['within_240mm']}] -> {OUT_SVG}, {OUT_PNG}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
