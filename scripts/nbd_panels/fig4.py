#!/usr/bin/env python3
"""
compose_fig4_draft.py
=====================
Draft pure-vector SVG composer for Fig4 (ERSP) — Neurobiology of Disease (190.00 mm).

Changes vs scripts/compose_figure_NBD.py (without modifying shared files):
1. Pure-vector black Stimulus Type Icons placed to the left of each stimulus bar
   above the top plot border in Row A:
   - Fig4a1 (Sound): Speaker icon (trapezoid cone + rectangle base + 2 curved arcs)
   - Fig4a2 (Light): Lightbulb icon (circle bulb + horizontal base lines + 5 rays)
2. Adaptive text contrast rule ("dark background -> white, yellow/light -> black"):
   - Fig4a1 left `p = 0.050` (over dark purple-blue contour, lum ~62) -> #ffffff
     (and nudged slightly right to sit cleanly inside the dashed contour).
   - Fig4a1 right `p = 0.050` (placed at translate(150.5, 38.5) matching
     Fig4_combined.svg, over light green-cyan background) -> #000000.
   - Fig4c1 all 7 asterisks (`*`) evaluated against embedded heatmap PNG luminance;
     all 7 sit on dark blue/purple cells (lum 58.4–110.7 < 128) -> #ffffff.
3. Exact Y-axis & plot-frame alignment across all 3 rows (A, B, C) and both columns.

Outputs:
- Figures_NBD/drafts/Fig4_draft.svg
- Figures_NBD/drafts/Fig4_draft_preview.png (300 DPI via Inkscape)
"""

from __future__ import annotations

import base64
import re
import struct
import subprocess
import sys
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path
from typing import Tuple

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "scripts"))

import compose_figure_NBD as base  # noqa: E402

SVG_NS = base.SVG_NS
DRAFTS_DIR = PROJECT_ROOT / "Figures_NBD" / "drafts"
OUT_SVG = DRAFTS_DIR / "Fig4_draft.svg"
OUT_PNG = DRAFTS_DIR / "Fig4_draft_preview.png"


# =============================================================================
# PNG LUMINANCE SAMPLER (stdlib only, no PIL required)
# =============================================================================
def decode_png_rgb(data: bytes) -> Tuple[int, int, int, bytearray]:
    assert data[:8] == b"\x89PNG\r\n\x1a\n"
    pos = 8
    idat = bytearray()
    w = h = bd = ct = 0
    while pos < len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        chunk = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"IHDR":
            w, h, bd, ct = struct.unpack(">IIBB", chunk[:10])
        elif ctype == b"IDAT":
            idat.extend(chunk)
        elif ctype == b"IEND":
            break
    raw = zlib.decompress(bytes(idat))
    bpp = {2: 3, 6: 4, 0: 1, 4: 2}[ct]
    stride = w * bpp
    out = bytearray(h * stride)
    for y in range(h):
        ftype = raw[y * (stride + 1)]
        row = bytearray(raw[y * (stride + 1) + 1 : (y + 1) * (stride + 1)])
        if ftype == 1:
            for i in range(bpp, stride):
                row[i] = (row[i] + row[i - bpp]) & 0xFF
        elif ftype == 2 and y > 0:
            prev = out[(y - 1) * stride : y * stride]
            for i in range(stride):
                row[i] = (row[i] + prev[i]) & 0xFF
        elif ftype == 3:
            prev = out[(y - 1) * stride : y * stride] if y > 0 else bytes(stride)
            for i in range(stride):
                a = row[i - bpp] if i >= bpp else 0
                b = prev[i]
                row[i] = (row[i] + ((a + b) >> 1)) & 0xFF
        elif ftype == 4:
            prev = out[(y - 1) * stride : y * stride] if y > 0 else bytes(stride)
            for i in range(stride):
                a = row[i - bpp] if i >= bpp else 0
                b = prev[i]
                c = prev[i - bpp] if i >= bpp else 0
                p = a + b - c
                pa, pb, pc = abs(p - a), abs(p - b), abs(p - c)
                pr = a if (pa <= pb and pa <= pc) else (b if pb <= pc else c)
                row[i] = (row[i] + pr) & 0xFF
        out[y * stride : (y + 1) * stride] = row
    return w, h, bpp, out


def sample_avg_luminance(
    group: ET.Element,
    tx: float,
    ty: float,
    box_x0: float = 54.0,
    box_y0: float = 28.0,
    box_w: float = 130.5,
    box_h: float = 113.5,
    rx: float = 4.0,
    ry: float = 4.0,
) -> Tuple[Tuple[float, float, float], float]:
    for el in group.iter():
        if el.tag.split("}")[-1] == "image":
            iw = float(el.attrib.get("width", "0"))
            if iw > 100:
                href = el.attrib.get("{http://www.w3.org/1999/xlink}href") or el.attrib.get("href") or ""
                w, h, bpp, buf = decode_png_rgb(base64.b64decode(href.split(",", 1)[1]))
                px0 = max(0, int((tx - rx - box_x0) / box_w * w))
                px1 = min(w - 1, int((tx + rx - box_x0) / box_w * w))
                py0 = max(0, int((ty - ry - box_y0) / box_h * h))
                py1 = min(h - 1, int((ty + ry - box_y0) / box_h * h))
                rs = gs = bs = n = 0
                for y in range(py0, py1 + 1):
                    for x in range(px0, px1 + 1):
                        idx = (y * w + x) * bpp
                        rs += buf[idx]
                        gs += buf[idx + 1]
                        bs += buf[idx + 2]
                        n += 1
                r, g, b = rs / n, gs / n, bs / n
                lum = 0.2126 * r + 0.7152 * g + 0.0722 * b
                return (round(r, 1), round(g, 1), round(b, 1)), round(lum, 1)
    raise RuntimeError("Could not locate plot <image> for luminance sampling")


# =============================================================================
# PURE-VECTOR STIMULUS ICONS (exact geometry matched with Fig3 & Fig5)
# =============================================================================
def add_speaker_icon(parent: ET.Element, x_left: float, y_center: float, icon_id: str = "icon_sound_speaker") -> None:
    """Solid black vector Speaker icon matching Fig3/Fig5 (stroke-width 0.8 pt)."""
    g = ET.SubElement(
        parent,
        f"{{{SVG_NS}}}g",
        {
            "id": icon_id,
            "transform": f"translate({x_left:.2f}, {y_center:.2f})",
            "fill": "none",
            "stroke": "#000000",
            "stroke-width": "0.80",
            "stroke-linecap": "round",
            "stroke-linejoin": "round",
        },
    )
    # Small rectangular magnet/base (solid black)
    ET.SubElement(
        g,
        f"{{{SVG_NS}}}rect",
        {
            "x": "0.0",
            "y": "-1.5",
            "width": "2.0",
            "height": "3.0",
            "fill": "#000000",
            "stroke": "#000000",
            "stroke-width": "0.4",
        },
    )
    # Trapezoid speaker cone (solid black)
    ET.SubElement(
        g,
        f"{{{SVG_NS}}}polygon",
        {
            "points": "2.0,-1.5 5.1,-3.6 5.1,3.6 2.0,1.5",
            "fill": "#000000",
            "stroke": "#000000",
            "stroke-width": "0.4",
        },
    )
    # Two curved sound-wave arcs
    ET.SubElement(g, f"{{{SVG_NS}}}path", {"d": "M 6.5 -1.9 A 2.5 2.5 0 0 1 6.5 1.9"})
    ET.SubElement(g, f"{{{SVG_NS}}}path", {"d": "M 8.1 -3.1 A 4.1 4.1 0 0 1 8.1 3.1"})


def add_lightbulb_icon(parent: ET.Element, x_center: float, y_center: float, icon_id: str = "icon_light_bulb") -> None:
    """Crisp black vector Lightbulb icon matching Fig3/Fig5 (stroke-width 0.8 pt)."""
    import math

    g = ET.SubElement(
        parent,
        f"{{{SVG_NS}}}g",
        {
            "id": icon_id,
            "transform": f"translate({x_center:.2f}, {y_center:.2f})",
            "fill": "none",
            "stroke": "#000000",
            "stroke-width": "0.80",
            "stroke-linecap": "round",
            "stroke-linejoin": "round",
        },
    )
    # Bulb circle
    ET.SubElement(g, f"{{{SVG_NS}}}circle", {"cx": "0.0", "cy": "-0.3", "r": "2.35", "fill": "none"})
    # Two short horizontal screw-base lines below bulb
    ET.SubElement(g, f"{{{SVG_NS}}}line", {"x1": "-1.25", "y1": "2.9", "x2": "1.25", "y2": "2.9"})
    ET.SubElement(g, f"{{{SVG_NS}}}line", {"x1": "-0.85", "y1": "4.0", "x2": "0.85", "y2": "4.0"})
    # Five short radiating rays around upper half (-160, -125, -90, -55, -20 deg)
    r_in, r_out = 3.45, 4.75
    for deg in (-160, -125, -90, -55, -20):
        rad = math.radians(deg)
        x1 = r_in * math.cos(rad)
        y1 = -0.3 + r_in * math.sin(rad)
        x2 = r_out * math.cos(rad)
        y2 = -0.3 + r_out * math.sin(rad)
        ET.SubElement(
            g,
            f"{{{SVG_NS}}}line",
            {"x1": f"{x1:.2f}", "y1": f"{y1:.2f}", "x2": f"{x2:.2f}", "y2": f"{y2:.2f}"},
        )


def replace_title_group(g: ET.Element, target_y_max: float, new_text: str, cx: float, y: float, font_size: float) -> None:
    """Replace a MATLAB-outlined bold title group with crisp Arial Bold SVG <text>."""
    for parent in g.iter():
        for ch in list(parent):
            if ch.tag.split("}")[-1] != "g":
                continue
            tr = ch.attrib.get("transform", "")
            st = ch.attrib.get("style", "")
            if "font-weight:bold" not in st:
                continue
            m = re.match(r"translate\(([0-9.-]+),([0-9.-]+)\)$", tr)
            if not m:
                continue
            ty = float(m.group(2))
            if ty < target_y_max:
                parent.remove(ch)
                t = ET.SubElement(
                    parent,
                    f"{{{SVG_NS}}}text",
                    {
                        "x": f"{cx:.2f}",
                        "y": f"{y:.2f}",
                        "text-anchor": "middle",
                        "font-family": "Arial, Helvetica, sans-serif",
                        "font-size": f"{font_size:.1f}",
                        "font-weight": "bold",
                        "fill": "#000000",
                        "style": "stroke:none;",
                    },
                )
                t.text = new_text
                print(f"  title -> '{new_text}' at ({cx:.2f}, {y:.2f}, {font_size:.1f} pt)")
                return


def lift_panel_a_headers(g: ET.Element, dy: float = 4.0) -> None:
    """Lift MATLAB-outlined title (y~10) and subtitle (y~19) upward for icon clearance."""
    for el in g.iter():
        if el.tag.split("}")[-1] != "g":
            continue
        tr = el.attrib.get("transform", "")
        m = re.match(r"translate\(([0-9.-]+),([0-9.-]+)\)$", tr)
        if not m:
            continue
        tx, ty = float(m.group(1)), float(m.group(2))
        if ty <= 21.0 and 40.0 <= tx <= 120.0:
            new_ty = ty - dy
            el.attrib["transform"] = f"translate({tx:g},{new_ty:g})"
            print(f"  lifted header/subtitle: ({tx:g},{ty:g}) -> ({tx:g},{new_ty:g})")


# =============================================================================
# ADAPTIVE TEXT CONTRAST POST-PROCESSING
# =============================================================================
def set_group_fill(g: ET.Element, color: str) -> None:
    st = g.attrib.get("style", "")
    # Remove any existing fill: declaration in style string
    st = re.sub(r"fill\s*:\s*[^;]+;?", "", st).strip()
    g.attrib["style"] = f"{st} fill:{color};" if st else f"fill:{color};"
    g.attrib["fill"] = color
    for ch in g.iter():
        if ch is not g and ch.tag.split("}")[-1] == "path":
            cst = ch.attrib.get("style", "")
            cst = re.sub(r"fill\s*:\s*[^;]+;?", "", cst).strip()
            ch.attrib["style"] = f"{cst} fill:{color};" if cst else f"fill:{color};"
            ch.attrib["fill"] = color


def postprocess_fig4a1(g: ET.Element) -> None:
    """Apply adaptive contrast to p=0.050 labels, dashed contours, and Speaker icon."""
    print("Post-processing Fig4a1 (Sound ERSP TF map):")
    # Restore dashed contour lines matching Fig4_combined.svg (stroke-dasharray="4,3")
    for el in g.iter():
        if el.tag.split("}")[-1] == "path":
            st = el.attrib.get("style", "")
            d_len = len(el.attrib.get("d", ""))
            if "fill:none; fill-rule:evenodd;" in st and d_len > 500:
                el.attrib["stroke-dasharray"] = "4,3"
                print(f"  contour path (d_len={d_len}) -> stroke-dasharray='4,3'")

    for el in g.iter():
        if el.tag.split("}")[-1] != "g":
            continue
        tr = el.attrib.get("transform", "")
        m = re.match(r"translate\(([0-9.-]+),([0-9.-]+)\)$", tr)
        if not m:
            continue
        tx, ty = float(m.group(1)), float(m.group(2))
        if not (54.0 <= tx <= 185.0 and 28.0 <= ty <= 142.0):
            continue
        # Left p=0.050 sits over dark purple-blue contour
        if tx < 130.0:
            # Slight nudge right so 'p' doesn't overlap the left dashed contour line
            new_tx, new_ty = 112.0, 35.8
            el.attrib["transform"] = f"translate({new_tx:.4f},{new_ty:.4f})"
            rgb, lum = sample_avg_luminance(g, new_tx, new_ty - 3.5, rx=10.0, ry=2.5)
            color = "#ffffff" if lum < 128.0 else "#000000"
            set_group_fill(el, color)
            print(f"  left  p=0.050 -> ({new_tx:.1f}, {new_ty:.1f}) bg RGB={rgb} lum={lum} -> {color}")
        # Right p=0.050: match clean Fig4_combined.svg placement (left of dashed line)
        else:
            new_tx, new_ty = 150.5, 38.5
            el.attrib["transform"] = f"translate({new_tx:.4f},{new_ty:.4f})"
            rgb, lum = sample_avg_luminance(g, new_tx, new_ty - 3.5, rx=10.0, ry=2.5)
            color = "#ffffff" if lum < 128.0 else "#000000"
            set_group_fill(el, color)
            print(f"  right p=0.050 -> ({new_tx:.1f}, {new_ty:.1f}) bg RGB={rgb} lum={lum} -> {color}")

    # Lift headers/subtitles by 4.0 pt for clean breathing room above Speaker icon
    lift_panel_a_headers(g, dy=4.0)
    # Replace main title with clean 'Auditory Cortex' (Speaker icon denotes auditory stim)
    replace_title_group(g, target_y_max=10.0, new_text="Auditory Cortex", cx=119.25, y=6.0, font_size=7.7)
    # Solid black Speaker icon matching Fig3/Fig5 (left of Sound stim bar 83.16..97.60, y=24.53)
    add_speaker_icon(g, x_left=71.5, y_center=22.8, icon_id="icon_sound_speaker")


def postprocess_fig4a2(g: ET.Element) -> None:
    """Lift headers/subtitles, simplify title, and add Lightbulb icon matching Fig3/Fig5."""
    print("Post-processing Fig4a2 (Light ERSP TF map):")
    lift_panel_a_headers(g, dy=4.0)
    replace_title_group(g, target_y_max=10.0, new_text="Visual Cortex", cx=119.25, y=6.0, font_size=7.7)
    add_lightbulb_icon(g, x_center=74.8, y_center=22.8, icon_id="icon_light_bulb")


def postprocess_fig4b(g: ET.Element, title_text: str) -> None:
    """Replace 'AC'/'VC' title with 'Auditory Cortex'/'Visual Cortex' matching Panel A."""
    print(f"Post-processing Fig4b ({title_text}):")
    replace_title_group(g, target_y_max=20.0, new_text=title_text, cx=100.75, y=13.5, font_size=7.5)


def postprocess_fig4c_heatmap(g: ET.Element, label: str) -> None:
    """Apply adaptive white/black contrast to any asterisks/text inside heatmap cells."""
    print(f"Post-processing {label} (t-map heatmap):")
    count = 0
    for el in g.iter():
        if el.tag.split("}")[-1] != "g":
            continue
        tr = el.attrib.get("transform", "")
        m = re.match(r"translate\(([0-9.-]+),([0-9.-]+)\)$", tr)
        if not m:
            continue
        tx, ty = float(m.group(1)), float(m.group(2))
        if not (54.0 <= tx <= 185.0 and 28.0 <= ty <= 142.0):
            continue
        rgb, lum = sample_avg_luminance(g, tx, ty, rx=4.0, ry=4.0)
        color = "#ffffff" if lum < 128.0 else "#000000"
        set_group_fill(el, color)
        count += 1
        print(f"  asterisk at ({tx:.1f}, {ty:.1f}) bg RGB={rgb} lum={lum} -> {color}")
    if count == 0:
        print("  (no inner labels/asterisks)")


# =============================================================================
# COMPOSITION (4 rows A-E, strictly mirrored to scripts/nbd_panels/fig5.py)
# =============================================================================
def _bold_fig4_target_tick_labels(root: ET.Element, fig5_mod) -> list[str]:
    """Replace 'AC' (Panel D) and 'VC' (Panel E) Batik path prefixes with Arial Bold <text>."""
    changes: list[str] = []
    specs = [
        ("Fig4_D_Fig4d_sub_Fig4d", "AC", [(112.0, 166.0, 3), (126.0, 168.0, 3)]),
        ("Fig4_E_Fig4e_sub_Fig4e", "VC", [(144.0, 166.0, 2), (158.0, 168.0, 2)]),
    ]
    rx = fig5_mod.TARGET_SPAN / (fig5_mod.DE_X1 - fig5_mod.DE_X0)
    for suffix, label_txt, targets in specs:
        panel_g = base._find_group_suffix(root, suffix)
        if panel_g is None:
            continue
        for orig_x, orig_y, n_prefix in targets:
            exp_x = fig5_mod._map_x(orig_x, fig5_mod.DE_X0, rx)
            best_g = None
            best_err = 999.0
            for g in panel_g.iter(base._svg("g")):
                tr = g.get("transform", "")
                if "rotate(-45)" not in tr:
                    continue
                xy, _ = fig5_mod._parse_translate(tr)
                if xy and abs(xy[1] - orig_y) < 0.5:
                    err = abs(xy[0] - exp_x)
                    if err < best_err and err < 1.5:
                        best_err = err
                        best_g = g
            if best_g is None:
                continue
            paths = [c for c in list(best_g) if c.tag == base._svg("path")]
            if not paths:
                continue
            orig_path = paths[0]
            sps = fig5_mod._split_subpaths(orig_path.get("d", ""))
            if len(sps) <= n_prefix:
                continue
            orig_path.set("d", " ".join(sps[n_prefix:]))
            bold_el = ET.Element(
                base._svg("text"),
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


def _tighten_fig4_gamma_kerning(root: ET.Element, fig5_mod) -> list[str]:
    """Pull mwb_cmmi10 'γ' glyphs back so X-axis expansion doesn't widen 'low-γ' / 'high-γ'."""
    changes: list[str] = []
    rx_b = fig5_mod.TARGET_SPAN / (fig5_mod.B_X1 - fig5_mod.B_X0)
    for suffix in ("Fig4_B_Fig4b3_sub_Fig4b3", "Fig4_B_Fig4b8_sub_Fig4b8"):
        g = base._find_group_suffix(root, suffix)
        if g is None:
            continue
        for ox_pref, ox_gam in ((123.0, 135.0), (141.0, 156.0)):
            target_x = fig5_mod._map_x(ox_gam, fig5_mod.B_X0, rx_b)
            pull = (ox_gam - ox_pref) * (rx_b - 1.0)
            for node in g.iter(base._svg("g")):
                xy, rest = fig5_mod._parse_translate(node.get("transform", ""))
                if xy and not rest and abs(xy[1] - 114.0) < 0.5 and abs(xy[0] - target_x) < 0.8:
                    node.set("transform", f"translate({xy[0] - pull:.4f},{xy[1]:.4f})")
        changes.append(f"{suffix}: tightened 2 γ glyphs")

    rx_de = fig5_mod.TARGET_SPAN / (fig5_mod.DE_X1 - fig5_mod.DE_X0)
    for suffix in ("Fig4_D_Fig4d_sub_Fig4d", "Fig4_E_Fig4e_sub_Fig4e"):
        g = base._find_group_suffix(root, suffix)
        if g is None:
            continue
        count = 0
        for parent in g.iter():
            children = list(parent)
            for i in range(1, len(children)):
                prev, cur = children[i - 1], children[i]
                if (
                    cur.tag == base._svg("g")
                    and "mwb_cmmi10" in (cur.get("style") or "")
                    and "rotate(-45)" in (cur.get("transform") or "")
                    and "rotate(-45)" in (prev.get("transform") or "")
                ):
                    xy_p, _ = fig5_mod._parse_translate(prev.get("transform", ""))
                    xy_c, rest_c = fig5_mod._parse_translate(cur.get("transform", ""))
                    if xy_p and xy_c:
                        orig_dx = (xy_c[0] - xy_p[0]) / rx_de
                        pull = orig_dx * (rx_de - 1.0)
                        cur.set("transform", f"translate({xy_c[0] - pull:.4f},{xy_c[1]:.4f}) {rest_c}")
                        count += 1
        changes.append(f"{suffix}: tightened {count} γ glyphs")
    return changes


def _replace_fig4b_title_centered(g: ET.Element, title_text: str, fig5_mod) -> None:
    """Replace 'AC'/'VC' title in Panel B centered over expanded TARGET_SPAN."""
    center_x = fig5_mod.B_X0 + fig5_mod.TARGET_SPAN / 2.0
    for parent in list(g.iter()):
        for ch in list(parent):
            tr = ch.get("transform", "")
            xy, rest = fig5_mod._parse_translate(tr)
            if xy and not rest and abs(xy[1] - 15.5625) < 0.5:
                parent.remove(ch)
    t_el = ET.SubElement(
        g,
        base._svg("text"),
        {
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
    t_el.text = title_text
    print(f"  Panel B title -> '{title_text}' at cx={center_x:.2f}")


def build_fig4_draft(*, write_outputs: bool = False) -> Tuple[ET.Element, dict]:
    from nbd_panels import fig5 as fig5_mod

    DRAFTS_DIR.mkdir(parents=True, exist_ok=True)

    # Mirror Fig5 exact 4-row layout geometry (190.00 mm wide, ~239 mm tall <= 240 mm):
    # - All 4 rows strictly locked to identical left Y-axis & right border:
    #     Left  col: Y-axis = 58.00 pt | right border = 58.00 + 144.5 * 1.14 = 222.73 pt
    #     Right col: Y-axis = 318.00 pt | right border = 318.00 + 144.5 * 1.14 = 482.73 pt
    scale = fig5_mod.SCALE
    ac_left_x = fig5_mod.LEFT_Y_AXIS - fig5_mod.AC_X0 * scale
    ac_right_x = fig5_mod.RIGHT_Y_AXIS - fig5_mod.AC_X0 * scale
    b_left_x = fig5_mod.LEFT_Y_AXIS - fig5_mod.B_X0 * scale
    b_right_x = fig5_mod.RIGHT_Y_AXIS - fig5_mod.B_X0 * scale
    label_x_left = fig5_mod.LABEL_X_LEFT
    label_x_right = fig5_mod.LABEL_X_RIGHT

    spec = base.FigureSpec(
        name="Fig4",
        source_folder="Fig4",
        rows=[
            base.RowSpec(
                panels=[
                    base.GridPanelSpec(
                        label="A",
                        files=["Fig4a1.svg", "Fig4a2.svg"],
                        cols=2,
                        scale=scale,
                        sub_x_offsets=[ac_left_x, ac_right_x],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=label_x_left,
                    ),
                ],
                vgap_after=-36.0,
                align_x="left",
            ),
            base.RowSpec(
                panels=[
                    base.GridPanelSpec(
                        label="B",
                        files=["Fig4b3.svg", "Fig4b8.svg"],
                        cols=2,
                        scale=scale,
                        sub_x_offsets=[b_left_x, b_right_x],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=label_x_left,
                    ),
                ],
                vgap_after=-48.0,
                align_x="left",
            ),
            base.RowSpec(
                panels=[
                    base.GridPanelSpec(
                        label="C",
                        files=["Fig4c1.svg", "Fig4c2.svg"],
                        cols=2,
                        scale=scale,
                        sub_x_offsets=[ac_left_x, ac_right_x],
                        top_pad=0.0,
                        x_override=0.0,
                        label_x=label_x_left,
                    ),
                ],
                vgap_after=-41.0,
                align_x="left",
            ),
            base.RowSpec(
                panels=[
                    base.GridPanelSpec(
                        label="D",
                        files=["Fig4d.svg"],
                        scale=scale,
                        top_pad=0.0,
                        x_override=ac_left_x,
                        label_x=label_x_left,
                    ),
                    base.GridPanelSpec(
                        label="E",
                        files=["Fig4e.svg"],
                        scale=scale,
                        top_pad=0.0,
                        x_override=ac_right_x,
                        label_x=label_x_right,
                    ),
                ],
                hgap=0.0,
                vgap_after=0.0,
                align_x="left",
            ),
        ],
    )

    svg_root, meta = base.compose_standard_figure(spec)

    # 1) Targeted pure-vector post-processing on A (icons, dashed contours, adaptive contrast) & C (asterisks)
    for el in svg_root.iter():
        eid = el.attrib.get("id", "")
        if eid == "Fig4_A_Fig4a1_sub_Fig4a1":
            postprocess_fig4a1(el)
        elif eid == "Fig4_A_Fig4a2_sub_Fig4a2":
            postprocess_fig4a2(el)
        elif eid == "Fig4_C_Fig4c1_sub_Fig4c1":
            postprocess_fig4c_heatmap(el, "Fig4c1")
        elif eid == "Fig4_C_Fig4c2_sub_Fig4c2":
            postprocess_fig4c_heatmap(el, "Fig4c2")

    # 2) Pure-vector X-axis expansion on B, D, E -> right border locks to A/C colorbar right edge
    expand_targets = [
        ("Fig4_B_Fig4b3_sub_Fig4b3", fig5_mod.B_X0, fig5_mod.B_X1),
        ("Fig4_B_Fig4b8_sub_Fig4b8", fig5_mod.B_X0, fig5_mod.B_X1),
        ("Fig4_D_Fig4d_sub_Fig4d", fig5_mod.DE_X0, fig5_mod.DE_X1),
        ("Fig4_E_Fig4e_sub_Fig4e", fig5_mod.DE_X0, fig5_mod.DE_X1),
    ]
    for suffix, x0, x1 in expand_targets:
        g = base._find_group_suffix(svg_root, suffix)
        if g is not None:
            rx = fig5_mod.expand_plot_x(g, x0, x1, fig5_mod.TARGET_SPAN)
            print(f"[Fig4] expanded {suffix}: [{x0},{x1}] -> width {fig5_mod.TARGET_SPAN:.2f} (rx={rx:.4f})")

    # 2b) Keep 'low-γ' and 'high-γ' kerning tight after X-axis expansion
    print("[Fig4] gamma kerning:", "; ".join(_tighten_fig4_gamma_kerning(svg_root, fig5_mod)))

    # 3) Panel B simplified titles centered over expanded plot width
    for suffix, title_txt in (
        ("Fig4_B_Fig4b3_sub_Fig4b3", "Auditory Cortex"),
        ("Fig4_B_Fig4b8_sub_Fig4b8", "Visual Cortex"),
    ):
        g = base._find_group_suffix(svg_root, suffix)
        if g is not None:
            _replace_fig4b_title_centered(g, title_txt, fig5_mod)

    # 4) Bold AC (Panel D) & VC (Panel E) x-axis tick labels
    print("[Fig4] bold ticks:", "; ".join(_bold_fig4_target_tick_labels(svg_root, fig5_mod)))

    # Verify strict column Y-axis & right plot-frame alignment across all 4 rows
    print("\nAlignment verification (canvas pt):")
    print(f"  Row A left  Y-axis: {fig5_mod.LEFT_Y_AXIS:.2f} | right border: {fig5_mod.LEFT_Y_AXIS + fig5_mod.TARGET_SPAN * scale:.2f}")
    print(f"  Row B left  Y-axis: {b_left_x + fig5_mod.B_X0 * scale:.2f} | right border: {b_left_x + (fig5_mod.B_X0 + fig5_mod.TARGET_SPAN) * scale:.2f}")
    print(f"  Row C left  Y-axis: {fig5_mod.LEFT_Y_AXIS:.2f} | right border: {fig5_mod.LEFT_Y_AXIS + fig5_mod.TARGET_SPAN * scale:.2f}")
    print(f"  Row D left  Y-axis: {fig5_mod.LEFT_Y_AXIS:.2f} | right border: {fig5_mod.LEFT_Y_AXIS + fig5_mod.TARGET_SPAN * scale:.2f}")
    print(f"  Row A right Y-axis: {fig5_mod.RIGHT_Y_AXIS:.2f} | right border: {fig5_mod.RIGHT_Y_AXIS + fig5_mod.TARGET_SPAN * scale:.2f}")
    print(f"  Row B right Y-axis: {b_right_x + fig5_mod.B_X0 * scale:.2f} | right border: {b_right_x + (fig5_mod.B_X0 + fig5_mod.TARGET_SPAN) * scale:.2f}")
    print(f"  Row C right Y-axis: {fig5_mod.RIGHT_Y_AXIS:.2f} | right border: {fig5_mod.RIGHT_Y_AXIS + fig5_mod.TARGET_SPAN * scale:.2f}")
    print(f"  Row E right Y-axis: {fig5_mod.RIGHT_Y_AXIS:.2f} | right border: {fig5_mod.RIGHT_Y_AXIS + fig5_mod.TARGET_SPAN * scale:.2f}")

    if write_outputs:
        ET.indent(svg_root, space="  ")
        ET.ElementTree(svg_root).write(OUT_SVG, encoding="utf-8", xml_declaration=True)
        print(f"\nWrote SVG: {OUT_SVG} ({meta['width_mm']:.2f} mm x {meta['height_mm']:.2f} mm, within_240mm={meta['within_240mm']})")
        subprocess.run(
            [
                base.INKSCAPE_BIN,
                str(OUT_SVG),
                "--export-type=png",
                "--export-dpi=300",
                "-o",
                str(OUT_PNG),
            ],
            check=True,
        )
        print(f"Rendered 300-DPI PNG: {OUT_PNG}")

    return svg_root, meta


def build() -> Tuple[ET.Element, dict]:
    return build_fig4_draft(write_outputs=False)


if __name__ == "__main__":
    build_fig4_draft(write_outputs=True)
