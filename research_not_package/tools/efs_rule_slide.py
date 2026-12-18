"""The EFS rule on toy reactions (figure 6) as native, editable PowerPoint shapes.

    python tools/efs_rule_slide.py [out.pptx]       (needs python-pptx)

Reaction squares are coloured by which list they score in: purple = loss of function, yellow = gain of function,
split on the diagonal = both (reversible). Every shape is editable; each row's reaction node is a group.
"""
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[2]
BG, INK, MUTED, DIM = "1C1D21", "EDEDED", "9A9AA0", "55555C"
UP, DOWN, LOF, GOF = "DB4A40", "4A90E2", "9B87F5", "E0A030"
FONT = "Calibri"
MET_R, RXN_S = 0.17, 0.38           # metabolite radius, reaction square side (inches)


def rgb(h):
    return RGBColor.from_string(h)


def label(shapes, x, y, w, txt, size, col, bold=False, italic=False, align="l", h=0.4, name=None):
    """Text box whose vertical centre is y; x is its left edge (align l), centre (c) or right edge (r)."""
    x0 = {"l": x, "c": x - w / 2, "r": x - w}[align]
    t = shapes.add_textbox(Inches(x0), Inches(y - h / 2), Inches(w), Inches(h))
    tf = t.text_frame
    tf.word_wrap, tf.vertical_anchor = True, MSO_ANCHOR.MIDDLE
    for side in ("margin_left", "margin_right", "margin_top", "margin_bottom"):
        setattr(tf, side, 0)
    for i, line in enumerate(txt.split("\n")):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = {"l": PP_ALIGN.LEFT, "c": PP_ALIGN.CENTER, "r": PP_ALIGN.RIGHT}[align]
        r = p.add_run(); r.text = line
        f = r.font
        f.name, f.size, f.bold, f.italic = FONT, Pt(size), bold, italic
        f.color.rgb = rgb(col)
    if name:
        t.name = name
    return t


def met(shapes, cx, cy, state, r=MET_R):
    """state: up, down, same (measured, unchanged), nm (not measured)."""
    s = shapes.add_shape(MSO_SHAPE.OVAL, Inches(cx - r), Inches(cy - r), Inches(2 * r), Inches(2 * r))
    s.shadow.inherit = False
    if state in ("up", "down"):
        s.fill.solid(); s.fill.fore_color.rgb = rgb(UP if state == "up" else DOWN)
        s.line.fill.background()
    else:
        s.fill.background()
        s.line.color.rgb = rgb(INK if state == "same" else MUTED)
        s.line.width = Pt(2.25 if state == "same" else 1.5)
        if state == "nm":
            s.line.dash_style = MSO_LINE_DASH_STYLE.DASH
    s.name = {"up": "increased", "down": "decreased", "same": "unchanged", "nm": "not measured"}[state]
    return s


def rxn(shapes, cx, cy, lof, gof, side=RXN_S):
    """Reaction square: purple (LoF), yellow (GoF), or split on the diagonal (both)."""
    x, y = Inches(cx - side / 2), Inches(cy - side / 2)
    if lof and gof:
        g = shapes.add_group_shape(); g.name = "reaction (both lists)"
        for col, rot in ((LOF, 0), (GOF, 180)):            # lower-left purple, upper-right yellow
            t = g.shapes.add_shape(MSO_SHAPE.RIGHT_TRIANGLE, x, y, Inches(side), Inches(side))
            t.rotation = rot
            t.fill.solid(); t.fill.fore_color.rgb = rgb(col)
            t.line.fill.background(); t.shadow.inherit = False
        return g
    s = shapes.add_shape(MSO_SHAPE.RECTANGLE, x, y, Inches(side), Inches(side))
    s.fill.solid(); s.fill.fore_color.rgb = rgb(LOF if lof else GOF if gof else MUTED)
    s.line.fill.background(); s.shadow.inherit = False
    s.name = "reaction (loss of function)" if lof else "reaction (gain of function)" if gof else "reaction"
    return s


def arrow(shapes, x1, y1, x2, y2, both=False, col=MUTED):
    c = shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
    c.line.color.rgb = rgb(col); c.line.width = Pt(1.75)
    ln = c.line._get_or_add_ln()
    for end in (("a:headEnd", "a:tailEnd") if both else ("a:tailEnd",)):
        e = etree.SubElement(ln, qn(end)); e.set("type", "triangle"); e.set("w", "med"); e.set("len", "med")
    return c


ROWS = [  # (label, substrate (state, value), products [(state, value)], reversible, magnitude, support, LoF, GoF, note)
    ("Both sides fit", ("up", "+2"), [("down", "−2")], False, "2", "2", "4", "0", "most support"),
    ("Substrate up only", ("up", "+2"), [("same", "0")], False, "2", "1", "2", "0", "same magnitude, less support"),
    ("Product down only", ("same", "0"), [("down", "−2")], False, "2", "1", "2", "0", "same magnitude, less support"),
    ("Reverse pattern", ("down", "−2"), [("up", "+2")], False, "2", "2", "0", "4", "overactive enzyme: other list"),
    ("Reversible reaction", ("up", "+2"), [("down", "−2")], True, "2", "2", "4", "4", "direction unknown: both lists"),
    ("Two products", ("up", "+2"), [("down", "−2"), ("down", "−2")], False, "2", "2", "4", "0",
     "side = mean of its products"),
    ("Two products, one\nnot measured", ("up", "+2"), [("down", "−2"), ("nm", "n/m")], False, "2", "2", "4", "0",
     "unmeasured product left out"),
]


def build(out):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = rgb(BG)
    s = slide.shapes

    label(s, 0.45, 0.5, 12.4, "Enzyme Function Score (EFS) = magnitude × support", 26, INK, bold=True, h=0.6,
          name="Title")
    label(s, 0.45, 1.05, 12.4, "magnitude = average |log2FC| of the sides that fit the pattern: how big the "
          "disturbance is.", 15, MUTED)
    label(s, 0.45, 1.42, 12.4, "support = number of sides that fit (substrate up, product down): how many "
          "measurements agree.", 15, MUTED)

    SX, RX, PX = 3.2, 4.15, 5.1                    # substrate, reaction, product centres
    MX, SPX, LX, GX, NX = 6.25, 7.15, 8.2, 9.15, 9.85
    label(s, (LX + GX) / 2, 1.95, 2.2, "EFS for", 14, MUTED, align="c")
    label(s, MX, 2.3, 1.2, "magnitude", 14, INK, bold=True, align="c")
    label(s, SPX, 2.3, 1.0, "support", 14, INK, bold=True, align="c")
    label(s, LX, 2.3, 1.0, "loss of\nfunction", 14, INK, bold=True, align="c", h=0.55)
    label(s, GX, 2.3, 1.0, "gain of\nfunction", 14, INK, bold=True, align="c", h=0.55)

    y = 2.88
    for lab, (s_st, s_v), prods, rv, mag, sup, lof, gof, note in ROWS:
        g = s.add_group_shape(); g.name = lab.replace("\n", " ")
        gs = g.shapes
        label(gs, 0.45, y, 2.3, lab, 16, INK, h=0.55)
        met(gs, SX, y, s_st)
        label(gs, SX - MET_R - 0.08, y, 0.4, s_v, 13, MUTED, align="r")
        arrow(gs, SX + MET_R + 0.04, y, RX - RXN_S / 2 - 0.04, y, both=rv)
        rxn(gs, RX, y, lof != "0", gof != "0")
        if len(prods) == 1:
            arrow(gs, RX + RXN_S / 2 + 0.04, y, PX - MET_R - 0.04, y, both=rv)
            met(gs, PX, y, prods[0][0])
            label(gs, PX + MET_R + 0.08, y, 0.4, prods[0][1], 13, MUTED)
        else:
            for (st_, v_), dy in zip(prods, (-0.16, 0.16)):
                arrow(gs, RX + RXN_S / 2 + 0.04, y, PX - 0.14, y + dy)
                met(gs, PX, y + dy, st_, r=0.11)
                label(gs, PX + 0.19, y + dy, 0.4, v_, 11.5, MUTED, h=0.3)
        label(gs, MX, y, 0.5, mag, 20, INK, align="c")
        label(gs, (MX + SPX) / 2, y, 0.3, "×", 18, MUTED, align="c")
        label(gs, SPX, y, 0.5, sup, 20, INK, align="c")
        label(gs, (SPX + LX) / 2, y, 0.3, "=", 18, MUTED, align="c")
        for xc, val, col in ((LX, lof, LOF), (GX, gof, GOF)):
            on = val != "0"
            label(gs, xc, y, 0.5, val, 22 if on else 18, col if on else DIM, bold=on, align="c")
        label(gs, NX, y, 3.3, note, 14, MUTED, italic=True)
        y += 0.58

    g = s.add_group_shape(); g.name = "Legend"
    gs = g.shapes
    x, ly = 0.6, 7.1
    for st, lab in (("up", "increased"), ("down", "decreased"), ("same", "unchanged"), ("nm", "not measured")):
        met(gs, x, ly, st, r=0.12); label(gs, x + 0.22, ly, 1.3, lab, 13, MUTED); x += 1.55
    for lo, go, lab in ((True, False, "loss of function"), (False, True, "gain of function"),
                        (True, True, "both")):
        rxn(gs, x, ly, lo, go, side=0.26); label(gs, x + 0.22, ly, 1.4, lab, 13, MUTED); x += 1.6 if go and lo \
            else 1.75
    prs.save(out)
    print("wrote", out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/6_efs_rule_slide.pptx")
