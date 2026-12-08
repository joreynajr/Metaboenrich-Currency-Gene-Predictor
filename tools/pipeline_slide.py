"""Pipeline slide as native, editable PowerPoint shapes, in three phases revealed on click.

    python tools/pipeline_slide.py [out.pptx]       (needs python-pptx)

Phase 1 (shown at start): metabolomics + network -> map changes.
Phase 2 (click 1): Enzyme Function Score (EFS) and the steered absorbing walk, each giving its own gene ranking;
                   the EFS also steers the walk.
Phase 3 (click 2): the two rankings combined into the final gene ranking.
Each phase is one group (named "Phase 1".."Phase 3" in the Selection Pane) with a fade-in on click.
No parameters on the slide; they are introduced on later slides.
"""
import re
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

ROOT = Path(__file__).resolve().parents[1]
BG, PANEL, BAND, BAND_LINE = "1C1D21", "26272D", "222328", "3A3B42"
INK, MUTED, EFS, WALK = "EDEDED", "9A9AA0", "9B87F5", "F2B33D"
FONT = "Calibri"


def rgb(h):
    return RGBColor.from_string(h)


def text(frame, lines, anchor=MSO_ANCHOR.MIDDLE):
    """lines: [(text, size, colour, bold, italic)]."""
    frame.word_wrap = True
    frame.vertical_anchor = anchor
    for side in ("margin_left", "margin_right", "margin_top", "margin_bottom"):
        setattr(frame, side, Inches(0.08))
    for i, (t, size, col, bold, ital) in enumerate(lines):
        p = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        p.alignment = PP_ALIGN.CENTER
        if i:
            p.space_before = Pt(4)
        r = p.add_run()
        r.text = t
        f = r.font
        f.name, f.size, f.bold, f.italic = FONT, Pt(size), bold, ital
        f.color.rgb = rgb(col)


def box(shapes, x, y, w, h, title, body=None, edge=INK, lw=2.0, name=None):
    s = shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h))
    s.adjustments[0] = 0.08
    s.fill.solid(); s.fill.fore_color.rgb = rgb(PANEL)
    s.line.color.rgb = rgb(edge); s.line.width = Pt(lw)
    s.shadow.inherit = False
    lines = [(title, 16, INK, True, False)]
    if body:
        lines.append((body, 12.5, MUTED, False, False))
    text(s.text_frame, lines)
    s.name = name or title
    return s


def band(shapes, x, w, title):
    s = shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(1.15), Inches(w), Inches(5.15))
    s.adjustments[0] = 0.04
    s.fill.solid(); s.fill.fore_color.rgb = rgb(BAND)
    s.line.color.rgb = rgb(BAND_LINE); s.line.width = Pt(1)
    s.shadow.inherit = False
    text(s.text_frame, [(title, 15, MUTED, True, False)], anchor=MSO_ANCHOR.TOP)
    s.name = title
    return s


def arrow(shapes, x1, y1, x2, y2, col=MUTED, label=None, lx=0.0, ly=0.0, lw=2.0):
    c = shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
    c.line.color.rgb = rgb(col); c.line.width = Pt(lw)
    ln = c.line._get_or_add_ln()
    tail = etree.SubElement(ln, qn("a:tailEnd")); tail.set("type", "triangle"); tail.set("w", "med"); tail.set("len", "med")
    if label:
        t = shapes.add_textbox(Inches((x1 + x2) / 2 + lx - 0.6), Inches((y1 + y2) / 2 + ly - 0.17), Inches(1.2),
                               Inches(0.34))
        text(t.text_frame, [(label, 13, col, False, True)])
        t.name = f"label {label}"
    return c


def appear_on_click(slide, spids):
    """Fade-in on click for each shape id in turn."""
    pars = []
    for sp in spids:
        pars.append(
            '<p:par><p:cTn id="{id}" fill="hold"><p:stCondLst><p:cond delay="indefinite"/></p:stCondLst><p:childTnLst>'
            '<p:par><p:cTn id="{id}" fill="hold"><p:stCondLst><p:cond delay="0"/></p:stCondLst><p:childTnLst>'
            '<p:par><p:cTn id="{id}" presetID="10" presetClass="entr" presetSubtype="0" fill="hold" grpId="0" '
            'nodeType="clickEffect"><p:stCondLst><p:cond delay="0"/></p:stCondLst><p:childTnLst>'
            '<p:set><p:cBhvr><p:cTn id="{id}" dur="1" fill="hold"><p:stCondLst><p:cond delay="0"/></p:stCondLst>'
            f'</p:cTn><p:tgtEl><p:spTgt spid="{sp}"/></p:tgtEl><p:attrNameLst><p:attrName>style.visibility'
            '</p:attrName></p:attrNameLst></p:cBhvr><p:to><p:strVal val="visible"/></p:to></p:set>'
            '<p:animEffect transition="in" filter="fade"><p:cBhvr><p:cTn id="{id}" dur="500"/><p:tgtEl>'
            f'<p:spTgt spid="{sp}"/></p:tgtEl></p:cBhvr></p:animEffect>'
            '</p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par></p:childTnLst></p:cTn></p:par>')
    n = iter(range(3, 1000))
    body = re.sub(r"\{id\}", lambda _: str(next(n)), "".join(pars))
    bld = "".join(f'<p:bldP spid="{sp}" grpId="0"/>' for sp in spids)
    xml = ('<p:timing xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main"><p:tnLst><p:par>'
           '<p:cTn id="1" dur="indefinite" restart="never" nodeType="tmRoot"><p:childTnLst>'
           '<p:seq concurrent="1" nextAc="seek"><p:cTn id="2" dur="indefinite" nodeType="mainSeq"><p:childTnLst>'
           f'{body}</p:childTnLst></p:cTn><p:prevCondLst><p:cond evt="onPrev" delay="0"><p:tgtEl><p:sldTgt/>'
           '</p:tgtEl></p:cond></p:prevCondLst><p:nextCondLst><p:cond evt="onNext" delay="0"><p:tgtEl><p:sldTgt/>'
           f'</p:tgtEl></p:cond></p:nextCondLst></p:seq></p:childTnLst></p:cTn></p:par></p:tnLst><p:bldLst>{bld}'
           '</p:bldLst></p:timing>')
    slide._element.append(etree.fromstring(xml))


def build(out):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = rgb(BG)

    t = slide.shapes.add_textbox(Inches(0.4), Inches(0.25), Inches(12.5), Inches(0.7))
    t.text_frame.word_wrap = True
    r = t.text_frame.paragraphs[0].add_run()
    r.text = "MetaboCatalyst: from metabolite changes to a ranked gene list"
    r.font.name, r.font.size, r.font.bold = FONT, Pt(28), True
    r.font.color.rgb = rgb(INK)
    t.name = "Title"

    # Phase 1: inputs and mapping
    g1 = slide.shapes.add_group_shape(); g1.name = "Phase 1"
    s = g1.shapes
    band(s, 0.3, 4.25, "Phase 1  ·  Inputs and mapping")
    box(s, 0.55, 1.85, 1.75, 1.15, "Metabolomics", "change per metabolite", MUTED)
    box(s, 0.55, 4.6, 1.75, 1.15, "Network", "human metabolism (Human-GEM)", MUTED)
    box(s, 2.6, 3.0, 1.75, 1.5, "Map changes", "which metabolites went up or down")
    arrow(s, 2.3, 2.6, 2.6, 3.35)
    arrow(s, 2.3, 5.0, 2.6, 4.15)

    # Phase 2: two readings of the data, each with its own ranking
    g2 = slide.shapes.add_group_shape(); g2.name = "Phase 2"
    s = g2.shapes
    band(s, 4.75, 4.85, "Phase 2  ·  Two readings of the data")
    box(s, 4.95, 1.75, 2.5, 1.55, "Enzyme Function Score (EFS)", "does a reaction show the footprint of a failing "
        "enzyme?", EFS, name="EFS")
    box(s, 4.95, 4.4, 2.5, 1.55, "Absorbing walk", "which reactions carry walkers from increased to decreased "
        "metabolites?", WALK, name="Walk")
    box(s, 7.95, 2.05, 1.45, 0.95, "EFS gene ranking", None, EFS, lw=1.5)
    box(s, 7.95, 4.7, 1.45, 0.95, "Walk gene ranking", None, WALK, lw=1.5)
    arrow(s, 4.35, 3.45, 4.95, 2.6)
    arrow(s, 4.35, 4.05, 4.95, 5.1)
    arrow(s, 7.45, 2.52, 7.95, 2.52, EFS)
    arrow(s, 7.45, 5.17, 7.95, 5.17, WALK)
    arrow(s, 6.2, 3.3, 6.2, 4.4, EFS, "steers", lx=0.6)

    # Phase 3: combine and rank
    g3 = slide.shapes.add_group_shape(); g3.name = "Phase 3"
    s = g3.shapes
    band(s, 9.8, 3.25, "Phase 3  ·  Combine and rank")
    box(s, 10.05, 2.75, 2.75, 1.3, "Combine", "EFS and walk evidence together")
    box(s, 10.05, 4.75, 2.75, 1.0, "Final gene ranking", None)
    arrow(s, 9.4, 2.52, 10.05, 3.15, EFS)
    arrow(s, 9.4, 5.17, 10.05, 3.7, WALK)
    arrow(s, 11.425, 4.05, 11.425, 4.75)

    appear_on_click(slide, [g2.shape_id, g3.shape_id])
    prs.save(out)
    print("wrote", out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/11_pipeline_slide.pptx")
