"""Steering (figure 8) as native, editable PowerPoint shapes.

    python tools/steering_slide.py [out.pptx]       (needs python-pptx)

Three forks: the top reaction has EFS +1 (purple, loss-of-function pattern), 0 (grey) or -1 (yellow, the reverse
pattern), the bottom one EFS 0. A walker picks a branch with weight e^(-beta x EFS), beta = 2; dots show where 20
walkers go. Colours match the EFS rule slide (tools/efs_rule_slide.py). Each panel is one group.
"""
import math
import sys
from pathlib import Path

from pptx import Presentation
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.util import Inches, Pt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from efs_rule_slide import BG, GOF, INK, LOF, MUTED, ROOT, arrow, label, rgb   # noqa: E402

ZERO, TRACK = "8E8E93", "3A3B42"
U = 13.333 / 16                       # inches per unit of the original 16 x 9 figure


def P(x, y):
    """Original figure coordinates (origin bottom left) -> slide inches (origin top left)."""
    return x * U, (9 - y) * U


def line(shapes, a, b, col, width_pt, round_cap=True):
    c = shapes.add_connector(MSO_CONNECTOR.STRAIGHT, Inches(a[0]), Inches(a[1]), Inches(b[0]), Inches(b[1]))
    c.line.color.rgb = rgb(col); c.line.width = Pt(width_pt)
    if round_cap:
        c.line._get_or_add_ln().set("cap", "rnd")
    return c


def circle(shapes, c, r, fill=None, edge=None, lw=1.8, name=None):
    s = shapes.add_shape(MSO_SHAPE.OVAL, Inches(c[0] - r), Inches(c[1] - r), Inches(2 * r), Inches(2 * r))
    s.shadow.inherit = False
    if fill:
        s.fill.solid(); s.fill.fore_color.rgb = rgb(fill)
    else:
        s.fill.background()
    if edge:
        s.line.color.rgb = rgb(edge); s.line.width = Pt(lw)
    else:
        s.line.fill.background()
    if name:
        s.name = name
    return s


def square(shapes, c, side, col, name):
    s = shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(c[0] - side / 2), Inches(c[1] - side / 2), Inches(side),
                         Inches(side))
    s.fill.solid(); s.fill.fore_color.rgb = rgb(col)
    s.line.fill.background(); s.shadow.inherit = False
    s.name = name
    return s


def build(out, beta=2.0, nwalk=20):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = rgb(BG)
    s = slide.shapes
    label(s, 0.42, 0.55, 12.4, "Steering: walkers turn away from reactions that look blocked", 26, INK, bold=True,
          h=0.6, name="Title")
    label(s, 0.42, 0.96, 12.4, "At each fork a walker picks a step with weight e^(−β × EFS), β = 2.  Dots: where 20 "
          "walkers go.", 15, MUTED)

    panels = [(1.0, "Looks blocked", "avoided", LOF), (0.0, "No evidence", "no change", ZERO),
              (-1.0, "Looks overactive (reverse pattern)", "preferred", GOF)]
    for i, (score, title, verdict, col) in enumerate(panels):
        g = slide.shapes.add_group_shape(); g.name = title
        gs = g.shapes
        x0 = 0.45 + i * 5.2
        w_top = math.exp(-beta * score)
        share = w_top / (w_top + 1.0)
        cx = P(x0 + 2.35, 0)[0]
        label(gs, cx, P(0, 7.05)[1], 4.2, title, 17, INK, bold=True, align="c")
        m = P(x0 + 0.95, 4.6)
        arrow(gs, P(x0 - 0.05, 0)[0], m[1], m[0] - 0.33 * U, m[1])
        for ry, ey_, sh, c, efs_txt, below in ((5.85, 5.85, share, col, None, False),
                                               (3.35, 3.35, 1 - share, ZERO, "EFS 0", True)):
            r, e = P(x0 + 2.55, ry), P(x0 + 4.25, ey_)
            line(gs, m, r, TRACK, 2 + 14 * sh)
            line(gs, r, e, TRACK, 2 + 14 * sh)
            square(gs, r, 0.46 * U, c, "reaction")
            circle(gs, e, 0.22 * U, edge=MUTED, name="decreased metabolite")
            k = int(round(sh * nwalk))
            seg = [(m, r), (r, e)]
            L = [math.dist(a, b) for a, b in seg]
            for j in range(k):
                t = (j + 0.5) / max(k, 1) * sum(L)
                (a, b), l0 = (seg[0], 0.0) if t <= L[0] else (seg[1], L[0])
                f = (t - l0) / math.dist(a, b)
                circle(gs, (a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])), 0.075 * U, fill=INK, name="walker")
            label(gs, e[0] + 0.3 * U, e[1], 0.8, f"{100 * sh:.0f}%", 16, INK, bold=True)
            if below:
                label(gs, r[0], r[1] + 0.6 * U, 1.2, efs_txt, 14, MUTED, align="c")
        circle(gs, m, 0.28 * U, edge=MUTED, lw=2, name="increased metabolite (fork)")
        top = P(x0 + 2.55, 5.85)
        lab = "EFS 0" if score == 0 else f"EFS {score:+g}".replace("-", "−")
        label(gs, top[0], top[1] - 0.6 * U, 1.2, lab, 14, col if score else MUTED, bold=True, align="c")
        wt = f"e^(−2 × {score:g}) = {w_top:.2f}".replace("× -1", "× −1")
        label(gs, cx, P(0, 2.3)[1], 4.2, f"weight {wt}  vs  1", 13.5, MUTED, align="c")
        label(gs, cx, P(0, 1.85)[1], 4.2, verdict, 16, col if score else MUTED, bold=True, italic=True, align="c")

    label(s, 0.5, P(0, 1.0)[1], 12.4, "Walkers start at increased metabolites; only walks that reach a decreased "
          "metabolite are counted. Gain-of-function list: signs flipped.", 13, MUTED)
    g = slide.shapes.add_group_shape(); g.name = "Legend"
    gs = g.shapes
    ky = P(0, 0.4)[1]
    label(gs, 0.5, ky, 1.6, "reaction EFS:", 13, MUTED)
    for j, (c, lab) in enumerate(((GOF, "negative (reverse pattern)"), (ZERO, "0"), (LOF, "positive (looks blocked)"))):
        xx = (2.2, 5.3, 6.4)[j]
        square(gs, (xx, ky), 0.26, c, "key " + lab)
        label(gs, xx + 0.22, ky, 2.5, lab, 13, MUTED)
    prs.save(out)
    print("wrote", out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/8_steering_slide.pptx")
