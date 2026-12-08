"""Absorbing walk on a toy network (figure 9) as native, editable PowerPoint shapes.

    python tools/walk_slide.py [out.pptx]       (needs python-pptx; traffic computed by metaboenrich.walk)

Traffic is shown in teal (purple and yellow are reserved for the EFS loss- and gain-of-function colours).
Each reaction (its path, walker dots, square and gene label) is one group; the ranked bars are one group.
"""
import math
import sys
from pathlib import Path

from pptx import Presentation
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.util import Inches

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from block_score_figures import toy_walk                                       # noqa: E402
from efs_rule_slide import BG, DOWN, INK, MUTED, ROOT, UP, label, rgb          # noqa: E402
from steering_slide import P, circle, line, square                             # noqa: E402

TRAF, OFF, TRACK, DEAD = "2AB3A6", "4A4B52", "3A3B42", "55555C"


def shade(f):
    """Grey (no traffic) to teal (most traffic)."""
    a, b = [int(OFF[i:i + 2], 16) for i in (0, 2, 4)], [int(TRAF[i:i + 2], 16) for i in (0, 2, 4)]
    return "".join(f"{round(x + f * (y - x)):02X}" for x, y in zip(a, b))


def build(out):
    rx, traffic, success = toy_walk()
    tmax = max(traffic.values())
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    slide = prs.slides.add_slide(prs.slide_layouts[6])
    slide.background.fill.solid(); slide.background.fill.fore_color.rgb = rgb(BG)
    s = slide.shapes
    label(s, 0.42, 0.55, 12.6, "Absorbing walk: where do walkers pass on their way from increased to decreased?",
          24, INK, bold=True, h=0.6, name="Title")
    label(s, 0.42, 0.96, 12.6, "1  Walkers are released at increased metabolites, in proportion to |log2FC|.    "
          "2  At each metabolite a walker picks its next reaction (steered by the EFS).", 13, MUTED)
    label(s, 0.42, 1.29, 12.6, "3  It is absorbed at a decreased metabolite; dead ends and walks over 12 reactions are "
          "discarded.    4  Traffic of the counted walks ranks reactions and genes.",
          13, MUTED)

    PM = {"S1": (1.0, 5.5), "S2": (1.0, 2.6), "A": (3.9, 5.5), "B": (3.9, 2.6), "C": (6.7, 4.05),
          "E": (6.4, 6.75), "D": (6.4, 1.7), "T1": (9.5, 5.5), "T2": (9.5, 2.6)}
    PR = {"r1": (2.45, 5.5), "r2": (2.45, 2.6), "r3": (5.3, 4.8), "r4": (5.3, 3.3), "r5": (8.1, 4.8),
          "r6": (8.1, 3.3), "r7": (5.15, 6.75), "r8": (5.15, 1.7), "r9": (6.7, 5.95)}
    for r, (sm, pm) in rx.items():
        g = s.add_group_shape(); g.name = "G" + r[1:]
        gs = g.shapes
        t = traffic[r]
        pts = [P(*PM[sm]), P(*PR[r]), P(*PM[pm])]
        if t > 1e-9:
            for a, b in zip(pts[:-1], pts[1:]):
                line(gs, a, b, TRACK, 2 + 16 * t / tmax)
            seg = list(zip(pts[:-1], pts[1:]))
            L = [math.dist(a, b) for a, b in seg]
            k = max(1, int(round(14 * t / tmax)))
            for j in range(k):
                d = (j + 0.5) / k * sum(L)
                (a, b), l0 = (seg[0], 0.0) if d <= L[0] else (seg[1], L[0])
                f = (d - l0) / math.dist(a, b)
                circle(gs, (a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])), 0.05, fill=INK, name="walker")
        else:
            for a, b in zip(pts[:-1], pts[1:]):
                c = line(gs, a, b, DEAD, 1.25, round_cap=False)
                c.line.dash_style = MSO_LINE_DASH_STYLE.DASH
        square(gs, pts[1], 0.38 * 13.333 / 16, shade(t / tmax) if t > 1e-9 else OFF, "reaction G" + r[1:])
        label(gs, pts[1][0], pts[1][1] + (0.42 if r == "r9" else -0.42), 0.6, "G" + r[1:], 12.5, INK, align="c", h=0.3)

    g = s.add_group_shape(); g.name = "Metabolites"
    gs = g.shapes
    for m, col in (("S1", UP), ("S2", UP), ("T1", DOWN), ("T2", DOWN)):
        circle(gs, P(*PM[m]), 0.34 * 13.333 / 16, fill=col, name=m)
    for m in ("A", "B", "C"):
        circle(gs, P(*PM[m]), 0.24 * 13.333 / 16, fill=BG, edge=MUTED, name=m)
    for m in ("E", "D"):
        c = P(*PM[m])
        circle(gs, c, 0.24 * 13.333 / 16, edge=MUTED, name=m + " (dead end)")
        label(gs, c[0], c[1], 0.3, "×", 20, UP, align="c", h=0.35)
        label(gs, c[0] + 0.33, c[1], 1.6, "dead end:\nwalks discarded", 12, MUTED, h=0.45)
    a = P(*PM["S1"]); label(gs, a[0], a[1] - 0.5, 1.2, "|log2FC| 2", 12.5, MUTED, align="c", h=0.3)
    a = P(*PM["S2"]); label(gs, a[0], a[1] + 0.5, 1.2, "|log2FC| 1", 12.5, MUTED, align="c", h=0.3)
    a = P(*PM["T1"]); label(gs, a[0], a[1] - 0.5, 1.2, "absorbs", 12.5, MUTED, align="c", h=0.3)
    a = P(*PM["T2"]); label(gs, a[0], a[1] + 0.52, 1.2, "absorbs", 12.5, MUTED, align="c", h=0.3)

    g = s.add_group_shape(); g.name = "Traffic ranking"
    gs = g.shapes
    tx = P(11.3, 0)[0]
    label(gs, tx, P(0, 6.85)[1], 3.5, "Traffic → gene rank", 17, INK, bold=True)
    label(gs, tx, P(0, 6.4)[1], 3.5, "share of counted walks passing each reaction", 12.5, MUTED)
    order = sorted(rx, key=lambda r: -traffic[r])
    vals = [traffic[r] for r in order]
    for i, (r, v) in enumerate(zip(order, vals)):
        rk = 1 + sum(w > v + 1e-12 for w in vals)
        yy = P(0, 5.8 - i * 0.5)[1]
        label(gs, tx, yy, 0.5, f"#{rk}", 13, MUTED)
        label(gs, tx + 0.46, yy, 0.5, "G" + r[1:], 13.5, INK)
        bw_ = 2.6 * v / tmax * 13.333 / 16
        if v > 1e-9:
            bar = square(gs, (tx + 0.96 + bw_ / 2, yy), 0.25, shade(v / tmax), "bar G" + r[1:])
            bar.width = Inches(bw_); bar.left = Inches(tx + 0.96)
        label(gs, tx + 1.04 + bw_, yy, 0.6, f"{v:.2f}", 12.5, MUTED)

    label(s, 0.42, P(0, 0.95)[1], 12.6, f"Computed with the package's walk on this toy network: {100 * success:.0f}% "
          "of released walkers are absorbed; G7 and G8 lead only to dead ends, so they carry no counted traffic.\n"
          "G1 ranks first because twice as many walkers start at S1. Steering is off here (every choice equal).",
          13, MUTED, h=0.5)
    g = s.add_group_shape(); g.name = "Legend"
    gs = g.shapes
    ly = P(0, 0.3)[1]
    for x, col, lab in ((0.5, UP, "increased"), (2.2, DOWN, "decreased")):
        circle(gs, (x, ly), 0.12, fill=col); label(gs, x + 0.22, ly, 1.3, lab, 13, MUTED)
    square(gs, (3.9, ly), 0.24, TRAF, "key traffic"); label(gs, 4.1, ly, 2.2, "reaction traffic (darker = less)",
                                                             13, MUTED)
    prs.save(out)
    print("wrote", out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/9_absorbing_walk_slide.pptx")
