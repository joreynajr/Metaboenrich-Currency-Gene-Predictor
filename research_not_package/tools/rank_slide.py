"""Three rankings (EFS, walk, final) for one case, as native, editable PowerPoint shapes (figure 10, simplified).

    python tools/rank_slide.py [out.pptx]       (needs python-pptx)

Slide 1: arginase deficiency (the EFS finds ARG1). Slide 2: ASL deficiency (the walk finds ASL).
Genes shown: the top 5 of each ranking plus the causal gene. Rows are in rank order within each column (not to
scale). The causal gene's line is drawn bold in purple; the others are faint. Dots: purple = gene has an EFS,
grey = no EFS evidence. Each gene is one group, named by its symbol.
"""
import os
import sys
from pathlib import Path

import pandas as pd
from pptx import Presentation
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt
from scipy.stats import rankdata

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS)); sys.path.insert(0, str(TOOLS.parent))
from efs_rule_slide import BG, INK, LOF, MUTED, ROOT, label, rgb     # noqa: E402
from steering_slide import circle, line                              # noqa: E402

FAINT, NOEV, TEAL, PILL = "4A4B52", "6B6B72", "2AB3A6", "2A2B31"
LAM, K = 0.3, 5


def data(unit):
    import blend_walk as bw
    from metaboenrich.blend import gene_block, reaction_sides
    os.chdir(ROOT)
    U = ROOT / "results/reafect_bench/units"
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    n = len(common)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    wr = pd.read_csv(ROOT / "results/beta_high/ranks.tsv.gz", sep="\t", index_col=0,
                     usecols=["ensembl_id", f"{unit}|walk 2"])[f"{unit}|walk 2"].reindex(common)
    bw._init()
    g, u = bw._W["graph"], bw._W["units"][unit]
    b = gene_block(bw.block_x(u), reaction_sides(g), g, common, measured=u["measured"])
    fs = (1 - (wr - 1) / n) * (1 + LAM * b)
    t = pd.DataFrame({"sym": [sym.get(e, e) for e in common], "walk": wr, "b": b,
                      "final": rankdata(-fs.values, method="average")}, index=common)
    t["efs"] = rankdata(-t.b.values, method="min")
    return t


def slide(prs, t, causal, title, sub, notes):
    keep = set()
    for k in ("efs", "walk", "final"):
        keep |= set(t.sort_values([k, "final"]).index[:K])
    keep |= set(t.index[t.sym == causal])
    kt = t.loc[sorted(keep)]
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid(); s.background.fill.fore_color.rgb = rgb(BG)
    sh = s.shapes
    label(sh, 0.5, 0.55, 12.4, title, 26, INK, bold=True, h=0.6, name="Title")
    label(sh, 0.5, 1.05, 12.4, sub, 15, MUTED)
    BX, WX, FX, top = 3.1, 5.9, 8.7, 2.25
    step = min(0.42, 4.6 / max(len(kt) - 1, 1))
    for x, h, col in ((BX, "EFS rank", LOF), (WX, "walk rank", TEAL), (FX, "final rank", INK)):
        label(sh, x, 1.7, 1.8, h, 17, col, bold=True, align="c")
    ys = {k: {e: top + i * step for i, e in enumerate(kt.sort_values([k, "final"]).index)}
          for k in ("efs", "walk", "final")}
    order = sorted(kt.index, key=lambda e: kt.sym[e] == causal)        # causal drawn last, on top
    P3 = {e: [(BX, ys["efs"][e]), (WX, ys["walk"][e]), (FX, ys["final"][e])] for e in kt.index}
    gl = sh.add_group_shape(); gl.name = "Lines"                       # all lines first, under every node
    for e in order:
        hi = kt.sym[e] == causal
        for a, b_ in zip(P3[e][:-1], P3[e][1:]):
            line(gl.shapes, a, b_, LOF if hi else FAINT, 3.5 if hi else 1.25)
    for e in order:
        r = kt.loc[e]
        hi, ev = r.sym == causal, r.b > 0
        g = sh.add_group_shape(); g.name = r.sym
        gs = g.shapes
        pts = P3[e]
        dc = LOF if ev else NOEV
        for p in (pts[0], pts[2]):
            circle(gs, p, 0.075 if hi else 0.055, fill=dc, edge=INK if hi else None, lw=1.5)
        pw, ph = (0.62, 0.3) if hi else (0.52, 0.24)                    # walk rank sits in a pill on the line
        pill = gs.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(WX - pw / 2), Inches(pts[1][1] - ph / 2),
                            Inches(pw), Inches(ph))
        pill.adjustments[0] = 0.5
        pill.fill.solid(); pill.fill.fore_color.rgb = rgb(LOF if hi else PILL)
        pill.line.color.rgb = rgb(INK if hi else dc); pill.line.width = Pt(1.5 if hi else 1)
        pill.shadow.inherit = False; pill.name = "walk rank"
        tf = pill.text_frame
        for side in ("margin_left", "margin_right", "margin_top", "margin_bottom"):
            setattr(tf, side, 0)
        tf.vertical_anchor = MSO_ANCHOR.MIDDLE
        p_ = tf.paragraphs[0]; p_.alignment = PP_ALIGN.CENTER
        run = p_.add_run(); run.text = f"#{r.walk:g}"
        run.font.name, run.font.size, run.font.bold = "Calibri", Pt(14 if hi else 11.5), hi
        run.font.color.rgb = rgb(BG if hi else INK)
        tc = INK if hi else MUTED
        efs_txt = f"#{r.efs:g}  {r.sym}" if ev else f"no EFS  {r.sym}"
        label(gs, BX - 0.15, pts[0][1], 2.2, efs_txt, 15 if hi else 12.5, tc, bold=hi, align="r", h=0.3)
        label(gs, FX + 0.15, pts[2][1], 2.2, f"{r.sym}  #{r.final:g}", 15 if hi else 12.5, tc, bold=hi, h=0.3)
    label(sh, 10.35, 3.75, 2.75, notes, 14, MUTED, h=3.0, name="Notes")
    label(sh, 0.5, 7.0, 12.4, f"Top {K} genes of each ranking, plus the causal gene; rows in rank order. "
          "Purple: gene has an EFS; grey: no EFS evidence.", 12, MUTED, name="Footer")


def build(out):
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    a = data("arg")
    r = a.loc[a.sym == "ARG1"].iloc[0]
    slide(prs, a, "ARG1", "Three rankings: the EFS finds the causal gene",
          "Arginase deficiency (real data). Final ranking = walk, boosted by the EFS.",
          f"EFS: ARG1 #{r.efs:g}.\nBoth sides of arginase fit the pattern.\n\nWalk: ARG1 #{r.walk:g}.\n"
          f"Walkers rarely pass through it.\n\nFinal: ARG1 #{r.final:g}.\nNear the top of the walk, "
          "positions are close, so the EFS decides.")
    d = data("asld")
    r = d.loc[d.sym == "ASL"].iloc[0]
    slide(prs, d, "ASL", "Three rankings: the walk finds the causal gene",
          "ASL deficiency (real data). Final ranking = walk, boosted by the EFS.",
          f"EFS: ASL #{r.efs:g}.\nOnly one side counts: fumarate rose, but argininosuccinate was not "
          f"measured.\n\nWalk: ASL #{r.walk:g}.\nIt sits on the main route from citrulline (up) to AMP (down)."
          f"\n\nFinal: ASL #{r.final:g}.\nThe walk carries it; the EFS only reorders the top few.")
    prs.save(out)
    print("wrote", out)
    for t, c in ((a, "ARG1"), (d, "ASL")):
        k = set()
        for col in ("efs", "walk", "final"):
            k |= set(t.sort_values([col, "final"]).index[:K])
        print(t.loc[sorted(k | set(t.index[t.sym == c]))].sort_values("final")[["sym", "efs", "walk", "final", "b"]])


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/10_rankings_slide.pptx")
