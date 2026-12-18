"""Two worked examples on real data, each as a close-up and a zoomed-out context slide (editable PowerPoint).

    python tools/case_slides.py [out.pptx]       (needs python-pptx, networkx)

1  Arginase deficiency (unit "arg"): the EFS finds ARG1 (close-up = figure 7, ported).
2  Arginase deficiency, zoomed out: every reaction touching those metabolites, coloured by EFS.
3  ASL deficiency (unit "asld"): the EFS alone ranks ASL #51; the walk ranks it #4 (final #5). Close-up of the
   routes that carry most counted walks.
4  ASL deficiency, zoomed out: the same kind of neighbourhood, coloured by walk traffic.

Colours: purple = EFS loss-of-function evidence, split purple/yellow = reversible (both lists), teal = walk
traffic, white outline = causal enzyme. Walk: steered (beta 2), capped at 12 reactions, as in the benchmark.
"""
import os
import sys
from collections import defaultdict
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from pptx import Presentation
from pptx.enum.dml import MSO_LINE_DASH_STYLE
from pptx.util import Inches, Pt

TOOLS = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS)); sys.path.insert(0, str(TOOLS.parent))
from efs_rule_slide import (BG, DOWN, GOF, INK, LOF, MUTED, ROOT, UP, arrow, label, met, rgb,   # noqa: E402
                            rxn)
from steering_slide import P, circle, line, square                                              # noqa: E402
from walk_slide import OFF, TRAF, shade                                                         # noqa: E402

DIM, EDGE = "55555C", "3A3B42"


# ---------------------------------------------------------------- data
def load():
    import blend_walk as bw
    from metaboenrich.blend import reaction_block, reaction_sides, steered_prep
    from metaboenrich.walk import absorbing_walk
    os.chdir(ROOT)
    bw._init()
    W = bw._W
    g, model = W["graph"], W["model"]
    sides = reaction_sides(g)
    U = ROOT / "results/reafect_bench/units"
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    walk_ranks = pd.read_csv(ROOT / "results/beta_high/ranks.tsv.gz", sep="\t", index_col=0)
    final = pd.read_csv(ROOT / "results/beta_high/per_unit.tsv", sep="\t").set_index("label")
    out = {"g": g, "model": model, "sides": sides, "sym": sym, "common": common}
    for unit in ("arg", "asld"):
        u = W["units"][unit]
        x = bw.block_x(u)
        efs = reaction_block(x, sides, u["measured"])
        prep = steered_prep(g, list(u["targets"]), x, 2.0, W["ws"], measured=u["measured"])
        res = absorbing_walk(g, u["sources"], u["targets"], u["phi"], kappa=None, ground=None, horizon=bw.CAP,
                             prep=prep)
        from metaboenrich.blend import gene_block
        b = gene_block(x, sides, g, common, measured=u["measured"])
        out[unit] = {"u": u, "x": x, "efs": efs, "traffic": res.conductivity, "b": b,
                     "walk": walk_ranks[f"{unit}|walk 2"].reindex(common),
                     "final_causal": final.loc[unit, "walk 2 + boost 0.3"]}
    return out


def names(g):
    idx = {}
    for i in range(g.n):
        if not g.is_reaction[i]:
            idx.setdefault(g.node_names[i], i)
    return idx


def base(g, r):
    return g.node_ids[r].split("#")[0]


def genes_of(D, r):
    gl = sorted({D["model"].genes.get(e) or e for e in D["g"].reaction_genes[r]})
    return ", ".join(gl)


# ---------------------------------------------------------------- slide helpers
def new_slide(prs, title, subtitle):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    s.background.fill.solid(); s.background.fill.fore_color.rgb = rgb(BG)
    label(s.shapes, 0.42, 0.55, 12.6, title, 26, INK, bold=True, h=0.6, name="Title")
    label(s.shapes, 0.42, 0.98, 12.6, subtitle, 15, MUTED)
    return s


def outline(shape, col=INK, w=2.25):
    shape.line.color.rgb = rgb(col); shape.line.width = Pt(w)


def legend(shapes, y, items, x=0.5, gap=None):
    """items: (kind, colour/state, text); kind met | rxn | split | causal."""
    for kind, c, lab in items:
        if kind == "met":
            met(shapes, x, y, c, r=0.11)
        elif kind == "rxn":
            square(shapes, (x, y), 0.22, c, "key " + lab)
        elif kind == "split":
            rxn(shapes, x, y, True, True, side=0.22)
        elif kind == "causal":
            outline(square(shapes, (x, y), 0.22, LOF, "key causal"))
        label(shapes, x + 0.2, y, 2.4, lab, 12, MUTED)
        x += gap or (0.5 + 0.088 * len(lab))


# ---------------------------------------------------------------- slide 1: arginase close-up (EFS)
def sg(v):
    return f"{v:+.2f}".replace("-", "−")


def slide_arg_close(prs, D):
    A, g = D["arg"], D["g"]
    nid = names(g)
    xs = {g.node_names[m]: v for m, v in A["x"].items()}
    meas = {g.node_names[m] for m in A["u"]["measured"]}
    st = lambda m: "up" if xs.get(m, 0) > 0 else "down" if xs.get(m, 0) < 0 else "same" if m in meas else "nm"
    v = lambda m: xs.get(m, 0.0)
    s = new_slide(prs, "The EFS finds the causal gene: arginase deficiency (ARG1)",
                  "Real data: every reaction around arginine and urea, with its Enzyme Function Score (EFS)")
    sh = s.shapes
    ax_, ay = P(1.6, 4.3)
    met(sh, ax_, ay, st("arginine"), r=0.35)
    label(sh, ax_, ay - 0.62, 1.6, "arginine", 17, INK, bold=True, align="c")
    label(sh, ax_, ay + 0.62, 1.6, f"x = {sg(v('arginine'))}", 14, MUTED, align="c")
    rows = [(6.6, "ARG1, ARG2", "urea", False, True), (5.1, "ARG1, ARG2, GATM", "ornithine", False, False),
            (3.6, "NOS1–3", "citrulline", False, False), (2.1, "ASL", "argininosuccinate", True, False)]
    rx_, px = P(4.6, 0)[0], P(6.6, 0)[0]
    for y0, gl, prod, rv, causal in rows:
        y = P(0, y0)[1]
        val = v("arginine") - v(prod)
        grp = sh.add_group_shape(); grp.name = gl
        gs = grp.shapes
        col = LOF if causal else MUTED
        arrow(gs, ax_ + 0.37, ay + (y - ay) * 0.12, rx_ - 0.24, y, both=rv, col=col)
        r = rxn(gs, rx_, y, True, rv, side=0.38 if causal else 0.32)
        if causal:
            outline(r)
        arrow(gs, rx_ + 0.24, y, px - 0.27, y, both=rv, col=col)
        met(gs, px, y, st(prod), r=0.22)
        label(gs, rx_, y - 0.38, 2.4, gl + ("  (causal)" if causal else ""), 15, LOF if causal else INK,
              bold=causal, align="c")
        lab = {"up": sg(v(prod)), "down": sg(v(prod)), "same": "unchanged", "nm": "not measured"}[st(prod)]
        if prod == "urea":
            label(gs, px, y - 0.42, 1.8, f"urea  {lab}", 15, INK, align="c")
        else:
            label(gs, px + 0.36, y - 0.12, 2.2, prod, 15, INK)
            label(gs, px + 0.36, y + 0.2, 2.2, lab, 13, MUTED)
        calc = (f"|{v('arginine'):.2f} − 0| = {val:.2f}" if rv else
                f"{v('arginine'):.2f} − ({sg(v(prod))}) = {val:.2f}" if v(prod) else f"{v('arginine'):.2f} − 0 = {val:.2f}")
        label(gs, rx_ - 0.17, y + 0.42, 2.6, calc, 13, LOF if causal else MUTED, bold=causal)
    uy = P(0, 6.6)[1]
    for y0, src, gl in ((7.05, "agmatine", "AGMAT"), (5.95, "allantoate", "ALLC")):
        grp = sh.add_group_shape(); grp.name = gl
        gs = grp.shapes
        y = P(0, y0)[1]
        sxx, rxx = P(10.4, 0)[0], P(9.0, 0)[0]
        met(gs, sxx, y, st(src), r=0.22); label(gs, sxx + 0.33, y, 1.6, src, 14, INK)
        arrow(gs, sxx - 0.29, y, rxx + 0.2, y)
        rxn(gs, rxx, y, True, False, side=0.32)
        arrow(gs, rxx - 0.2, y, px + 0.3, uy + (-0.1 if y < uy else 0.1))
        label(gs, rxx, y - 0.33, 2.6, f"{gl}:  0 − ({sg(v('urea'))}) = {-v('urea'):.2f}", 13, MUTED, align="c")
    grp = sh.add_group_shape(); grp.name = "Gene EFS"
    gs = grp.shapes
    b = A["b"]
    bs = {D["sym"].get(e, e): val for e, val in b[b > 0].items()}
    tx, ty = P(12.3, 4.6)
    label(gs, tx, ty, 3.0, "Gene EFS", 16, INK, bold=True)
    label(gs, tx, ty + 0.34, 3.2, f"{int((b > 0).sum())} of {len(b):,} genes score > 0; top:", 12.5, MUTED)
    yy = ty + 0.8
    for gl, why in ((("ARG1", "ARG2"), "two-sided"), (("NOS1", "NOS2", "NOS3", "GATM", "ASL"), "arginine up"),
                    (("UMPS", "DHODH"), "orotate up"), (("AGMAT", "ALLC"), "urea down")):
        col = LOF if "ARG1" in gl else INK
        label(gs, tx, yy, 0.6, f"{bs[gl[0]]:.2f}", 15, col, bold=True)
        label(gs, tx + 0.62, yy, 2.4, ", ".join(gl) if len(gl) < 4 else "NOS1–3, GATM, ASL", 14, col)
        label(gs, tx + 0.62, yy + 0.27, 2.4, why, 12, MUTED, italic=True)
        yy += 0.66
    label(sh, 0.42, P(0, 0.98)[1], 12.4, "Every reaction using arginine gets its +3.96. Only arginase also has its "
          "product (urea) fall, so it scores highest.", 15, INK)
    g_ = sh.add_group_shape(); g_.name = "Legend"
    legend(g_.shapes, P(0, 0.35)[1], [("met", "up", "increased"), ("met", "down", "decreased"),
                                       ("met", "same", "unchanged"), ("met", "nm", "not measured"),
                                       ("rxn", LOF, "EFS > 0 (loss of function)"),
                                       ("split", None, "reversible: both lists"), ("causal", None, "causal enzyme")])


# ---------------------------------------------------------------- slide 3: ASL close-up (walk)
ASL_MAIN = [("citrulline", None), ("R_MAR03811#2", "ASS1"), ("argininosuccinate", None), ("R_MAR03813#2", "ASL"),
            ("fumarate", None), ("R_MAR04412#2", "ADSL"), ("AMP", None)]
ASL_SIDE = [("citrulline", None), ("R_MAR03809#1", "OTC"), ("carbamoyl-phosphate", None),
            ("R_MAR09940#1", "no gene"), ("Homocitrulline", None), ("R_MAR09940#2", "no gene"), ("lysine", None)]


def slide_asl_close(prs, D):
    A, g = D["asld"], D["g"]
    nid, rid = names(g), {g.node_ids[i]: i for i in range(g.n) if g.is_reaction[i]}
    x, meas, traf, efs = A["x"], set(A["u"]["measured"]), A["traffic"], A["efs"]
    st = lambda m: "up" if x.get(m, 0) > 0 else "down" if x.get(m, 0) < 0 else "same" if m in meas else "nm"
    tmax = max(traf[rid[r]] for r, gl in ASL_MAIN + ASL_SIDE if gl)
    s = new_slide(prs, "The walk finds the causal gene: ASL deficiency",
                  "Real data: the two routes that carry most counted walks, from increased to decreased metabolites")
    sh = s.shapes
    xs = [0.9 + 1.3 * i for i in range(7)]
    for row, y, rname in ((ASL_SIDE, 5.05, "Second route"), (ASL_MAIN, 2.75, "Main route")):
        grp = sh.add_group_shape(); grp.name = rname
        gs = grp.shapes
        pts = []
        for i, (node, gl) in enumerate(row):
            px_, py = xs[i], y
            if i == 0 and row is ASL_SIDE:
                px_, py = xs[0], 2.75                                   # shared citrulline
            pts.append((px_, py))
        for i, (node, gl) in enumerate(row):
            if gl:
                t = traf[rid[node]]
                w = 2 + 14 * t / tmax
                line(gs, pts[i - 1], pts[i], EDGE, w); line(gs, pts[i], pts[i + 1], EDGE, w)
        for i, (node, gl) in enumerate(row):
            px_, py = pts[i]
            if gl:
                r = rid[node]; t = traf[r]
                sq = square(gs, (px_, py), 0.36 if gl == "ASL" else 0.3, shade(t / tmax), f"{gl} ({node})")
                if gl == "ASL":
                    outline(sq)
                label(gs, px_, py - 0.38, 1.6, gl, 14,
                      INK, bold=gl == "ASL", align="c")
                label(gs, px_, py + 0.36, 1.3, f"traffic {t:.2f}", 12, TRAF, align="c", h=0.25)
                label(gs, px_, py + 0.58, 1.3, f"EFS {efs.get(r, 0):.2f}", 12, MUTED, align="c", h=0.25)
            elif not (i == 0 and row is ASL_SIDE):
                m = nid[node]
                met(gs, px_, py, st(m), r=0.2)
                val = {"up": sg(x.get(m, 0)), "down": sg(x.get(m, 0)), "same": "unchanged",
                       "nm": "not measured"}[st(m)]
                label(gs, px_, py - 0.4, 1.6, node.replace("-phosphate", " phosphate").replace("Homo", "homo"),
                      12.5, INK, align="c")
                if node == "citrulline":
                    label(gs, px_ - 0.26, py, 0.8, val, 12, MUTED, align="r", h=0.25)
                else:
                    label(gs, px_, py + 0.36, 1.3, val, 12, MUTED, align="c", h=0.25)
    label(sh, xs[5], 2.75 + 0.82, 2.2, "(via adenylosuccinate, not measured)", 11, MUTED, italic=True, align="c",
          h=0.25)

    sym, b, walk, common = D["sym"], A["b"], A["walk"], D["common"]
    from scipy.stats import rankdata
    efs_rank = pd.Series(rankdata(-b.values, method="min"), index=common)
    ens = {v_: k for k, v_ in sym.items()}
    e_asl = ens["ASL"]
    grp = sh.add_group_shape(); grp.name = "ASL ranks"
    gs = grp.shapes
    tx = 9.75
    label(gs, tx, 1.75, 3.3, "Where ASL ranks", 16, INK, bold=True)
    for k, (lab, val, col) in enumerate((("EFS alone", efs_rank[e_asl], LOF), ("Walk", walk[e_asl], TRAF),
                                         ("Final (combined)", A["final_causal"], INK))):
        yy = 2.2 + 0.42 * k
        label(gs, tx, yy, 2.0, lab, 14, MUTED)
        label(gs, tx + 2.1, yy, 1.0, f"#{val:g}", 18, col, bold=True)
    top = walk.sort_values().head(5)
    label(gs, tx, 3.65, 3.3, "Walk's top genes", 14, INK, bold=True)
    label(gs, tx, 3.98, 3.3, "  ".join(f"#{int(r_)} {sym.get(e, e)}" for e, r_ in top.items() if r_ <= 5),
          12.5, MUTED, h=0.5)
    label(sh, tx, 5.25, 3.3, "Why the EFS misses ASL: its own neighbours barely changed. Argininosuccinate was not "
          "measured and arginine did not change; only fumarate (+1.56) counts.\n\nWhy the walk finds it: citrulline, "
          "the largest increase, drains through ASS1, ASL and ADSL to AMP, a decreased metabolite.", 12.5, MUTED,
          h=2.4)
    label(sh, 0.42, 6.55, 9.2, "Line width and teal shading: share of counted walks through each reaction. Steered "
          "walk, capped at 12 reactions, as in the benchmark.", 12, MUTED, h=0.45)
    g_ = sh.add_group_shape(); g_.name = "Legend"
    legend(g_.shapes, 7.1, [("met", "up", "increased"), ("met", "down", "decreased"), ("met", "same", "unchanged"),
                             ("met", "nm", "not measured"), ("rxn", TRAF, "walk traffic"),
                             ("causal", None, "causal enzyme")])


# ---------------------------------------------------------------- slides 2 and 4: zoomed-out context
def mix(col, f):
    """Blend from the no-score grey (f = 0) to `col` (f = 1)."""
    a, b = [int(OFF[i:i + 2], 16) for i in (0, 2, 4)], [int(col[i:i + 2], 16) for i in (0, 2, 4)]
    return "".join(f"{round(x + f * (y - x)):02X}" for x, y in zip(a, b))


def shade_f(v, vmax):
    """Shade strength for a score or |log2FC|: power 1.5 with a floor of 0.25, so every non-zero value keeps its
    hue and the largest stands out. 3.96 of 6.13 -> 0.64; 0.5 of 6.13 -> 0.27."""
    return 0.25 + 0.75 * (v / vmax) ** 1.5


efs_f = shade_f


def split_square(shapes, c, side, c_lof, c_gof, name):
    """Reversible reaction: square split on the diagonal, lower-left LoF colour, upper-right GoF colour."""
    from pptx.enum.shapes import MSO_SHAPE
    g = shapes.add_group_shape(); g.name = name + " (reversible)"
    for col, rot in ((c_lof, 0), (c_gof, 180)):
        t = g.shapes.add_shape(MSO_SHAPE.RIGHT_TRIANGLE, Inches(c[0] - side / 2), Inches(c[1] - side / 2),
                               Inches(side), Inches(side))
        t.rotation = rot
        t.fill.solid(); t.fill.fore_color.rgb = rgb(col)
        t.line.fill.background(); t.shadow.inherit = False
    return g


def slide_context(prs, D, unit, focus_mets, focus_rxn_ids, causal_gene, mode, title, subtitle, note, callout=None):
    """callout: (reaction base ids, text): a note placed above the metabolites of those reactions."""
    A, g = D[unit], D["g"]
    nid = names(g)
    x, meas = A["x"], set(A["u"]["measured"])
    m2r, r2m = defaultdict(set), defaultdict(set)
    for m, r in g.edges.tolist():
        m2r[m].add(r); r2m[r].add(m)
    fm = {nid[n] for n in focus_mets}
    rx = set().union(*(m2r[m] for m in fm))
    mets = fm | set().union(*(r2m[r] for r in rx))
    # merge carbon channels of one reaction into one node
    rb = defaultdict(list)
    for r in rx:
        rb[base(g, r)].append(r)
    G = nx.Graph()
    for b_, rs in rb.items():
        for r in rs:
            for m in r2m[r]:
                G.add_edge(("m", m), ("r", b_))
    pos = nx.kamada_kawai_layout(G)
    xy = np.array(list(pos.values()))
    lo, hi = xy.min(0), xy.max(0)
    X0, X1, Y0, Y1 = 0.5, 9.0, 1.45, 6.75
    to = lambda p: (X0 + (p[0] - lo[0]) / (hi[0] - lo[0]) * (X1 - X0), Y0 + (p[1] - lo[1]) / (hi[1] - lo[1]) * (Y1 - Y0))
    score = {}
    for b_, rs in rb.items():
        if mode == "efs":
            score[b_] = max(A["efs"].get(r, 0.0) for r in rs)
        else:
            score[b_] = max(float(A["traffic"][r]) for r in rs)
    smax = max(score.values())
    if focus_rxn_ids is None:                     # reactions joining two metabolites of the close-up
        focus_b = {b_ for b_, rs in rb.items() if len(set().union(*(r2m[r] for r in rs)) & fm) >= 2}
    else:
        focus_b = {f.split("#")[0] for f in focus_rxn_ids}
    s = new_slide(prs, title, subtitle)
    sh = s.shapes
    # direction for the reactions that need explaining: close-up reactions and the callout's reactions
    arrow_b = set(focus_b) | (set(callout[0]) if callout else set())
    dirn = {}                                     # (metabolite, base) -> "in" (substrate), "out" (product), "both"
    for b_ in arrow_b & set(rb):
        for r in rb[b_]:
            su, pr, rv = D["sides"][r][:3]
            for m in su:
                dirn[(m, b_)] = "both" if rv else "in"
            for m in pr:
                dirn[(m, b_)] = "both" if rv else "out"
    xmax = max(abs(x.get(m, 0.0)) for m in mets)

    def met_r(m):
        r_ = 0.13 if m in fm else 0.065
        return r_ * (0.7 + 0.6 * abs(x[m]) / xmax) if x.get(m, 0) else r_

    ge = sh.add_group_shape(); ge.name = "Edges"
    for (a, b_) in G.edges():
        mnode, rnode = (a, b_) if a[0] == "m" else (b_, a)
        foc = mnode[1] in fm and rnode[1] in focus_b
        d = dirn.get((mnode[1], rnode[1]))
        col, w = ("6A6B72", 1.75) if foc else ("5A5B62", 1.1) if d else (EDGE, 0.75)
        if d is None:
            line(ge.shapes, to(pos[mnode]), to(pos[rnode]), col, w, round_cap=False)
            continue
        pm, pr_ = to(pos[mnode]), to(pos[rnode])
        a0, a1 = (pm, pr_) if d == "in" else (pr_, pm)            # draw substrate -> reaction -> product
        L = max(np.hypot(a1[0] - a0[0], a1[1] - a0[1]), 1e-6)
        u_ = ((a1[0] - a0[0]) / L, (a1[1] - a0[1]) / L)
        c_m = met_r(mnode[1]) + 0.03                                 # stop heads at the node's edge
        c_r = (0.13 if rnode[1] in focus_b else 0.08)
        c1, c0 = (c_r, c_m) if d == "in" else (c_m, c_r)
        a1 = (a1[0] - c1 * u_[0], a1[1] - c1 * u_[1])
        if d == "both":
            a0 = (a0[0] + c0 * u_[0], a0[1] + c0 * u_[1])
        arrow(ge.shapes, a0[0], a0[1], a1[0], a1[1], both=(d == "both"), col=col).line.width = Pt(w)
    gr = sh.add_group_shape(); gr.name = "Reactions"
    gc = sh.add_group_shape(); gc.name = "Causal reaction"            # drawn above the others
    placed, labels = [], []
    order = sorted(rb, key=lambda b_: (causal_gene not in {D["model"].genes.get(e) or e for r in rb[b_]
                                                            for e in g.reaction_genes[r]}, b_))
    for b_ in order:
        rs = rb[b_]
        p = to(pos[("r", b_)])
        sc = score[b_]
        foc = b_ in focus_b
        gl = {D["model"].genes.get(e) or e for r in rs for e in g.reaction_genes[r]}
        side = 0.2 if foc else 0.11
        causal_here = causal_gene in gl and foc
        tgt = gc.shapes if causal_here else gr.shapes
        if mode == "efs":
            rev = any(D["sides"][r][2] for r in rs)
            f = efs_f(sc, smax)
            side *= 0.7 + 0.6 * sc / smax                 # size follows the EFS too
            if sc <= 1e-12:
                shp = square(tgt, p, side, OFF, b_)
            elif rev:
                shp = split_square(tgt, p, side, mix(LOF, f), mix(GOF, f), b_)
            else:
                shp = square(tgt, p, side, mix(LOF, f), b_)
        else:
            shp = square(tgt, p, side, shade(sc / smax) if sc > 1e-9 else OFF, b_)
        if causal_gene in gl and foc and hasattr(shp, "line"):
            outline(shp, w=2)
        near = any(abs(p[0] - q[0]) < 0.75 and abs(p[1] - q[1]) < 0.3 for q in placed)
        if foc and gl and not near:
            placed.append(p)
            lab = ", ".join(sorted(gl))
            lab = lab if len(lab) < 22 else lab[:20] + "…"
            labels.append((p, lab, causal_gene in gl))
    gl_ = sh.add_group_shape(); gl_.name = "Reaction labels"          # drawn last, so no square covers them
    for p, lab, causal in labels:
        label(gl_.shapes, p[0], p[1] - 0.22, 1.8, lab, 10.5, LOF if causal else INK, bold=causal, align="c", h=0.22)
    gm = sh.add_group_shape(); gm.name = "Metabolites"
    for m in mets:
        p = to(pos[("m", m)])
        state = "up" if x.get(m, 0) > 0 else "down" if x.get(m, 0) < 0 else "same" if m in meas else "nm"
        foc = m in fm
        r_ = 0.13 if foc else 0.065
        if state in ("up", "down"):                     # shade follows |log2FC|, as reactions follow their score
            fx = shade_f(abs(x[m]), xmax)
            circle(gm.shapes, p, r_ * (0.7 + 0.6 * abs(x[m]) / xmax), fill=mix(UP if state == "up" else DOWN, fx),
                   name=g.node_names[m])
        else:
            c_ = circle(gm.shapes, p, r_, fill=BG, edge=INK if state == "same" else DIM, lw=1.25 if foc else 0.75,
                        name=g.node_names[m])
            if state == "nm":
                c_.line.dash_style = MSO_LINE_DASH_STYLE.DASH
        if foc:
            label(gm.shapes, p[0], p[1] + r_ + 0.11, 1.8, g.node_names[m], 11 if foc else 9.5,
                  INK if foc else MUTED, bold=foc, align="c", h=0.2)
    if callout:
        cb, ctxt = callout
        pts = [to(pos[("m", m)]) for b_ in cb if b_ in rb for r in rb[b_] for m in r2m[r] if m not in fm]
        if pts:
            w, ty = 2.6, 1.7
            mx = sum(p[0] for p in pts) / len(pts)
            cx = min(max(mx, X0 + w / 2), 9.5 - w / 2)
            top = min(p[1] for p in pts)
            gco = sh.add_group_shape(); gco.name = "Callout"
            line(gco.shapes, (mx, ty + 0.42), (mx, top - 0.12), LOF, 1.0, round_cap=False)
            label(gco.shapes, cx, ty, w, ctxt, 10.5, LOF, italic=True, align="c", h=0.8)
    label(sh, 9.6, 2.6, 3.4, note.format(n_r=len(rb), n_m=len(mets)), 13, MUTED, h=3.2)
    g_ = sh.add_group_shape(); g_.name = "Legend"
    items = [("met", "up", "increased"), ("met", "down", "decreased"), ("met", "same", "unchanged"),
             ("met", "nm", "not measured")]
    items += ([("rxn", mix(LOF, efs_f(smax * 0.1, smax)), "low EFS"), ("rxn", LOF, f"high EFS ({smax:.2f})"),
               ("split", None, "reversible"), ("rxn", OFF, "EFS 0")] if mode == "efs"
              else [("rxn", TRAF, "walk traffic"), ("rxn", OFF, "none")])
    legend(g_.shapes, 7.1, items)


def build(out):
    D = load()
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    slide_arg_close(prs, D)
    slide_context(prs, D, "arg", ["arginine", "urea", "ornithine", "citrulline", "argininosuccinate", "agmatine",
                                  "allantoate"],
                  None, "ARG1", "efs", "Arginase deficiency, zoomed out",
                  "Every reaction that touches the metabolites of the close-up, coloured by EFS",
                  "{n_r} reactions and {n_m} metabolites: every reaction using arginine, urea, ornithine, citrulline, "
                  "argininosuccinate, agmatine or allantoate.\n\nBold labels: the metabolites of the close-up. "
                  "Large squares: reactions joining two of those metabolites. Arrows (substrate → reaction → product) on the reactions discussed.\n\nShading and size follow the numbers: brighter, "
                  "larger purple = higher EFS; brighter, larger red or blue = larger change (|log2FC|).\n\n"
                  "Arginine feeds dozens of reactions, "
                  "and each one picks up its +3.96. Only arginase also has its product (urea) fall.",
                  callout=({"R_MAR05268", "R_MAR05269", "R_MAR05270", "R_MAR05283"},
                           "apoC1–3 → 17 amino acids\n(arginine is one of the products)\n"
                           "8 fall, 8 unchanged, arginine rises\n"
                           "averaged: EFS only 0.4–0.6"))
    focus_asl = [r for r, gl in ASL_MAIN + ASL_SIDE if gl]
    slide_asl_close(prs, D)
    slide_context(prs, D, "asld", ["citrulline", "argininosuccinate", "fumarate", "AMP", "carbamoyl-phosphate",
                                   "Homocitrulline", "lysine"], focus_asl, "ASL", "walk",
                  "ASL deficiency, zoomed out",
                  "Every reaction that touches the metabolites of the close-up, coloured by walk traffic",
                  "{n_r} reactions and {n_m} metabolites: every reaction using citrulline, argininosuccinate, "
                  "fumarate, AMP, carbamoyl phosphate, homocitrulline or lysine.\n\nBold labels and large squares: "
                  "the two routes of the close-up, with arrows for direction (double-headed = reversible).\n\nShading follows the numbers: brighter teal = more traffic; "
                  "brighter, larger red or blue = larger change (|log2FC|).\n\nMost reactions here carry little or no counted traffic; the "
                  "walk concentrates on the few that connect the increases to the decreases.")
    prs.save(out)
    print("wrote", out)


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/7_case_examples.pptx")
