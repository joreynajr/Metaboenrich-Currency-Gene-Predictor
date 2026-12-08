"""Explainer figures for the block score, in the dark style of the deck's PKU example (results/figures/5_pku_example).

    python tools/block_score_figures.py

6_block_rule        the rule on toy reactions: both sides fit, one side only (x2), reverse pattern, reversible,
                    two products (mean per side, D46), two products with one not measured
7_block_arginase    arginase deficiency (unit "arg"): the real neighbourhood of arginine and urea, scores from the data

Writes PNG (200 dpi) and SVG to results/figures.
"""
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "tools"))

BG, INK, MUTED, RXN = "#1C1D21", "#EDEDED", "#9A9AA0", "#8E8E93"
UP, DOWN, CAUSAL, GOF = "#DB4A40", "#4A90E2", "#9B87F5", "#E0A030"
plt.rcParams.update({"font.family": "Calibri", "svg.fonttype": "none"})


def sg(v):
    """Signed number with a true minus sign."""
    return f"{v:+.2f}".replace("-", "−")


def canvas(w, h):
    fig = plt.figure(figsize=(w, h), facecolor=BG)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor(BG)
    ax.set_xlim(0, w); ax.set_ylim(0, h); ax.axis("off"); ax.set_aspect("equal")
    return fig, ax


def met(ax, x, y, state, r=0.32):
    """state: 'up', 'down', 'same' (measured, unchanged), 'nm' (not measured)."""
    if state == "up":
        ax.add_patch(Circle((x, y), r, color=UP, zorder=3))
    elif state == "down":
        ax.add_patch(Circle((x, y), r, color=DOWN, zorder=3))
    elif state == "same":
        ax.add_patch(Circle((x, y), r * 0.85, fill=False, ec=INK, lw=2.5, zorder=3))
    else:
        ax.add_patch(Circle((x, y), r * 0.85, fill=False, ec=MUTED, lw=1.8, ls=(0, (2, 2)), zorder=3))


def rxn(ax, x, y, color=RXN, s=0.34):
    ax.add_patch(Rectangle((x - s / 2, y - s / 2), s, s, color=color, zorder=3))


def arrow(ax, p, q, both=False, color=MUTED, lw=2.0):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="<|-|>" if both else "-|>", mutation_scale=14, color=color,
                                 lw=lw, shrinkA=0, shrinkB=0, zorder=2))


def legend(ax, y, x0=0.5, gap=2.6, extra=(), items_n=4):
    items = [("up", "increased"), ("down", "decreased"), ("same", "unchanged"), ("nm", "not measured")][:items_n]
    x = x0
    for st, lab in items:
        met(ax, x, y, st, r=0.17); ax.text(x + 0.3, y, lab, color=MUTED, fontsize=13, va="center"); x += gap
    for col, lab in extra:
        rxn(ax, x, y, col, s=0.26); ax.text(x + 0.3, y, lab, color=MUTED, fontsize=13, va="center"); x += gap


def fig_rule(out):
    W, H = 16, 9
    fig, ax = canvas(W, H)
    ax.text(0.5, 8.45, "Block evidence score = magnitude × support", color=INK, fontsize=26, weight="bold",
            va="center")
    ax.text(0.5, 7.85, "magnitude = average |log2FC| of the sides that fit the pattern: how big the disturbance is.",
            color=MUTED, fontsize=15, va="center")
    ax.text(0.5, 7.4, "support = number of sides that fit (substrate up, product down): how many measurements agree.",
            color=MUTED, fontsize=15, va="center")
    MX, SPX, LX, GX = 7.35, 8.45, 9.75, 10.95
    ax.text(MX, 6.55, "magnitude", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    ax.text(SPX, 6.55, "support", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    ax.text((LX + GX) / 2, 6.95, "evidence score for", color=MUTED, fontsize=14, ha="center")
    ax.text(LX, 6.55, "loss of\nfunction", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    ax.text(GX, 6.55, "gain of\nfunction", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    # (label, substrate (state, value), products [(state, value)], reversible, magnitude, support, LoF, GoF, note)
    rows = [("Both sides fit", ("up", "+2"), [("down", "−2")], False, "2", "2", "4", "0", "most support"),
            ("Substrate up only", ("up", "+2"), [("same", "0")], False, "2", "1", "2", "0",
             "same magnitude, less support"),
            ("Product down only", ("same", "0"), [("down", "−2")], False, "2", "1", "2", "0",
             "same magnitude, less support"),
            ("Reverse pattern", ("down", "−2"), [("up", "+2")], False, "2", "2", "0", "4",
             "overactive enzyme: other list"),
            ("Reversible reaction", ("up", "+2"), [("down", "−2")], True, "2", "2", "4", "4",
             "direction unknown: both lists"),
            ("Two products", ("up", "+2"), [("down", "−2"), ("down", "−2")], False, "2", "2", "4", "0",
             "side = mean of its products"),
            ("Two products, one\nnot measured", ("up", "+2"), [("down", "−2"), ("nm", "n/m")], False, "2", "2",
             "4", "0", "unmeasured product left out")]
    y, r = 5.9, 0.26
    SX, RX, PX = 3.55, 4.75, 5.95
    for lab, (s_st, s_v), prods, rv, mag, sup, lof, gof, note in rows:
        ax.text(0.5, y, lab, color=INK, fontsize=16, va="center", linespacing=0.95)
        met(ax, SX, y, s_st, r=r)
        ax.text(SX - r - 0.12, y, s_v, color=MUTED, fontsize=13, ha="right", va="center")
        arrow(ax, (SX + r + 0.05, y), (RX - 0.2, y), both=rv)
        rxn(ax, RX, y, s=0.3)
        if len(prods) == 1:
            arrow(ax, (RX + 0.2, y), (PX - r - 0.05, y), both=rv)
            met(ax, PX, y, prods[0][0], r=r)
            ax.text(PX + r + 0.12, y, prods[0][1], color=MUTED, fontsize=13, va="center")
        else:
            for (st_, v_), dy in zip(prods, (0.2, -0.2)):
                arrow(ax, (RX + 0.2, y), (PX - 0.2, y + dy * 0.9))
                met(ax, PX, y + dy, st_, r=0.16)
                ax.text(PX + 0.28, y + dy, v_, color=MUTED, fontsize=11.5, va="center")
        ax.text(MX, y, mag, color=INK, fontsize=20, ha="center", va="center")
        ax.text((MX + SPX) / 2, y, "×", color=MUTED, fontsize=18, ha="center", va="center")
        ax.text(SPX, y, sup, color=INK, fontsize=20, ha="center", va="center")
        ax.text((SPX + LX) / 2 + 0.05, y, "=", color=MUTED, fontsize=18, ha="center", va="center")
        for xc, val, col in ((LX, lof, CAUSAL), (GX, gof, GOF)):
            on = val != "0"
            ax.text(xc, y, val, color=col if on else "#55555C", fontsize=22 if on else 18,
                    weight="bold" if on else "normal", ha="center", va="center")
        ax.text(11.75, y, note, color=MUTED, fontsize=14, va="center", style="italic")
        y -= 0.8
    legend(ax, 0.3, x0=0.6)
    for ext in ("png", "svg"):
        fig.savefig(out / f"6_block_rule.{ext}", dpi=200, facecolor=BG)
    plt.close(fig)


def arg_data():
    """Block values and gene scores for the arginase-deficiency comparison, from the benchmark inputs."""
    import numpy as np
    import pandas as pd
    import blend_walk as bw
    from signed_local import reaction_sides
    os.chdir(ROOT)
    U = ROOT / "results/reafect_bench/units"
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    bw._init()
    g, u = bw._W["graph"], bw._W["units"]["arg"]
    x = bw.block_x(u)
    A, rev, genes = bw.block_tables(g, reaction_sides(g), common)
    b = bw.block_scores(A, rev, genes, x, common)
    name = {i: g.node_names[i] for i in range(g.n) if not g.is_reaction[i]}
    xs = {name[m]: v for m, v in x.items()}
    meas = {name[m] for m in u["measured"] if m in name}
    bsym = {sym.get(e, e): v for e, v in b[b > 0].items()}
    return xs, meas, bsym, int((b > 0).sum()), len(common)


def fig_arginase(out):
    xs, meas, b, n_scored, n_genes = arg_data()
    st = lambda m: ("up" if xs.get(m, 0) > 0 else "down" if xs.get(m, 0) < 0 else "same" if m in meas else "nm")
    v = lambda m: xs.get(m, 0.0)
    W, H = 16, 9
    fig, ax = canvas(W, H)
    ax.text(0.5, 8.45, "Block scores in arginase deficiency (ARG1)", color=INK, fontsize=26, weight="bold",
            va="center")
    ax.text(0.5, 7.85, "Real data: every reaction around arginine and urea, with its score", color=MUTED,
            fontsize=15, va="center")
    ax_, ay = 1.6, 4.3
    met(ax, ax_, ay, st("arginine"), r=0.42)
    ax.text(ax_, ay + 0.75, "arginine", color=INK, fontsize=17, ha="center", weight="bold")
    ax.text(ax_, ay - 0.75, f"x = {sg(v('arginine'))}", color=MUTED, fontsize=14, ha="center")
    rows = [  # (y, genes, product, reversible, causal, calc)
        (6.6, "ARG1, ARG2", "urea", False, True, None),
        (5.1, "ARG1, ARG2, GATM", "ornithine", False, False, None),
        (3.6, "NOS1–3", "citrulline", False, False, None),
        (2.1, "ASL", "argininosuccinate", True, False, None)]
    rx_, px = 4.6, 6.6
    for y, gl, prod, rv, causal, _ in rows:
        s = v("arginine") - v(prod)
        arrow(ax, (ax_ + 0.45, ay + (y - ay) * 0.12), (rx_ - 0.25, y), both=rv,
              color=CAUSAL if causal else MUTED, lw=3 if causal else 2)
        rxn(ax, rx_, y, CAUSAL if causal else RXN, s=0.42 if causal else 0.34)
        arrow(ax, (rx_ + 0.25, y), (px - 0.4, y), both=rv, color=CAUSAL if causal else MUTED, lw=3 if causal else 2)
        met(ax, px, y, st(prod))
        ax.text(rx_, y + 0.42, gl, color=CAUSAL if causal else INK, fontsize=15, ha="center",
                weight="bold" if causal else "normal")
        lab = {"up": sg(v(prod)), "down": sg(v(prod)), "same": "unchanged", "nm": "not measured"}[st(prod)]
        if prod == "urea":
            ax.text(px, y + 0.5, f"urea  {lab}", color=INK, fontsize=15, ha="center", va="center")
        else:
            ax.text(px + 0.45, y + 0.1, prod, color=INK, fontsize=15, va="center")
            ax.text(px + 0.45, y - 0.3, lab, color=MUTED, fontsize=13, va="center")
        calc = f"{v('arginine'):.2f} − ({sg(v(prod))}) = {s:.2f}" if v(prod) else f"{v('arginine'):.2f} − 0 = {s:.2f}"
        if rv:
            calc = f"|{v('arginine'):.2f} − 0| = {s:.2f}"
        ax.text(rx_ - 0.2, y - 0.5, calc, color=CAUSAL if causal else MUTED, fontsize=13, ha="left",
                weight="bold" if causal else "normal")
    # other routes into urea
    uy = 6.6
    for yy, src, gl in ((7.3, "agmatine", "AGMAT"), (5.9, "allantoate", "ALLC")):
        sxx, rxx = 10.4, 9.0
        met(ax, sxx, yy, st(src)); ax.text(sxx + 0.42, yy, src, color=INK, fontsize=14, va="center")
        arrow(ax, (sxx - 0.35, yy), (rxx + 0.22, yy))
        rxn(ax, rxx, yy)
        arrow(ax, (rxx - 0.22, yy), (px + 0.36, uy + 0.12 * (1 if yy > uy else -1)))
        ax.text(rxx, yy + 0.36, f"{gl}:  0 − ({sg(v('urea'))}) = {-v('urea'):.2f}",
                color=MUTED, fontsize=13, ha="center")
    # gene list
    tx, ty = 12.3, 4.6
    ax.text(tx, ty, "Gene block score b", color=INK, fontsize=16, weight="bold")
    ax.text(tx, ty - 0.4, f"{n_scored} of {n_genes:,} genes score > 0; top:", color=MUTED, fontsize=12.5)
    groups = [(("ARG1", "ARG2"), "two-sided"), (("NOS1", "NOS2", "NOS3", "GATM", "ASL"), "arginine up"),
              (("UMPS", "DHODH"), "orotate up"), (("AGMAT", "ALLC"), "urea down")]
    yy = ty - 0.95
    for gs, why in groups:
        val = b[gs[0]]
        lab = ", ".join(gs) if len(gs) < 4 else "NOS1–3, GATM, ASL"
        col = CAUSAL if "ARG1" in gs else INK
        ax.text(tx, yy, f"{val:.2f}", color=col, fontsize=15, weight="bold", va="center")
        ax.text(tx + 0.75, yy, lab, color=col, fontsize=14, va="center")
        ax.text(tx + 0.75, yy - 0.33, why, color=MUTED, fontsize=12, va="center", style="italic")
        yy -= 0.8
    ax.text(0.5, 0.95, "Every reaction using arginine gets its +3.96. Only arginase also has its product (urea) "
            "fall, so it scores highest.", color=INK, fontsize=15, va="center")
    legend(ax, 0.35, x0=0.6, gap=2.5, extra=((CAUSAL, "causal enzyme"),))
    for ext in ("png", "svg"):
        fig.savefig(out / f"7_block_arginase.{ext}", dpi=200, facecolor=BG)
    plt.close(fig)


def fig_steer(out, beta=2.0):
    import math
    POS, NEG, ZERO = "#9B87F5", "#2AB3A6", RXN
    W, H = 16, 9
    fig, ax = canvas(W, H)
    ax.text(0.5, 8.45, "Steering: walkers turn away from reactions that look blocked", color=INK, fontsize=26,
            weight="bold", va="center")
    ax.text(0.5, 7.85, "At each fork a walker picks a step with weight e^(−β × block score), β = 2.  "
            "Dots: where 20 walkers go.", color=MUTED, fontsize=15, va="center")
    panels = [(1.0, "Looks blocked", "avoided", POS), (0.0, "No evidence", "no change", ZERO),
              (-1.0, "Looks open (reverse pattern)", "preferred", NEG)]
    nwalk = 20
    for i, (score, title, verdict, col) in enumerate(panels):
        x0 = 0.45 + i * 5.2
        w_top = math.exp(-beta * score)
        share = w_top / (w_top + 1.0)
        ax.text(x0 + 2.35, 6.95, title, color=INK, fontsize=17, ha="center", weight="bold")
        mx, my = x0 + 0.95, 4.6
        top, bot = (x0 + 2.55, 5.85), (x0 + 2.55, 3.35)
        ends = (x0 + 4.25, 5.85), (x0 + 4.25, 3.35)
        arrow(ax, (x0 - 0.05, my), (mx - 0.33, my))
        ax.add_patch(Circle((mx, my), 0.28, fill=False, ec=MUTED, lw=2, zorder=3))
        for (rx, ry), (ex, ey), sh, c in ((top, ends[0], share, col), (bot, ends[1], 1 - share, ZERO)):
            ax.plot([mx, rx, ex], [my, ry, ey], color="#3A3B42", lw=2 + 14 * sh, solid_capstyle="round", zorder=1)
            rxn(ax, rx, ry, c, s=0.46)
            ax.add_patch(Circle((ex, ey), 0.22, fill=False, ec=MUTED, lw=1.8, zorder=3))
            k = int(round(sh * nwalk))
            seg = [((mx, my), (rx, ry)), ((rx, ry), (ex, ey))]
            L = [math.dist(a, b) for a, b in seg]
            for j in range(k):
                t = (j + 0.5) / max(k, 1) * sum(L)
                (a, b), l0 = (seg[0], 0.0) if t <= L[0] else (seg[1], L[0])
                f = (t - l0) / math.dist(a, b)
                px, py = a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])
                ax.add_patch(Circle((px, py), 0.075, color=INK, zorder=4))
            ax.text(ex + 0.38, ey, f"{100 * sh:.0f}%", color=INK, fontsize=16, va="center", weight="bold")
        ax.text(top[0], top[1] + 0.48, f"block {score:+g}".replace("+0", "0").replace("-", "−"),
                color=col if score else MUTED, fontsize=14, ha="center", weight="bold")
        ax.text(bot[0], bot[1] - 0.6, "block 0", color=MUTED, fontsize=14, ha="center")
        wt = f"e^(−2 × {score:g}) = {w_top:.2f}".replace("−2 × -1", "−2 × −1")
        ax.text(x0 + 2.35, 2.25, f"weight {wt}  vs  1", color=MUTED, fontsize=13.5, ha="center")
        ax.text(x0 + 2.35, 1.8, verdict, color=col if score else MUTED, fontsize=16, ha="center", style="italic",
                weight="bold")
    # colour key for reaction block score
    kx, ky = 0.6, 0.4
    ax.text(kx, ky, "reaction block score:", color=MUTED, fontsize=13, va="center")
    for j, (c, lab) in enumerate(((NEG, "negative (looks open)"), (ZERO, "0"), (POS, "positive (looks blocked)"))):
        xx = kx + 2.6 + j * 3.0
        rxn(ax, xx, ky, c, s=0.3); ax.text(xx + 0.3, ky, lab, color=MUTED, fontsize=13, va="center")
    ax.text(0.6, 1.0, "Walkers start at increased metabolites; only walks that reach a decreased metabolite are counted. "
            "Gain-of-function list: signs flipped.", color=MUTED, fontsize=13, va="center")
    for ext in ("png", "svg"):
        fig.savefig(out / f"8_steering.{ext}", dpi=200, facecolor=BG)
    plt.close(fig)


def toy_walk():
    """The toy network for figure 9 and its absorbing-walk traffic, computed by metaboenrich.walk."""
    import numpy as np
    from metaboenrich.network import Graph
    from metaboenrich.walk import absorbing_walk
    mets = ["S1", "S2", "A", "B", "C", "E", "D", "T1", "T2"]
    rx = {"r1": ("S1", "A"), "r2": ("S2", "B"), "r3": ("A", "C"), "r4": ("B", "C"), "r5": ("C", "T1"),
          "r6": ("C", "T2"), "r7": ("A", "E"), "r8": ("B", "D"), "r9": ("A", "T1")}
    ids = mets + list(rx)
    ix = {k: i for i, k in enumerate(ids)}
    edges, sides, arcs = [], [], []
    for r, (s, p) in rx.items():
        edges += [(ix[s], ix[r]), (ix[p], ix[r])]; sides += ["substrate", "product"]
        arcs += [(ix[s], ix[r]), (ix[r], ix[p])]
    g = Graph(node_ids=ids, node_names=ids, is_reaction=np.array([k.startswith("r") for k in ids]),
              edges=np.array(edges), arcs=np.array(arcs), reaction_genes={ix[r]: ["G" + r[1:]] for r in rx},
              index=ix, edge_side=sides)
    res = absorbing_walk(g, [ix["S1"], ix["S2"]], [ix["T1"], ix["T2"]],
                         {ix["S1"]: 2.0, ix["S2"]: 1.0, ix["T1"]: 1.0, ix["T2"]: 1.0})
    return rx, {r: float(res.conductivity[ix[r]]) for r in rx}, res.walk_info["walk_success_fraction"]


def fig_walk(out):
    import math
    from matplotlib.colors import LinearSegmentedColormap
    rx, traffic, success = toy_walk()
    cmap = LinearSegmentedColormap.from_list("traffic", ["#4A4B52", "#F2B33D"])
    tmax = max(traffic.values())
    W, H = 16, 9
    fig, ax = canvas(W, H)
    ax.text(0.5, 8.45, "Absorbing walk: where do walkers pass on their way from increased to decreased?",
            color=INK, fontsize=24, weight="bold", va="center")
    ax.text(0.5, 7.85, "1  Walkers are released at increased metabolites, in proportion to |log2FC|.    "
            "2  At each metabolite a walker picks its next reaction (steered by β).", color=MUTED, fontsize=14,
            va="center")
    ax.text(0.5, 7.45, "3  It is absorbed at a decreased metabolite; walks that hit a dead end or run past 12 reactions "
            "are discarded.    4  Traffic of the counted walks ranks the reactions and their genes.",
            color=MUTED, fontsize=14, va="center")
    P = {"S1": (1.0, 5.5), "S2": (1.0, 2.6), "A": (3.9, 5.5), "B": (3.9, 2.6), "C": (6.7, 4.05),
         "E": (6.4, 6.75), "D": (6.4, 1.7), "T1": (9.5, 5.5), "T2": (9.5, 2.6)}
    R = {"r1": (2.45, 5.5), "r2": (2.45, 2.6), "r3": (5.3, 4.8), "r4": (5.3, 3.3), "r5": (8.1, 4.8),
         "r6": (8.1, 3.3), "r7": (5.15, 6.75), "r8": (5.15, 1.7), "r9": (6.7, 5.95)}
    for r, (s, p) in rx.items():
        t = traffic[r]
        pts = [P[s], R[r], P[p]]
        if t > 1e-9:
            ax.plot(*zip(*pts), color="#3A3B42", lw=2 + 16 * t / tmax, solid_capstyle="round", zorder=1)
            seg = list(zip(pts[:-1], pts[1:]))
            L = [math.dist(a, b) for a, b in seg]
            k = max(1, int(round(14 * t / tmax)))
            for j in range(k):
                d = (j + 0.5) / k * sum(L)
                (a, b), l0 = (seg[0], 0.0) if d <= L[0] else (seg[1], L[0])
                f = (d - l0) / math.dist(a, b)
                ax.add_patch(Circle((a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])), 0.06, color=INK,
                                    zorder=2))
        else:
            ax.plot(*zip(*pts), color="#55555C", lw=1.5, ls=(0, (3, 3)), zorder=1)
        rxn(ax, *R[r], cmap(t / tmax) if t > 1e-9 else "#4A4B52", s=0.38)
        ax.text(R[r][0], R[r][1] + 0.36, "G" + r[1:], color=INK, fontsize=12.5, ha="center")
    for m, st_ in (("S1", "up"), ("S2", "up"), ("T1", "down"), ("T2", "down")):
        met(ax, *P[m], st_, r=0.34)
    for m in ("A", "B", "C"):
        ax.add_patch(Circle(P[m], 0.24, fc=BG, ec=MUTED, lw=1.8, zorder=3))
    for m in ("E", "D"):
        ax.add_patch(Circle(P[m], 0.24, fill=False, ec=MUTED, lw=1.8, zorder=3))
        ax.text(P[m][0], P[m][1], "×", color=UP, fontsize=20, ha="center", va="center", zorder=5)
        ax.text(P[m][0] + 0.4, P[m][1], "dead end:\nwalks discarded", color=MUTED, fontsize=12, va="center")
    ax.text(P["S1"][0], P["S1"][1] + 0.55, "|log2FC| 2", color=MUTED, fontsize=12.5, ha="center")
    ax.text(P["S2"][0], P["S2"][1] - 0.42, "|log2FC| 1", color=MUTED, fontsize=12.5, ha="center", va="top")
    for m in ("T1", "T2"):
        ax.text(P[m][0], P[m][1] + (0.55 if m == "T1" else -0.62), "absorbs", color=MUTED, fontsize=12.5,
                ha="center")
    # ranked traffic
    tx = 11.3
    ax.text(tx, 6.75, "Traffic → gene rank", color=INK, fontsize=17, weight="bold")
    ax.text(tx, 6.35, "share of counted walks passing each reaction", color=MUTED, fontsize=12.5)
    order = sorted(rx, key=lambda r: -traffic[r])
    vals = [traffic[r] for r in order]
    from scipy.stats import rankdata
    ranks = rankdata([-v for v in vals], method="min")
    for i, (r, v, rk) in enumerate(zip(order, vals, ranks)):
        yy = 5.8 - i * 0.5
        ax.text(tx, yy, f"#{int(rk)}", color=MUTED, fontsize=13, va="center")
        ax.text(tx + 0.55, yy, "G" + r[1:], color=INK, fontsize=13.5, va="center")
        bw_ = 2.6 * v / tmax
        if v > 1e-9:
            ax.add_patch(Rectangle((tx + 1.15, yy - 0.15), bw_, 0.3, color=cmap(v / tmax), zorder=3))
        ax.text(tx + 1.25 + bw_, yy, f"{v:.2f}", color=MUTED, fontsize=12.5, va="center")
    ax.text(0.5, 0.85, f"Computed with the package's walk on this toy network: {100 * success:.0f}% of released walkers "
            "are absorbed; G7 and G8 lead only to dead ends, so they carry no counted traffic.\n"
            "G1 ranks first because twice as many walkers start at S1. Steering is off here (every choice equal).",
            color=MUTED, fontsize=13, va="center", linespacing=1.5)
    legend(ax, 0.3, x0=0.6, items_n=2)
    for ext in ("png", "svg"):
        fig.savefig(out / f"9_absorbing_walk.{ext}", dpi=200, facecolor=BG)
    plt.close(fig)


def combine_data(lam=0.3):
    """Arginase deficiency: walk ranks (avoid walk beta 2, D46; results/beta_high), gene block scores, final ranks."""
    import pandas as pd
    from scipy.stats import rankdata
    import blend_walk as bw
    from metaboenrich.blend import gene_block, reaction_sides
    os.chdir(ROOT)
    U = ROOT / "results/reafect_bench/units"
    common = list(pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0).index)
    n = len(common)
    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    wr = pd.read_csv(ROOT / "results/beta_high/ranks.tsv.gz", sep="\t", index_col=0,
                     usecols=["ensembl_id", "arg|walk 2"])["arg|walk 2"].reindex(common)
    bw._init()
    g, u = bw._W["graph"], bw._W["units"]["arg"]
    b = gene_block(bw.block_x(u), reaction_sides(g), g, common, measured=u["measured"])
    pos = 1 - (wr - 1) / n
    fs = pos * (1 + lam * b)
    fr = pd.Series(rankdata(-fs.values, method="average"), index=common)
    t = pd.DataFrame({"sym": [sym.get(e, e) for e in common], "walk": wr, "pos": pos, "b": b, "score": fs,
                      "final": fr})
    return t, n


def fig_combine(out, lam=0.3):
    from scipy.stats import rankdata
    t, n = combine_data(lam)
    t["block"] = rankdata(-t.b.values, method="min")
    keep = t[(t.walk <= 10) | (t.final <= 10) | (t.block <= 9)].copy()
    W, H = 16, 9
    fig, ax = canvas(W, H)
    ax.text(0.5, 8.45, "Three rankings: block evidence, walk, and the two combined", color=INK, fontsize=26,
            weight="bold", va="center")
    ax.text(0.5, 7.85, f"final score = walk position × (1 + λ × b)      walk position = 1 − (walk rank − 1) / "
            f"{n:,}      λ = {lam:g}", color=MUTED, fontsize=15, va="center")
    ax.text(0.5, 7.4, "Arginase deficiency (real data): genes in the top 10 of any of the three rankings.",
            color=MUTED, fontsize=15, va="center")
    BX, WX, FX, top, step = 2.55, 5.9, 9.25, 6.5, 0.3
    heads = ((BX, "block rank", "right", "b alone"), (WX, "walk rank", "center", "walker traffic"),
             (FX, "final rank", "left", "combined"))
    for x, h, ha, sub in heads:
        ax.text(x, 7.0, h, color=INK, fontsize=15, ha=ha, weight="bold")
    order = {k: {e: top - i * step for i, e in enumerate(keep.sort_values([k, "final"]).index)}
             for k in ("block", "walk", "final")}
    for e, r in keep.iterrows():
        ev = r.b > 0
        hi = r.sym in ("ARG1", "ARG2")
        col = CAUSAL if hi else ("#8C7BD9" if ev else "#6B6B72")
        lw = 3.0 if hi else 1.3
        xs = [BX + 0.15, WX - 0.05, WX + 0.05, FX - 0.15]
        ys = [order["block"][e], order["walk"][e], order["walk"][e], order["final"][e]]
        ax.plot(xs, ys, color=col, lw=lw, alpha=1.0 if hi else 0.8, zorder=3 if hi else 2)
        for xx, yy in ((BX + 0.15, ys[0]), (WX, ys[1]), (FX - 0.15, ys[3])):
            ax.add_patch(Circle((xx, yy), 0.055, color=col, zorder=4))
        fw = "bold" if hi else "normal"
        tc = CAUSAL if hi else INK
        blab = f"#{r.block:g}  {r.sym}" if ev else f"no evidence  {r.sym}"
        ax.text(BX, ys[0], blab, color=tc if ev else MUTED, fontsize=12.5, ha="right", va="center", weight=fw)
        ax.text(WX + 0.12, ys[1], f"#{r.walk:g}", color=tc, fontsize=11.5, va="center", weight=fw, zorder=5,
                bbox=dict(boxstyle="square,pad=0.08", fc=BG, ec="none"))
        ax.text(FX, ys[3], f"{r.sym}  #{r.final:g}", color=tc, fontsize=12.5, va="center", weight=fw)
    ex = 11.4
    ax.text(ex, 7.0, "How they combine", color=INK, fontsize=16, weight="bold")
    ax.text(ex, 6.55, "The final score uses the value of b, not\nits rank: a gene's walk position is "
            "multiplied\nby 1 + 0.3 × b.\n\nBlock evidence alone ties many genes\n(NOS1–3, GATM and ASL all "
            "score 3.96)\nand says nothing about genes with no\nfootprint. The walk orders everything,\nbut "
            "near its top the positions are\nall 0.9–1, so b decides there.\n\nARG1: block #1, walk #72, "
            "final #1.\nOTC: no block evidence, walk #4, final #104.", color=MUTED, fontsize=13.5, va="top",
            linespacing=1.4)
    ax.text(0.5, 0.75, "Purple: genes with block evidence; grey: none. Block ranks of tied genes show the highest "
            "place they share. Walk steered (β = 2), capped at 12 reactions.", color=MUTED, fontsize=12.5,
            va="center")
    for ext in ("png", "svg"):
        fig.savefig(out / f"10_combining.{ext}", dpi=200, facecolor=BG)
    plt.close(fig)


def fig_flow(out):
    """Pipeline in three phases (columns). Writes the full figure (11_pipeline), the cumulative builds
    (11_pipeline_p1..p3) and transparent per-phase layers (11_pipeline_layer1..3) to stack with click animations."""
    from matplotlib.patches import FancyBboxPatch
    TRAF = "#F2B33D"
    W, H = 16, 9
    BANDS = {1: (0.3, 6.95, "Phase 1", "Inputs and mapping"), 2: (7.2, 11.55, "Phase 2", "Two readings of the data"),
             3: (11.8, 15.7, "Phase 3", "Combine and rank")}

    def draw(phases, transparent):
        fig, ax = canvas(W, H)
        if transparent:
            fig.patch.set_alpha(0); ax.patch.set_alpha(0)

        def box(x0, y0, x1, y1, title, body, ec, tc=INK):
            ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0.02,rounding_size=0.15",
                                        fc="#26272D", ec=ec, lw=2.2, zorder=2))
            cx = (x0 + x1) / 2
            ax.text(cx, y1 - 0.32 if body else (y0 + y1) / 2, title, color=tc, fontsize=15, ha="center",
                    va="center", weight="bold", zorder=3)
            if body:
                ax.text(cx, y1 - 0.68, body, color=MUTED, fontsize=12.5, ha="center", va="top", zorder=3,
                        linespacing=1.35)

        def link(p, q, label=None, col=MUTED, off=(0, 0.22), ha="center"):
            ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=16, color=col, lw=2, zorder=1,
                                         shrinkA=2, shrinkB=2))
            if label:
                ax.text((p[0] + q[0]) / 2 + off[0], (p[1] + q[1]) / 2 + off[1], label, color=col, fontsize=12.5,
                        ha=ha, va="center", style="italic")

        def band(k):
            x0, x1, name, sub = BANDS[k]
            ax.add_patch(FancyBboxPatch((x0, 1.75), x1 - x0, 5.95, boxstyle="round,pad=0.02,rounding_size=0.2",
                                        fc="#222328", ec="#3A3B42", lw=1.2, zorder=0))
            ax.text((x0 + x1) / 2, 7.38, f"{name}  ·  {sub}", color=MUTED, fontsize=14, ha="center", va="center",
                    weight="bold", zorder=3)

        if 1 in phases:
            ax.text(0.5, 8.45, "MetaboCatalyst: from metabolite changes to a ranked gene list", color=INK,
                    fontsize=26, weight="bold", va="center")
            band(1)
            box(0.6, 4.95, 3.0, 6.45, "Metabolomics", "log2FC and p\nper metabolite", MUTED)
            box(0.6, 2.25, 3.0, 3.75, "Network", "Human-GEM, pruned:\nreactions, sides, genes", MUTED)
            box(3.55, 3.35, 6.65, 5.15, "1  Map changes", "x = log2FC if significant, else 0\n"
                "increased = walk sources\ndecreased = walk targets", INK)
            link((3.0, 5.7), (3.55, 4.7))
            link((3.0, 3.0), (3.55, 3.8))
        if 2 in phases:
            band(2)
            box(7.6, 4.95, 11.15, 6.75, "2  Block evidence", "per reaction: mean x substrates\n− mean x products\n"
                "per gene: best reaction → b", CAUSAL)
            box(7.6, 2.05, 11.15, 3.95, "3  Steered absorbing walk", "increased → decreased, ≤ 12 reactions\n"
                "step weight e^(−β × score), β = 2\ntraffic of arriving walks → rank", TRAF)
            link((6.65, 4.7), (7.6, 5.6))
            link((6.65, 3.8), (7.6, 3.0))
            link((9.375, 4.95), (9.375, 3.95), "steers", col=CAUSAL, off=(0.45, 0))
        if 3 in phases:
            band(3)
            box(12.15, 4.2, 15.35, 5.7, "4  Combine", "walk position × (1 + λ × b)\nλ = 0.3", INK)
            box(12.15, 2.45, 15.35, 3.35, "Final gene ranking", "", INK)
            link((11.15, 5.85), (12.15, 5.35), "b", col=CAUSAL, off=(0.05, 0.25))
            link((11.15, 3.6), (12.15, 4.55), "walk rank", col=TRAF, off=(0.62, -0.25))
            link((13.75, 4.2), (13.75, 3.35))
            ax.add_patch(FancyBboxPatch((0.4, 0.45), 15.2, 0.85, boxstyle="round,pad=0.02,rounding_size=0.12",
                                        fc="none", ec=GOF, lw=1.6, ls=(0, (4, 3))))
            ax.text(8.0, 0.87, "Gain-of-function list: the same four steps with every x flipped (walk runs "
                    "decreased → increased; scores the overactive pattern). Built in, not yet evaluated.",
                    color=MUTED, fontsize=13, ha="center", va="center")
        return fig

    for name, ph, tr in [("11_pipeline", {1, 2, 3}, False), ("11_pipeline_p1", {1}, False),
                         ("11_pipeline_p2", {1, 2}, False), ("11_pipeline_p3", {1, 2, 3}, False),
                         ("11_pipeline_layer1", {1}, False), ("11_pipeline_layer2", {2}, True),
                         ("11_pipeline_layer3", {3}, True)]:
        fig = draw(ph, tr)
        for ext in (("png", "svg") if name == "11_pipeline" else ("png",)):
            fig.savefig(out / f"{name}.{ext}", dpi=200, facecolor="none" if tr else BG, transparent=tr)
        plt.close(fig)


def main():
    out = ROOT / "results/figures"; out.mkdir(parents=True, exist_ok=True)
    fig_rule(out)
    fig_arginase(out)
    fig_steer(out)
    fig_walk(out)
    fig_combine(out)
    fig_flow(out)


if __name__ == "__main__":
    main()
