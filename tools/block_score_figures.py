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


def main():
    out = ROOT / "results/figures"; out.mkdir(parents=True, exist_ok=True)
    fig_rule(out)
    fig_arginase(out)
    fig_steer(out)


if __name__ == "__main__":
    main()
