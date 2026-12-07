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
    W, H = 16, 9
    fig, ax = canvas(W, H)
    ax.text(0.5, 8.45, "Steering: walkers avoid steps that look blocked", color=INK, fontsize=26, weight="bold",
            va="center")
    ax.text(0.5, 7.85, "step score = x(where the walker is) − x(where the step leads)      "
            "weight = e^(−β × step score),  β = 2      share = weight / sum of weights",
            color=MUTED, fontsize=15, va="center")
    mx, my = 2.3, 4.6
    met(ax, mx, my, "up", r=0.42)
    ax.text(mx, my + 0.72, "M", color=INK, fontsize=18, ha="center", weight="bold")
    ax.text(mx, my - 0.72, "x = +1", color=MUTED, fontsize=14, ha="center")
    ax.text(mx, my - 1.1, "walker is here", color=MUTED, fontsize=13, ha="center", style="italic")
    steps = [(6.3, "down", -1.0, "decreased"), (4.6, "same", 0.0, "unchanged"), (2.9, "up", 1.0, "also increased")]
    wts = [math.exp(-beta * (1.0 - v)) for _, _, v, _ in steps]
    tot = sum(wts)
    RX, DX = 4.9, 6.9
    SC, WX, BX, BW = 9.0, 10.55, 12.1, 2.6
    ax.text(SC, 7.05, "step\nscore", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    ax.text(WX, 7.05, "weight", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    ax.text(BX + BW / 2, 7.05, "share of walkers", color=INK, fontsize=14, ha="center", va="center", weight="bold")
    for (y, st_, v, lab), w in zip(steps, wts):
        s = 1.0 - v
        arrow(ax, (mx + 0.45, my + (y - my) * 0.15), (RX - 0.22, y))
        rxn(ax, RX, y)
        arrow(ax, (RX + 0.22, y), (DX - 0.36, y))
        met(ax, DX, y, st_)
        ax.text(DX, y + 0.5, f"x = {sg(v).replace('.00', '')}" if v else "x = 0", color=MUTED, fontsize=13, ha="center")
        ax.text(DX, y - 0.55, lab, color=MUTED, fontsize=13, ha="center")
        ax.text(SC, y, f"1 − ({sg(v).replace('.00', '')}) = {s:g}" if v else "1 − 0 = 1", color=INK, fontsize=15,
                ha="center", va="center")
        ax.text(WX, y, f"e^−{beta * s:g} = {w:.3f}" if s else "e^0 = 1", color=INK, fontsize=15, ha="center",
                va="center")
        for dy, share, col, tag in ((0.2, 1 / 3, "#55555C", "no steering"), (-0.2, w / tot, CAUSAL, "steered")):
            ax.add_patch(Rectangle((BX, y + dy - 0.13), BW * share, 0.26, color=col, zorder=3))
            ax.text(BX + BW * share + 0.1, y + dy, f"{100 * share:.0f}%" if share >= 0.01 else f"{100 * share:.1f}%",
                    color=INK if col == CAUSAL else MUTED, fontsize=12.5, va="center")
    ax.add_patch(Rectangle((BX, 2.0), 0.3, 0.2, color="#55555C")); ax.text(BX + 0.4, 2.1, "no steering (β = 0)",
                                                                            color=MUTED, fontsize=12.5, va="center")
    ax.add_patch(Rectangle((BX, 1.65), 0.3, 0.2, color=CAUSAL)); ax.text(BX + 0.4, 1.75, "steered (β = 2)",
                                                                        color=MUTED, fontsize=12.5, va="center")
    ax.text(0.5, 1.25, "Walkers start at increased metabolites and stop at decreased ones; only walks that arrive are "
            "counted.\nA gene's walk rank comes from the walker traffic through its reactions. Irreversible "
            "reactions are only walked forward.\nGain-of-function list: every x flips sign, so walkers avoid steps "
            "that look overactive.", color=MUTED, fontsize=13.5, va="center", linespacing=1.5)
    legend(ax, 0.3, x0=0.6, items_n=3)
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
