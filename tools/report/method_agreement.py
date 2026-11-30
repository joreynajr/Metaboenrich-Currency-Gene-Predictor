"""Do the walk and Reafect agree, or complement each other? (D30)

The head-to-head figures ask who ranks the causal gene higher. This asks how the two rankings relate:

    1. own list -> shared list: how much each method's causal-gene rank moves when both rank the same ~1,060 genes
    2. rank_difference   delta = rank_Reafect - rank_walk per comparison (positive: walk better), Wilcoxon
    3. rank_agreement    Spearman of the two causal-gene ranks, scatter with top-10 / top-50 quadrants
    4. complementarity   top-k recovery by walk, Reafect, either, both (k = 1, 5, 10, 50)
    5. top_gene_overlap  how many of each method's top-k genes the other method also puts in its top k

Every analysis is run for walk sources = increased (up) and sources = decreased (down). "Best of up/down" takes
the better of the two walk ranks per comparison AFTER seeing the causal gene: an oracle, not a blind method.

    python tools/report/method_agreement.py

Reads results/reafect_bench/units/ (per_unit.tsv, common_ranks.tsv.gz); writes results/method_agreement/.
Nothing is rerun.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, hypergeom, spearmanr, wilcoxon

ROOT = Path(__file__).resolve().parents[2]
INK, GREY = "#000000", "#8a8a8a"
GROUPS = [(True, "gene loss", "#009E73", "o"), (False, "inhibitor / gain of function", "#CC79A7", "^")]
WALKS = [("up", "Walk ↑src"), ("down", "Walk ↓src"), ("best", "Best of ↑/↓ (oracle, NOT blind)")]
KS = [1, 5, 10, 50]
BOOT = 2000

plt.rcParams.update({"font.family": "Arial", "font.size": 8, "text.color": INK, "axes.labelcolor": INK,
                     "axes.edgecolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.titlesize": 8.5,
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none"})


def save(fig, out, name):
    for ext in ("png", "svg"):
        try:
            fig.savefig(out / f"{name}.{ext}", dpi=200, bbox_inches="tight", pad_inches=0.12)
        except OSError:                                   # open in a viewer on Windows: write beside it
            fig.savefig(out / f"{name}_new.{ext}", dpi=200, bbox_inches="tight", pad_inches=0.12)
            print(f"{name}.{ext} is locked (open?); wrote {name}_new.{ext}")
    plt.close(fig)


def load(units):
    u = pd.read_csv(units / "per_unit.tsv", sep="\t")
    u["primary"] = u.primary.astype(bool)
    u["R"] = u.reafect_common_rank
    u["up"], u["down"] = u.walk_up_common_rank, u.walk_down_common_rank
    u["best"] = u[["up", "down"]].min(axis=1)
    c = pd.read_csv(units / "common_ranks.tsv.gz", sep="\t", index_col=0)
    return u, c


def legend_handles():
    return [plt.Line2D([], [], ls="", marker=m, color=col, mec="white", mew=0.4, ms=5, label=f"{lab}")
            for _, lab, col, m in GROUPS]


# ---- 1. own list -> shared list -----------------------------------------------------------------------------
def universe_shift(u, n):
    rows = []
    for key, lab, own_rank in [("reafect", "Reafect", "reafect_causal_ec_rank"), ("walk_up", "Walk ↑src", "walk_up_rank"),
                               ("walk_down", "Walk ↓src", "walk_down_rank")]:
        own, sh = u[f"{key}_own_pct"], u[f"{key}_common_pct"]
        d = sh - own
        rows.append({"method": lab, "own list": "scored enzymes (median %d)" % u.reafect_n_enzymes.median()
                     if key == "reafect" else "2,191 network genes",
                     "median own rank": u[own_rank].median(), "median own pct": own.median(),
                     "median shared rank": u[f"{key}_common_rank"].median(), "median shared pct": sh.median(),
                     "median pct change": d.median(), "units better on shared": int((d < 0).sum()),
                     "units worse on shared": int((d > 0).sum()), "units unchanged": int((d == 0).sum())})
    return pd.DataFrame(rows)


# ---- 2. rank difference -------------------------------------------------------------------------------------
def wil(x):
    x = np.asarray(x, float)
    return wilcoxon(x[x != 0]).pvalue if (x != 0).sum() >= 1 else np.nan


def rank_difference(u, out):
    stats = []
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4), sharey=True)
    for ax, (w, lab) in zip(axs, WALKS):
        v = u.assign(d=u.R - u[w]).sort_values("d").reset_index(drop=True)
        cl = v.groupby("cluster").d.median()
        s = {"walk": lab, "n": len(v), "walk better (delta > 0)": int((v.d > 0).sum()),
             "Reafect better (delta < 0)": int((v.d < 0).sum()), "tied": int((v.d == 0).sum()),
             "median delta": v.d.median(), "wilcoxon p (units)": wil(v.d),
             "clusters walk better": int((cl > 0).sum()), "clusters Reafect better": int((cl < 0).sum()),
             "clusters tied": int((cl == 0).sum()), "wilcoxon p (cluster medians)": wil(cl)}
        stats.append(s)
        ax.axhline(0, color=INK, lw=0.8)
        for prim, _, col, m in GROUPS:
            q = v[v.primary == prim]
            ax.scatter(q.index, q.d, s=16, color=col, marker=m, edgecolor="white", lw=0.4, zorder=3)
        ax.set_yscale("symlog", linthresh=10)
        ax.set_xticks([]); ax.spines["bottom"].set_visible(False)
        ax.set_title(f"{lab}\nwalk better {s['walk better (delta > 0)']}, Reafect better "
                     f"{s['Reafect better (delta < 0)']}, tied {s['tied']}\nWilcoxon p = {s['wilcoxon p (units)']:.2g} "
                     f"(clusters {s['clusters walk better']}–{s['clusters Reafect better']}, "
                     f"p = {s['wilcoxon p (cluster medians)']:.2g})", loc="left")
        ax.set_xlabel("comparisons, sorted by delta")
    axs[0].set_ylabel("delta = rank Reafect − rank walk\n(shared list of %d genes; > 0: walk better)" % 1060)
    axs[0].set_yticks([-1000, -100, -10, 0, 10, 100, 1000], ["−1000", "−100", "−10", "0", "10", "100", "1000"])
    fig.legend(handles=legend_handles(), loc="lower left", bbox_to_anchor=(0.0, -0.08), ncol=2, frameon=False)
    fig.suptitle("Rank difference per comparison, walk vs Reafect (y axis linear within ±10, log beyond)",
                 x=0.01, ha="left", weight="bold", y=1.06)
    save(fig, out, "rank_difference")
    return pd.DataFrame(stats)


# ---- 3. agreement -------------------------------------------------------------------------------------------
def quadrant(a, b):
    if a <= 10 and b <= 10:
        return "both top 10"
    if a <= 50 and b <= 50:
        return "both top 50 (not both top 10)"
    if a <= 50:
        return "walk only top 50"
    if b <= 50:
        return "Reafect only top 50"
    return "neither top 50"


QUADS = ["both top 10", "both top 50 (not both top 10)", "walk only top 50", "Reafect only top 50", "neither top 50"]


def rank_agreement(u, out, n):
    stats, quads = [], []
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True)
    for ax, (w, lab) in zip(axs, WALKS):
        rho, p = spearmanr(u[w], u.R)
        s = {"walk": lab, "spearman rho": rho, "p": p}
        for prim, glab, _, _ in GROUPS:
            q = u[u.primary == prim]
            s[f"rho {glab}"] = spearmanr(q[w], q.R)[0]
        stats.append(s)
        qd = pd.Series([quadrant(a, b) for a, b in zip(u[w], u.R)]).value_counts().reindex(QUADS, fill_value=0)
        quads.append(qd.rename(lab))
        ax.axvline(10, color=GREY, lw=0.6, ls=":"); ax.axhline(10, color=GREY, lw=0.6, ls=":")
        ax.axvline(50, color=GREY, lw=0.6, ls="--"); ax.axhline(50, color=GREY, lw=0.6, ls="--")
        ax.plot([1, n], [1, n], color=GREY, lw=0.6)
        for prim, _, col, m in GROUPS:
            q = u[u.primary == prim]
            ax.scatter(q[w], q.R, s=16, color=col, marker=m, edgecolor="white", lw=0.4, zorder=3)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(0.8, n * 1.3); ax.set_ylim(0.8, n * 1.3)
        ax.set_xlabel(f"{lab}: causal gene rank")
        ax.set_title(f"{lab}\nSpearman rho = {rho:.2f} (p = {p:.2g})\nboth top 10: {qd.iloc[0]}, both top 50: "
                     f"{qd.iloc[0] + qd.iloc[1]}, walk only: {qd.iloc[2]},\nReafect only: {qd.iloc[3]}, "
                     f"neither: {qd.iloc[4]}  (only / neither: top 50)", loc="left")
        ax.set_xticks([1, 10, 50, 100, 1000], ["1", "10", "50", "100", "1000"])
    axs[0].set_yticks([1, 10, 50, 100, 1000], ["1", "10", "50", "100", "1000"])
    axs[0].set_ylabel("Reafect: causal gene rank")
    fig.legend(handles=legend_handles(), loc="lower left", bbox_to_anchor=(0.0, -0.06), ncol=2, frameon=False)
    fig.suptitle(f"Causal-gene ranks, walk vs Reafect (shared list of {n} genes; dotted: top 10, dashed: top 50, "
                 "line: equal rank)", x=0.01, ha="left", weight="bold", y=1.13)
    save(fig, out, "rank_agreement")
    return pd.DataFrame(stats), pd.concat(quads, axis=1)


# ---- 4. complementarity -------------------------------------------------------------------------------------
def complementarity(u, out, n):
    rng = np.random.default_rng(0)
    clusters = u.cluster.unique()
    idx = {c: np.flatnonzero(u.cluster.values == c) for c in clusters}
    rows = []
    for w, lab in WALKS:
        for k in KS:
            a, b = (u[w] <= k).values, (u.R <= k).values
            either = a | b
            boot = []
            for _ in range(BOOT):
                ii = np.concatenate([idx[c] for c in rng.choice(clusters, len(clusters))])
                boot.append(either[ii].mean() - max(a[ii].mean(), b[ii].mean()))
            lo, hi = np.percentile(boot, [2.5, 97.5])
            disc_a, disc_b = int((a & ~b).sum()), int((~a & b).sum())
            rows.append({"walk": lab, "k": k, "walk recall": a.mean(), "Reafect": b.mean(), "walk only": disc_a / len(u),
                         "Reafect only": disc_b / len(u), "both": (a & b).mean(), "either": either.mean(),
                         "n walk only": disc_a, "n Reafect only": disc_b, "n both": int((a & b).sum()),
                         "n either": int(either.sum()),
                         "gain over better single": either.mean() - max(a.mean(), b.mean()),
                         "gain 95% CI (cluster bootstrap)": f"{lo:.3f} to {hi:.3f}",
                         "clusters adding to gain": len(set(u.cluster[~a & b]) if a.mean() >= b.mean()
                                                        else set(u.cluster[a & ~b])),
                         "gain expected from a random second list": (1 - max(a.mean(), b.mean())) * k / n,
                         "McNemar exact p (walk vs Reafect)": binomtest(disc_a, disc_a + disc_b).pvalue
                         if disc_a + disc_b else np.nan})
    t = pd.DataFrame(rows)
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.2), sharey=True)
    for ax, (w, lab) in zip(axs, WALKS):
        d = t[t.walk == lab]
        for col, name, style in [("either", "either", dict(color=INK, lw=2.0)),
                                 ("walk recall", "walk", dict(color=INK, lw=1.0, ls="--", marker="o", ms=3.5)),
                                 ("Reafect", "Reafect", dict(color=INK, lw=1.0, ls=":", marker="s", ms=3.5)),
                                 ("both", "both", dict(color=GREY, lw=1.0, marker="^", ms=3.5))]:
            ax.plot(d.k, d[col], label=name, **style)
        for k, e in zip(d.k, d.either):
            ax.text(k, e + 0.025, f"{e:.0%}", ha="center", fontsize=6.8)
        ax.set_xscale("log"); ax.set_xticks(KS, [str(k) for k in KS]); ax.minorticks_off()
        ax.set_ylim(0, 1); ax.set_xlabel("top k (shared list)")
        ax.set_title(lab, loc="left")
    axs[0].set_ylabel(f"fraction of {len(u)} comparisons\nwith the causal gene in the top k")
    axs[0].legend(frameon=False, loc="upper left")
    fig.suptitle("Recovery by each method, by either (union) and by both (intersection)", x=0.01, ha="left",
                 weight="bold", y=1.03)
    save(fig, out, "complementarity")
    return t


# ---- 5. top-gene overlap ------------------------------------------------------------------------------------
PAIRS = [("reafect", "walk_up", "Reafect vs walk ↑src"), ("reafect", "walk_down", "Reafect vs walk ↓src"),
         ("reafect", "flow", "Reafect vs current flow"), ("walk_up", "walk_down", "walk ↑src vs walk ↓src"),
         ("walk_up", "flow", "walk ↑src vs current flow"), ("walk_down", "flow", "walk ↓src vs current flow")]
FOUR = [("reafect", "Reafect"), ("walk_up", "Walk ↑src"), ("walk_down", "Walk ↓src"), ("flow", "Current flow")]


def top_set(r, k):
    """Genes whose tie group starts at or above rank k (ranks are mid-ranks); the tied tail is never 'top'."""
    size = r.map(r.value_counts())
    first = r - (size - 1) / 2
    return set(r.index[(first <= k) & (r < r.max())])


def top_gene_overlap(u, c, out, n):
    rows = []
    for unit, prim in zip(u.label, u.primary):
        for m1, m2, lab in PAIRS:
            r1, r2 = c[f"{unit}|{m1}"], c[f"{unit}|{m2}"]
            for k in (10, 50):
                A, B = top_set(r1, k), top_set(r2, k)
                if not A or not B:            # a walk with no sources ranks nothing
                    rows.append({"unit": unit, "primary": prim, "pair": lab, "k": k, "skipped": True})
                    continue
                x = len(A & B)
                rows.append({"unit": unit, "primary": prim, "pair": lab, "k": k, "skipped": False,
                             "n1": len(A), "n2": len(B), "shared": x, "overlap": x / min(len(A), len(B)),
                             "chance": max(len(A), len(B)) / n, "fold": (x / (len(A) * len(B) / n)),
                             "p": hypergeom.sf(x - 1, n, len(A), len(B))})
    g = pd.DataFrame(rows)
    ok = g[~g.skipped]
    summ = ok.groupby(["pair", "k"], sort=False).agg(
        units=("unit", "size"), median_shared=("shared", "median"), median_overlap=("overlap", "median"),
        median_chance=("chance", "median"), median_fold=("fold", "median"),
        units_above_chance_p05=("p", lambda p: int((p < 0.05).sum())),
        units_no_shared_gene=("shared", lambda s: int((s == 0).sum()))).reset_index()
    summ["skipped (no sources)"] = summ.apply(lambda r: int(g[(g.pair == r.pair) & (g.k == r.k)].skipped.sum()), axis=1)

    fig, axs = plt.subplots(2, 1, figsize=(10, 6.8), sharey=True)
    for ax, k in zip(axs, (10, 50)):
        ax.axvline(2.5, color=GREY, lw=0.6)
        for i, (_, _, lab) in enumerate(PAIRS):
            d = ok[(ok.pair == lab) & (ok.k == k)]
            jit = np.random.default_rng(i).uniform(-0.18, 0.18, len(d))
            for prim, _, col, m in GROUPS:
                sel = (d.primary == prim).values
                ax.scatter(i + jit[sel], d.overlap[sel], s=14, color=col, marker=m, edgecolor="white", lw=0.4,
                           zorder=3)
            ax.plot([i - 0.3, i + 0.3], [d.overlap.median()] * 2, color=INK, lw=2)
            ax.plot([i - 0.3, i + 0.3], [d.chance.median()] * 2, color=GREY, lw=1, ls="--")
            ax.text(i + 0.33, d.overlap.median(), f"{d.overlap.median():.0%}", va="center", fontsize=7)
        ax.set_xticks(range(len(PAIRS)), [p[2].replace(" vs ", " vs\n", 1) for p in PAIRS])
        ax.set_xlim(-0.5, len(PAIRS) - 0.4); ax.set_ylim(-0.03, 1.03)
        ax.set_title(f"top {k}" + ("    left: Reafect vs each of ours; right: our methods with each other" if k == 10
                                   else ""), loc="left")
        ax.set_ylabel("share of top-k genes also in the\nother method's top k (overlap coefficient)")
    h = legend_handles() + [plt.Line2D([], [], color=INK, lw=2, label="median"),
                            plt.Line2D([], [], color=GREY, lw=1, ls="--", label="expected by chance")]
    fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, -0.04), ncol=4, frameon=False)
    fig.suptitle(f"How many high-ranking genes the methods share, per comparison (shared list of {n} genes)",
                 x=0.01, ha="left", weight="bold", y=1.01)
    fig.tight_layout()
    save(fig, out, "top_gene_overlap")
    return g, summ


def four_way(u, c, out, k=50):
    """Every gene in any of the four top-k lists, by which lists hold it; mean genes per comparison."""
    pats = {}
    used = 0
    for unit in u.label:
        sets = {m: top_set(c[f"{unit}|{m}"], k) for m, _ in FOUR}
        if not all(sets.values()):
            continue
        used += 1
        for g in set().union(*sets.values()):
            key = tuple(g in sets[m] for m, _ in FOUR)
            pats[key] = pats.get(key, 0) + 1
    t = pd.DataFrame([{**{lab: k_[i] for i, (_, lab) in enumerate(FOUR)}, "genes per comparison": v / used}
                      for k_, v in pats.items()]).sort_values("genes per comparison", ascending=False)
    t["lists"] = t[[lab for _, lab in FOUR]].sum(axis=1)
    fig = plt.figure(figsize=(10, 4.6))
    ax = fig.add_axes([0.2, 0.42, 0.78, 0.5]); mx = fig.add_axes([0.2, 0.06, 0.78, 0.32], sharex=ax)
    x = np.arange(len(t))
    ax.bar(x, t["genes per comparison"], color=[INK if n_ == 4 else GREY if n_ == 1 else "#4d4d4d"
                                               for n_ in t.lists], width=0.7)
    for xi, v in zip(x, t["genes per comparison"]):
        ax.text(xi, v + 0.3, f"{v:.1f}", ha="center", fontsize=6.8)
    ax.set_ylabel(f"genes per comparison\n(mean over {used})"); ax.tick_params(axis="x", length=0, labelbottom=False)
    for j, (_, lab) in enumerate(FOUR):
        yy = len(FOUR) - 1 - j
        on = t[lab].values
        mx.scatter(x, [yy] * len(x), s=34, color=np.where(on, INK, "#dddddd"), zorder=3)
        mx.text(-0.8, yy, lab, ha="right", va="center", fontsize=8)
    for xi, row in zip(x, t[[lab for _, lab in FOUR]].values):
        ys = [len(FOUR) - 1 - j for j, v in enumerate(row) if v]
        if len(ys) > 1:
            mx.plot([xi, xi], [min(ys), max(ys)], color=INK, lw=1.2)
    mx.set_ylim(-0.6, len(FOUR) - 0.4); mx.axis("off")
    ax.set_xlim(-0.6, len(t) - 0.4)
    fig.suptitle(f"Which of the four top-{k} lists each gene is in (black bar: all four; light: one list only); "
                 f"comparisons where every method ranks genes: {used}", x=0.01, ha="left", weight="bold")
    save(fig, out, "four_way_overlap")
    return t.drop(columns="lists"), used


# ---- summary ------------------------------------------------------------------------------------------------
def md_table(df, fmt="{:.3g}"):
    cols = list(df.columns)
    f = lambda v: fmt.format(v) if isinstance(v, (float, np.floating)) else str(v)
    return "\n".join(["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)] +
                     ["| " + " | ".join(f(v) for v in r) + " |" for r in df.itertuples(index=False)])


def headline(diff, rho, comp, ov):
    L = []
    for (w, lab), d, r in zip(WALKS, diff.itertuples(), rho.itertuples()):
        c10 = comp[(comp.walk == lab) & (comp.k == 10)].iloc[0]
        c50 = comp[(comp.walk == lab) & (comp.k == 50)].iloc[0]
        L.append(f"- **{lab}**: walk better in {d[3]}, Reafect in {d[4]} (Wilcoxon p = {d[7]:.2g}; clusters "
                 f"{d[8]}–{d[9]}, p = {d[11]:.2g}). Causal-gene ranks correlate at rho = {r[2]:.2f}. Top 10: walk "
                 f"{c10['walk recall']:.0%}, Reafect {c10.Reafect:.0%}, either {c10.either:.0%} (+{c10['gain over better single']:.0%} "
                 f"over the better one, 95% CI {c10['gain 95% CI (cluster bootstrap)']}); top 50: either "
                 f"{c50.either:.0%} (+{c50['gain over better single']:.0%}, {c50['gain 95% CI (cluster bootstrap)']}).")
    for r in ov.itertuples():
        if r.pair.startswith("Reafect"):
            L.append(f"- {r.pair}, top {r.k}: median {r.median_shared:.0f} shared genes (overlap {r.median_overlap:.0%}"
                     f", chance {r.median_chance:.1%}); above chance (p < 0.05) in {r.units_above_chance_p05} of "
                     f"{r.units}.")
    return L


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default="results/reafect_bench/units")
    a.add_argument("--out", default="results/method_agreement")
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    u, c = load(Path(args.units))
    n = len(c)
    shift = universe_shift(u, n)
    diff = rank_difference(u, out)
    rho, quads = rank_agreement(u, out, n)
    comp = complementarity(u, out, n)
    per, ov = top_gene_overlap(u, c, out, n)
    four, n4 = four_way(u, c, out)
    u.assign(delta_up=u.R - u.up, delta_down=u.R - u.down, delta_best=u.R - u.best)[
        ["label", "cluster", "primary", "causal_genes", "R", "up", "down", "best", "delta_up", "delta_down",
         "delta_best"]].rename(columns={"R": "rank_reafect", "up": "rank_walk_up", "down": "rank_walk_down",
                                        "best": "rank_walk_best_oracle"}).to_csv(out / "per_unit.tsv", sep="\t",
                                                                                 index=False)
    comp.to_csv(out / "complementarity.tsv", sep="\t", index=False)
    per.to_csv(out / "top_gene_overlap_per_unit.tsv", sep="\t", index=False)

    L = ["# MetaboCatalyst: walk, current flow and Reafect, agreement and complementarity (D30)", "",
         f"{len(u)} comparisons ({int(u.primary.sum())} gene loss, {int((~u.primary).sum())} inhibitor / gain of "
         f"function; {u.cluster.nunique()} clusters). All ranks are on the shared list of {n} genes that both "
         "methods can rank (`results/reafect_bench/units/common_ranks.tsv.gz`); a gene a method leaves unscored, "
         "or every gene when a walk has no sources, sits at the tied tail rank. \"Best of up/down\" picks the "
         "better walk rank after seeing the causal gene: **an oracle, not a blind method**.",
         "", "Built by `tools/report/method_agreement.py` from existing ranks; nothing was rerun.", "",
         "## Headline", ""] + headline(diff, rho, comp, ov) + ["",
         "## 1. Own list to shared list", "",
         "Own lists differ: Reafect ranks the enzymes it scores, the walk ranks 2,191 network genes. Percentile: "
         "0 = top.", "", md_table(shift), "",
         "## 2. Rank difference (delta = rank Reafect − rank walk; > 0 walk better)", "",
         "Figure: `rank_difference.png`. Wilcoxon signed-rank on non-zero deltas; the cluster line repeats it "
         "on per-cluster median deltas, since comparisons from one study are not independent.", "",
         md_table(diff), "", "## 3. Agreement on the causal gene", "", "Figure: `rank_agreement.png`.", "",
         md_table(rho), "", md_table(quads.reset_index().rename(columns={"index": "quadrant"}), "{}"), "",
         "## 4. Complementarity: causal gene in the top k", "",
         "Figure: `complementarity.png`. Fractions of comparisons. Gain = either − the better single method; CI "
         "from 2,000 cluster bootstraps. \"Gain expected from a random second list\" is what pairing the better "
         "method with an uninformative ranking would add. McNemar compares walk-only with Reafect-only hits.",
         "", md_table(comp), "", "## 5. Shared high-ranking genes", "",
         "Figure: `top_gene_overlap.png`. For each comparison, the genes each method ranks in its top k: a tie group "
         "that starts at or above rank k is kept whole (Reafect ties genes that share an EC number), so a set can "
         "be a little larger than k; the tied tail of unscored genes is never counted. Overlap = shared genes / the "
         "smaller set; chance = the overlap expected from two random sets of those sizes; p = hypergeometric. "
         "The pairs among our own three methods are the reference for how alike two of our rankings are. "
         "Comparisons where a method ranks no gene (no sources: every gene tied) are skipped.", "", md_table(ov), "",
         "## 6. All four top-50 lists together", "",
         f"Figure: `four_way_overlap.png`. Over the {n4} comparisons where all four methods rank genes: the mean "
         "number of genes per comparison in each combination of lists (True = in that method's top 50).", "",
         md_table(four, "{:.1f}"), ""]
    (out / "summary.md").write_text("\n".join(L), encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
