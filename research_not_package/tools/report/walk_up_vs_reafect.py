"""Walk (sources = increased) vs Reafect: which genes each one puts at the top, and why (D32).

Only these two methods. In each comparison a gene on the shared list is in one group:
    walk only     in the walk's top 50, not Reafect's
    both          in both top-50 lists
    Reafect only  in Reafect's top 50, not the walk's
    not picked    in neither (the background)

    1_connectedness_by_group     how connected the picked genes are
    2_connectedness_drives_pick  does connectedness decide what each method picks, also among genes equally close to
                                 the data?
    3_gene_map                   every gene by connectedness, coloured by which method picks it
    4_function                   pathways of each group, with the genes behind them
    5_position_vs_data           how close each group sits to the comparison's changed / measured metabolites and to
                                 the causal gene
    6_agreement_by_data_source   how much the two top-50 lists overlap, by where the data come from
    7_recurring_genes            genes a method picks in many unrelated comparisons
plus genes.xlsx (one row per gene; one row per gene and comparison) and summary.md.

    python tools/report/walk_up_vs_reafect.py

Reads results/reafect_bench/units/ and results/method_agreement/; rebuilds the network and each comparison's
metabolite roles with the repository code (nothing reranked); writes results/walk_up_vs_reafect/.
"""
import argparse
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

from method_agreement import INK, GREY, save, top_set
from selection_profile import ROOT, build, distances, ec_codes, gene_table

K = 50
WALK, REA = "walk_up", "reafect"
GROUPS = [("walk only", "#2f5c8f"), ("both", "#000000"), ("Reafect only", "#d1670a"), ("not picked", "#bdbdbd")]
GCOL = dict(GROUPS)
WCOL, RCOL = GCOL["walk only"], GCOL["Reafect only"]


def picks(c, pu, gt, g_rxn, graph, units, model):
    """One row per gene and comparison: group, both ranks, and where the gene sits relative to the data."""
    ens = {s: e for e, s in model.genes.items()}
    rows = []
    for r in pu.itertuples():
        W, R = top_set(c[f"{r.label}|{WALK}"], K), top_set(c[f"{r.label}|{REA}"], K)
        if not W or not R:
            continue
        u = units[r.label]
        changed = set(u["sources"]) | set(u["targets"])
        causal = {x for s in r.causal_genes.split(";") for x in g_rxn.get(ens.get(s, ""), [])}
        hop_c = distances(graph, g_rxn, c.index, changed)
        d = pd.DataFrame({"comparison": r.label, "cluster": r.cluster, "gene": c.index,
                          "walk rank": c[f"{r.label}|{WALK}"].values, "Reafect rank": c[f"{r.label}|{REA}"].values,
                          # hops on the metabolite-reaction graph -> reactions in between (0 = uses it directly)
                          "uses a changed metabolite": (hop_c == 1).values,
                          "reactions to nearest changed metabolite": ((hop_c - 1) / 2).values,
                          "reactions to nearest measured metabolite":
                              ((distances(graph, g_rxn, c.index, u["measured"]) - 1) / 2).values,
                          "reactions to the causal gene": (distances(graph, g_rxn, c.index, causal) / 2).values})
        inW, inR = d.gene.isin(W), d.gene.isin(R)
        d["group"] = np.select([inW & ~inR, inW & inR, ~inW & inR], ["walk only", "both", "Reafect only"], "not picked")
        rows.append(d)
    t = pd.concat(rows, ignore_index=True)
    return t.join(gt, on="gene")


def boxes(ax, t, col, title, ylabel, log=False):
    data = [t.loc[t.group == g, col].dropna() for g, _ in GROUPS]
    bp = ax.boxplot(data, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color="white", lw=1.6))
    for b, (g, c_) in zip(bp["boxes"], GROUPS):
        b.set_facecolor(c_); b.set_edgecolor(c_)
    for i, v in enumerate(data):
        ax.annotate(f"median {v.median():.3g}", (i + 1, v.median()), xytext=(0, -11), textcoords="offset points",
                    ha="center", fontsize=6.5, color=INK)
    ax.set_xticks(range(1, 5), [f"{g}\n({len(v):,})" for (g, _), v in zip(GROUPS, data)], fontsize=7)
    if log:
        ax.set_yscale("log")
    ax.set_title(title, loc="left", fontsize=8.5); ax.set_ylabel(ylabel, fontsize=7.5)


def fig1(t, out):
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.9))
    boxes(axs[0], t, "n_reactions", "How many reactions the gene's enzyme carries out", "reactions (log scale)", True)
    boxes(axs[1], t, "hub_sum", "How busy the metabolites it acts on are",
          "summed number of connections of its\nmetabolites, per reaction (log scale)", True)
    boxes(axs[2], t, "iso_partners", "How many other genes do the same reactions", "other genes (isoenzymes)")
    fig.suptitle(f"How connected are the genes each method puts in its top {K}? (each box: all gene × comparison "
                 "pairs in the group; count below)", x=0.01, ha="left", weight="bold", y=1.02)
    fig.tight_layout()
    save(fig, out, "1_connectedness_by_group")


def rate_by_bin(t, col, rank, q=5, near=None):
    """Share of gene x comparison pairs in the method's top 50, by quintile of `col`; cluster bootstrap 95% CI."""
    s = t if near is None else t[t["uses a changed metabolite"] == near]
    bins = pd.qcut(t.drop_duplicates("gene").set_index("gene")[col].rank(method="first"), q, labels=False)
    s = s.assign(bin=s.gene.map(bins), hit=s[rank] <= K)
    obs = s.groupby("bin").hit.mean()
    rng = np.random.default_rng(0)
    cl = s.cluster.unique()
    by = {c_: g.groupby("bin").hit.agg(["sum", "size"]) for c_, g in s.groupby("cluster")}
    boot = []
    for _ in range(500):
        pick = rng.choice(cl, len(cl))
        tot = sum((by[c_] for c_ in pick), start=pd.DataFrame(0, index=obs.index, columns=["sum", "size"])).fillna(0)
        boot.append(tot["sum"] / tot["size"])
    b = pd.concat(boot, axis=1)
    return obs, b.quantile(.025, axis=1), b.quantile(.975, axis=1)


def within_rho(t, col, rank):
    """Per comparison: Spearman of rank vs `col` among genes the method actually scored (tied tail left out)."""
    out = []
    for _, d in t.groupby("comparison"):
        d = d[d[rank] < d[rank].max()]
        if len(d) > 10:
            out.append(-spearmanr(d[col], d[rank])[0])          # sign flipped: > 0 = more connected ranks higher
    return np.array(out)


def fig2(t, out):
    fig, axs = plt.subplots(2, 3, figsize=(13.5, 7.4))
    res = {}
    for row, (col, lab) in enumerate([("n_reactions", "reactions the enzyme carries out"),
                                      ("hub_sum", "how busy its metabolites are")]):
        for j, (near, ttl) in enumerate([(None, "all genes"), (True, "only genes that use a changed metabolite"),
                                         (False, "only genes that do not")]):
            ax = axs[row, j]
            for rank, name, c_ in [("walk rank", "walk", WCOL), ("Reafect rank", "Reafect", RCOL)]:
                o, lo, hi = rate_by_bin(t, col, rank, near=near)
                ax.errorbar(o.index + (0.06 if name == "Reafect" else -0.06), o, yerr=[(o - lo).clip(0), (hi - o).clip(0)], color=c_,
                            marker="o", ms=4, lw=1.4, capsize=2, label=name)
                res[(col, ttl, name)] = (o.iloc[0], o.iloc[-1])
            base = (t if near is None else t[t["uses a changed metabolite"] == near])
            ax.axhline(K / t.groupby("comparison").size().median(), color=GREY, lw=0.8, ls="--")
            ax.set_xticks(range(5), ["fewest", "", "middle", "", "most"] if col == "n_reactions"
                          else ["least busy", "", "middle", "", "busiest"], fontsize=7)
            ax.set_ylim(0, None)
            ax.set_title(f"{ttl}  ({len(base):,} pairs)", loc="left", fontsize=8)
            if j == 0:
                ax.set_ylabel(f"chance of being picked (top {K})\nby fifth of genes: {lab}", fontsize=7.5)
    axs[0, 0].legend(frameon=False, fontsize=7.5)
    axs[0, 0].text(4.2, K / t.groupby("comparison").size().median(), "random pick", fontsize=6.5, color=GREY,
                   va="bottom", ha="right")
    fig.suptitle("Does connectedness decide what each method picks?  Genes split into five equal groups by "
                 "connectedness; bars: 95% CI over studies.\nMiddle and right columns compare only genes equally "
                 "close to the data, so a slope there comes from the method, not from the measurements.",
                 x=0.01, ha="left", weight="bold", y=1.03, fontsize=9.5)
    fig.tight_layout()
    save(fig, out, "2_connectedness_drives_pick")
    rho = {(col, name): within_rho(t, col, rank) for col in ("n_reactions", "hub_sum")
           for rank, name in [("walk rank", "walk"), ("Reafect rank", "Reafect")]}
    return res, rho


def gene_summary(t):
    g = t.groupby("gene").agg(symbol=("symbol", "first"), subsystem=("subsystem", "first"),
                              reactions=("n_reactions", "first"), metabolite_busyness=("hub_sum", "first"),
                              isoenzymes=("iso_partners", "first"), comparisons=("comparison", "nunique"))
    for grp, _ in GROUPS[:3]:
        g[grp] = t[t.group == grp].groupby("gene").size().reindex(g.index).fillna(0).astype(int)
    g["walk picks"] = g["walk only"] + g["both"]
    g["Reafect picks"] = g["Reafect only"] + g["both"]
    return g.sort_values(["walk picks", "Reafect picks"], ascending=False)


def fig3(g, out, label_n=12):
    fig, ax = plt.subplots(figsize=(10.5, 7))
    n = g.comparisons.max()
    lean = (g["walk picks"] - g["Reafect picks"]) / n
    never = (g["walk picks"] + g["Reafect picks"]) == 0
    ax.scatter(g.reactions[never], g.metabolite_busyness[never], s=8, color="#e0e0e0", lw=0, label="never picked")
    sz = 8 + 160 * (g["walk picks"] + g["Reafect picks"])[~never] / (2 * n)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("rw", [RCOL, "#f2f2f2", WCOL])
    sc = ax.scatter(g.reactions[~never], g.metabolite_busyness[~never], s=sz, c=lean[~never], cmap=cmap,
                    vmin=-0.5, vmax=0.5, edgecolor="white", lw=0.4)
    lab = pd.concat([g.nlargest(label_n, "walk picks"), g.nlargest(label_n, "Reafect picks")]).drop_duplicates("symbol")
    for r in lab.itertuples():
        ax.annotate(r.symbol, (r.reactions, r.metabolite_busyness), fontsize=6.5, xytext=(3, 2),
                    textcoords="offset points", color=INK)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("reactions the gene's enzyme carries out (log scale)")
    ax.set_ylabel("how busy its metabolites are\n(summed connections per reaction, log scale)")
    cb = fig.colorbar(sc, ax=ax, fraction=0.03)
    cb.set_label("picked more often by Reafect  ←      →  by the walk\n(difference in share of comparisons)", fontsize=7)
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    ax.set_title(f"Every gene on the shared list, placed by connectedness. Dot size: how often either method picks it "
                 f"(top {K}); colour: which one. Named: the {label_n} genes each method picks most.", loc="left",
                 fontsize=8.5, weight="bold")
    save(fig, out, "3_gene_map")


def fig4(t, out, top=12):
    bg = t[t.group == "not picked"].subsystem.value_counts(normalize=True)
    share = {g: t[t.group == g].subsystem.value_counts(normalize=True) for g, _ in GROUPS[:3]}
    keep = pd.concat([share[g].head(6) for g in share]).index.unique()[:top]
    fig = plt.figure(figsize=(13, 0.42 * len(keep) + 1.6))
    ax = fig.add_axes([0.25, 0.08, 0.3, 0.8])
    y = np.arange(len(keep))[::-1]
    for i, (g, c_) in enumerate(GROUPS):
        v = [(share[g] if g in share else bg).get(s, 0) for s in keep]
        ax.barh(y + (1.5 - i) * 0.2, v, 0.2, color=c_, label=g)
    ax.set_yticks(y, keep, fontsize=7.5); ax.set_xlabel("share of the group's genes")
    ax.legend(frameon=False, fontsize=7, loc="lower right")
    ax.set_title("Which pathways each group's genes belong to", loc="left", fontsize=8.5, weight="bold")
    tx = fig.add_axes([0.57, 0.08, 0.42, 0.8]); tx.axis("off"); tx.set_ylim(-0.5, len(keep) - 0.5)
    tx.text(0, len(keep) - 0.3, "most often picked: walk only  |  Reafect only", fontsize=7.5, weight="bold", va="bottom")
    for s, yy in zip(keep, y):
        w = t[(t.group == "walk only") & (t.subsystem == s)].symbol.value_counts().head(4)
        r = t[(t.group == "Reafect only") & (t.subsystem == s)].symbol.value_counts().head(4)
        tx.text(0, yy, ", ".join(w.index) or "–", fontsize=7, color=WCOL, va="center")
        tx.text(0.52, yy, ", ".join(r.index) or "–", fontsize=7, color=RCOL, va="center")
    save(fig, out, "4_function")
    return keep, share, bg


def fig5(t, out):
    feats = [("uses a changed metabolite", "Share of genes whose enzyme directly\nuses or makes a changed metabolite",
              "share"),
             ("reactions to nearest changed metabolite", "Reactions between the gene and the\nnearest changed "
              "metabolite (0 = uses it)", "reactions"),
             ("reactions to nearest measured metabolite", "Reactions between the gene and the\nnearest measured "
              "metabolite (0 = uses it)", "reactions"),
             ("reactions to the causal gene", "Reactions between the gene and the\ntrue causal gene (0 = same "
              "reaction)", "reactions")]
    per = t.groupby(["comparison", "group"])[[f for f, _, _ in feats]].mean().reset_index()
    fig, axs = plt.subplots(1, 4, figsize=(14, 3.8))
    stats = {}
    for ax, (f, title, yl) in zip(axs, feats):
        data = [per.loc[per.group == g, f].dropna() for g, _ in GROUPS]
        bp = ax.boxplot(data, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color="white", lw=1.6))
        for b, (g, c_) in zip(bp["boxes"], GROUPS):
            b.set_facecolor(c_); b.set_edgecolor(c_)
        for i, v in enumerate(data):
            ax.annotate(f"{v.median():.2g}", (i + 1, v.median()), xytext=(0, -10), textcoords="offset points",
                        ha="center", fontsize=6.5)
        ax.set_xticks(range(1, 5), [g for g, _ in GROUPS], fontsize=7, rotation=20)
        ax.set_title(title, loc="left", fontsize=8); ax.set_ylabel(yl, fontsize=7.5)
        w = per.pivot(index="comparison", columns="group", values=f)[["walk only", "Reafect only"]].dropna()
        stats[f] = (w["walk only"].median(), w["Reafect only"].median(), wilcoxon(w["walk only"], w["Reafect only"]).pvalue)
        ax.text(0.98, 0.98, f"walk only vs Reafect only\np = {stats[f][2]:.2g}", transform=ax.transAxes, ha="right",
                va="top", fontsize=6.5)
    fig.suptitle("Where the picked genes sit relative to the comparison's data (each box: one value per comparison)",
                 x=0.01, ha="left", weight="bold", y=1.03)
    fig.tight_layout()
    save(fig, out, "5_position_vs_data")
    return stats


def fig6(pu, ov, reg, out):
    o = ov[(ov.k == K) & ~ov.skipped & (ov.pair == "Reafect vs walk ↑src")]
    o = o.merge(pu[["label", "collection", "perturbation"]], left_on="unit", right_on="label").merge(reg, on="label",
                                                                                                    how="left")
    o["data source"] = o.collection.map({"A_inborn_errors": "inborn-error patients\n(Bongaerts/Miller z-scores)",
                                         "C_workbench": "Metabolomics\nWorkbench",
                                         "D_metabolights": "MetaboLights"})
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.8), gridspec_kw={"width_ratios": [1, 1.2, 1.2, 1]})
    for ax, col in zip(axs[:3], ["data source", "sample_matrix", "perturbation"]):
        cats = o[col].fillna("?").value_counts().index.tolist()
        for i, k in enumerate(cats):
            v = o[o[col].fillna("?") == k].overlap
            ax.scatter(i + np.random.default_rng(i).uniform(-0.15, 0.15, len(v)), v, s=12, color=INK, alpha=0.6)
            ax.plot([i - 0.25, i + 0.25], [v.median()] * 2, color=INK, lw=2)
            ax.text(i + 0.28, v.median(), f"{v.median():.2f}", fontsize=7, va="center")
        ax.set_xticks(range(len(cats)), [f"{k}\n(n = {(o[col].fillna('?') == k).sum()})" for k in cats], fontsize=7,
                      rotation=20, ha="right")
        ax.set_ylim(-0.02, 0.8); ax.set_title(col.replace("_", " "), loc="left", fontsize=8.5)
    axs[0].set_ylabel(f"share of top-{K} genes the two\nmethods have in common")
    axs[3].scatter(o.n_changed, o.overlap, s=12, color=INK, alpha=0.6)
    axs[3].set_xscale("log"); axs[3].set_xlabel("changed metabolites in the network")
    rho = spearmanr(o.n_changed, o.overlap)[0]
    axs[3].set_title(f"amount of signal (Spearman {rho:.2f})", loc="left", fontsize=8.5)
    fig.suptitle("Do the walk and Reafect agree more on some kinds of data? (one dot per comparison; line: median)",
                 x=0.01, ha="left", weight="bold", y=1.03)
    fig.tight_layout()
    save(fig, out, "6_agreement_by_data_source")
    return o


def fig7(g, out, n=15):
    N = g.comparisons.max()
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.8))
    for ax, col, other, c_, name in [(axs[0], "walk picks", "Reafect picks", WCOL, "walk"),
                                     (axs[1], "Reafect picks", "walk picks", RCOL, "Reafect")]:
        d = g.nlargest(n, col)[::-1]
        ax.barh(range(len(d)), d[col] / N, color=c_, label=f"{name} picks it")
        ax.barh(range(len(d)), d[other] / N, color="none", edgecolor=INK, lw=0.8, hatch="////",
                label="the other method picks it")
        ax.set_yticks(range(len(d)), [f"{s}  ({int(r)} rxn)" for s, r in zip(d.symbol, d.reactions)], fontsize=7.5)
        ax.set_xlim(0, 0.7); ax.set_xlabel(f"share of the {N} comparisons with the gene in the top {K}")
        ax.set_title(f"The {n} genes the {name} picks most often", loc="left", fontsize=8.5)
        ax.legend(frameon=False, fontsize=7, loc="lower right")
    fig.suptitle("Genes picked again and again, whatever the comparison, are picked by the method more than by the "
                 "data", x=0.01, ha="left", weight="bold", y=1.02)
    fig.tight_layout()
    save(fig, out, "7_recurring_genes")


# ---- where each method succeeds: one row per comparison, described by its causal gene and its data ----------
PATHWAY_GROUPS = [
    ("nucleotide", ("purine", "pyrimidine", "nucleotide")),
    ("lipid / fatty acid", ("fatty", "lipid", "carnitine", "cholesterol", "sphingo", "glycerophospho", "bile",
                            "steroid", "acylglyceride", "beta oxidation", "ketone", "eicosanoid")),
    ("cofactor / vitamin", ("vitamin", "folate", "thiamine", "biotin", "riboflavin", "nicotinate", "pantothenate",
                            "porphyrin", "heme", "coenzyme", "retinol", "one carbon", "ubiquinone")),
    ("central carbon / TCA", ("glycolysis", "tricarboxylic", "pentose", "oxidative phosphorylation", "pyruvate",
                              "propanoate", "butanoate", "fructose", "galactose", "starch", "glyoxylate", "c5-branched",
                              "inositol")),
    ("amino acid / urea", ("amino", "alanine", "arginine", "glycine", "serine", "cysteine", "methionine", "lysine",
                           "tyrosine", "phenylalanine", "tryptophan", "valine", "leucine", "isoleucine", "histidine",
                           "glutamate", "aspartate", "urea", "proline", "glutathione", "taurine")),
]


def pathway_group(s):
    s = str(s).lower()
    return next((g for g, keys in PATHWAY_GROUPS if any(k in s for k in keys)), "other")


def thirds(v, labels):
    return pd.qcut(v.rank(method="first"), 3, labels=labels).astype(str)


def outcomes(pu, gt, g_rxn, graph, units, model, reg):
    ens = {s: e for e, s in model.genes.items()}
    rows = []
    for r in pu.itertuples():
        u = units[r.label]
        changed = set(u["sources"]) | set(u["targets"])
        cg = [ens[s] for s in r.causal_genes.split(";") if s in ens and s in set(gt.symbol)]
        f = gt.loc[cg]
        hop_c = distances(graph, g_rxn, cg, changed)
        hop_m = distances(graph, g_rxn, cg, u["measured"])
        rows.append({"comparison": r.label, "cluster": r.cluster, "causal gene": r.causal_genes.replace(";", ", "),
                     "collection": r.collection, "perturbation": r.perturbation, "n_changed": len(changed),
                     "pathway": f.subsystem.iloc[0], "pathway group": pathway_group(f.subsystem.iloc[0]),
                     "reactions": f.n_reactions.mean(), "busyness": f.hub_sum.mean(),
                     "uses a changed metabolite": bool((hop_c == 1).any()),
                     "uses a measured metabolite": bool((hop_m == 1).any()),
                     "Reafect can score it": bool(r.causal_scored_by_reafect),
                     "walk rank": r.walk_up_common_rank, "Reafect rank": r.reafect_common_rank})
    o = pd.DataFrame(rows).merge(reg[["label", "sample_matrix"]], left_on="comparison", right_on="label",
                                 how="left").drop(columns="label")
    o["sample_matrix"] = o.sample_matrix.fillna("not recorded").replace("", "not recorded")
    o["data source"] = o.collection.map({"A_inborn_errors": "inborn-error patients", "C_workbench": "Workbench",
                                         "D_metabolights": "MetaboLights"})
    o["reactions (thirds)"] = thirds(o.reactions, ["few", "some", "many"])
    o["busyness (thirds)"] = thirds(o.busyness, ["quiet", "medium", "busy"])
    o["changed metabolites (thirds)"] = thirds(o.n_changed, ["few", "some", "many"])
    return o


SUCCESS_PANELS = [
    ("Where the data come from", [("data source", "data source"), ("sample_matrix", "sample"),
                                  ("perturbation", "perturbation"),
                                  ("changed metabolites (thirds)", "how many metabolites changed")]),
    ("The causal gene's network position", [("reactions (thirds)", "reactions its enzyme carries out"),
                                            ("busyness (thirds)", "how busy its metabolites are"),
                                            ("uses a changed metabolite", "its enzyme uses a changed metabolite"),
                                            ("Reafect can score it", "Reafect can score it (EC in its modules)")]),
    ("The causal gene's function", [("pathway group", "pathway")]),
]


def success_bars(ax, o, col, title):
    cats = [c_ for c_ in (["few", "some", "many"] if "(thirds)" in col and "busy" not in col else
                          ["quiet", "medium", "busy"] if "busy" in col else
                          o[col].value_counts().index.tolist())]
    x = np.arange(len(cats))
    for j, (rank, c_) in enumerate([("walk rank", WCOL), ("Reafect rank", RCOL)]):
        t50 = [(o[o[col] == k][rank] <= 50).mean() for k in cats]
        t10 = [(o[o[col] == k][rank] <= 10).mean() for k in cats]
        xx = x + (j - 0.5) * 0.36
        ax.bar(xx, t50, 0.34, color=c_, alpha=0.35, edgecolor=c_)
        ax.bar(xx, t10, 0.34, color=c_)
    labels = []
    for k in cats:
        d = o[o[col] == k]
        w, r = int((d["walk rank"] < d["Reafect rank"]).sum()), int((d["walk rank"] > d["Reafect rank"]).sum())
        name = textwrap.fill(str(k).replace("_", " "), 13)
        labels.append(f"{name}\nn = {len(d)}\n{w}–{r}")
    ax.set_xticks(x, labels, fontsize=6.5)
    ax.set_ylim(0, 1); ax.set_title(title, loc="left", fontsize=8)


def fig8(o, out, name="8_where_each_method_succeeds", level=None):
    fig = plt.figure(figsize=(16, 11))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1], hspace=0.75, wspace=0.28)
    axes = []
    for row, (block, panels) in enumerate(SUCCESS_PANELS):
        for j, (col, title) in enumerate(panels):
            ax = fig.add_subplot(gs[row, j] if col != "pathway group" else gs[row, :3])
            success_bars(ax, o, col, title)
            if j == 0:
                ax.set_ylabel("share of comparisons with the\ncausal gene in the top 10 (solid)\nor top 50 (pale)",
                              fontsize=7.5)
                ax.text(0, 1.22, block, transform=ax.transAxes, fontsize=9.5, weight="bold")
            axes.append(ax)
    lg = fig.add_subplot(gs[2, 3]); lg.axis("off")
    h = [matplotlib.patches.Patch(color=WCOL, label="walk ↑src, top 10"),
         matplotlib.patches.Patch(color=WCOL, alpha=0.35, label="walk ↑src, top 50"),
         matplotlib.patches.Patch(color=RCOL, label="Reafect, top 10"),
         matplotlib.patches.Patch(color=RCOL, alpha=0.35, label="Reafect, top 50")]
    lg.legend(handles=h, frameon=False, fontsize=8, loc="upper left")
    lg.text(0, 0.05, "Under each pair of bars: number of comparisons, then\nwalk higher – Reafect higher (how many "
                     "comparisons\neach method ranked the causal gene above the other).\n"
                     "Groups are small and overlap (inborn errors are also\nthe body-fluid and inherited-defect groups), so "
                     "read\nthese as where to look, not as tests.", fontsize=7, transform=lg.transAxes, va="bottom")
    fig.suptitle(f"Under which conditions does each method find the causal gene? ({len(o)} comparisons, " +
                 (level or "shared list of 1,060 genes)"), x=0.01, ha="left", weight="bold",
                 y=0.985 if level else 0.96, fontsize=11)
    save(fig, out, name)


def merged_ranks(oc, path):
    """Walk ranks with genes that share their best reaction merged into one entry (D34 C2); Reafect's own EC ranks."""
    m = pd.read_csv(path, sep="\t").set_index("label")
    return oc.assign(**{"walk rank": oc.comparison.map(m.C2).values,
                        "Reafect rank": oc.comparison.map(m["Reafect EC"]).values})


def fig9(o, out):
    order = [g for g, _ in PATHWAY_GROUPS][::-1] + ["other"]
    o = o.assign(_g=o["pathway group"].map({g: i for i, g in enumerate(order)})).sort_values(
        ["_g", "Reafect rank"], ascending=[True, False]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(10, 0.2 * len(o) + 1.8))
    y = np.arange(len(o))
    for i, r in o.iterrows():
        ax.plot([r["walk rank"], r["Reafect rank"]], [i, i], color="#cfcfcf", lw=1, zorder=1)
    ax.scatter(o["walk rank"], y, s=22, color=WCOL, zorder=3, label="walk ↑src")
    ax.scatter(o["Reafect rank"], y, s=22, color=RCOL, zorder=3, label="Reafect")
    unsc = o[~o["Reafect can score it"]]
    ax.scatter(unsc["Reafect rank"], unsc.index, s=34, facecolor="none", edgecolor=INK, lw=0.8, zorder=4,
               label="Reafect cannot score this gene")
    ax.axvline(10, color=GREY, lw=0.6, ls=":"); ax.axvline(50, color=GREY, lw=0.6, ls="--")
    ax.set_xscale("log"); ax.set_xlim(0.8, 1300)
    ax.set_yticks(y, [f"{r['causal gene']}  ·  {r['data source']}  ·  {r.comparison[:28]}" for _, r in o.iterrows()],
                  fontsize=6)
    ax.set_ylim(-0.7, len(o) - 0.3)
    for g, d in o.groupby("pathway group", sort=False):
        ax.axhline(d.index.min() - 0.5, color=INK, lw=0.5)
        ax.text(1150, d.index.max(), g, ha="right", va="top", fontsize=8, weight="bold")
    ax.set_xlabel("rank of the causal gene (log scale; dotted: top 10, dashed: top 50; left is better)")
    ax.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0, -0.035), ncol=3)
    ax.set_title("Every comparison: the causal gene, where its data come from, and both methods' ranks, grouped by "
                 "pathway.\nA walk dot near 530 with no line to the left means the walk had no increased "
                 "metabolites to start from.", loc="left", fontsize=9, weight="bold")
    save(fig, out, "9_every_comparison")


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--agreement", default=str(ROOT / "results/method_agreement"))
    a.add_argument("--out", default=str(ROOT / "results/walk_up_vs_reafect"))
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    c = pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0)
    model, graph, units, subsys = build()
    gt, g_rxn = gene_table(model, graph, subsys, ec_codes(), c.index)
    t = picks(c, pu, gt, g_rxn, graph, units, model)
    g = gene_summary(t)

    fig1(t, out)
    res, rho = fig2(t, out)
    fig3(g, out)
    keep, share, bg = fig4(t, out)
    pos = fig5(t, out)
    reg = pd.read_csv(ROOT / "benchmarks/data_registry.tsv", sep="\t", dtype=str).fillna("")
    reg["label"] = np.where(reg.collection.isin(["C_workbench", "D_metabolights"]), reg.study + "_" + reg.sub_unit,
                            reg.sub_unit)
    nch = pd.Series({k: len(set(v["sources"]) | set(v["targets"])) for k, v in units.items()}, name="n_changed")
    reg = reg[["label", "sample_matrix"]].drop_duplicates("label").merge(nch.rename_axis("label").reset_index(),
                                                                         on="label", how="right")
    o = fig6(pu, pd.read_csv(Path(args.agreement) / "top_gene_overlap_per_unit.tsv", sep="\t"), reg, out)
    fig7(g, out)
    oc = outcomes(pu, gt, g_rxn, graph, units, model, reg)
    fig8(oc, out)
    merged = ROOT / "results/gene_consolidation/per_unit.tsv"
    om = merged_ranks(oc, merged) if merged.exists() else None
    if om is not None:
        fig8(om, out, "8b_where_each_method_succeeds_merged",
             "ranked as groups:\nwalk genes that share their best reaction merged into one entry (D34); Reafect "
             "ranked by enzyme class, EC)")
    fig9(oc, out)

    with pd.ExcelWriter(out / "genes.xlsx") as xw:
        oc.drop(columns="cluster").to_excel(xw, "causal gene per comparison", index=False)
        g.reset_index().rename(columns={"gene": "ensembl"}).to_excel(xw, "per gene", index=False)
        t[t.group != "not picked"][["comparison", "symbol", "group", "walk rank", "Reafect rank", "subsystem",
                                    "n_reactions", "hub_sum", "uses a changed metabolite",
                                    "reactions to nearest changed metabolite", "reactions to the causal gene"]
                                   ].sort_values(["comparison", "group", "walk rank"]).to_excel(
            xw, "per comparison", index=False)

    n = t.comparison.nunique()
    med = t.groupby("group")[["n_reactions", "hub_sum", "iso_partners"]].median().reindex([g_ for g_, _ in GROUPS])
    plain = {"n_reactions": "reactions the enzyme carries out", "hub_sum": "how busy its metabolites are"}
    L = [f"# MetaboCatalyst: walk (sources = increased) vs Reafect, which genes each picks (D32)", "",
         f"{n} comparisons where both methods rank genes; top {K} on the shared list of {len(c)} genes. Groups: walk "
         "only, both, Reafect only, not picked. Gene lists: `genes.xlsx`.", "",
         "## 1. Connectedness", "", "Medians over gene × comparison pairs (`1_connectedness_by_group.png`):", "",
         "| group | reactions | metabolite busyness | isoenzymes |", "|---|---|---|---|"] + \
        [f"| {k} | {v.n_reactions:.0f} | {v.hub_sum:.1f} | {v.iso_partners:.0f} |" for k, v in med.iterrows()] + \
        ["", f"Chance of being picked, least vs most connected fifth of genes (`2_connectedness_drives_pick.png`; "
             "random pick about {:.1%}):".format(K / t.groupby('comparison').size().median()), "",
         "| measure | genes compared | walk: least → most | Reafect: least → most |", "|---|---|---|---|"] + \
        [f"| {plain[col]} | {ttl} | {res[(col, ttl, 'walk')][0]:.1%} → {res[(col, ttl, 'walk')][1]:.1%} | "
         f"{res[(col, ttl, 'Reafect')][0]:.1%} → {res[(col, ttl, 'Reafect')][1]:.1%} |"
         for col in ("n_reactions", "hub_sum") for ttl in ("all genes", "only genes that use a changed metabolite",
                                                           "only genes that do not")] + \
        ["", "Within each comparison, Spearman of rank vs connectedness among the genes the method scored (> 0: "
             "more connected genes rank higher); median over comparisons and how many comparisons are > 0:", ""] + \
        [f"- {name}, {plain[col]}: median {np.median(v):.2f}; > 0 in {int((v > 0).sum())} of {len(v)}"
         for (col, name), v in rho.items()] + \
        ["", "## 2. Function", "", "Share of each group's genes by pathway (`4_function.png`):", "",
         "| pathway | walk only | both | Reafect only | not picked |", "|---|---|---|---|---|"] + \
        [f"| {s} | {share['walk only'].get(s, 0):.1%} | {share['both'].get(s, 0):.1%} | "
         f"{share['Reafect only'].get(s, 0):.1%} | {bg.get(s, 0):.1%} |" for s in keep] + \
        ["", "## 3. Position relative to the data", "", "Medians over comparisons, walk only vs Reafect only "
             "(`5_position_vs_data.png`):", ""] + \
        [f"- {f}: walk only {w:.2f}, Reafect only {r:.2f} (p = {p:.2g})" for f, (w, r, p) in pos.items()] + \
        ["", "Overlap of the two top-50 lists by data source (`6_agreement_by_data_source.png`):", ""] + \
        [f"- {k.replace(chr(10), ' ')}: median {v.median():.2f} (n = {len(v)})"
         for k, v in o.groupby("data source").overlap] + \
        ["", "## 4. Recurring genes", "", "`7_recurring_genes.png`; full counts in `genes.xlsx`, sheet \"per gene\".", "",
         "## 5. Where each method finds the causal gene", "",
         "One row per comparison, described by its causal gene and its data (`8_where_each_method_succeeds.png`, "
         "`9_every_comparison.png`; sheet \"causal gene per comparison\"). Figures 1-7 use every top-50 pick; these "
         "two use only the causal gene. Groups are small and overlap, so they show where to look, not tests.", "",
         "| condition | group | n | walk top 10 | Reafect top 10 | walk top 50 | Reafect top 50 | walk higher | "
         "Reafect higher |", "|---|---|---|---|---|---|---|---|---|"] + \
        [f"| {col} | {k} | {len(d)} | {(d['walk rank'] <= 10).mean():.0%} | {(d['Reafect rank'] <= 10).mean():.0%} | "
         f"{(d['walk rank'] <= 50).mean():.0%} | {(d['Reafect rank'] <= 50).mean():.0%} | "
         f"{int((d['walk rank'] < d['Reafect rank']).sum())} | {int((d['walk rank'] > d['Reafect rank']).sum())} |"
         for _, panels in SUCCESS_PANELS for col, _ in panels for k, d in oc.groupby(col)] + [""]
    if om is not None:
        L += ["## 6. The same, ranked as groups (D34)", "",
              "`8b_where_each_method_succeeds_merged.png`: the walk's genes that share their best reaction count as one "
              "entry; Reafect ranks its own enzyme classes (ECs). Same columns as section 5.", "",
              "| condition | group | n | walk top 10 | Reafect top 10 | walk top 50 | Reafect top 50 | walk higher | "
              "Reafect higher |", "|---|---|---|---|---|---|---|---|---|"] + \
             [f"| {col} | {k} | {len(d)} | {(d['walk rank'] <= 10).mean():.0%} | {(d['Reafect rank'] <= 10).mean():.0%} | "
              f"{(d['walk rank'] <= 50).mean():.0%} | {(d['Reafect rank'] <= 50).mean():.0%} | "
              f"{int((d['walk rank'] < d['Reafect rank']).sum())} | {int((d['walk rank'] > d['Reafect rank']).sum())} |"
              for _, panels in SUCCESS_PANELS for col, _ in panels for k, d in om.groupby(col)] + [""]
    (out / "summary.md").write_text("\n".join(L), encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
