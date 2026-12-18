"""What kind of genes does each method put at the top? (D31)

For every comparison, each gene on the shared list is put in one category per pair (Reafect vs one of ours):
"Reafect only", "both" or "ours only" (in that method's top 50), or "neither" (the background). The categories are
then described by:

    network    reactions per gene, hub contact (summed metabolite degree, top-1% hub metabolites), reaction size,
               isoenzyme partners, mitochondrial reactions
    function   Human-GEM subsystem and EC class
    data       hops to the nearest changed / measured metabolite of that comparison, distance to the causal gene;
               per comparison, Reafect-ours overlap by data source (collection, sample matrix, panel size)
    recurrence how often a method puts the same gene in its top 50 regardless of the comparison

    python tools/report/selection_profile.py

Reads results/reafect_bench/units/ and rebuilds the network and each comparison's metabolite roles with the
repository code (no ranking is rerun); writes results/selection_profile/.
"""
import argparse
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools")); sys.path.insert(0, str(Path(__file__).parent))
from method_agreement import INK, GREY, save, top_set   # noqa: E402

K = 50
OURS = [("walk_up", "Walk ↑src", "#2f5c8f", "o"), ("walk_down", "Walk ↓src", "#7fa8d8", "s"),
        ("flow", "Current flow", "#555555", "^")]
CATS = ["Reafect only", "both", "ours only", "neither"]
NET = [("n_reactions", "reactions per gene"), ("hub_sum", "hub contact\n(summed metabolite degree)"),
       ("touches_hub", "share touching a top-1%\nhub metabolite"),
       ("iso_partners", "isoenzyme partners"), ("mito", "share with a\nmitochondrial reaction")]
DATA = [("adj_changed", "share next to a\nchanged metabolite"),
        ("d_changed", "hops to nearest changed\nmetabolite (if reachable)"),
        ("d_measured", "hops to nearest\nmeasured metabolite"), ("d_causal", "reaction steps to\nthe causal gene")]


# ---- network and annotations --------------------------------------------------------------------------------
def build():
    import os
    os.chdir(ROOT)
    from metaboenrich.daa import load_name_bridge
    from metaboenrich.gem import load_subsystems
    from null_calibration import registry_units
    from reafect_bench import _network
    model, graph = _network()
    units = {u["label"]: u for u in registry_units(model, graph, load_name_bridge("data/id_translation.csv"),
                                                   "increased")[0]}
    return model, graph, units, load_subsystems("data/Human-GEM.yml")


def ec_codes(path=ROOT / "data/Human-GEM.xml"):
    out = {}
    for m in re.finditer(r'<reaction [^>]*id="([^"]+)"(.*?)</reaction>', path.read_text(encoding="utf-8"), re.S):
        ecs = re.findall(r"ec-code/([0-9][0-9.n-]*)", m.group(2))
        if ecs:
            out[m.group(1)] = ecs
    return out


def gene_table(model, graph, subsys, ecs, genes):
    deg = np.bincount(graph.edges.ravel(), minlength=graph.n).astype(float)
    mets_of = {}
    for mi, ri in graph.edges:
        mets_of.setdefault(ri, []).append(mi)
    hub = set(np.flatnonzero(~graph.is_reaction)[deg[~graph.is_reaction] >= np.quantile(deg[~graph.is_reaction], .99)])
    g_rxn = {}
    for r, gs in graph.reaction_genes.items():
        for g in gs:
            g_rxn.setdefault(g, []).append(r)

    def sbml(rid):
        return rid if rid in model.reactions else f"R_{rid}"

    rows = []
    for g in genes:
        rs = g_rxn.get(g, [])
        ids = [sbml(x) for r in rs for x in graph.reactions_of(r)]
        subs = pd.Series([s for i in ids for s in subsys.get(i, subsys.get(i.removeprefix("R_"), []))])
        ec = pd.Series([e.split(".")[0] for i in ids for e in ecs.get(i, [])])
        comps = {model.species[s].compartment for i in ids if i in model.reactions
                 for s in (*model.reactions[i].substrates, *model.reactions[i].products)}
        rows.append({"gene": g, "symbol": model.genes.get(g, g), "n_reactions": len(rs),
                     "hub_sum": np.mean([deg[mets_of.get(r, [])].sum() for r in rs]) if rs else np.nan,
                     "touches_hub": float(any(m in hub for r in rs for m in mets_of.get(r, []))),

                     "iso_partners": len({h for r in rs for h in graph.reaction_genes[r]} - {g}),
                     "mito": float("m" in comps),
                     "subsystem": subs.mode().iloc[0] if len(subs) else "(none)",
                     "ec_class": ec.mode().iloc[0] if len(ec) else "no EC"})
    return pd.DataFrame(rows).set_index("gene"), g_rxn


def distances(graph, g_rxn, genes, nodes):
    """Per gene: hops from its nearest reaction node to the nearest of `nodes` (undirected bipartite graph)."""
    if not nodes:
        return pd.Series(np.nan, index=genes)
    u, v = graph.edges.T
    A = sp.csr_matrix((np.ones(2 * len(u)), (np.r_[u, v], np.r_[v, u])), shape=(graph.n, graph.n))
    d = dijkstra(A, unweighted=True, indices=sorted(nodes), min_only=True)
    s = pd.Series({g: min((d[r] for r in g_rxn.get(g, [])), default=np.nan) for g in genes})
    return s.replace(np.inf, np.nan)                     # no path: missing, counted in "unreachable"


# ---- per comparison ----------------------------------------------------------------------------------------
def categories(c, unit, m):
    R, M = top_set(c[f"{unit}|reafect"], K), top_set(c[f"{unit}|{m}"], K)
    if not R or not M:
        return None
    cat = pd.Series("neither", index=c.index)
    cat[list(R - M)] = "Reafect only"; cat[list(M - R)] = "ours only"; cat[list(R & M)] = "both"
    return cat


def long_table(pu, c, gt, g_rxn, graph, units, model):
    ens = {s: e for e, s in model.genes.items()}
    rows = []
    for r in pu.itertuples():
        u = units[r.label]
        changed = set(u["sources"]) | set(u["targets"])
        causal_rx = {x for s in r.causal_genes.split(";") for x in g_rxn.get(ens.get(s, ""), [])}
        d = pd.DataFrame({"d_changed": distances(graph, g_rxn, c.index, changed),
                          "d_measured": distances(graph, g_rxn, c.index, u["measured"]),
                          "d_causal": distances(graph, g_rxn, c.index, causal_rx) / 2})
        d["unreachable"] = d.d_changed.isna().astype(float)
        d["adj_changed"] = (d.d_changed == 1).astype(float)
        for m, *_ in OURS:
            cat = categories(c, r.label, m)
            if cat is None:
                continue
            rows.append(d.assign(unit=r.label, cluster=r.cluster, pair=m, cat=cat.values))
    t = pd.concat(rows).rename_axis("gene").reset_index()
    return t.join(gt, on="gene")


def per_unit_means(t, cols):
    return t.groupby(["pair", "unit", "cat"])[cols].mean().reset_index()


def compare(pm, cols):
    rows = []
    for m, lab, *_ in OURS:
        d = pm[pm.pair == m]
        for f in cols:
            w = d.pivot(index="unit", columns="cat", values=f)
            row = {"method": lab, "feature": f}
            for k in CATS:
                row[k] = w[k].median() if k in w else np.nan
            both = w[["Reafect only", "ours only"]].dropna() if {"Reafect only", "ours only"} <= set(w) else []
            row["units"] = len(both)
            row["p (ours only vs Reafect only)"] = wilcoxon(both["ours only"], both["Reafect only"]).pvalue \
                if len(both) > 5 and (both["ours only"] != both["Reafect only"]).any() else np.nan
            rows.append(row)
    return pd.DataFrame(rows)


def dot_panels(stats, feats, out, name, title, ncol=3):
    nrow = int(np.ceil(len(feats) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 2.7 * nrow), squeeze=False)
    for ax, (f, lab) in zip(axs.flat, feats):
        for j, (m, mlab, col, mk) in enumerate(OURS):
            s = stats[(stats.feature == f) & (stats.method == mlab)].iloc[0]
            x = np.arange(len(CATS)) + (j - 1) * 0.14
            ax.plot(x, [s[k] for k in CATS], color=col, marker=mk, ms=5, lw=0.8, label=mlab)
        ax.set_xticks(range(len(CATS)), ["Reafect\nonly", "both", "ours\nonly", "neither\n(background)"])
        ax.set_title(lab, loc="left", fontsize=8)
        ax.tick_params(axis="x", labelsize=7)
    for ax in axs.flat[len(feats):]:
        ax.axis("off")
    axs[0, 0].legend(frameon=False, fontsize=7)
    fig.suptitle(title, x=0.01, ha="left", weight="bold")
    fig.tight_layout()
    save(fig, out, name)


def enrichment(t, col, top=4):
    rows = []
    for m, lab, *_ in OURS:
        d = t[t.pair == m]
        bg = d[d.cat == "neither"][col].value_counts(normalize=True)
        for k in CATS[:3]:
            fr = d[d.cat == k][col].value_counts(normalize=True)
            n = int((d.cat == k).sum())
            for s, v in fr.items():
                rows.append({"method": lab, "cat": k, col: s, "share": v, "background": bg.get(s, 0),
                             "log2 enrichment": np.log2((v + 1e-3) / (bg.get(s, 0) + 1e-3)), "n": n})
    e = pd.DataFrame(rows)
    keep = e.sort_values("share", ascending=False).groupby(["method", "cat"]).head(top)[col].unique()
    return e, list(keep)


def function_fig(e, keep, ec, out):
    cols = [(m, k) for _, m, *_ in OURS for k in CATS[:3]]
    M = np.array([[e[(e.method == m) & (e.cat == k) & (e.subsystem == s)]["log2 enrichment"].sum()
                   if len(e[(e.method == m) & (e.cat == k) & (e.subsystem == s)]) else np.nan for m, k in cols]
                  for s in keep])
    fig = plt.figure(figsize=(11, 0.32 * len(keep) + 3.2))
    ax = fig.add_axes([0.32, 0.30, 0.55, 0.62])
    im = ax.imshow(M, cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
    ax.set_yticks(range(len(keep)), keep, fontsize=7)
    ax.set_xticks(range(len(cols)), [f"{m}\n{k}" for m, k in cols], fontsize=6.5, rotation=90)
    for i in range(len(keep)):
        for j in range(len(cols)):
            if not np.isnan(M[i, j]):
                ax.text(j, i, f"{M[i, j]:.1f}", ha="center", va="center", fontsize=5.8, color=INK)
    for x in (2.5, 5.5):
        ax.axvline(x, color=INK, lw=0.8)
    cb = fig.colorbar(im, ax=ax, fraction=0.03); cb.set_label("log2 share vs background", fontsize=7)
    ax.set_title("Subsystems: enrichment over the genes no method picked (most common subsystems of each category)",
                 loc="left", fontsize=8.5, weight="bold")
    ax2 = fig.add_axes([0.32, 0.04, 0.55, 0.12])
    classes = ["1", "2", "3", "4", "5", "6", "7", "no EC"]
    names = {"1": "oxido-\nreductase", "2": "transferase", "3": "hydrolase", "4": "lyase", "5": "isomerase",
             "6": "ligase", "7": "translocase", "no EC": "no EC"}
    w = 0.8 / 4
    for j, (lab, col) in enumerate([("Reafect only", "#d1670a"), ("both", INK), ("ours only", "#2f5c8f"),
                                    ("neither", "#cccccc")]):
        d = ec[(ec.method == "Walk ↑src") & (ec.cat == lab)].set_index("ec_class")["share"] if lab != "neither" \
            else ec[ec.method == "Walk ↑src"].drop_duplicates("ec_class").set_index("ec_class")["background"]
        ax2.bar(np.arange(len(classes)) + (j - 1.5) * w, [d.get(x, 0) for x in classes], w, color=col, label=lab)
    ax2.set_xticks(range(len(classes)), [names[x] for x in classes], fontsize=6.5)
    ax2.set_ylabel("share", fontsize=7); ax2.legend(frameon=False, fontsize=6.5, ncol=4, loc="upper right")
    ax2.set_title("EC class, Reafect vs walk ↑src", loc="left", fontsize=8)
    save(fig, out, "selection_function")


def data_source_fig(pu, ov, reg, out):
    o = ov[(ov.k == K) & (~ov.skipped)].copy()
    o["method"] = o.pair.map({"Reafect vs walk ↑src": "Walk ↑src", "Reafect vs walk ↓src": "Walk ↓src",
                              "Reafect vs current flow": "Current flow"})
    o = o.dropna(subset=["method"]).merge(pu[["label", "collection", "perturbation", "n_measured"]],
                                          left_on="unit", right_on="label")
    o = o.merge(reg, on="label", how="left")
    o["source"] = o.collection.map({"A_inborn_errors": "A inborn errors (z)", "B_published": "B published",
                                    "C_workbench": "C Workbench", "D_metabolights": "D MetaboLights"}).fillna(o.collection)
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.6), gridspec_kw={"width_ratios": [1.2, 1.2, 1.2, 1]})
    for ax, col, lab in zip(axs[:3], ["source", "sample_matrix", "perturbation"],
                            ["data source", "sample matrix", "perturbation"]):
        cats = o[col].fillna("?").value_counts().index.tolist()
        for j, (m, mlab, c_, mk) in enumerate(OURS):
            d = o[o.method == mlab]
            for i, k in enumerate(cats):
                v = d[d[col].fillna("?") == k].overlap
                ax.scatter(np.full(len(v), i + (j - 1) * 0.22), v, s=9, color=c_, marker=mk, alpha=0.7)
                ax.plot([i + (j - 1) * 0.22 - 0.09, i + (j - 1) * 0.22 + 0.09], [v.median()] * 2, color=INK, lw=1.6)
        ax.set_xticks(range(len(cats)), [f"{k}\n(n={int((o[o.method == 'Walk ↑src'][col].fillna('?') == k).sum())})"
                                         for k in cats], fontsize=6.5, rotation=30, ha="right")
        ax.set_title(lab, loc="left", fontsize=8); ax.set_ylim(-0.02, 1)
    axs[0].set_ylabel("Reafect–ours top-50 overlap")
    ax = axs[3]
    for m, mlab, c_, mk in OURS:
        d = o[o.method == mlab]
        ax.scatter(d.n_changed, d.overlap, s=10, color=c_, marker=mk, alpha=0.8, label=mlab)
    ax.set_xscale("log"); ax.set_xlabel("changed metabolites in the network"); ax.set_title("signal size", loc="left",
                                                                                          fontsize=8)
    ax.legend(frameon=False, fontsize=6.5)
    fig.suptitle("Does agreement with Reafect depend on where the data come from? (one point per comparison and method; "
                 "bar: median)", x=0.01, ha="left", weight="bold", y=1.02)
    save(fig, out, "selection_data_source")
    return o


def recurrence(c, pu, gt, out):
    rows, tops = [], []
    meths = [("reafect", "Reafect", "#d1670a")] + [(m, l, col) for m, l, col, _ in OURS]
    fig, axs = plt.subplots(1, 2, figsize=(11, 3.4))
    for m, lab, col in meths:
        sets = [top_set(c[f"{u}|{m}"], K) for u in pu.label]
        sets = [s for s in sets if s]
        cnt = pd.Series([g for s in sets for g in s]).value_counts()
        frac = cnt / len(sets)
        slots = sum(len(s) for s in sets)
        rows.append({"method": lab, "comparisons": len(sets), "distinct genes in any top 50": len(cnt),
                     "share of top-50 slots held by genes in >= 25% of comparisons": cnt[frac >= .25].sum() / slots,
                     "genes in >= 25% of comparisons": int((frac >= .25).sum()),
                     "genes in >= 50% of comparisons": int((frac >= .5).sum())})
        for g, n in cnt.head(10).items():
            tops.append({"method": lab, "gene": gt.symbol.get(g, g), "comparisons": n, "share": n / len(sets),
                         "subsystem": gt.subsystem.get(g), "reactions": gt.n_reactions.get(g),
                         "hub contact": gt.hub_sum.get(g)})
        xs = np.sort(frac.values)[::-1]
        axs[0].plot(np.arange(1, len(xs) + 1), xs, color=col, lw=1.4, label=lab)
    axs[0].set_xscale("log"); axs[0].set_xlabel("genes, most often picked first"); axs[0].legend(frameon=False, fontsize=7)
    axs[0].set_ylabel(f"share of comparisons with the\ngene in the top {K}")
    axs[0].set_title("How often the same genes come back", loc="left", fontsize=8.5)
    r = pd.DataFrame(rows)
    axs[1].barh(r.method[::-1], r["share of top-50 slots held by genes in >= 25% of comparisons"][::-1],
                color=[c_ for _, _, c_ in meths][::-1])
    for i, v in enumerate(r["share of top-50 slots held by genes in >= 25% of comparisons"][::-1]):
        axs[1].text(v + 0.01, i, f"{v:.0%}", va="center", fontsize=7)
    axs[1].set_xlim(0, 1); axs[1].set_xlabel(f"share of top-{K} slots taken by genes that are in the top {K}\nof at "
                                             "least a quarter of all comparisons")
    axs[1].set_title("Top lists filled by the same recurring genes", loc="left", fontsize=8.5)
    fig.tight_layout()
    save(fig, out, "selection_recurrence")
    return r, pd.DataFrame(tops)


def md(df, fmt="{:.3g}"):
    cols = list(df.columns)
    f = lambda v: fmt.format(v) if isinstance(v, (float, np.floating)) else str(v)
    return "\n".join(["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)] +
                     ["| " + " | ".join(f(v) for v in r) + " |" for r in df.itertuples(index=False)])


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--agreement", default=str(ROOT / "results/method_agreement"))
    a.add_argument("--out", default=str(ROOT / "results/selection_profile"))
    args = a.parse_args(argv)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    pu = pd.read_csv(Path(args.units) / "per_unit.tsv", sep="\t")
    c = pd.read_csv(Path(args.units) / "common_ranks.tsv.gz", sep="\t", index_col=0)
    model, graph, units, subsys = build()
    gt, g_rxn = gene_table(model, graph, subsys, ec_codes(), c.index)
    t = long_table(pu, c, gt, g_rxn, graph, units, model)
    feats = [f for f, _ in NET + DATA]
    pm = per_unit_means(t, feats)
    st = compare(pm, feats)
    dot_panels(st, NET, out, "selection_network", f"Network properties of the genes in the top {K} (median over "
               "comparisons of each category's mean)")
    dot_panels(st, DATA, out, "selection_data", f"Where the top-{K} genes sit relative to the comparison's data "
               "(median over comparisons)", ncol=3)
    e, keep = enrichment(t, "subsystem")
    ec, _ = enrichment(t, "ec_class", top=8)
    function_fig(e, keep, ec, out)
    reg = pd.read_csv(ROOT / "benchmarks/data_registry.tsv", sep="\t", dtype=str).fillna("")
    reg["label"] = np.where(reg.collection.isin(["C_workbench", "D_metabolights"]), reg.study + "_" + reg.sub_unit,
                            reg.sub_unit)
    n_changed = pd.Series({k: len(set(v["sources"]) | set(v["targets"])) for k, v in units.items()}, name="n_changed")
    reg = reg[["label", "sample_matrix", "data_format"]].drop_duplicates("label").merge(
        n_changed.rename_axis("label").reset_index(), on="label", how="right")
    ov = pd.read_csv(Path(args.agreement) / "top_gene_overlap_per_unit.tsv", sep="\t")
    ds = data_source_fig(pu, ov, reg, out)
    rec, tops = recurrence(c, pu, gt, out)
    gt.to_csv(out / "gene_features.tsv", sep="\t")
    st.to_csv(out / "category_features.tsv", sep="\t", index=False)
    e.to_csv(out / "subsystem_enrichment.tsv", sep="\t", index=False)
    tops.to_csv(out / "recurrent_genes.tsv", sep="\t", index=False)
    by_src = ds.groupby(["method", "source"]).overlap.agg(["size", "median"]).reset_index()
    by_mat = ds.groupby(["method", "sample_matrix"]).overlap.agg(["size", "median"]).reset_index()
    rho = ds.groupby("method")[["overlap", "n_changed"]].corr(method="spearman").xs("overlap", level=1).n_changed
    big = e[(e.n >= 50)].sort_values("log2 enrichment", ascending=False)
    L = ["# MetaboCatalyst: what kind of genes each method puts at the top (D31)", "",
         f"Top {K} on the shared list of {len(c)} genes, per comparison. For each of our methods, every gene is "
         "\"Reafect only\", \"both\", \"ours only\" or \"neither\" (the background). Feature values are averaged "
         "within each comparison and category, then the median over comparisons is shown; p is a paired Wilcoxon "
         "of \"ours only\" vs \"Reafect only\" over comparisons that have both.", "",
         "Built by `tools/report/selection_profile.py`; nothing reranked.", "",
         "## 1. Network properties and position relative to the data", "",
         "Figures: `selection_network.png`, `selection_data.png`. Hops are counted on the metabolite-reaction "
         "graph (1 = the gene's reaction uses a changed metabolite); reaction steps to the causal gene = hops / 2.",
         "", md(st), "", "## 2. Function", "",
         "Figure: `selection_function.png`. Subsystem = the most common Human-GEM subsystem of the gene's reactions; "
         "EC class from Human-GEM's reaction annotations. Shares are pooled over comparisons (genes repeat across "
         "comparisons, so these are descriptive, not tests). Most enriched subsystems (categories with >= 50 "
         "gene-comparison pairs):", "",
         md(big.groupby(["method", "cat"]).head(3)[["method", "cat", "subsystem", "share", "background",
                                                     "log2 enrichment", "n"]]), "",
         "## 3. Data source", "",
         "Figure: `selection_data_source.png`. Reafect–ours top-50 overlap per comparison.", "",
         md(by_src), "", md(by_mat), "",
         "Spearman, overlap vs number of changed metabolites: " +
         ", ".join(f"{m} {v:.2f}" for m, v in rho.items()), "",
         "## 4. Recurrence", "",
         "Figure: `selection_recurrence.png`. A gene that sits in the top 50 of many unrelated comparisons is "
         "picked by the method's structure more than by the data.", "", md(rec), "", md(tops, "{:.2f}"), ""]
    (out / "summary.md").write_text("\n".join(L), encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
