"""Two bins, each scored against its own null, merged by p (D39).

Per comparison, shared-list genes are split before ranking: bin 1 = a reaction touches a measured metabolite,
bin 2 = the rest. Bin 1 is scored by the D38 N2 block score, bin 2 by the walk's rank (sources = increased, whole
network). Each score becomes a permutation p (B shuffles of the measured metabolites' labels, shared by both bins);
one list is ranked by p, ties by within-bin rank / bin size.

    python tools/binned_calibrated.py [--perms 500] [--workers 4]

Per-comparison results are cached in results/binned_calibrated/units/ (rerun resumes). Writes
results/binned_calibrated/: ranks.tsv.gz, per_unit.tsv, summary.md, 1_top_k.png/.svg, 2_causal_p_by_bin.png/.svg.
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "research_not_package/tools")); sys.path.insert(0, str(ROOT / "research_not_package/tools/report"))
_W = {}


def _init():
    os.chdir(ROOT)
    from correction_eval import Evaluator
    from metaboenrich.daa import load_name_bridge
    from null_calibration import Calibrator
    from reafect_bench import _network
    from signed_local import reaction_sides
    from signed_walk import unit_inputs
    model, graph = _network()
    bridge = load_name_bridge("data/id_translation.csv")
    _W.update(model=model, graph=graph, units=unit_inputs(model, graph, bridge), sides=reaction_sides(graph),
              ev=Evaluator(model, graph, bridge, Calibrator(graph, None, "flow"), "walk", "increased"))


def walk_ranks(src, tgt, phi, ground, common):
    """The benchmark walk's gene ranks (lower = better), on the shared list."""
    from metaboenrich.scoring import node_table, reaction_table
    from metaboenrich.walk import absorbing_walk
    g, ev = _W["graph"], _W["ev"]
    if not src or not (tgt or ground):
        return np.full(len(common), (1 + len(ev.universe)) / 2.0)
    res = absorbing_walk(g, src, tgt, phi, kappa=None, ground=ground)
    rxn = reaction_table(node_table(g, res), g, _W["model"], set(src) | set(tgt), ["conductivity", "bottleneck"])
    return ev.gene_ranks(rxn, rxn.final_score)[0].reindex(common).to_numpy(float)


def run_unit(args):
    """One comparison: bins, observed statistics, permutation p, merged rank, per shared-list gene."""
    label, common, perms, seed = args
    from reafect_bench import z_from_p
    g, u = _W["graph"], _W["units"][label]
    measured = list(dict.fromkeys(u["measured"]))
    mi = {m: i for i, m in enumerate(measured)}
    t = u["daa"].assign(z=lambda d: z_from_p(d.log2fc, d.p))
    t = t.loc[t.z.abs().sort_values(ascending=False).index].drop_duplicates("node")
    z = np.array([dict(zip(t.node, t.z)).get(m, 0.0) for m in measured])
    assert set(u["sources"]) | set(u["targets"]) <= set(mi)

    # bin 1: reactions touching a measured metabolite, as a signed reaction x metabolite matrix
    rx, rows, rev = [], [], []
    for r, (s, p, rv) in _W["sides"].items():
        a = np.zeros(len(measured))
        for m in s:
            if m in mi:
                a[mi[m]] += 1
        for m in p:
            if m in mi:
                a[mi[m]] -= 1
        if any(m in mi for m in list(s) + list(p)):
            rx.append(r); rows.append(a); rev.append(rv)
    A, rev = np.array(rows), np.array(rev)
    pos = {gn: i for i, gn in enumerate(common)}
    gene_rx = {}
    for k, r in enumerate(rx):
        for gn in g.reaction_genes[r]:
            if gn in pos:
                gene_rx.setdefault(pos[gn], []).append(k)
    bin1 = np.zeros(len(common), bool)
    bin1[list(gene_rx)] = True
    idx1 = np.array(sorted(gene_rx), dtype=int)

    def block(zv):
        sc = A @ zv
        sc = np.where(rev, np.abs(sc), sc)
        return np.array([sc[gene_rx[i]].max() for i in idx1])

    def walk(order):
        """Walk ranks with measured metabolite i relabelled as measured[order[i]]."""
        mp = {m: measured[order[i]] for i, m in enumerate(measured)}
        src, tgt = [mp[x] for x in u["sources"]], [mp[x] for x in u["targets"]]
        phi = {mp[x]: v for x, v in u["phi"].items()}
        ground = None if u["ground"] is None else [m for m in measured if m not in set(src)]
        return walk_ranks(src, tgt, phi, ground, common)

    rng = np.random.default_rng(seed)
    b_obs, w_obs = block(z), walk(np.arange(len(measured)))
    b_ge, w_le = np.zeros(len(idx1)), np.zeros(len(common))
    for _ in range(perms):
        order = rng.permutation(len(measured))
        zp = np.empty_like(z); zp[order] = z
        b_ge += block(zp) >= b_obs - 1e-12
        w_le += walk(order) <= w_obs
    p = (1 + w_le) / (perms + 1)
    p[idx1] = (1 + b_ge) / (perms + 1)
    within = np.empty(len(common))
    within[idx1] = rankdata(-b_obs, method="average")
    within[~bin1] = rankdata(w_obs[~bin1], method="average")
    frac = within / np.where(bin1, bin1.sum(), (~bin1).sum())
    order = np.lexsort((frac, p))
    merged = np.empty(len(common)); merged[order] = np.arange(1, len(common) + 1)
    stat = w_obs.copy(); stat[idx1] = b_obs
    print(label, int(bin1.sum()), flush=True)
    return pd.DataFrame({"bin": np.where(bin1, 1, 2), "statistic": stat, "p": p, "rank in bin": within,
                         "merged": merged}, index=pd.Index(common, name="ensembl_id"))


def main(argv=None):
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--units", default=str(ROOT / "results/reafect_bench/units"))
    a.add_argument("--out", default=str(ROOT / "results/binned_calibrated"))
    a.add_argument("--perms", type=int, default=500)
    a.add_argument("--workers", type=int, default=4)
    args = a.parse_args(argv)
    out = Path(args.out); cache = out / "units"; cache.mkdir(parents=True, exist_ok=True)
    U = Path(args.units)
    pu = pd.read_csv(U / "per_unit.tsv", sep="\t")
    cr = pd.read_csv(U / "common_ranks.tsv.gz", sep="\t", index_col=0)
    common = list(cr.index)
    files = {r.label: cache / f"{i:03d}.tsv.gz" for i, r in enumerate(pu.itertuples())}
    todo = [(l, common, args.perms, 1000 + i) for i, l in enumerate(pu.label) if not files[l].exists()]
    if todo:
        with ProcessPoolExecutor(args.workers, initializer=_init) as ex:
            for (l, *_), df in zip(todo, ex.map(run_unit, todo)):
                df.to_csv(files[l], sep="\t")
    per = {l: pd.read_csv(f, sep="\t", index_col=0) for l, f in files.items()}

    sym = pd.read_csv(U / "ours_ranks.tsv.gz", sep="\t", index_col=0, usecols=[0, 1]).symbol
    ens = {}
    for e, s in sym.items():
        ens.setdefault(s, e)
    rows = []
    for r in pu.itertuples():
        df = per[r.label]
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in df.index]
        c = df.loc[ce].sort_values("merged").iloc[0]
        rows.append({"label": r.label, "cluster": r.cluster, "perturbation": r.perturbation,
                     "causal_genes": r.causal_genes, "bin": int(c["bin"]), "p": c.p, "rank in bin": c["rank in bin"],
                     "bin 1 genes": int((df["bin"] == 1).sum()), "bin 2 genes": int((df["bin"] == 2).sum()),
                     "bin 2 share of top 10": float((df.loc[df.merged <= 10, "bin"] == 2).mean()),
                     "merged": c.merged, "walk": min(cr[f"{r.label}|walk_up"][e] for e in ce),
                     "Reafect": r.reafect_common_rank})
    d = pd.DataFrame(rows)
    pd.concat({l: df[["p", "merged"]] for l, df in per.items()}, axis=1).to_csv(out / "ranks.tsv.gz", sep="\t")
    d.to_csv(out / "per_unit.tsv", sep="\t", index=False)
    figures(d, out, args.perms)
    bins_figure(per, d, pu, ens, out)
    (out / "summary.md").write_text(summary(d, args.perms), encoding="utf-8")
    print((out / "summary.md").read_text(encoding="utf-8"))


def figures(d, out, perms):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from method_agreement import INK, GREY, save
    ks = np.arange(1, 101)
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    for col, name, colour in (("merged", "Two bins, merged by p", "#08519c"), ("walk", "Walk alone", GREY),
                              ("Reafect", "Reafect", "#d95f02")):
        y = [(d[col] <= k).sum() for k in ks]
        ax.plot(ks, y, color=colour, lw=2)
        ax.text(101, y[-1], f"{name} ({y[9]} at 10, {y[49]} at 50)", va="center", fontsize=7, color=INK)
    for k in (10, 50):
        ax.axvline(k, color=GREY, lw=0.5, ls=":")
    ax.set_xlim(1, 100); ax.set_ylim(0, len(d))
    ax.set_xlabel("guesses (top k of one list of 1,060 genes)")
    ax.set_ylabel(f"causal gene found (of {len(d)} comparisons)")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title("Same number of guesses for every method", fontsize=9, loc="left")
    save(fig, out, "1_top_k")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(4.6, 2.6))
    rng = np.random.default_rng(0)
    for b, colour in ((1, "#08519c"), (2, "#6baed6")):
        g = d[d["bin"] == b]
        caught = g.merged <= 10
        y = b + rng.uniform(-0.18, 0.18, len(g))
        ax.scatter(g.p[~caught], y[~caught], s=14, facecolor="white", edgecolor=colour, lw=1)
        ax.scatter(g.p[caught], y[caught], s=14, color=colour)
    ax.axvline(1 / (perms + 1), color=GREY, lw=0.6, ls=":")
    ax.text(1 / (perms + 1), 2.5, " smallest possible p", fontsize=6.5, color=GREY, va="center")
    ax.set_xscale("log")
    ax.set_yticks([1, 2], [f"Bin 1: touches a measured\nmetabolite ({(d['bin'] == 1).sum()})",
                           f"Bin 2: network only\n({(d['bin'] == 2).sum()})"])
    ax.set_ylim(2.6, 0.4)
    ax.set_xlabel("causal gene's permutation p (filled = in the merged top 10)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("Where each causal gene lands", fontsize=9, loc="left")
    save(fig, out, "2_causal_p_by_bin")
    plt.close(fig)


def bins_figure(per, d, pu, ens, out):
    """Per bin: its size, the p-values of all its genes and of the causal genes, and the causal gene's rank
    within the bin by p and by raw score. Writes 3_bins.png/.svg and bins.md."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from method_agreement import INK, GREY, save
    allp, causal = {1: [], 2: []}, {1: [], 2: []}
    for r in pu.itertuples():
        df = per[r.label]
        ce = [e for e in (ens.get(s) for s in r.causal_genes.split(";")) if e in df.index]
        c = df.loc[ce].sort_values("merged").index[0]
        for b in (1, 2):
            g = df[df["bin"] == b]
            allp[b].append(g.p.to_numpy())
            if df.at[c, "bin"] == b:
                by_p = int((g.merged < df.at[c, "merged"]).sum()) + 1           # merged order within the bin
                causal[b].append((df.at[c, "p"], by_p, df.at[c, "rank in bin"], len(g)))
    edges = np.linspace(0, 1, 21)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    L = ["# Bin 1 and bin 2 separately (D39)", "",
         "Rank in bin by p: the gene's place among its own bin's genes sorted by permutation p (ties by raw score). "
         "Rank in bin by raw score: block score (bin 1) or walk (bin 2) alone.", "",
         "| | bin 1: touches a measured metabolite | bin 2: network only |", "|---|---|---|"]
    stats = {}
    for ax, b, colour in ((axes[0], 1, "#08519c"), (axes[1], 2, "#6baed6")):
        p = np.concatenate(allp[b]); cp = np.array([x[0] for x in causal[b]])
        sizes = np.array([len(x) for x in allp[b]])
        ax.hist(p, edges, weights=np.full(len(p), 100 / len(p)), color="#d9d9d9", edgecolor="white",
                label="all genes in the bin")
        ax.hist(cp, edges, weights=np.full(len(cp), 100 / len(cp)), histtype="step", color=colour, lw=2,
                label=f"causal genes ({len(cp)})")
        ax.axhline(5, color=INK, lw=0.7, ls="--")
        ax.text(1.0, 5.6, "no signal (5% per bar)", ha="right", fontsize=6.5)
        ax.set_title(f"Bin {b}: {'touches a measured metabolite' if b == 1 else 'network only'}\n"
                     f"{np.median(sizes):.0f} genes per comparison (range {sizes.min()}-{sizes.max()})",
                     fontsize=8, loc="left")
        ax.set_xlabel("permutation p")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.legend(frameon=False, fontsize=7, loc="upper center")
        byp, raw = np.array([x[1] for x in causal[b]]), np.array([x[2] for x in causal[b]])
        stats[b] = [f"{np.median(sizes):.0f} ({sizes.min()}-{sizes.max()})", str(len(cp)),
                    f"{(p <= 0.05).mean():.1%}", f"{(cp <= 0.05).mean():.0%} ({int((cp <= 0.05).sum())})",
                    f"{np.median(cp):.2g}", f"{int((byp <= 10).sum())} / {int((byp <= 50).sum())} / {np.median(byp):g}",
                    f"{int((raw <= 10).sum())} / {int((raw <= 50).sum())} / {np.median(raw):g}"]
    axes[0].set_ylabel("% of genes")
    save(fig, out, "3_bins")
    plt.close(fig)
    for i, name in enumerate(["genes per comparison, median (range)", "comparisons whose causal gene is here",
                              "all genes with p <= 0.05", "causal genes with p <= 0.05", "causal gene median p",
                              "causal gene rank in bin by p: top 10 / top 50 / median",
                              "causal gene rank in bin by raw score: top 10 / top 50 / median"]):
        L.append(f"| {name} | {stats[1][i]} | {stats[2][i]} |")
    (out / "bins.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


def summary(d, perms):
    from signed_walk import paired
    L = ["# MetaboCatalyst: two bins, each against its own null, merged by p (D39)", "",
         f"{len(d)} comparisons, shared list of 1,060 genes, {perms} permutations (smallest p {1 / (perms + 1):.4f}). "
         "One merged list, so every method gets the same number of guesses. Lower rank is better.", "",
         f"Bin sizes (median genes): bin 1 {d['bin 1 genes'].median():g}, bin 2 {d['bin 2 genes'].median():g}. "
         f"Share of merged top-10 slots from bin 2: median {d['bin 2 share of top 10'].median():.0%}, "
         f"mean {d['bin 2 share of top 10'].mean():.0%}.", "",
         "## Causal gene in the top k", "", "| ranking | top 1 | top 10 | top 20 | top 50 | median rank |",
         "|---|---|---|---|---|---|"]
    for c, name in (("merged", "two bins, merged by p"), ("walk", "walk alone"), ("Reafect", "Reafect")):
        L.append(f"| {name} | " + " | ".join(str(int((d[c] <= k).sum())) for k in (1, 10, 20, 50))
                 + f" | {d[c].median():g} |")
    L += ["", "## Against the walk and Reafect (D33 rule)", "",
          "| vs | comparisons better / worse / tied | clusters better / worse | cluster sign test p |", "|---|---|---|---|"]
    for ref in ("walk", "Reafect"):
        w, l, t, cw, cl, p = paired(d, "merged", ref)
        L.append(f"| {ref} | {w} / {l} / {t} | {cw} / {cl} | {p:.3g} |")
    L += ["", "## By bin of the causal gene", "",
          "| bin | comparisons | merged top 10 | merged top 50 | median p | rank in bin top 10 | median bin size |",
          "|---|---|---|---|---|---|---|"]
    for b, g in d.groupby("bin"):
        L.append(f"| {b} | {len(g)} ({g.cluster.nunique()} studies) | {int((g.merged <= 10).sum())} | "
                 f"{int((g.merged <= 50).sum())} | {g.p.median():.3g} | {int((g['rank in bin'] <= 10).sum())} | "
                 f"{g[f'bin {b} genes'].median():g} |")
    L += ["", "## By perturbation: merged top 10 / walk top 10 / Reafect top 10", "",
          "| perturbation | n | in bin 1 | merged | walk | Reafect |", "|---|---|---|---|---|---|"]
    for k, g in d.groupby("perturbation"):
        L.append(f"| {k} | {len(g)} | {int((g['bin'] == 1).sum())} | {int((g.merged <= 10).sum())} | "
                 f"{int((g.walk <= 10).sum())} | {int((g.Reafect <= 10).sum())} |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
