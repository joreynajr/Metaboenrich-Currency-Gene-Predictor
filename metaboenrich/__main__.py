"""MetaboCatalyst prototype: current-flow analysis of a DAA on Human-GEM.

    python -m metaboenrich --daa examples/example_daa.csv --out results/example
    python -m metaboenrich --mode boost --daa examples/example_daa.csv --out results/example_boost

--mode boost (D44, D45) is the best version on the test set: the absorbing walk capped at 12 reactions on the
3-rule network, sources = increased, walkers steered away from blocked reactions (--avoid-beta, default 2; 0 = the
D44 walk), its gene ranking lifted by each gene's local block score (metaboenrich/blend.py). Every boost run also
writes the gain-of-function mirror (gof_genes.tsv: sources = decreased, block read as product up / substrate down),
not yet evaluated. Judged on the test set; not the default until confirmed on new comparisons.
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from .cytoscape import write_graphml
from . import __version__
from .daa import ORIENTATIONS, load_daa, load_name_bridge
from .flow import GROUND
from .flow import current_flow
from .gem import download_human_gem, load_sbml, load_subsystems
from .scoring import gene_table, node_table, pathway_table, rank_score, reaction_table, transporter_table
from .network import (DEFAULT_REACTION_EDITS, build_graph, load_reaction_edits, metabolite_degrees,
                      resolve_currency, transport_genes)
from .walk import ANY, absorbing_walk

DEFAULT_MODEL = "data/Human-GEM.xml"


def build_parser():
    """The command-line parser (also used by the docs' CLI reference)."""
    p = argparse.ArgumentParser(prog="metaboenrich", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--model", default=DEFAULT_MODEL,
                   help="SBML model; the default path is downloaded (Human-GEM v2.0.1) if missing")
    p.add_argument("--daa", required=True, help="DAA table (.csv or .tsv)")
    p.add_argument("--out", default="results", help="output directory (default: %(default)s)")
    p.add_argument("--id-col", nargs="+", default=["metabolite"],
                   help="metabolite identifier column(s), tried in order: Human-GEM id, HMDB, KEGG, ChEBI "
                        "or name, e.g. --id-col HMDB KEGG Name (default: %(default)s)")
    p.add_argument("--fc-col", default="log2FC", help="log2 fold-change column (default: %(default)s)")
    p.add_argument("--fc-linear", action="store_true", help="--fc-col holds linear fold change, not log2")
    p.add_argument("--p-col", default="padj", help="p-value column (default: %(default)s)")
    p.add_argument("--alpha", type=float, default=0.05, help="significance cutoff (default: %(default)s)")
    p.add_argument("--sources", choices=ORIENTATIONS, default=None,
                   help="which significant metabolites act as sources: decreased (default since D20; the "
                        "increased ones are then the targets) or increased (protocol §1.3, the original "
                        "enzyme-block reading; the default for --mode boost)")
    p.add_argument("--min-log2fc", type=float, default=0.0,
                   help="sources/targets also need |log2FC| >= this, e.g. 0.585 for 1.5-fold (default: %(default)s)")
    p.add_argument("--mode", choices=["undirected", "directed", "walk", "boost"], default="undirected",
                   help="directed keeps only pairs joined by a directed s->t path (protocol §2.2); "
                        "walk (experimental) replaces current flow with an absorbing random walk that follows "
                        "reaction directions from sources (weighted by |log2FC|) to targets (see metaboenrich/walk.py); "
                        "boost (D44): the walk capped at 12 reactions on the 3-rule network, sources = increased, "
                        "gene ranks lifted by the local block score (see metaboenrich/blend.py); the network "
                        "options (currency, reaction edits, atom pairs) do not apply to it")
    p.add_argument("--walk-cap", type=int, default=None, metavar="L",
                   help="walk/boost: only walkers absorbed within L reactions count (D41; boost default 12)")
    p.add_argument("--boost-lambda", type=float, default=None, metavar="LAM",
                   help="boost: gene score = walk position * (1 + LAM * block score) (default 0.3)")
    p.add_argument("--avoid-beta", type=float, default=None, metavar="B",
                   help="boost: walkers pick reaction directions with weight exp(-B * block score), so blocked "
                        "reactions pass fewer walkers (default 2, under test; 0 = the D44 walk)")
    p.add_argument("--walk-kappa", type=float, default=None, metavar="K",
                   help="walk mode: a target absorbs a walker with probability 1 - exp(-K * |log2FC|) and lets "
                        "the rest walk on (default: absorb every walker)")
    p.add_argument("--pair-weight", choices=["unit", "fc"], default="unit",
                   help="unit: every pair injects 1 A (protocol as written); "
                        "fc: weight pair by (|log2FC_s| + |log2FC_t|) / 2")
    p.add_argument("--currency-mode", choices=["role", "remove"], default="role",
                   help="role: remove inorganic currency everywhere, and cofactors (ATP, NAD+, CoA, ...) only "
                        "where they act as exchangers, keeping their synthesis/catabolism reactions; "
                        "remove: remove all of them everywhere (default: %(default)s)")
    p.add_argument("--no-default-currency", action="store_true", help="don't apply the curated currency lists")
    p.add_argument("--currency", nargs="*", default=[], metavar="MET_ID",
                   help="extra metabolites to remove everywhere (Human-GEM ids, e.g. MAM01261)")
    p.add_argument("--currency-degree", type=int, default=None,
                   help="also treat any metabolite in more than N reactions as currency")
    p.add_argument("--reaction-edits", default=str(DEFAULT_REACTION_EDITS),
                   help="TSV of (reaction_id, met_id) pairs to remove from the model, correcting "
                        "annotation problems; 'none' to disable (default: the bundled reaction_edits.tsv)")
    p.add_argument("--atom-pairs", default=None, metavar="JSON",
                   help="experimental: split reactions into carbon-sharing channels using pairs from "
                        "python -m metaboenrich.atoms (default: off)")
    p.add_argument("--max-reaction-size", type=int, default=20,
                   help="drop pseudo-reactions with more than N metabolites (default: %(default)s)")
    p.add_argument("--scoring", choices=["raw", "loo"], default="raw",
                   help="rank on raw conductivity/bottleneck (default; best on the inborn-error benchmark) "
                        "or on leave-one-out versions, which discount reactions whose score rests on a "
                        "single source or target. Both are always written to reactions.tsv")
    p.add_argument("--no-leave-one-out", action="store_true", help=argparse.SUPPRESS)  # old spelling of --scoring raw
    p.add_argument("--one-sided", choices=["auto", "off"], default="auto",
                   help="auto: if there are no significant targets (or sources), the measured, unchanged "
                        "metabolites take their place: current is withdrawn (or supplied) evenly through "
                        "them (default: %(default)s)")
    p.add_argument("--id-translation", default=None, metavar="CSV",
                   help="synonym table (KEGG, HMDB, NAME1..NAMEn) used to map metabolites given by name")
    p.add_argument("--subsystems", default="data/Human-GEM.yml",
                   help="Human-GEM YAML with reaction subsystems, for pathways.tsv (downloaded if missing)")
    p.add_argument("--pathway-top", type=int, default=100,
                   help="pathways.tsv tests subsystems for over-representation among the top N reactions "
                        "(default: %(default)s)")
    p.add_argument("--cytoscape-min-current", type=float, default=0.1,
                   help="current_subnetwork.graphml keeps edges carrying at least this share of the "
                        "current for at least one source-target pair (default: %(default)s)")
    p.add_argument("--bottleneck-tau", type=float, default=0.5,
                   help="threshold for the bottleneck_frac column: fraction of pairs in which a node "
                        "carries >= tau of the current (default: %(default)s)")
    return p


def parse_args(argv=None):
    return build_parser().parse_args(argv)


def write_cytoscape(out, graph, model, flow, rxn, inter, ep, on, sources, targets, min_current):
    """Write cytoscape/full_network.graphml (every node, with scores) and
    cytoscape/current_subnetwork.graphml (edges carrying >= min_current of
    the unit current for at least one source-target pair, plus every
    source/target).
    Returns (nodes, edges) in the subnetwork."""
    cyto = out / "cytoscape"
    cyto.mkdir(exist_ok=True)
    n = graph.n
    col = lambda: [None] * n

    role = ["reaction" if r else "metabolite" for r in graph.is_reaction]
    for v in sources:
        role[v] = "source"
    for v in targets:
        role[v] = "target"
    attrs = {"label": list(graph.node_names),
             "type": ["reaction" if r else "metabolite" for r in graph.is_reaction],
             "role": role}
    for k in ("log2fc", "p"):
        attrs[k] = col()
        for node, v in zip(on.node, on[k]):
            attrs[k][node] = float(v)
    for k in ("final_score", "rank", "conductivity_loo", "bottleneck_loo", "conductivity", "bottleneck",
              "accumulated_current", "genes", "only_reaction_of"):
        attrs[k] = col()
    for table in (rxn, inter):
        ranks = table.final_score.rank(ascending=False, method="min")
        for i, r in table.iterrows():
            for k in ("final_score", "conductivity_loo", "bottleneck_loo", "conductivity", "bottleneck",
                      "accumulated_current"):
                attrs[k][i] = float(r[k])
            attrs["rank"][i] = int(ranks[i])
            if graph.is_reaction[i]:
                attrs["genes"][i] = r.genes
                attrs["only_reaction_of"][i] = r.only_reaction_of
    for _, r in ep.iterrows():
        i = graph.index[r.met_id]
        attrs["final_score"][i] = float(r.final_score)
        attrs["conductivity"][i] = float(r.conductivity)   # mean effective conductance for endpoints
        attrs["bottleneck"][i] = float(r.bottleneck)
    for i in range(n):
        if role[i] == "metabolite" and attrs["final_score"][i] is not None:
            role[i] = "intermediate"

    edge_attrs = {"mean_current": [float(x) for x in flow.edge_current],
                  "max_current": [float(x) for x in flow.edge_max_current],
                  "side": graph.edge_side,
                  "reversible": [bool(graph.reversible[r]) for r in graph.edges[:, 1]]}

    write_graphml(cyto / "full_network.graphml", graph, attrs, edge_attrs)
    e_mask = flow.edge_max_current >= min_current
    n_mask = np.zeros(n, bool)
    n_mask[graph.edges[e_mask].ravel()] = True
    n_mask[list(sources) + list(targets)] = True
    return write_graphml(cyto / "current_subnetwork.graphml", graph, attrs, edge_attrs, n_mask, e_mask)


def boost_genes(genes, graph, model, x, lam, measured=None):
    """genes.tsv for --mode boost: every gene with walk traffic or a block score, ranked by boost (D44).
    x: block values per metabolite node (gof_x(x) for the gain-of-function list).
    Universe = every gene on the network; genes with no walk traffic share the bottom walk rank."""
    from .blend import boost, gene_block, reaction_sides
    universe = sorted({g for v in graph.reaction_genes.values() for g in v})
    scored = list(genes.ensembl_id) if len(genes) else []
    walk_rank = {g: i + 1 for i, g in enumerate(scored)}
    tail = (len(scored) + 1 + len(universe)) / 2.0
    wr = pd.Series({g: float(walk_rank.get(g, tail)) for g in universe})
    b = boost(wr, gene_block(x, reaction_sides(graph), graph, universe, measured), lam)
    keep = b[(b.walk_rank < tail) | (b.block_score > 0)].copy()
    keep["walk_traffic"] = keep.walk_rank < tail
    keep.loc[~keep.walk_traffic, "walk_rank"] = np.nan
    out = keep.rename_axis("ensembl_id").reset_index()
    out.insert(1, "symbol", out.ensembl_id.map(lambda g: model.genes.get(g, "")))
    if len(genes):
        out = out.merge(genes.drop(columns="symbol"), on="ensembl_id", how="left")
    return out.sort_values(["boost_rank", "walk_rank"]).reset_index(drop=True)


def main(argv=None):
    for stream in (sys.stdout, sys.stderr):      # Windows consoles (cp1252) cannot print arrows
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    args = parse_args(argv)
    boosted = args.mode == "boost"
    if args.sources is None:
        args.sources = "increased" if boosted else "decreased"
    if boosted:
        from .blend import AVOID_BETA, LAMBDA
        args.walk_cap = 12 if args.walk_cap is None else args.walk_cap
        args.boost_lambda = LAMBDA if args.boost_lambda is None else args.boost_lambda
        args.avoid_beta = AVOID_BETA if args.avoid_beta is None else args.avoid_beta
        if args.walk_kappa is not None:
            raise SystemExit("--walk-kappa is not defined for --mode boost")
    elif args.boost_lambda is not None or args.avoid_beta is not None:
        raise SystemExit("--boost-lambda and --avoid-beta need --mode boost")
    walk = args.mode in ("walk", "boost")
    if args.walk_cap is not None and not walk:
        raise SystemExit("--walk-cap needs --mode walk or boost")
    if walk and args.scoring == "loo":
        raise SystemExit("--scoring loo is not defined for --mode walk")
    if args.walk_kappa is not None and not walk:
        raise SystemExit("--walk-kappa needs --mode walk")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    if not Path(args.model).exists():
        if args.model != DEFAULT_MODEL:
            raise SystemExit(f"Model file not found: {args.model}")
        download_human_gem(args.model)
    model = load_sbml(args.model)
    print(f"Loaded {model.id} {model.version}: {len(model.reactions)} reactions, "
          f"{len(model.species)} species, {len(model.genes)} genes")

    # --- currency metabolites -------------------------------------------------
    rules, missing = resolve_currency(model, args.currency_mode, not args.no_default_currency,
                                      args.currency, args.currency_degree, args.max_reaction_size)
    if missing:
        print(f"  note: curated currency names not in model: {', '.join(missing)}")
    if args.reaction_edits.lower() != "none":
        rules.edits, unknown = load_reaction_edits(args.reaction_edits, model)
        n_edits = sum(len(v) for v in rules.edits.values())
        print(f"Reaction edits: {n_edits} metabolite(s) removed from {len(rules.edits)} reaction(s) "
              f"({args.reaction_edits})")
        if unknown:
            print(f"  warning: reaction edits not matching the model: {unknown}")

    bridge = load_name_bridge(args.id_translation) if args.id_translation else None
    daa, unmapped, dupes = load_daa(args.daa, model, args.id_col, args.fc_col, args.p_col,
                                    args.alpha, args.fc_linear, args.min_log2fc, name_bridge=bridge,
                                    sources=args.sources)
    via = daa.matched_on.str.contains("id_translation|loose").sum()
    print(f"DAA: {len(daa) + len(unmapped)} rows, {len(daa)} mapped ({via} by name lookup), {len(unmapped)} unmapped, "
          f"{(daa.role == 'source').sum()} sources, {(daa.role == 'target').sum()} targets "
          f"(sources = significantly {args.sources})")

    lost = daa[daa.met_id.isin(rules.removed) & (daa.role != "")]
    if len(lost):
        print(f"  warning: {len(lost)} significant DAA metabolites are currency and were removed: "
              + ", ".join(lost.input_id.astype(str)))
        daa.loc[lost.index, "role"] = "currency (removed)"

    # --- graph and current flow --------------------------------------------
    atom_pairs = None
    if args.atom_pairs:
        from .atoms import load_atom_pairs
        atom_pairs = load_atom_pairs(args.atom_pairs)
    if boosted:
        from . import structure
        stage = {s[0]: s for s in structure.stages(model, "three_rule", atom_dir=str(Path(args.model).parent))}
        stage = stage["three_rule"]
        graph = build_graph(model, stage[3], stage[4], stage[5], **stage[6])
        print("Network: 3-rule pruning (final stage), as in the benchmark")
    else:
        graph = build_graph(model, rules, args.max_reaction_size, atom_pairs=atom_pairs)
    if atom_pairs is not None:
        print(f"Carbon channels: {len(atom_pairs)} reactions split by carbon pairs; "
              f"{len(graph.unmapped_reactions)} kept whole (no mapping); "
              f"{len(graph.no_pair_reactions)} dropped (no carbon pair after currency rules)")
    n_rxn = int(graph.is_reaction.sum())
    audit = pd.DataFrame(graph.currency_audit, columns=["met_id", "reaction_id", "decision", "partner"])
    if boosted:
        print(f"Graph: {graph.n - n_rxn} metabolite nodes, {n_rxn} reaction nodes, {len(graph.edges)} edges "
              "(3-rule pruning; currency_metabolites.tsv describes the --currency-mode rules, not this network)")
    else:
        print(f"Graph: {graph.n - n_rxn} metabolite nodes, {n_rxn} reaction nodes, {len(graph.edges)} edges "
              f"({len(rules.removed)} currency metabolites removed everywhere"
              + (f"; {len(rules.family_of)} cofactors kept in {(audit.decision == 'kept').sum()} "
                 f"synthesis/catabolism reactions, removed from {(audit.decision == 'exchange').sum()} "
                 f"exchange reactions" if rules.family_of else "") + ")")

    deg, met_names = metabolite_degrees(model, args.max_reaction_size)
    rxn_names = {r.id: r.name for r in model.reactions.values()}
    daa_by_met = daa.set_index("met_id")
    counts = audit.groupby(["met_id", "decision"]).size().unstack(fill_value=0)
    cur = pd.DataFrame({"met_id": list(deg), "name": [met_names[m] for m in deg],
                        "n_reactions": list(deg.values())})
    cur["handling"] = cur.met_id.map(
        lambda m: f"removed ({rules.removed[m]})" if m in rules.removed
        else f"role-filtered ({rules.family_of[m]})" if m in rules.family_of else "")
    for col in ("kept", "exchange"):
        cur[f"{col}_reactions"] = cur.met_id.map(counts[col] if col in counts else {}).fillna(0).astype(int)
    cur["in_daa"] = cur.met_id.isin(daa_by_met.index)
    cur["daa_log2fc"] = cur.met_id.map(daa_by_met["log2fc"])
    cur = cur.sort_values("n_reactions", ascending=False)
    cur.to_csv(out / "currency_metabolites.tsv", sep="\t", index=False)
    if len(audit):
        audit.insert(1, "met_name", audit.met_id.map(met_names))
        audit.insert(3, "reaction_name", audit.reaction_id.map(rxn_names))
        audit["partner_name"] = audit.partner.map(met_names).fillna("")
        audit.sort_values(["met_name", "decision", "reaction_id"]).to_csv(
            out / "currency_edges.tsv", sep="\t", index=False)

    daa["node"] = daa.met_id.map(graph.index)
    off_graph = daa[daa.node.isna() & daa.role.isin(["source", "target"])]
    if len(off_graph):
        print(f"  warning: {len(off_graph)} significant DAA metabolites have no usable reactions: "
              + ", ".join(off_graph.input_id.astype(str)))
        daa.loc[off_graph.index, "role"] = "not in graph"
    on = daa.dropna(subset=["node"]).astype({"node": int})
    sources = on[on.role == "source"].node.tolist()
    targets = on[on.role == "target"].node.tolist()
    phi = dict(zip(on.node, on.phi)) if args.pair_weight == "fc" or walk else None

    # One-sided data: nothing significant in one direction. The ground is the
    # measured metabolites that did not change.
    ground = None
    if args.one_sided == "auto" and bool(sources) != bool(targets):
        if args.mode == "directed":
            print("  note: one-sided mode needs undirected flow; running without it")
        else:
            ground = on[on.role == ""].node.tolist()
            other = "increased" if args.sources == "decreased" else "decreased"
            side = f"sources ({args.sources})" if sources else f"targets ({other})"
            print(f"One-sided: only {side} are significant; {'walkers are' if walk else 'current is'} "
                  f"exchanged with {len(ground)} measured, unchanged metabolites (the ground)")
    if boosted:
        from .blend import block_x, gof_x, steered_prep
        from .walk import walk_states
        x = block_x(sources, targets, phi or {}, args.sources)
        measured = set(on.node)                  # every DAA metabolite on the network (D46 side means)
        ws = walk_states(graph) if args.avoid_beta else None

        def boost_walk(src, tgt, xx):
            absorbers = list(tgt) if tgt else (list(ground) if ground and src else [])
            prep = (steered_prep(graph, absorbers, xx, args.avoid_beta, ws, measured)
                    if absorbers and args.avoid_beta else None)
            return absorbing_walk(graph, src, tgt, phi, kappa=None, tau=args.bottleneck_tau, ground=ground,
                                  horizon=("steps", args.walk_cap), prep=prep)

        flow = boost_walk(sources, targets, x)
        # Gain-of-function mirror: walkers from the other side, block read as product up / substrate down.
        flow_gof = boost_walk(targets, sources, gof_x(x))
    elif walk:
        flow = absorbing_walk(graph, sources, targets, phi, kappa=args.walk_kappa,
                              tau=args.bottleneck_tau, ground=ground,
                              horizon=None if args.walk_cap is None else ("steps", args.walk_cap))
    if walk:
        wi = flow.walk_info
        print(f"Absorbing walk: {len(flow.pairs)} source-target pairs reached, {len(flow.excluded)} not; "
              f"{wi['walk_success_fraction']:.1%} of released walkers reach a target; "
              f"{wi['walk_sources_unreached']} sources reach no target "
              f"({'full absorption' if args.walk_kappa is None else f'kappa={args.walk_kappa}'}"
              f"{f', capped at {args.walk_cap} reactions' if args.walk_cap else ''}"
              f"{', one-sided' if ground else ''})")
    else:
        flow = current_flow(graph, sources, targets, weights=phi,
                            directed=args.mode == "directed", tau=args.bottleneck_tau, ground=ground)
        print(f"Current flow: {len(flow.pairs)} source-target pairs retained, {len(flow.excluded)} excluded "
              f"({args.mode}{', one-sided' if ground else ''})")

    # --- scoring (§1.5) -------------------------------------------------------
    nodes = node_table(graph, flow)
    use_loo = args.scoring == "loo" and not args.no_leave_one_out
    score_cols = ["conductivity_loo", "bottleneck_loo"] if use_loo else ["conductivity", "bottleneck"]
    endpoints = set(sources) | set(targets)

    rxn = reaction_table(nodes, graph, model, endpoints, score_cols)
    rxn.drop(columns="is_reaction").rename(columns={"node_id": "reaction_id"}).to_csv(
        out / "reactions.tsv", sep="\t", index=False)

    inter = nodes[~nodes.is_reaction & (nodes.conductivity > 0) & ~nodes.index.isin(endpoints)].copy()
    inter["final_score"] = rank_score(inter, score_cols)
    inter = inter.sort_values(["final_score", "conductivity"], ascending=False)
    inter.drop(columns="is_reaction").rename(columns={"node_id": "met_id"}).to_csv(
        out / "intermediate_metabolites.tsv", sep="\t", index=False)

    ep_rows = []
    for _, r in on[on.node.isin(flow.endpoint.keys())].iterrows():
        e = flow.endpoint[r.node]
        ep_rows.append({"input_id": r.input_id, "met_id": r.met_id, "name": graph.node_names[r.node],
                        "role": r.role, "log2fc": r.log2fc, "p": r.p, "pairs": e["pairs"],
                        # conductivity: mean effective conductance 1/R_eff to its partners
                        "conductivity": e["eff_conductance"],
                        # bottleneck: max share of current it relays between *other* pairs
                        "bottleneck": (flow.bottleneck_loo if use_loo else flow.bottleneck)[r.node],
                        "conduit_current": flow.conductivity[r.node],
                        # mean share of its own current leaving through a single reaction
                        "exit_concentration": e["max_edge_share"]})
    ep = pd.DataFrame(ep_rows)
    if len(ep):
        ep["final_score"] = pd.concat([rank_score(g, ["conductivity", "bottleneck"])
                                       for _, g in ep.groupby("role")])
        ep = ep.sort_values(["role", "final_score"], ascending=[True, False])
    ep.to_csv(out / "source_target_metabolites.tsv", sep="\t", index=False)

    genes = gene_table(rxn, graph, model)
    if boosted:
        genes = boost_genes(genes, graph, model, x, args.boost_lambda, measured)
        print(f"Boost: {int((genes.block_score > 0).sum())} genes have a block score (lambda {args.boost_lambda}, "
              f"avoid beta {args.avoid_beta})")
        rxn_gof = reaction_table(node_table(graph, flow_gof), graph, model, endpoints, score_cols)
        rxn_gof.drop(columns="is_reaction").rename(columns={"node_id": "reaction_id"}).to_csv(
            out / "gof_reactions.tsv", sep="\t", index=False)
        genes_gof = boost_genes(gene_table(rxn_gof, graph, model), graph, model, gof_x(x), args.boost_lambda,
                                measured)
        genes_gof.to_csv(out / "gof_genes.tsv", sep="\t", index=False)
        print(f"Gain-of-function list (not yet evaluated): {len(genes_gof)} genes -> gof_genes.tsv")
    genes.to_csv(out / "genes.tsv", sep="\t", index=False)

    # Pathways (Human-GEM subsystems) over-represented among the top reactions.
    subsystems = load_subsystems(args.subsystems)
    pathways = pathway_table(rxn, graph, subsystems, args.pathway_top)
    pathways.to_csv(out / "pathways.tsv", sep="\t", index=False)

    # Transporters, scored by what they carry (kept apart from the enzyme ranking).
    changed = on[on.role.isin(["source", "target"])]
    met_scores = dict(zip(changed.met_id, zip(changed.log2fc.abs().rank(pct=True), ["measured change"] * len(changed))))
    for i, r in inter.iterrows():
        met_scores.setdefault(r.node_id, (float(r.final_score), "carries current"))
    transporters = transporter_table(transport_genes(model, rules), met_scores, model)
    if len(transporters):
        transporters["best_metabolite"] = transporters.best_metabolite.map(lambda m: f"{m} {met_names.get(m, '')}")
    transporters.to_csv(out / "transporters.tsv", sep="\t", index=False)

    daa.drop(columns="node").to_csv(out / "daa_mapping.tsv", sep="\t", index=False)
    if len(unmapped):
        unmapped.to_csv(out / "daa_unmapped.tsv", sep="\t", index=False)
    if flow.excluded:
        label = lambda v: "ground" if v == GROUND else "any" if v == ANY else graph.node_ids[v]
        pd.DataFrame([(label(s), label(t), why) for s, t, why in flow.excluded],
                     columns=["source", "target", "reason"]).to_csv(out / "excluded_pairs.tsv", sep="\t", index=False)

    # --- Cytoscape ----------------------------------------------------------
    n_cyto = write_cytoscape(out, graph, model, flow, rxn, inter, ep, on, sources, targets,
                             args.cytoscape_min_current)

    edge_list = "\n".join(sorted(f"{graph.node_ids[m]}\t{graph.node_ids[r]}\t{s}"
                                 for (m, r), s in zip(graph.edges, graph.edge_side)))
    summary = {
        "metaboenrich_version": __version__,
        "network_edges": len(graph.edges),
        # sha256 of the sorted edge list; equals network/network_info.json's
        # edges_sha256 when the run used the locked network
        "network_edges_sha256": hashlib.sha256(edge_list.encode()).hexdigest(),
        "orientation": {"sources": args.sources},
        "scoring": "leave-one-out" if use_loo else "raw", "one_sided": bool(ground),
        "id_translation": str(args.id_translation or ""),
        "atom_pairs": str(args.atom_pairs or ""),
        "model": f"{model.id} {model.version}", "daa": str(args.daa), "mode": args.mode,
        "walk_cap_reactions": args.walk_cap, "boost_lambda": args.boost_lambda, "avoid_beta": args.avoid_beta,
        "gain_of_function_list": "gof_genes.tsv (not yet evaluated)" if boosted else None,
        "network": "three_rule" if boosted else "currency rules",
        "pair_weight": "|log2FC| start weights (walk)" if walk else args.pair_weight, "alpha": args.alpha, "bottleneck_tau": args.bottleneck_tau,
        "currency_mode": args.currency_mode,
        "currency_removed_everywhere": len(rules.removed),
        "cofactors_role_filtered": len(rules.family_of),
        "reaction_edits": sum(len(v) for v in rules.edits.values()),
        "graph_metabolites": graph.n - n_rxn, "graph_reactions": n_rxn,
        "sources": len(sources), "targets": len(targets),
        "pairs_retained": len(flow.pairs), "pairs_excluded": len(flow.excluded),
        "reactions_carrying_current": len(rxn), "genes_scored": len(genes),
        "cytoscape_min_current": args.cytoscape_min_current,
        "cytoscape_subnetwork_nodes": n_cyto[0], "cytoscape_subnetwork_edges": n_cyto[1],
        "runtime_s": round(time.time() - t0, 1),
    }
    if walk:
        summary.update(flow.walk_info)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))

    print(f"\nTop reactions:")
    for _, r in rxn.head(10).iterrows():
        note = f"  <- only reaction of {r.only_reaction_of}" if r.only_reaction_of else ""
        c, b = r[score_cols[0]], r[score_cols[1]]
        print(f"  {r.final_score:.3f}  cond={c:.3f} bott={b:.3f}  "
              f"{r.node_id} {r['name'][:50]}  [{r.genes[:40]}]{note}")
    if len(genes):
        print(f"Top genes: " + ", ".join(f"{g.symbol or g.ensembl_id}" for _, g in genes.head(15).iterrows()))
    print(f"Cytoscape: {out / 'cytoscape'}/current_subnetwork.graphml ({n_cyto[0]} nodes, {n_cyto[1]} edges "
          f"carrying >= {args.cytoscape_min_current} of some pair's current) and full_network.graphml")
    print(f"\nWrote results to {out}/ in {summary['runtime_s']}s")


if __name__ == "__main__":
    main()
