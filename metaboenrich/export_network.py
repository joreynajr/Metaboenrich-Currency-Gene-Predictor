"""Export an analysis network as plain tables and GraphML, with a record of how it was built.

    python -m metaboenrich.export_network --out network
    python -m metaboenrich.export_network --network three-rule --out network_three_rule

--network currency-rules (default) is the role-based network every mode but boost runs on
(currency handling and reaction edits); its locked copy is network/. --network three-rule is
the 3-rule pruned network --mode boost runs on, built the same way (needs RDKit and the atom
mappings next to the model).

This depends only on the model and the network settings, not on a DAA, so the exported copy is
the fixed network every analysis of that kind runs on. network_info.json's edges_sha256 equals
the network_edges_sha256 in a run's summary.json when the run used this network.

Writes nodes.tsv, edges.tsv, network.graphml and network_info.json; currency-rules also writes
currency_edges.tsv. In the 3-rule network a reaction split into carbon links has one reaction
node per link (R_MAR03827#1, #2); human_gem_reaction names the reaction behind each node and its
genes are on every link.
"""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import pandas as pd

from . import __version__
from .cytoscape import write_graphml
from .gem import HUMAN_GEM_SHA256, HUMAN_GEM_URL, download_human_gem, load_sbml
from .network import (COFACTOR_FAMILIES, DEFAULT_REACTION_EDITS, build_graph, load_reaction_edits,
                      resolve_currency)

DEFAULT_MODEL = "data/Human-GEM.xml"
NETWORKS = ("currency-rules", "three-rule")

# Files next to the model that the 3-rule network is built from (hashed into network_info.json).
THREE_RULE_INPUTS = ["Human-GEM.xml", "Human-GEM.yml", "Human-GEM_metabolites.tsv", "atom_pairs_raw.json",
                     "kegg_rclass_pairs.json", "atom_pairs_union.json"]


def _sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def edges_sha256(graph):
    """sha256 of the sorted edge list, as summary.json's network_edges_sha256."""
    return hashlib.sha256("\n".join(sorted(
        f"{graph.node_ids[m]}\t{graph.node_ids[r]}\t{s}" for (m, r), s in zip(graph.edges, graph.edge_side)
    )).encode()).hexdigest()


def build_three_rule(model, atom_dir):
    """The 3-rule pruned network, built exactly as --mode boost builds it."""
    from . import structure
    stage = {s[0]: s for s in structure.stages(model, "three_rule", atom_dir=str(atom_dir))}["three_rule"]
    return build_graph(model, stage[3], stage[4], stage[5], **stage[6])


def _three_rule_info(model, graph, atom_dir):
    from . import structure
    from .atoms import CARRIER_MIN_LOADED, COUPLE_MIN_REACTIONS
    software = {"python": platform.python_version()}
    for mod in ("numpy", "scipy", "pandas", "rdkit"):
        try:
            software[mod] = __import__(mod).__version__
        except Exception:
            software[mod] = None
    atom_dir = Path(atom_dir)
    return {
        "method": "3-rule pruning of Human-GEM",
        "steps": [
            "Merge compartments; drop transport and exchange reactions (one metabolite after merging)",
            "Step 1: drop biomass reactions, reactions with a pool pseudo-metabolite, and transporters "
            "carrying a carbon-containing metabolite across a membrane",
            "Rule 1: split each reaction into substrate->product links that share carbon atoms "
            "(KEGG RCLASS pairs plus cleaned RXNMapper atom maps, union); molecules without carbon link nothing",
            f"Rule 2: remove cofactor couples, pairs found in {COUPLE_MIN_REACTIONS} or more reactions",
            f"Rule 3: remove carrier links; a carrier is found whole inside at least {CARRIER_MIN_LOADED} partners, "
            "always attached at the same atom through a heteroatom",
            "Safeguard: a reaction the rules would leave with no link keeps its rarest link, unless it carries "
            "any metabolite across a membrane",
            "Drop reactions still listing more than 20 metabolites",
        ],
        "parameters": {"couple_min_reactions": COUPLE_MIN_REACTIONS, "carrier_min_loaded": CARRIER_MIN_LOADED,
                       "max_reaction_size": 20, "pair_source": "union"},
        "inputs_sha256": {f: _sha256(atom_dir / f) for f in THREE_RULE_INPUTS if (atom_dir / f).exists()},
        "carriers": sorted({s.name for s in model.species.values() if s.met_id in structure.CARRIERS_FOUND}),
        "human_gem_reactions": len({r for i in range(graph.n) if graph.is_reaction[i]
                                    for r in graph.reactions_of(i)}),
        "genes": len({x for v in graph.reaction_genes.values() for x in v}),
        "software": software,
    }


def main(argv=None):
    p = argparse.ArgumentParser(prog="metaboenrich.export_network", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--model", default=DEFAULT_MODEL)
    p.add_argument("--out", default="network")
    p.add_argument("--network", choices=NETWORKS, default="currency-rules",
                   help="currency-rules: the role-based network (all modes but boost; default). "
                        "three-rule: the 3-rule pruned network --mode boost runs on")
    p.add_argument("--currency-mode", choices=["role", "remove"], default="role",
                   help="currency-rules only")
    p.add_argument("--reaction-edits", default=str(DEFAULT_REACTION_EDITS), help="currency-rules only")
    p.add_argument("--max-reaction-size", type=int, default=20, help="currency-rules only (three-rule uses 20)")
    args = p.parse_args(argv)
    three_rule = args.network == "three-rule"

    if not Path(args.model).exists():
        if args.model != DEFAULT_MODEL:
            raise SystemExit(f"Model file not found: {args.model}")
        download_human_gem(args.model)
    sha = hashlib.sha256(Path(args.model).read_bytes()).hexdigest()
    model = load_sbml(args.model)
    if three_rule:
        graph = build_three_rule(model, Path(args.model).parent)
        rules = None
    else:
        rules, _ = resolve_currency(model, args.currency_mode, max_reaction_size=args.max_reaction_size)
        if args.reaction_edits.lower() != "none":
            rules.edits, _ = load_reaction_edits(args.reaction_edits, model)
        graph = build_graph(model, rules, args.max_reaction_size)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    species = {}
    for s in model.species.values():
        species.setdefault(s.met_id, s)

    rows = []
    for i, nid in enumerate(graph.node_ids):
        if graph.is_reaction[i]:
            genes = graph.reaction_genes[i]
            row = {"node_id": nid, "name": graph.node_names[i], "type": "reaction"}
            if three_rule:
                row["human_gem_reaction"] = ";".join(graph.reactions_of(i))
            row.update({"reversible": graph.reversible[i],
                        "genes": ";".join(model.genes.get(g) or g for g in genes),
                        "ensembl_ids": ";".join(genes)})
            rows.append(row)
        else:
            s = species.get(nid)
            row = {"node_id": nid, "name": graph.node_names[i], "type": "metabolite"}
            if s is not None:
                row.update({"formula": s.formula, "hmdb": ";".join(s.xrefs.get("hmdb", [])),
                            "kegg": ";".join(s.xrefs.get("kegg", [])),
                            "chebi": ";".join(s.xrefs.get("chebi", []))})
            if not three_rule:
                row["cofactor_family"] = rules.family_of.get(nid, "")
            rows.append(row)
    nodes = pd.DataFrame(rows)
    nodes.to_csv(out / "nodes.tsv", sep="\t", index=False)

    edges = pd.DataFrame({
        "metabolite": [graph.node_ids[m] for m in graph.edges[:, 0]],
        "reaction": [graph.node_ids[r] for r in graph.edges[:, 1]],
        "side": graph.edge_side,
        "reversible": [graph.reversible[r] for r in graph.edges[:, 1]],
    })
    edges.to_csv(out / "edges.tsv", sep="\t", index=False)

    node_attrs = {c: nodes[c].where(nodes[c].notna(), None).tolist() for c in nodes.columns if c != "node_id"}
    node_attrs["label"] = node_attrs.pop("name")
    write_graphml(out / "network.graphml", graph, node_attrs,
                  {"side": graph.edge_side, "reversible": edges.reversible.tolist()})

    n_rxn = int(graph.is_reaction.sum())
    info = {
        "model": f"{model.id} {model.version}",
        "model_url": HUMAN_GEM_URL if sha == HUMAN_GEM_SHA256 else str(args.model),
        "model_sha256": sha,
        "network": args.network,
        "metaboenrich_version": __version__,
    }
    if three_rule:
        info.update(_three_rule_info(model, graph, Path(args.model).parent))
    else:
        names = {s.met_id: s.name for s in model.species.values()}
        audit = pd.DataFrame(graph.currency_audit, columns=["met_id", "reaction_id", "decision", "partner"])
        audit.insert(1, "met_name", audit.met_id.map(names))
        audit["partner_name"] = audit.partner.map(names).fillna("")
        audit.sort_values(["met_name", "decision", "reaction_id"]).to_csv(
            out / "currency_edges.tsv", sep="\t", index=False)
        info.update({
            "currency_mode": args.currency_mode,
            "removed_everywhere": {names[m]: why for m, why in sorted(rules.removed.items(),
                                                                      key=lambda x: names[x[0]])},
            "cofactor_families": {f: spec["members"] for f, spec in COFACTOR_FAMILIES.items()}
            if args.currency_mode == "role" else {},
            "pool_metabolites_dropped_with_their_reactions": sorted(names[m] for m in rules.pools),
            "reaction_edits": {r: sorted(names[m] for m in ms) for r, ms in rules.edits.items()},
            "max_reaction_size": args.max_reaction_size,
            "cofactor_edges_kept": int((audit.decision == "kept").sum()),
            "cofactor_edges_removed_as_exchange": int((audit.decision == "exchange").sum()),
        })
    info.update({
        "metabolite_nodes": graph.n - n_rxn,
        "reaction_nodes": n_rxn,
        "edges": len(graph.edges),
        # same fingerprint as each run's summary.json network_edges_sha256
        "edges_sha256": edges_sha256(graph),
    })
    (out / "network_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"Exported the {args.network} network: {info['metabolite_nodes']} metabolites, {n_rxn} reactions, "
          f"{len(graph.edges)} edges to {out}/")


if __name__ == "__main__":
    main()
