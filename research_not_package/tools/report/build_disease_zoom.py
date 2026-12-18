"""Build the Disease Zoom page: the pruned analysis network around each showcase
OMIM disease, at three zoom levels, in one self-contained HTML page. Same stack as
the Network Explorer (build_network_report.py): the benchmark's network, its
deterministic force layout with label-aware spreading, and the pinned, hash-checked
cytoscape.js inlined into the page.

Views per disease:
    enzyme         the causal gene's reactions and their metabolites
    neighbourhood  plus every reaction on those metabolites, and their metabolites;
                   hubs (more than HUB edges) are drawn but not expanded, and the
                   expansion threshold is lowered until the view has <= MAX_NODES nodes.
                   Hallmark metabolites further out are joined by a shortest path.
    pathway        every network reaction in the Human-GEM subsystems of the causal
                   reactions (the largest subsystems are dropped if the view would pass MAX_NODES)

Hallmark metabolites and their expected direction are written by hand below, from the
disease's standard biochemistry; they are the signature a simulation should produce.

Inputs: data/Human-GEM.xml, .yml; data/omim_simulations/omim_diseases_all.tsv
(benchmarks/omim_pathway_diseases.py); data/vendor/cytoscape-<version>.min.js.

    python tools/report/build_disease_zoom.py --out data/omim_simulations/disease_zoom.html
"""
import argparse
import heapq
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "research_not_package/tools" / "report"))
from build_network_report import CYTOSCAPE_VERSION, Network, cytoscape_js, layout   # noqa: E402

TEMPLATE = ROOT / "research_not_package/tools" / "report" / "disease_zoom_template.html"
OMIM = ROOT / "data" / "omim_simulations" / "omim_diseases_all.tsv"
HUB, MAX_NODES = 30, 420
ALIAS = {"provitamin D3": "7-dehydrocholesterol (provitamin D3)"}     # Human-GEM name -> the name biologists use

DISEASES = [
    {"id": "slos", "omim": "OMIM:270400", "gene": "DHCR7", "short": "Smith–Lemli–Opitz",
     "why": "One reaction with signal on both sides: 7-dehydrocholesterol builds up before the block and cholesterol "
            "falls after it. No other gene shares DHCR7's reactions.",
     "up": {"provitamin D3": "7-dehydrocholesterol (7-DHC), the diagnostic marker",
            "7-dehydrodesmosterol": "the parallel substrate in the Bloch branch"},
     "down": {"cholesterol": "the product; low in most patients (a network hub)",
              "desmosterol": "the Bloch-branch product"}},
    {"id": "cpt2", "omim": "OMIM:608836", "gene": "CPT2", "short": "CPT2 deficiency",
     "why": "The newborn-screening signature is long-chain acylcarnitines, which lipidomics measures directly. Caveat: "
            "CRAT shares most of CPT2's network reactions, so the two genes can tie; only CPT2's own reactions "
            "separate them. Free carnitine is a hub at the centre of the view.",
     "up": {"L-palmitoylcarnitine": "C16, the primary marker", "L-oleoylcarnitine": "C18:1",
            "stearoylcarnitine": "C18"},
     "down": {"L-carnitine": "free carnitine, secondary deficiency", "O-acetylcarnitine": "C2, low"}},
    {"id": "galt", "omim": "OMIM:230400", "gene": "GALT", "short": "Classic galactosemia",
     "why": "A tight, well-known signature on three reactions with no isozymes; the non-lipid control.",
     "up": {"galactose-1-phosphate": "the diagnostic marker (red cells)", "galactose": "accumulates upstream",
            "galactitol": "made from galactose by aldose reductase"},
     "down": {}},
]


def neighbours(net, v):
    g = net.graph
    return [int(g.edges[e, 1]) if not g.is_reaction[v] else int(g.edges[e, 0]) for e in net.edges_of.get(v, [])]


def shortest_path(net, start, goal, deg):
    """Dijkstra from a set of nodes to one node; passing through a hub costs more, so paths avoid hubs."""
    dist, prev, heap = {s: 0 for s in start}, {}, [(0, s) for s in start]
    while heap:
        d, v = heapq.heappop(heap)
        if v == goal:
            path = [v]
            while path[-1] in prev:
                path.append(prev[path[-1]])
            return path
        if d > dist.get(v, 1e9):
            continue
        for w in neighbours(net, v):
            nd = d + (1 if deg[w] <= HUB else 25)
            if nd < dist.get(w, 1e9):
                dist[w], prev[w] = nd, v
                heapq.heappush(heap, (nd, w))
    return []


def view(net, nodes, deg, seed, key):
    g = net.graph
    nodes = sorted(set(nodes))
    local = {v: i for i, v in enumerate(nodes)}
    ns = set(nodes)
    edges = sorted({e for v in nodes if g.is_reaction[v] for e in net.edges_of.get(v, []) if int(g.edges[e, 0]) in ns})
    pos = layout(net, nodes, [(local[int(g.edges[e, 0])], local[int(g.edges[e, 1])]) for e in edges], seed)
    return {"key": key, "nodes": nodes, "edges": edges, "pos": [int(round(x)) for x in pos.ravel()]}


def build_disease(net, d, deg, omim):
    g = net.graph
    name_to = {}
    for v in range(g.n):
        if not g.is_reaction[v]:
            name_to.setdefault(g.node_names[v], v)
    causal = [r for r, s in net.symbols.items() if d["gene"] in s]
    mets1 = sorted({m for r in causal for m in neighbours(net, r)})
    hall = {**{n: "up" for n in d["up"]}, **{n: "down" for n in d["down"]}}
    hall_nodes = {n: name_to.get(n) for n in hall}

    def with_hallmarks(nodes):
        nodes = set(nodes)
        for n, v in hall_nodes.items():
            if v is not None and v not in nodes:
                nodes |= set(shortest_path(net, nodes & set(causal) or set(causal), v, deg))
        return nodes

    enzyme = set(causal) | set(mets1)
    for cap in (HUB, 15, 10, 6, 3):
        rx2 = {r for m in mets1 if deg[m] <= cap for r in neighbours(net, m)}
        nb = enzyme | rx2 | {m for r in rx2 for m in neighbours(net, r)}
        if len(with_hallmarks(nb)) <= MAX_NODES:
            break
    nb = with_hallmarks(nb) if len(with_hallmarks(nb)) <= MAX_NODES else with_hallmarks(enzyme)

    subs = Counter(net.sub_of[r] for r in causal)
    pw_subs = [s for s, _ in subs.most_common()]
    while True:
        rx = {r for r in net.rxn_nodes if net.sub_of[int(r)] in pw_subs}
        pw = {int(r) for r in rx} | {m for r in rx for m in neighbours(net, int(r))} | enzyme   # each zoom holds the last
        if len(pw) <= MAX_NODES or len(pw_subs) == 1:
            break
        pw_subs = pw_subs[:-1]

    o = omim.loc[d["omim"]]
    sharing = Counter(s for r in causal for s in net.symbols[r] if s != d["gene"])
    return {
        "id": d["id"], "omim": d["omim"], "gene": d["gene"], "short": d["short"], "name": o.disease, "why": d["why"],
        "causal": causal, "pw_subs": pw_subs,
        "hallmarks": [{"name": ALIAS.get(n, n), "dir": hall[n], "note": (d["up"] | d["down"])[n], "node": hall_nodes[n]} for n in hall],
        "sharing": [f"{s} ({k} of {len(causal)})" for s, k in sharing.most_common()],
        "facts": {"family": o.main_family, "metabolic_hpo": int(o.metabolic_hpo), "lipid_hpo": int(o.lipid_hpo),
                  "terms": o.metabolic_terms if isinstance(o.metabolic_terms, str) else "",
                  "pubmed_metabolomics": None if pd.isna(o.pubmed_metabolomics) else int(o.pubmed_metabolomics),
                  "pubmed_lipidomics": None if pd.isna(o.pubmed_lipidomics) else int(o.pubmed_lipidomics)},
        "views": [view(net, with_hallmarks(enzyme), deg, 11, "enzyme"), view(net, nb, deg, 12, "neighbourhood"),
                  view(net, with_hallmarks(pw), deg, 13, "pathway")],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "data" / "omim_simulations" / "disease_zoom.html"))
    args = ap.parse_args()
    net = Network(str(ROOT / "data" / "Human-GEM.xml"), str(ROOT / "data" / "Human-GEM.yml"))
    g = net.graph
    deg = {v: len(net.edges_of.get(v, [])) for v in range(g.n)}
    omim = pd.read_csv(OMIM, sep="\t").set_index("omim")
    cases = [build_disease(net, d, deg, omim) for d in DISEASES]

    # one global node / edge table; views refer to it by index
    gn, ge = {}, {}
    for c in cases:
        for v in c["views"]:
            for n in v["nodes"]:
                gn.setdefault(n, len(gn))
            for e in v["edges"]:
                ge.setdefault(e, len(ge))
    nodes = list(gn)
    edges = list(ge)
    for c in cases:
        c["causal"] = [gn[r] for r in c["causal"] if r in gn]
        for h in c["hallmarks"]:
            h["node"] = gn.get(h["node"]) if h["node"] is not None else None
        for v in c["views"]:
            v["nodes"] = [gn[n] for n in v["nodes"]]
            v["edges"] = [ge[e] for e in v["edges"]]
        print(f"{c['id']}: " + ", ".join(f"{v['key']} {len(v['nodes'])} nodes" for v in c["views"]))
    payload = {
        "meta": {"hub": HUB, "cytoscape": CYTOSCAPE_VERSION, "network_nodes": g.n,
                 "network_genes": len(net.universe)},
        "nodes": {"id": [g.node_ids[v] for v in nodes], "name": [ALIAS.get(g.node_names[v], g.node_names[v]) for v in nodes],
                  "kind": [int(g.is_reaction[v]) for v in nodes],
                  "genes": [";".join(net.symbols[v]) if g.is_reaction[v] else "" for v in nodes],
                  "sub": [net.sub_of[v] if g.is_reaction[v] else "" for v in nodes],
                  "deg": [deg[v] for v in nodes]},
        "edges": {"m": [gn[int(g.edges[e, 0])] for e in edges], "r": [gn[int(g.edges[e, 1])] for e in edges],
                  "dir": [int(net.edge_dir[e]) for e in edges]},
        "cases": cases,
    }
    page = TEMPLATE.read_text(encoding="utf-8")
    data = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/")
    page = page.replace("/*__CYTOSCAPE__*/", cytoscape_js()).replace("/*__DATA__*/", data)
    Path(args.out).write_text(page, encoding="utf-8")
    print(f"wrote {args.out} ({Path(args.out).stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
