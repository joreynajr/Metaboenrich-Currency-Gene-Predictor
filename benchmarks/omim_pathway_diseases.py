"""OMIM diseases whose causal genes sit in one pathway or a handful, and whether
metabolism or lipids have been associated with them. First step towards
simulated test data (data/omim_simulations/).

Sources (public, no OMIM licence needed; data/ is not committed):
    HPO release files, in data/omim_simulations/sources/
        genes_to_disease.txt   OMIM disease -> causal gene (from NCBI mim2gene_medgen, i.e. OMIM's own links)
        phenotype.hpoa         disease names and curated clinical / biochemical features (HPO terms)
        hp.obo                 the HPO ontology, to expand terms to their descendants
      fetch with
        curl -L -o <file> https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/<file>
    Human-GEM v2.0.1 (data/Human-GEM.xml, .yml; downloaded and hash-checked if missing)

Pathways are Human-GEM subsystems, the pathways Metaboenrich itself scores, so a
selected disease can be simulated on the analysis network. Human-GEM splits some
pathways finely (fatty-acid oxidation alone is ~25 subsystems: each beta-oxidation
variant, each carnitine shuttle), so subsystems are also merged into broader
families (FAMILY below) and the count of families is the one used to classify.
Transport, exchange and bookkeeping subsystems are not pathways and are not counted.

Per disease:
    n_families_80   fewest families that hold 80% of the causal genes' pathway reactions
    pathway_class   single (1), handful (2-3), several (4+), no pathway reaction (only transport or
                    unassigned reactions), not in Human-GEM. Each causal gene weighs equally.
    on_network      all / some / none of the causal genes are on the analysis network
                    (the 2,302-gene ranking universe), i.e. scorable by Metaboenrich
    metabolic_hpo   HPO features under biochemical abnormality (circulating, urine, CSF, tissue
                    metabolites; abnormal metabolism; enzyme activity), excluding electrolytes and proteins
    lipid_hpo       HPO features about lipids (descendants of abnormal circulating lipid
                    concentration / glycolipid metabolism, or a lipid word in the term name)
    lipid_pathway   the main pathway family is a lipid family in Human-GEM
    pubmed_*        papers NCBI links to the causal genes, and how many are metabolomics, lipidomics
                    or lipid papers (benchmarks/omim_pubmed.py; empty until it has run)
    metabolism_associated / lipid_associated   HPO features or metabolomics / lipidomics papers
    evidence_tier   1 curated biochemical HPO features; 2 only metabolomics / lipidomics papers;
                    3 neither

    python benchmarks/omim_pathway_diseases.py --out data/omim_simulations
"""
import argparse
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metaboenrich.gem import download_human_gem, load_sbml, load_subsystems              # noqa: E402
from metaboenrich.network import DEFAULT_REACTION_EDITS, build_graph, load_reaction_edits, resolve_currency  # noqa: E402

NOT_PATHWAYS = {"Transport reactions", "Exchange/demand reactions", "Isolated", "Miscellaneous", "Pool reactions",
                "Artificial reactions", "Protein assembly", "Protein degradation", "Protein modification",
                "Aminoacyl-tRNA biosynthesis", "Dietary fiber binding"}

# subsystem (regex, matched in order) -> family. Unlisted subsystems are their own family.
FAMILY = [
    (r"^(Beta oxidation|Fatty acid oxidation|Fatty acid degradation|Carnitine shuttle|Fatty acid activation|Acyl-CoA hydrolysis)",
     "Fatty acid oxidation"),
    (r"^(Fatty acid biosynthesis|Fatty acid elongation|Fatty acid desaturation|Fatty acid metabolism)", "Fatty acid synthesis"),
    (r"^(Cholesterol biosynthesis|Cholesterol metabolism|Terpenoid backbone|Formation and hydrolysis of cholesterol esters)",
     "Cholesterol"),
    (r"^(Sphingolipid|Glycosphingolipid)", "Sphingolipid"),
    (r"^(Glycerophospholipid|Glycerolipid|Acylglycerides|Triacylglycerol|Ether lipid|Phosphatidylinositol phosphate)",
     "Glycerolipid / glycerophospholipid"),
    (r"^(Arachidonic|Leukotriene|Prostaglandin|Eicosanoid|Omega-3|Omega-6|Linoleate)", "Eicosanoid / PUFA"),
    (r"^(Bile acid)", "Bile acid"),
    (r"^(Steroid|Estrogen|Androgen|Glucocorticoid)", "Steroid hormone"),
    (r"^(Vitamin A|Retinol)", "Vitamin A / retinol"),
    (r"^(Vitamin B2|Riboflavin)", "Riboflavin"),
    (r"^(Ubiquinone)", "Ubiquinone"),
    (r"^(Keratan sulfate|Chondroitin|Heparan sulfate)", "Glycosaminoglycan"),
    (r"^(N-glycan|O-glycan|Blood group|Glycosylphosphatidylinositol)", "Glycan / GPI anchor"),
    (r"^(Purine|Pyrimidine|Nucleotide)", "Nucleotide"),
    (r"^(Tricarboxylic|Glyoxylate)", "TCA cycle"),
    (r"^(Phenylalanine|Tyrosine)", "Phenylalanine / tyrosine"),
    (r"^(Drug metabolism|Xenobiotics)", "Drug / xenobiotic"),
]
LIPID_FAMILIES = {"Fatty acid oxidation", "Fatty acid synthesis", "Cholesterol", "Sphingolipid",
                  "Glycerolipid / glycerophospholipid", "Eicosanoid / PUFA", "Bile acid", "Steroid hormone",
                  "Vitamin D metabolism", "Vitamin E metabolism", "Inositol phosphate metabolism"}

# HPO: what counts as a metabolic (biochemical) feature, and as a lipid feature
METABOLIC_ROOTS = ["HP:0032180", "HP:0003110", "HP:0025454", "HP:0032243", "HP:0032245", "HP:0033012",
                   "HP:0031685", "HP:0001946", "HP:0034684", "HP:0011014"]
METABOLIC_EXCLUDE = ["HP:0003111", "HP:0010876", "HP:0025456"]        # electrolytes, proteins
LIPID_ROOTS = ["HP:0003119", "HP:0010969"]
LIPID_WORDS = re.compile(r"lipid|cholesterol|triglycerid|fatty acid|lipoprotein|acylcarnitine|carnitine|sphingo|"
                         r"ceramide|ganglioside|sulfatide|phospholipid|plasmalogen|bile acid|sterol|lipidosis|"
                         r"xanthom|chylomicron|phytanic|pristanic|acylglycerol", re.I)
NOT_LIPID = re.compile(r"antibod", re.I)        # antiphospholipid antibodies are autoimmune, not lipid metabolism


def family(sub):
    for pat, fam in FAMILY:
        if re.match(pat, sub):
            return fam
    return sub


def read_obo(path):
    names, parents, obsolete = {}, defaultdict(set), set()
    tid = None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line == "[Term]":
            tid = None
        elif line.startswith("[") and line != "[Term]":
            tid = "skip"
        elif tid != "skip" and line.startswith("id: "):
            tid = line[4:]
        elif tid and tid != "skip" and line.startswith("name: "):
            names[tid] = line[6:]
        elif tid and tid != "skip" and line.startswith("is_a: "):
            parents[tid].add(line[6:].split(" ! ")[0])
        elif tid and line == "is_obsolete: true":
            obsolete.add(tid)
    children = defaultdict(set)
    for c, ps in parents.items():
        for p in ps:
            children[p].add(c)
    return names, children, obsolete


def descendants(children, roots):
    out, stack = set(), list(roots)
    while stack:
        t = stack.pop()
        if t not in out:
            out.add(t)
            stack.extend(children.get(t, ()))
    return out


def gene_pathways(model, subsystems):
    """{gene symbol: Counter(family -> pathway reactions)} and {symbol: Counter(subsystem)} over the full model."""
    fam, sub = defaultdict(Counter), defaultdict(Counter)
    for rid, rxn in model.reactions.items():
        subs = [s for s in subsystems.get(rid, []) if s not in NOT_PATHWAYS]
        for g in rxn.genes:
            sym = model.genes.get(g, "")
            for s in subs:
                sub[sym][s] += 1
                fam[sym][family(s)] += 1
    return fam, sub


def n_to_cover(counter, share=0.8):
    total, acc = sum(counter.values()), 0
    for i, (_, v) in enumerate(counter.most_common(), start=1):
        acc += v
        if acc >= share * total:
            return i
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=str(ROOT / "data" / "omim_simulations"))
    ap.add_argument("--model", default=str(ROOT / "data" / "Human-GEM.xml"))
    ap.add_argument("--yml", default=str(ROOT / "data" / "Human-GEM.yml"))
    args = ap.parse_args(argv)
    out = Path(args.out)
    src = out / "sources"

    # ---- OMIM disease -> genes (Mendelian links only)
    g2d = pd.read_csv(src / "genes_to_disease.txt", sep="\t")
    g2d = g2d[g2d.disease_id.str.startswith("OMIM:") & g2d.association_type.eq("MENDELIAN")]
    genes_of = g2d.groupby("disease_id").gene_symbol.agg(lambda s: sorted(set(s)))

    # ---- HPO features per disease
    hpoa = pd.read_csv(src / "phenotype.hpoa", sep="\t", comment="#", dtype=str)
    hpoa = hpoa[hpoa.database_id.str.startswith("OMIM:")]
    name_of = hpoa.groupby("database_id").disease_name.first()
    pos = hpoa[(hpoa.aspect == "P") & (hpoa.qualifier.fillna("") != "NOT")]
    terms_of = pos.groupby("database_id").hpo_id.agg(set)
    names, children, obsolete = read_obo(src / "hp.obo")
    metabolic = descendants(children, METABOLIC_ROOTS) - descendants(children, METABOLIC_EXCLUDE)
    lipid = descendants(children, LIPID_ROOTS) | {t for t in metabolic if LIPID_WORDS.search(names.get(t, ""))}
    lipid |= {t for t, n in names.items() if LIPID_WORDS.search(n) and t not in obsolete}
    lipid = {t for t in lipid if not NOT_LIPID.search(names.get(t, ""))}

    # ---- Human-GEM pathways and the analysis network
    if not Path(args.model).exists():
        download_human_gem(args.model)
    model = load_sbml(args.model)
    subsystems = load_subsystems(args.yml)
    fam_of, sub_of = gene_pathways(model, subsystems)
    in_model = set(model.genes.values())
    rules, _ = resolve_currency(model, "role")
    rules.edits, _ = load_reaction_edits(DEFAULT_REACTION_EDITS, model)
    graph = build_graph(model, rules)
    universe = {model.genes.get(g, "") for gs in graph.reaction_genes.values() for g in gs}
    print(f"{len(genes_of)} OMIM diseases with Mendelian gene links; Human-GEM {len(in_model)} genes, "
          f"network universe {len(universe)} genes")

    rows = []
    for did, genes in genes_of.items():
        fam, sub = Counter(), Counter()
        for g in genes:                       # each gene counts equally, however many reactions it has
            gf = fam_of.get(g, {})
            tot = sum(gf.values())
            for k, v in gf.items():
                fam[k] += v / tot
            sub.update(sub_of.get(g, {}))
        gem = [g for g in genes if g in in_model]
        net = [g for g in genes if g in universe]
        if not gem:
            cls, n80 = "not in Human-GEM", None
        elif not fam:
            cls, n80 = "no pathway reaction", None
        else:
            n80 = n_to_cover(fam)
            cls = "single" if n80 == 1 else "handful" if n80 <= 3 else "several"
        terms = terms_of.get(did, set())
        met_t = sorted(terms & metabolic)
        lip_t = sorted(terms & lipid)
        top = fam.most_common(1)[0][0] if fam else ""
        rows.append({
            "omim": did, "disease": name_of.get(did, ""), "genes": ";".join(genes),
            "genes_in_gem": len(gem), "genes_on_network": len(net),
            "on_network": "all" if net and len(net) == len(genes) else "some" if net else "none",
            "pathway_class": cls, "n_families_80": n80, "n_families": len(fam), "n_subsystems": len(sub),
            "main_family": top, "main_family_share": round(fam[top] / sum(fam.values()), 3) if fam else None,
            "families": "; ".join(f"{k} ({v:.2f})" for k, v in fam.most_common()),
            "lipid_pathway": top in LIPID_FAMILIES,
            "n_hpo": len(terms), "metabolic_hpo": len(met_t), "lipid_hpo": len(lip_t),
            "metabolic_terms": "; ".join(names.get(t, t) for t in met_t),
            "lipid_terms": "; ".join(names.get(t, t) for t in lip_t),
        })
    df = pd.DataFrame(rows)
    # literature (benchmarks/omim_pubmed.py), per gene; a disease takes the sum over its causal genes
    pm_path = out / "pubmed_gene_counts.tsv"
    pm_cols = ["pubmed_linked", "pubmed_metabolomics", "pubmed_lipidomics", "pubmed_lipid"]
    if pm_path.exists():
        pm = pd.read_csv(pm_path, sep="	").set_index("gene")
        for c in pm_cols:
            df[c] = [sum(pm[c].get(g, 0) for g in s.split(";")) if all(g in pm.index for g in s.split(";")) else None
                     for s in df.genes]
    else:
        for c in pm_cols:
            df[c] = None
    lit_met = df.pubmed_metabolomics.fillna(0).gt(0) | df.pubmed_lipidomics.fillna(0).gt(0)
    df["metabolism_associated"] = df.metabolic_hpo.gt(0) | df.lipid_hpo.gt(0) | lit_met
    df["lipid_associated"] = df.lipid_hpo.gt(0) | df.pubmed_lipidomics.fillna(0).gt(0)
    # evidence tier: 1 = curated biochemical features (HPO); 2 = only metabolomics / lipidomics papers on a causal
    # gene; 3 = neither (often a signalling or chromatin gene that happens to have one model reaction)
    df["evidence_tier"] = [1 if m or l else 2 if t else 3
                           for m, l, t in zip(df.metabolic_hpo.gt(0), df.lipid_hpo.gt(0), lit_met)]

    out.mkdir(parents=True, exist_ok=True)
    df.sort_values(["pathway_class", "main_family", "disease"]).to_csv(out / "omim_diseases_all.tsv", sep="\t", index=False)
    cand = df[df.pathway_class.isin(["single", "handful"]) & df.on_network.eq("all")]
    cand = cand.sort_values(["evidence_tier", "pathway_class", "lipid_associated", "metabolic_hpo"],
                            ascending=[True, False, False, False])
    cand.to_csv(out / "omim_pathway_candidates.tsv", sep="\t", index=False)

    print(df.pathway_class.value_counts().to_string())
    print(f"\ncandidates (single or handful, all genes on the network): {len(cand)}")
    print(pd.crosstab(cand.pathway_class, [cand.metabolism_associated, cand.lipid_associated]).to_string())
    print(pd.crosstab(cand.pathway_class, cand.evidence_tier).to_string())
    print(f"wrote {out / 'omim_diseases_all.tsv'} and {out / 'omim_pathway_candidates.tsv'}")


if __name__ == "__main__":
    main()
