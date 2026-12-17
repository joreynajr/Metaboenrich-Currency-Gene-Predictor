"""Literature check for the OMIM pathway candidates: per causal gene, how many
PubMed papers NCBI links to the gene (Gene -> PubMed, curated) and how many of
those are metabolomics, lipidomics or lipid papers.

Linked papers rather than a text search on the symbol, because many symbols
are also common abbreviations (PAH, OTC, ASL, CBS). The counts are a rough
signal: a gene's linked papers cover all its diseases, not only the OMIM entry.

Reads  data/omim_simulations/omim_pathway_candidates.tsv and sources/genes_to_disease.txt
Writes data/omim_simulations/pubmed_gene_counts.tsv (reused as a cache; delete it to refresh)

    python benchmarks/omim_pubmed.py
then rerun benchmarks/omim_pathway_diseases.py to merge the counts.
"""
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "omim_simulations"
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
QUERIES = {
    "pubmed_metabolomics": 'metabolomic*[tiab] OR metabolome[tiab] OR "metabolic profiling"[tiab] OR "metabolite profiling"[tiab]',
    "pubmed_lipidomics": "lipidomic*[tiab] OR lipidome[tiab]",
    "pubmed_lipid": 'lipid*[tiab] OR cholesterol[tiab] OR triglyceride*[tiab] OR "fatty acid*"[tiab] OR sphingolipid*[tiab]',
}


_lock, _last = threading.Lock(), [0.0]


def _wait():
    """NCBI allows 3 requests a second without an API key; space all calls, across threads, by 0.36 s."""
    with _lock:
        delay = _last[0] + 0.36 - time.monotonic()
        if delay > 0:
            time.sleep(delay)
        _last[0] = time.monotonic()


def call(path, data):
    data = {**data, "tool": "metaboenrich-omim"}
    for attempt in range(5):
        _wait()
        try:
            req = urllib.request.Request(E + path, data=urllib.parse.urlencode(data, doseq=True).encode())
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode()
        except Exception:                              # rate limit or network hiccup: back off and retry
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"E-utilities call failed: {path}")


def linked_pmids(gene_id):
    x = call("elink.fcgi", {"dbfrom": "gene", "db": "pubmed", "id": gene_id, "linkname": "gene_pubmed"})
    return re.findall(r"<Link>\s*<Id>(\d+)</Id>", x)


def count(pmids, query):
    total = 0
    for i in range(0, len(pmids), 2000):               # keep each POSTed query a manageable size
        ids = " OR ".join(f"{p}[uid]" for p in pmids[i:i + 2000])
        x = call("esearch.fcgi", {"db": "pubmed", "term": f"({ids}) AND ({query})", "rettype": "count"})
        total += int(re.search(r"<Count>(\d+)</Count>", x).group(1))
    return total


def main():
    cand = pd.read_csv(OUT / "omim_pathway_candidates.tsv", sep="\t")
    g2d = pd.read_csv(OUT / "sources" / "genes_to_disease.txt", sep="\t")
    gene_id = dict(zip(g2d.gene_symbol, g2d.ncbi_gene_id.str.replace("NCBIGene:", "")))
    genes = sorted({g for s in cand.genes for g in s.split(";")})
    cache_path = OUT / "pubmed_gene_counts.tsv"
    cache = pd.read_csv(cache_path, sep="\t") if cache_path.exists() else pd.DataFrame(columns=["gene"])
    done = set(cache.gene)
    rows = cache.to_dict("records")
    todo = [g for g in genes if g not in done]
    print(f"{len(genes)} genes, {len(todo)} to query")
    def one(g):
        pmids = linked_pmids(gene_id[g]) if g in gene_id else []
        row = {"gene": g, "ncbi_gene_id": gene_id.get(g, ""), "pubmed_linked": len(pmids)}
        for col, q in QUERIES.items():
            row[col] = count(pmids, q) if pmids else 0
        return row

    with ThreadPoolExecutor(3) as pool:                # three in flight; _wait keeps the rate at 3 a second
        for i, fut in enumerate(as_completed([pool.submit(one, g) for g in todo]), 1):
            rows.append(fut.result())
            if i % 25 == 0 or i == len(todo):
                pd.DataFrame(rows).to_csv(cache_path, sep="	", index=False)
                print(f"  {i}/{len(todo)}", flush=True)
    print(f"wrote {cache_path}")


if __name__ == "__main__":
    main()
