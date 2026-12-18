"""Build the OMIM pathway table page: every OMIM disease from
benchmarks/omim_pathway_diseases.py in one sortable, filterable table.

    python tools/report/build_omim_table.py --out data/omim_simulations/omim_table.html
"""
import argparse
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "data" / "omim_simulations" / "omim_diseases_all.tsv"
FIELDS = ["omim", "disease", "genes", "pathway_class", "n_families_80", "main_family", "main_family_share", "on_network",
          "genes_on_network", "metabolic_hpo", "lipid_hpo", "pubmed_metabolomics", "pubmed_lipidomics", "pubmed_lipid",
          "pubmed_linked", "evidence_tier", "lipid_pathway", "families", "metabolic_terms", "lipid_terms", "n_hpo"]

PAGE = r"""<title>OMIM Pathway Diseases</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=Public+Sans:wght@400;500;600;700&display=swap">
<style>
/* Layout: header and filter bar in one reading column; the table runs full width and scrolls on its own.
   Same family as the project's reports: Public Sans + IBM Plex Mono, slate neutrals, blue accent. */
:root{
  --page:#f3f5f7;--surface:#fbfcfd;--ink:#12161b;--ink-2:#4a5360;--muted:#6b7480;--rule:#dfe4ea;--axis:#c5ccd4;
  --accent:#1f63b5;--accent-bg:#e7effa;--hover:#eef2f6;
  --t1:#1d7a4f;--t1-bg:#e3f3ea;--t2:#9a6a12;--t2-bg:#f8efdc;--t3:#6b7480;--t3-bg:#eceff2;
  --lipid:#a3460f;--lipid-bg:#fbeadf;
  --sans:"Public Sans",system-ui,-apple-system,"Segoe UI",sans-serif;
  --mono:"IBM Plex Mono",ui-monospace,Consolas,monospace;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --page:#0f1216;--surface:#161a1f;--ink:#eef1f5;--ink-2:#b3bcc7;--muted:#8d96a1;--rule:#262c33;--axis:#38414b;
  --accent:#6ea6ec;--accent-bg:#17263a;--hover:#1c2128;
  --t1:#5cc596;--t1-bg:#15291f;--t2:#e2b45c;--t2-bg:#2b2416;--t3:#8d96a1;--t3-bg:#1f242a;
  --lipid:#f0a172;--lipid-bg:#33221a;color-scheme:dark}}
:root[data-theme="dark"]{
  --page:#0f1216;--surface:#161a1f;--ink:#eef1f5;--ink-2:#b3bcc7;--muted:#8d96a1;--rule:#262c33;--axis:#38414b;
  --accent:#6ea6ec;--accent-bg:#17263a;--hover:#1c2128;
  --t1:#5cc596;--t1-bg:#15291f;--t2:#e2b45c;--t2-bg:#2b2416;--t3:#8d96a1;--t3-bg:#1f242a;
  --lipid:#f0a172;--lipid-bg:#33221a;color-scheme:dark}
*{box-sizing:border-box}
body{background:var(--page);color:var(--ink);font:15px/1.55 var(--sans);
  padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:36px 64px}
main{max-width:1320px;margin-inline:auto;display:grid;gap:22px}
main>*{min-width:0}
h1{margin:0;font-size:clamp(28px,3.6vw,36px);font-weight:700;letter-spacing:-.015em;line-height:1.15;text-wrap:balance}
p{margin:0}
a{color:var(--accent)}
code,.mono{font-family:var(--mono);font-size:.88em}
.eyebrow{font:500 12px/1.4 var(--mono);letter-spacing:.08em;text-transform:uppercase;color:var(--muted)}
.lede{color:var(--ink-2);max-width:78ch}
header{display:grid;gap:10px}
.counts{display:flex;flex-wrap:wrap;gap:6px 22px;font-size:14px;color:var(--ink-2)}
.counts b{color:var(--ink);font-variant-numeric:tabular-nums;font-weight:650}

.filters{background:var(--surface);border:1px solid var(--rule);border-radius:10px;padding:14px 16px;display:grid;gap:12px}
.row{display:flex;flex-wrap:wrap;gap:10px 18px;align-items:center}
.group{display:flex;flex-wrap:wrap;gap:6px;align-items:center}
.group>.lab{font:500 11.5px/1.3 var(--mono);letter-spacing:.06em;text-transform:uppercase;color:var(--muted);margin-right:2px}
input[type=search],select{font:inherit;font-size:14px;color:var(--ink);background:var(--page);border:1px solid var(--axis);border-radius:6px;padding:6px 10px}
input[type=search]{width:min(340px,100%)}
select{max-width:100%}
.chip{font:500 12.5px/1 var(--sans);color:var(--ink-2);background:var(--page);border:1px solid var(--axis);border-radius:999px;padding:6px 11px;cursor:pointer}
.chip[aria-pressed=true]{color:var(--accent);background:var(--accent-bg);border-color:var(--accent)}
.chip:focus-visible,button:focus-visible,input:focus-visible,select:focus-visible,th button:focus-visible{outline:2px solid var(--accent);outline-offset:2px}
.reset{font:500 13px var(--sans);color:var(--accent);background:none;border:0;padding:4px 0;cursor:pointer}
.status{font-size:13.5px;color:var(--ink-2)}
.status b{color:var(--ink);font-variant-numeric:tabular-nums}

.tbl{overflow-x:auto;background:var(--surface);border:1px solid var(--rule);border-radius:10px}
table{border-collapse:collapse;width:100%;min-width:1180px;font-size:13.5px}
th,td{text-align:left;padding:8px 10px;border-bottom:1px solid var(--rule);vertical-align:top}
th{background:var(--surface);position:sticky;top:0;z-index:1;padding:0}
th button{all:unset;box-sizing:border-box;display:flex;gap:4px;align-items:center;width:100%;padding:9px 10px;cursor:pointer;
  font:500 11px/1.3 var(--mono);letter-spacing:.05em;text-transform:uppercase;color:var(--muted);white-space:nowrap}
th.num button{justify-content:flex-end}
th button[data-dir]{color:var(--ink)}
th button[data-dir=asc]::after{content:"▲";font-size:9px}
th button[data-dir=desc]::after{content:"▼";font-size:9px}
td.num{text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}
td.zero{color:var(--muted)}
tbody tr.main{cursor:pointer}
tbody tr.main:hover td{background:var(--hover)}
tbody tr.open td{background:var(--hover);border-bottom-color:transparent}
td.dis{min-width:240px;max-width:360px}
td.dis .id{display:block;font:12px var(--mono);color:var(--muted)}
td.genes code{font-size:12px}
td.fam{min-width:190px}
.pill{display:inline-block;font:500 11.5px/1.5 var(--mono);border-radius:999px;padding:0 8px;white-space:nowrap}
.cls-single{color:var(--accent);background:var(--accent-bg)}
.cls-handful{color:var(--ink-2);background:var(--t3-bg)}
.cls-other{color:var(--muted)}
.tier{display:inline-flex;align-items:center;gap:5px;font:500 11.5px/1.5 var(--mono);border-radius:999px;padding:0 8px;white-space:nowrap}
.tier-1{color:var(--t1);background:var(--t1-bg)}.tier-2{color:var(--t2);background:var(--t2-bg)}.tier-3{color:var(--t3);background:var(--t3-bg)}
.lip{color:var(--lipid);background:var(--lipid-bg)}
.detail td{padding:4px 14px 16px;background:var(--hover)}
.detail dl{display:grid;grid-template-columns:max-content 1fr;gap:6px 16px;margin:0;font-size:13.5px;max-width:1100px}
.detail dt{font:500 11px/1.9 var(--mono);letter-spacing:.05em;text-transform:uppercase;color:var(--muted)}
.detail dd{margin:0;color:var(--ink-2);min-width:0}
@media (max-width:560px){.detail dl{grid-template-columns:1fr}}
.more{display:flex;justify-content:center;padding:14px}
.more button{font:500 14px var(--sans);color:var(--accent);background:var(--surface);border:1px solid var(--axis);border-radius:6px;padding:8px 16px;cursor:pointer}
.empty{padding:28px;text-align:center;color:var(--muted)}
details.notes{font-size:14px;color:var(--ink-2);max-width:92ch}
details.notes summary{cursor:pointer;color:var(--ink);font-weight:600}
details.notes ul{margin:8px 0 0;padding-left:1.2em;display:grid;gap:6px}
footer{font-size:12.5px;color:var(--muted);border-top:1px solid var(--rule);padding-top:14px}
</style>

<main>
<header>
  <div class="eyebrow">Metaboenrich · OMIM simulation candidates</div>
  <h1>OMIM pathway diseases</h1>
  <p class="lede">Every OMIM disease with a Mendelian gene link, classified by how many Human-GEM pathways its causal genes
  fall in, and whether metabolism or lipids have been tied to it. Click a row for its pathways and the HPO features behind
  the flags.</p>
  <div class="counts" id="counts"></div>
</header>

<details class="notes">
  <summary>How the columns are made</summary>
  <ul>
    <li><b>Pathway class</b>: the fewest Human-GEM pathway families that hold 80% of the causal genes' reactions (each gene
      weighs equally). Single = 1, handful = 2–3, several = 4 or more. Subsystems are merged into families so that, for
      example, the ~25 beta-oxidation and carnitine-shuttle subsystems count as one. Transport and exchange reactions are not
      pathways; a gene with only those is "no pathway reaction".</li>
    <li><b>On network</b>: whether the causal genes are among the 2,302 genes Metaboenrich can rank.</li>
    <li><b>Metabolic / lipid HPO</b>: curated HPO features about metabolites (blood, urine, CSF, tissue), abnormal metabolism
      or enzyme activity; lipid features are the lipid subset (lipoproteins, cholesterol, fatty acids, acylcarnitines,
      sphingolipids, bile acids, xanthomas). Electrolytes and proteins are left out.</li>
    <li><b>PubMed</b>: papers NCBI links to the causal genes that are metabolomics, lipidomics or lipid papers. Per gene, so a
      gene behind several diseases shares its count across them.</li>
    <li><b>Evidence tier</b>: 1 = curated biochemical HPO features; 2 = only metabolomics or lipidomics papers; 3 = neither.
      Tier 3 single-pathway hits are often signalling or chromatin genes with one model reaction (for example histone
      methyltransferases filed under lysine metabolism). HPO's biochemical annotation is incomplete: GABA-transaminase
      deficiency has none, though raised GABA defines it.</li>
  </ul>
</details>

<section class="filters" aria-label="Filters">
  <div class="row">
    <input type="search" id="q" placeholder="Search disease, gene or OMIM number" aria-label="Search">
    <div class="group" id="f-class"><span class="lab">Pathways</span></div>
    <div class="group" id="f-net"><span class="lab">On network</span></div>
  </div>
  <div class="row">
    <div class="group" id="f-tier"><span class="lab">Evidence</span></div>
    <div class="group" id="f-flags"><span class="lab">Show only</span></div>
    <div class="group"><span class="lab">Main pathway</span>
      <select id="f-family" aria-label="Main pathway family"><option value="">All</option></select></div>
  </div>
  <div class="row">
    <span class="status" id="status"></span>
    <button class="reset" id="reset" type="button">Reset to simulation candidates</button>
  </div>
</section>

<div class="tbl">
  <table>
    <thead><tr id="head"></tr></thead>
    <tbody id="body"></tbody>
  </table>
  <div class="more" id="more" hidden><button type="button" id="more-btn">Show more</button></div>
</div>

<footer>__FOOTER__</footer>
</main>

<script>
const F = __FIELDS__;
const RAW = __DATA__;
const D = RAW.map(r => Object.fromEntries(F.map((k, i) => [k, r[i]])));

const COLS = [
  {k:"disease", t:"Disease"},
  {k:"genes", t:"Causal genes"},
  {k:"pathway_class", t:"Pathways"},
  {k:"n_families_80", t:"Families (80%)", num:true},
  {k:"main_family", t:"Main pathway"},
  {k:"main_family_share", t:"Share", num:true},
  {k:"on_network", t:"On network"},
  {k:"metabolic_hpo", t:"Metab. HPO", num:true},
  {k:"lipid_hpo", t:"Lipid HPO", num:true},
  {k:"pubmed_metabolomics", t:"Metabolomics papers", num:true},
  {k:"pubmed_lipidomics", t:"Lipidomics papers", num:true},
  {k:"evidence_tier", t:"Evidence", num:true},
];
const CLASSES = ["single","handful","several","no pathway reaction","not in Human-GEM"];
const NETS = ["all","some","none"];
const TIERS = [[1,"1 · HPO biochemical"],[2,"2 · papers only"],[3,"3 · none"]];
const FLAGS = [["lipid","Lipid-associated"],["lipidpath","Lipid pathway"],["metab","Metabolism-associated"]];
const DEFAULT = {q:"", cls:new Set(["single","handful"]), net:new Set(["all"]), tier:new Set(), flags:new Set(), family:"",
                 sort:[{k:"evidence_tier",dir:"asc"}]};
let S = clone(DEFAULT), limit = 150, openId = null;

function clone(s){ return {q:s.q, cls:new Set(s.cls), net:new Set(s.net), tier:new Set(s.tier), flags:new Set(s.flags),
                           family:s.family, sort:s.sort.map(x => ({...x}))}; }
const esc = s => String(s ?? "").replace(/[&<>"]/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;"}[c]));
const fmt = (v, d=0) => v === null || v === undefined || v === "" ? "–" : Number(v).toLocaleString(undefined,{maximumFractionDigits:d});

function chips(id, items, set){
  const g = document.getElementById(id);
  items.forEach(([v, label]) => {
    const b = document.createElement("button");
    b.type = "button"; b.className = "chip"; b.textContent = label; b.dataset.v = v;
    b.addEventListener("click", () => { const key = isNaN(v) ? v : Number(v);
      S[set].has(key) ? S[set].delete(key) : S[set].add(key); limit = 150; render(); });
    g.appendChild(b);
  });
}
chips("f-class", CLASSES.map(c => [c, c]), "cls");
chips("f-net", NETS.map(c => [c, c]), "net");
chips("f-tier", TIERS, "tier");
chips("f-flags", FLAGS, "flags");
const fam = document.getElementById("f-family");
[...new Set(D.map(r => r.main_family).filter(Boolean))].sort().forEach(f => {
  const o = document.createElement("option"); o.value = o.textContent = f; fam.appendChild(o); });
fam.addEventListener("change", () => { S.family = fam.value; limit = 150; render(); });
const q = document.getElementById("q");
q.addEventListener("input", () => { S.q = q.value.trim().toLowerCase(); limit = 150; render(); });
document.getElementById("reset").addEventListener("click", () => { S = clone(DEFAULT); limit = 150; render(); });
document.getElementById("more-btn").addEventListener("click", () => { limit += 300; render(); });

const head = document.getElementById("head");
COLS.forEach(c => {
  const th = document.createElement("th"); if (c.num) th.className = "num";
  const b = document.createElement("button"); b.type = "button"; b.textContent = c.t; b.dataset.k = c.k;
  b.addEventListener("click", e => {
    const cur = S.sort.find(x => x.k === c.k);
    const dir = cur && cur.dir === (c.num ? "desc" : "asc") ? (c.num ? "asc" : "desc") : (c.num ? "desc" : "asc");
    S.sort = e.shiftKey ? [...S.sort.filter(x => x.k !== c.k), {k:c.k, dir}] : [{k:c.k, dir}];
    render();
  });
  th.appendChild(b); head.appendChild(th);
});

function pass(r){
  if (S.cls.size && !S.cls.has(r.pathway_class)) return false;
  if (S.net.size && !S.net.has(r.on_network)) return false;
  if (S.tier.size && !S.tier.has(r.evidence_tier)) return false;
  if (S.flags.has("lipid") && !(r.lipid_hpo > 0 || r.pubmed_lipidomics > 0)) return false;
  if (S.flags.has("lipidpath") && !r.lipid_pathway) return false;
  if (S.flags.has("metab") && r.evidence_tier === 3) return false;
  if (S.family && r.main_family !== S.family) return false;
  if (S.q && !(`${r.disease} ${r.genes} ${r.omim}`.toLowerCase().includes(S.q))) return false;
  return true;
}
function cmp(a, b){
  for (const {k, dir} of S.sort){
    let x = a[k], y = b[k];
    const nx = x === null || x === "" || x === undefined, ny = y === null || y === "" || y === undefined;
    if (nx || ny){ if (nx && ny) continue; return nx ? 1 : -1; }      // blanks last either way
    const c = typeof x === "number" ? x - y : String(x).localeCompare(String(y));
    if (c) return dir === "asc" ? c : -c;
  }
  return String(a.disease).localeCompare(String(b.disease));
}

function cls(c){ return c === "single" ? "cls-single" : c === "handful" ? "cls-handful" : "cls-other"; }
function num(v, d=0){ return `<td class="num${!v ? " zero" : ""}">${fmt(v, d)}</td>`; }
function detail(r){
  const omim = r.omim.replace("OMIM:", "");
  return `<tr class="detail"><td colspan="${COLS.length}"><dl>
    <dt>OMIM</dt><dd><a href="https://omim.org/entry/${esc(omim)}" target="_blank" rel="noopener">${esc(r.omim)}</a></dd>
    <dt>Pathway families</dt><dd>${esc(r.families) || "–"}</dd>
    <dt>Genes on network</dt><dd>${fmt(r.genes_on_network)} of ${r.genes.split(";").length}</dd>
    <dt>Metabolic HPO</dt><dd>${esc(r.metabolic_terms) || "none annotated"}</dd>
    <dt>Lipid HPO</dt><dd>${esc(r.lipid_terms) || "none annotated"}</dd>
    <dt>PubMed</dt><dd>${r.pubmed_linked === null ? "not queried (only simulation candidates are)" :
      `${fmt(r.pubmed_linked)} papers linked to the gene(s); ${fmt(r.pubmed_metabolomics)} metabolomics, ${fmt(r.pubmed_lipidomics)} lipidomics, ${fmt(r.pubmed_lipid)} mention lipids`}</dd>
    <dt>HPO features</dt><dd>${fmt(r.n_hpo)} annotated in total</dd>
  </dl></td></tr>`;
}

function render(){
  document.querySelectorAll("#f-class .chip").forEach(b => b.setAttribute("aria-pressed", S.cls.has(b.dataset.v)));
  document.querySelectorAll("#f-net .chip").forEach(b => b.setAttribute("aria-pressed", S.net.has(b.dataset.v)));
  document.querySelectorAll("#f-tier .chip").forEach(b => b.setAttribute("aria-pressed", S.tier.has(Number(b.dataset.v))));
  document.querySelectorAll("#f-flags .chip").forEach(b => b.setAttribute("aria-pressed", S.flags.has(b.dataset.v)));
  fam.value = S.family; q.value = S.q;
  head.querySelectorAll("button").forEach(b => { const s = S.sort.find(x => x.k === b.dataset.k);
    s ? b.dataset.dir = s.dir : delete b.dataset.dir; });

  const rows = D.filter(pass).sort(cmp);
  const shown = rows.slice(0, limit);
  const t1 = rows.filter(r => r.evidence_tier === 1).length, lip = rows.filter(r => r.lipid_hpo > 0 || r.pubmed_lipidomics > 0).length;
  document.getElementById("status").innerHTML =
    `<b>${rows.length.toLocaleString()}</b> of ${D.length.toLocaleString()} diseases · <b>${t1.toLocaleString()}</b> with HPO biochemical features · <b>${lip.toLocaleString()}</b> lipid-associated`;
  document.getElementById("body").innerHTML = shown.length ? shown.map(r => {
    const open = r.omim === openId;
    const tier = r.evidence_tier ? `<span class="tier tier-${r.evidence_tier}">${r.evidence_tier}</span>` : "–";
    return `<tr class="main${open ? " open" : ""}" data-id="${esc(r.omim)}" tabindex="0" aria-expanded="${open}">
      <td class="dis">${esc(r.disease) || "<i>no HPO name</i>"}<span class="id">${esc(r.omim)}</span></td>
      <td class="genes">${r.genes.split(";").map(g => `<code>${esc(g)}</code>`).join(" ")}</td>
      <td><span class="pill ${cls(r.pathway_class)}">${esc(r.pathway_class)}</span></td>
      ${num(r.n_families_80)}
      <td class="fam">${esc(r.main_family) || "–"}${r.lipid_pathway ? ' <span class="pill lip">lipid</span>' : ""}</td>
      ${r.main_family_share === null ? '<td class="num zero">–</td>' : num(Math.round(r.main_family_share * 100)).replace("</td>", "%</td>")}
      <td>${esc(r.on_network)}</td>
      ${num(r.metabolic_hpo)}${num(r.lipid_hpo)}${num(r.pubmed_metabolomics)}${num(r.pubmed_lipidomics)}
      <td class="num">${tier}</td></tr>${open ? detail(r) : ""}`;
  }).join("") : `<tr><td colspan="${COLS.length}" class="empty">No diseases match these filters. Reset to see the simulation candidates.</td></tr>`;
  document.getElementById("more").hidden = rows.length <= limit;
  document.getElementById("more-btn").textContent = `Show ${Math.min(300, rows.length - limit)} more`;

  const c = s => D.filter(r => r.pathway_class === s && r.on_network === "all").length;
  document.getElementById("counts").innerHTML =
    `<span><b>${D.length.toLocaleString()}</b> OMIM diseases</span><span><b>${c("single").toLocaleString()}</b> single pathway, on network</span>` +
    `<span><b>${c("handful").toLocaleString()}</b> handful, on network</span>` +
    `<span><b>${D.filter(r => (r.pathway_class === "single" || r.pathway_class === "handful") && r.on_network === "all" && r.evidence_tier === 1).length.toLocaleString()}</b> of those with HPO biochemical features</span>`;
}
document.getElementById("body").addEventListener("click", e => {
  if (e.target.closest("a")) return;
  const tr = e.target.closest("tr.main"); if (!tr) return;
  openId = openId === tr.dataset.id ? null : tr.dataset.id; render();
});
document.getElementById("body").addEventListener("keydown", e => {
  if (e.key !== "Enter" && e.key !== " ") return;
  const tr = e.target.closest("tr.main"); if (!tr) return;
  e.preventDefault(); openId = openId === tr.dataset.id ? null : tr.dataset.id; render();
  document.querySelector(`tr.main[data-id="${CSS.escape(tr.dataset.id)}"]`)?.focus();
});
render();
</script>
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=str(ROOT / "data" / "omim_simulations" / "omim_table.html"))
    args = ap.parse_args()
    df = pd.read_csv(SRC, sep="\t")
    rows = []
    for _, r in df[FIELDS].iterrows():
        row = []
        for k in FIELDS:
            v = r[k]
            if pd.isna(v):
                v = None
            elif hasattr(v, "item"):
                v = v.item()
            if isinstance(v, float) and v.is_integer() and k != "main_family_share":
                v = int(v)
            row.append(v)
        rows.append(row)
    footer = ("Built by <code>tools/report/build_omim_table.py</code> from <code>benchmarks/omim_pathway_diseases.py</code> "
              "and <code>benchmarks/omim_pubmed.py</code>. Sources: HPO release 2026-09-01 (OMIM disease–gene links from "
              "NCBI mim2gene_medgen; phenotype annotations), Human-GEM v2.0.1, PubMed via NCBI Gene links.")
    html = (PAGE.replace("__FIELDS__", json.dumps(FIELDS)).replace("__DATA__", json.dumps(rows, separators=(",", ":")))
            .replace("__FOOTER__", footer))
    Path(args.out).write_text(html, encoding="utf-8")
    print(f"wrote {args.out} ({Path(args.out).stat().st_size / 1e6:.1f} MB, {len(rows)} diseases)")


if __name__ == "__main__":
    main()
