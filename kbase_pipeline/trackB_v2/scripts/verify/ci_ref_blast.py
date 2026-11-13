"""Independent CI-subunit check of every emulated CI gene.
(1) KO proxy: the gene's own eggNOG/KOfam KO (fungi_recon.sqlite, read-only immutable).
(2) BLAST proxy for Janaka's 173-protein test (genuine_CI_subunits.faa is not readable: it lives
    under a dotdir): reference = every protein of the 46 recon proteomes whose eggNOG/KOfam KO is a
    canonical CI KO (purge_v3's 44) or the CI accessory KOs K11352/K11353; blastp (2.17) e<1e-5."""
import json, os, sqlite3, subprocess, sys, glob
from collections import defaultdict
B = "/scratch/afreiburger/biot_poplar"; V = B + "/verify"
DB = "file:/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/derived/fungi_recon.sqlite?mode=ro&immutable=1"
PROT = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/external/protein_family_genomes/proteomes"
pur = json.load(open(B + "/vendor_janaka/ci_family_purge_v3.json"))
CIKO = set(pur["canonical_ci_ko"]) | {"K11352", "K11353"}
c = sqlite3.connect(DB, uri=True)
def fasta(p):
    d, cur = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"): cur = l[1:].split()[0]; d[cur] = []
        elif cur: d[cur].append(l)
    return {k: "".join(v) for k, v in d.items()}
# ---- reference
ref = {}
rows = c.execute("select genome_id, gene_id, ko from independent_annotations where ko != ''").fetchall()
want = defaultdict(dict)
for g, gene, ko in rows:
    ks = {k for k in ko.replace(",", ";").split(";") if k}
    if ks & CIKO: want[g][gene] = sorted(ks & CIKO)
nmiss = 0
for g, genes in want.items():
    p = os.path.join(PROT, g + ".faa")
    if not os.path.exists(p):
        nmiss += len(genes); continue
    s = fasta(p)
    for gene, ks in genes.items():
        if gene in s: ref[f"{g}|{gene}"] = (s[gene], ks)
        else: nmiss += 1
print("reference proteins:", len(ref), "unresolved:", nmiss, "genomes:", len(want))
with open(V + "/ci_reference.faa", "w") as fh:
    for k, (seq, ks) in ref.items(): fh.write(f">{k}\n{seq}\n")
json.dump({k: ks for k, (seq, ks) in ref.items()}, open(V + "/ci_reference_ko.json", "w"))
subprocess.run(["/scratch/afreiburger/bin/makeblastdb", "-dbtype", "prot", "-in", V + "/ci_reference.faa"], check=True, capture_output=True)
# ---- queries: CI genes of every non-strict build
SUMS = sorted(glob.glob(B + "/results/trackB_v2/blast229/*/*_summary.json"))
q, builds = {}, {}
for sp in SUMS:
    s = json.load(open(sp)); o = s["label"]
    faa = B + f"/inputs/benchmark/{o}.faa"
    if not os.path.exists(faa): faa = B + f"/inputs/extended/{o}.faa"
    seqs = fasta(faa)
    for k, b in s["builds"].items():
        if "strict" in k: continue
        builds[(o, k)] = b["ci_genes"]
        for g in b["ci_genes"]: q[f"{o}|{g}"] = seqs[g]
with open(V + "/ci_query.faa", "w") as fh:
    for k, v in q.items(): fh.write(f">{k}\n{v}\n")
out = V + "/ci_query_vs_ref.tsv"
subprocess.run(["/scratch/afreiburger/bin/blastp", "-query", V + "/ci_query.faa", "-db", V + "/ci_reference.faa",
                "-outfmt", "6", "-evalue", "1e-5", "-max_target_seqs", "50", "-num_threads", "8", "-out", out], check=True)
best = {}
refko = json.load(open(V + "/ci_reference_ko.json"))
for l in open(out):
    p = l.split("\t")
    if p[0] not in best or float(p[11]) > best[p[0]][2]:
        best[p[0]] = (p[1], float(p[10]), float(p[11]), float(p[2]), refko[p[1]])
res = {}
for (o, k), genes in sorted(builds.items()):
    if not genes: continue
    hit = {g: best.get(f"{o}|{g}") for g in genes}
    res[f"{o}:{k}"] = {"n_ci_genes": len(genes), "n_with_CI_homolog": sum(1 for v in hit.values() if v),
                       "no_homolog": [g for g, v in hit.items() if not v],
                       "best": {g: v for g, v in hit.items()}}
    print(f"{o:20} {k:15} CI genes {len(genes):3}  with CI-reference homolog (e<1e-5) {res[f'{o}:{k}']['n_with_CI_homolog']:3}  none: {res[f'{o}:{k}']['no_homolog']}")
json.dump({"method": __doc__, "n_reference": len(ref), "ci_kos": sorted(CIKO), "results": res}, open(V + "/ci_reference_blast.json", "w"), indent=1)
