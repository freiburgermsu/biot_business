"""What the genes without a KBase protein translation (and the few whose KBase translation differs from JGI)
add to the Track A release default_temp model.

Compares, per organism, the build on the KBase translations (what the platform BLASTs) with the build on the
full JGI gene_N proteome, both through the same validated emulator:
  Phchr4_2: results/gate/Phchr4_2_kbase  vs results/full/Phchr4_2_full
  Caecom1 : results/caecom1_kbase/Caecom1_kbase vs results/full/Caecom1_full
Reports reaction gains/losses, per-reaction gene changes, which genes are new and why (untranslated in KBase /
translation differs / indirect: a pre-existing gene whose BBH changed), the BBH pair changes, and KEGG pathways
(ModelSEEDDatabase v1.0 reactions.tsv 'pathways' column, KEGG entries) of the affected reactions; plus
direction QC and the gene-id existence check.
Usage: python -I compare_full_vs_kbase.py <trackA_root> <reactions.tsv> <out_dir>"""
import csv
import json
import os
import sys
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import trackA as A  # noqa: E402

R, MSDB, OUT = sys.argv[1:4]
os.makedirs(OUT, exist_ok=True)
csv.field_size_limit(1 << 30)
kegg = {}
with open(MSDB) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        pw = []
        for seg in (row.get("pathways") or "").split("|"):
            seg = seg.strip()
            if seg.startswith("KEGG:"):
                pw += [p.strip() for p in seg[5:].split(";") if p.strip()]
        kegg[row["id"]] = {"name": row["name"], "kegg": pw}
meta = json.load(open(os.path.join(R, "inputs", "stage_queries.json")))


def load(path):
    md = json.load(open(path))
    return {r["id"]: r for r in md["modelreactions"]}, md


def genes(r):
    return sorted({g for a in A.rxn_struct(r) for s in a for g in s})


def pairs(path):
    with open(path) as fh:
        next(fh)
        return {tuple(l.rstrip("\n").split("\t")) for l in fh}


def rinfo(rid):
    base = A._split_us(rid)[0]
    k = kegg.get(base)
    return {"name": k["name"] if k else "", "kegg_pathways": k["kegg"] if k else ([] if base.startswith("rxn") else ["(non-ModelSEED id)"])}


def equation(r, cname):
    def side(sign):
        t = []
        for g in r.get("modelReactionReagents", []):
            c = float(g["coefficient"])
            if (c < 0) == (sign < 0):
                cid = g["modelcompound_ref"].split("/")[-1]
                a = abs(c)
                t.append(("" if a == 1 else f"{a:g} ") + f"{cname.get(cid, cid)}[{A._split_us(cid)[-1]}]")
        return " + ".join(t)
    return f"{side(-1)} {r.get('direction', '=')} {side(1)}"


report = {}
rows = []
for lab, kb_dir, kb_lab, full_lab, gref in (("Phchr4_2", "gate", "Phchr4_2_kbase", "Phchr4_2_full", "276551_7_1"),
                                            ("Caecom1", "caecom1_kbase", "Caecom1_kbase", "Caecom1_full", "276551_10_1")):
    K, kmd = load(os.path.join(R, "results", kb_dir, f"{kb_lab}.fbamodel.json"))
    F, fmd = load(os.path.join(R, "results", "full", f"{full_lab}.fbamodel.json"))
    pk = pairs(os.path.join(R, "results", kb_dir, f"{kb_lab}.bbh_pairs.tsv"))
    pf = pairs(os.path.join(R, "results", "full", f"{full_lab}.bbh_pairs.tsv"))
    feats = json.load(open(os.path.join(R, "inputs", "ref", f"genome_{gref}_loc.json")))["data"]["features"]
    kbt = {f["id"] for f in feats if (f.get("protein_translation") or "").strip()}
    untr = {f["id"] for f in feats} - kbt
    differs = set(meta[lab]["differs"])
    cname = {c["id"]: c.get("name") or c["id"] for c in kmd["modelcompounds"] + fmd["modelcompounds"]}
    desc = lambda k, M: {"model_name": M[k].get("name", ""), "equation": equation(M[k], cname)}  # noqa: E731
    gk = {g for r in K.values() for g in genes(r)}
    gf = {g for r in F.values() for g in genes(r)}

    def why(g):
        return "no_kbase_translation" if g in untr else ("kbase_translation_differs" if g in differs else "indirect")
    added = sorted(set(F) - set(K))
    lost = sorted(set(K) - set(F))
    changed = {k: {"genes_added": sorted(set(genes(F[k])) - set(genes(K[k]))),
                   "genes_removed": sorted(set(genes(K[k])) - set(genes(F[k])))}
               for k in sorted(set(F) & set(K)) if genes(F[k]) != genes(K[k])}
    new_genes = sorted(gf - gk)
    lost_genes = sorted(gk - gf)
    gene_rxns = defaultdict(list)
    for k, r in F.items():
        for g in genes(r):
            gene_rxns[g].append(k)
    pw = Counter()
    for k in added:
        for p in rinfo(k)["kegg_pathways"] or ["(no KEGG pathway)"]:
            pw[p] += 1
    pw_changed = Counter()
    for k in changed:
        for p in rinfo(k)["kegg_pathways"] or ["(no KEGG pathway)"]:
            pw_changed[p] += 1
    ent = {
        "kbase_build": {"n_reactions": len(K), "n_genes": len(gk), "n_bbh_pairs": len(pk)},
        "full_build": {"n_reactions": len(F), "n_genes": len(gf), "n_bbh_pairs": len(pf)},
        "n_untranslated_in_kbase": len(untr), "n_translation_differs": len(differs),
        "bbh_pairs_gained": len(pf - pk), "bbh_pairs_lost": len(pk - pf),
        "bbh_pairs_lost_list": sorted(pk - pf),
        "bbh_pairs_gained_by_reason": dict(Counter(why(t) for c, t in pf - pk)),
        "reactions_added": [{"id": k, "genes": genes(F[k]), **rinfo(k), **desc(k, F)} for k in added],
        "reactions_lost": [{"id": k, "genes_kbase_build": genes(K[k]), **rinfo(k), **desc(k, K)} for k in lost],
        "reactions_gene_set_changed": {k: dict(v, **rinfo(k), **desc(k, F)) for k, v in changed.items()},
        "new_genes": [{"gene": g, "reason": why(g), "reactions": sorted(gene_rxns[g])} for g in new_genes],
        "new_genes_by_reason": dict(Counter(why(g) for g in new_genes)),
        "untranslated_genes_in_full_model": sorted(g for g in gf if g in untr),
        "genes_lost": lost_genes,
        "kegg_pathways_of_added_reactions": dict(pw.most_common()),
        "kegg_pathways_of_gene_changed_reactions": dict(pw_changed.most_common()),
        "directions_full": dict(Counter(r["direction"] for r in F.values())),
        "directions_kbase": dict(Counter(r["direction"] for r in K.values())),
        "compartments_full": dict(Counter(A._split_us(k)[-1] for k in F)),
        "n_geneless_full": sum(1 for r in F.values() if not genes(r)),
        "n_compounds_full": len(fmd["modelcompounds"]), "n_compounds_kbase": len(kmd["modelcompounds"]),
        "gene_ids_all_features_of_genome": {"genome": gref.replace("_", "/"), "n_jgi_gene_N": meta[lab]["n_jgi"],
                                            "all_present": meta[lab]["jgi_ids_all_features_of_genome"],
                                            "model_genes_not_features": sorted(gf - {f["id"] for f in feats})},
    }
    report[lab] = ent
    for k in added:
        rows.append([lab, "reaction_added", k, rinfo(k)["name"], desc(k, F)["model_name"], desc(k, F)["equation"],
                     ",".join(genes(F[k])), ";".join(why(g) for g in genes(F[k])), "|".join(rinfo(k)["kegg_pathways"])])
    for k in lost:
        rows.append([lab, "reaction_lost", k, rinfo(k)["name"], desc(k, K)["model_name"], desc(k, K)["equation"],
                     ",".join(genes(K[k])), "", "|".join(rinfo(k)["kegg_pathways"])])
    for k, v in changed.items():
        rows.append([lab, "genes_changed", k, rinfo(k)["name"], desc(k, F)["model_name"], desc(k, F)["equation"],
                     "+" + ",".join(v["genes_added"]) + " -" + ",".join(v["genes_removed"]),
                     ";".join(why(g) for g in v["genes_added"]), "|".join(rinfo(k)["kegg_pathways"])])
A.jdump(report, os.path.join(OUT, "full_vs_kbase_translations.json"))
with open(os.path.join(OUT, "full_vs_kbase_translations.tsv"), "w") as fh:
    fh.write("organism\tchange\treaction\tmodelseed_name\tmodel_name\tequation\tgenes\tgene_reason\tkegg_pathways\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")
print(json.dumps({lab: {k: v for k, v in e.items() if k in (
    "kbase_build", "full_build", "bbh_pairs_gained", "bbh_pairs_lost", "bbh_pairs_gained_by_reason",
    "new_genes_by_reason", "directions_full", "directions_kbase", "n_geneless_full", "n_compounds_full",
    "kegg_pathways_of_added_reactions", "gene_ids_all_features_of_genome")} | {
    "n_reactions_added": len(e["reactions_added"]), "n_reactions_lost": len(e["reactions_lost"]),
    "n_reactions_gene_changed": len(e["reactions_gene_set_changed"]), "n_new_genes": len(e["new_genes"]),
    "n_genes_lost": len(e["genes_lost"])} for lab, e in report.items()}, indent=1))
