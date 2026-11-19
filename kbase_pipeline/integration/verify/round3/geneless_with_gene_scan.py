"""Global scan (round-3 verifier): gene-less, non-transport, non-blocked reactions whose ModelSEED DB EC (fully specified,
no '-') is the EC of a RANK-1 KOfam assignment of some gene; flags whether a same-base copy in another compartment
carries a GPR (localisation duplicate) and whether the reaction carries flux at the growth optimum.
usage: scan.py model.json gene_ko.tsv msdb_dir biomass medium.json [supp_json] out.tsv"""
import csv, glob, json, os, re, sys
import cobra
mp, ko, msdb, bio, medp, supp, outp = sys.argv[1:8]
csv.field_size_limit(10 ** 9)
DB = {}
for f in sorted(glob.glob(os.path.join(msdb, "reaction_*.tsv"))):
    if re.search(r"reaction_\d+\.tsv$", f):
        for row in csv.DictReader(open(f), delimiter="\t"):
            DB[row["id"]] = sorted(e for e in (row.get("ec_numbers") or "").split("|") if re.match(r"^\d+\.\d+\.\d+\.\d+$", e))
EC = {}
for row in csv.DictReader((l for l in open(ko) if not l.startswith("#")), delimiter="\t"):
    if row["rank_in_gene"] != "1":
        continue
    mm = re.search(r"\[EC:([^\]]+)\]", row["definition"] or "")
    for e in (mm.group(1).split() if mm else []):
        EC.setdefault(e, set()).add(f'{row["gene_id"]}({row["ko"]},{row["score_over_threshold"]})')
m = cobra.io.load_json_model(mp); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
md = json.load(open(medp)); md = {c: (v["ex_lb"], v["ex_ub"]) for c, v in md.items()}; md.update({k: tuple(v) for k, v in json.loads(supp).items()})
for r in m.reactions:
    if r.id.startswith("EX_"): r.bounds = (0, 1000)
    if r.id.startswith("bio") and r.id != bio: r.bounds = (0, 0)
for c, b in md.items():
    if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = b
m.objective = bio
sol = cobra.flux_analysis.pfba(m, fraction_of_optimum=0.999).fluxes
rows = []
for r in sorted(m.reactions, key=lambda x: x.id):
    if r.boundary or r.gene_reaction_rule.strip() or r.bounds == (0, 0) or len({x.compartment for x in r.metabolites}) > 1:
        continue
    b = r.id.rsplit("_", 1)[0]
    ecs = DB.get(b, [])
    genes = sorted({g for e in ecs for g in EC.get(e, ())})
    if not genes:
        continue
    copies = [f"{x.id}[{x.gene_reaction_rule[:30]}]" for x in m.reactions if x.id.rsplit("_", 1)[0] == b and x.id != r.id and x.gene_reaction_rule.strip()]
    rows.append({"reaction": r.id, "ec": ",".join(ecs), "rank1_kofam_genes": " ".join(genes[:6]), "gene_carrying_copy": " ".join(copies),
                 "flux_at_optimum": round(float(sol[r.id]), 8), "name": (r.name or "")[:60]})
with open(outp, "w") as fh:
    w = csv.DictWriter(fh, list(rows[0]) if rows else ["empty"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
print(len(rows), "gene-less reactions with a rank-1 KOfam gene for their EC;",
      sum(1 for x in rows if not x["gene_carrying_copy"]), "without a gene-carrying copy;",
      sum(1 for x in rows if not x["gene_carrying_copy"] and abs(x["flux_at_optimum"]) > 1e-9), "of those carry flux at the optimum")
for x in rows:
    if not x["gene_carrying_copy"]:
        print(" ", x["reaction"], x["ec"], x["rank1_kofam_genes"][:60], x["flux_at_optimum"], x["name"][:40])
