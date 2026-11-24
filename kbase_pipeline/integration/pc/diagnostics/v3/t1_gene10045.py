"""v3 T1: gene_10045 on rxn02228_c0 (3-mercaptolactate:NAD+ oxidoreductase) in the Phchr4_2 v2 final model (276551/42/2).
User rule: "if removing the gene removes a hidden ATP loop, then it should definitely be removed, otherwise if it is
connected to another active reaction then keep the gene." Three model variants: v2 as saved (gene on), gene-less (GPR
removed; network identical), deleted (reaction removed). Writes ../../results_v3/t1/. Read-only on the input model.
usage (local, TMPDIR set): python -I t1_gene10045.py MODEL.json"""
import collections, csv, gzip, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PC = os.path.dirname(os.path.dirname(HERE))
PIPE = os.path.dirname(os.path.dirname(PC))
OUT = os.path.join(PC, "results_v3", "t1")
os.makedirs(OUT, exist_ok=True)
os.environ.setdefault("BIOT_MSDB_DIR", os.path.join(PIPE, "atp_harness", "cache", "ModelSEEDDatabase_5389554a", "Biochemistry"))
os.environ["PC_FULL_RESULTS"] = os.path.join(OUT, "_pc_full_scratch")
os.environ["PC_FULL_MODELS"] = os.path.join(OUT, "_pc_full_scratch")
sys.argv, MODEL = [sys.argv[0]], sys.argv[1]
sys.path.insert(0, PC)
import cobra  # noqa: E402
import pc_full as P  # noqa: E402
from common import apply_media_json, bt, load_media_json  # noqa: E402
import pc_steps as ps  # noqa: E402
import evidence as ev  # noqa: E402
from cobra.flux_analysis import flux_variability_analysis as fva, pfba  # noqa: E402
from cobra.flux_analysis.loopless import loopless_solution  # noqa: E402

RID, GENE = "rxn02228_c0", "gene_10045"
COF = {"cpd00003", "cpd00004", "cpd00067", "cpd00001", "cpd00006", "cpd00005"}
FA = os.path.join(PIPE, "full_annotation", "pfam_kofam")


def wtsv(rows, name):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, keys or ["empty"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


def load():
    return bt.make_deterministic(cobra.io.load_json_model(MODEL))


v2 = load()
r = v2.reactions.get_by_id(RID)
db = P.msdb_reactions().get("rxn02228", {})
ident = {"reaction": RID, "name": r.name, "equation_ids": r.build_reaction_string(),
         "equation_names": r.build_reaction_string(use_metabolite_names=True), "compartments": sorted(r.compartments),
         "bounds": list(r.bounds), "gpr": r.gene_reaction_rule, "notes": r.notes,
         "db_name": db.get("name"), "db_equation_names": db.get("definition"), "db_ec_numbers": db.get("ec_numbers"),
         "db_reversibility": db.get("reversibility"), "db_kegg_pathways": db.get("pathways"), "db_status": db.get("status"),
         "origin": "Track A v2 draft (notes kbase_id; no chain stage changed it)" if "kbase_id" in r.notes else "chain",
         "gene_10045_reactions": sorted(x.id for x in v2.genes.get_by_id(GENE).reactions)}
# gene_10045 annotation
ko_rows = [x for x in ev._read_tsv(ev.KO_TSV) if x["gene_id"] == GENE]
hits = [x for x in ev._read_tsv(os.path.join(FA, "results", "kofam_hits_Phchr4_2.tsv.gz")) if x["gene_id"] == GENE]
hits.sort(key=lambda x: -float(x["used_score"]) / float(x["threshold"]) if x["threshold"] not in ("", "-") else 0)
kodef = {x["knum"]: x["definition"] for x in ev._read_tsv(ev.KO_LIST)}
pf = [x for x in ev._read_tsv(ev.PFAM_GENE_TSV) if x["gene_id"] == GENE]
ident["gene_10045_kofam_assigned"] = [f'{x["ko"]} {x["definition"]} ratio {x["score_over_threshold"]} rank {x["rank_in_gene"]}; JGI: {x["jgi_product_name"]}' for x in ko_rows]
ident["gene_10045_kofam_top_hits"] = [f'{x["ko"]} {kodef.get(x["ko"], "")[:60]} {float(x["used_score"]):.1f}/{x["threshold"]} = {float(x["used_score"]) / float(x["threshold"]):.3f} assigned={x["assigned"]}'
                                      for x in hits[:6] if x["threshold"] not in ("", "-")]
ident["gene_10045_pfam"] = [f'{x["pfam_architecture"]} ({x["pfam_names"]})' for x in pf]
k16 = [x for x in ev._read_tsv(ev.KO_TSV) if x["ko"] in ("K00016", "K00101", "K00467")]
ident["genome_K00016_K00101_K00467_assigned"] = [f'{x["gene_id"]}:{x["ko"]}@{x["score_over_threshold"]}' for x in k16]
# connectivity
conn = []
for x, c in sorted(r.metabolites.items(), key=lambda t: t[0].id):
    other = sorted(y.id for y in x.reactions if y.id != RID)
    conn.append({"metabolite": x.id, "name": x.name, "coef": c, "cofactor": x.id.rsplit("_", 1)[0] in COF,
                 "n_other_reactions": len(other), "other_reactions": ";".join(other[:12]) if not x.id.rsplit("_", 1)[0] in COF else f"{len(other)} (cofactor)",
                 "same_species_other_compartments": ";".join(f"{y.id}:{len(y.reactions)} rxns" for y in v2.metabolites
                                                              if y.id.rsplit("_", 1)[0] == x.id.rsplit("_", 1)[0] and y.id != x.id)})
wtsv(conn, "t1_connectivity.tsv")
ident["non_cofactor_metabolites_linked_to_other_reactions"] = [c["metabolite"] for c in conn if not c["cofactor"] and c["n_other_reactions"]]

# variants
gl = load(); gl.reactions.get_by_id(RID).gene_reaction_rule = ""
de = load(); de.remove_reactions([de.reactions.get_by_id(RID)], remove_orphans=False)
VAR = {"v2_gene_on": v2, "geneless": gl, "deleted": de}
for nm, m in VAR.items():
    cobra.io.save_json_model(m, os.path.join(OUT, f"_model_{nm}.json"), sort=True)

# flux / FVA / loopless on the two media
fx = []
for med in ("MaltExtract_aerobic", "KirkDefined_aerobic"):
    md = load_media_json(med)
    for nm, m in VAR.items():
        for thi in (("offered", {}), ("thiamine_closed", {"EX_cpd00305_e0": (0.0, 1000.0)})) if med.startswith("Kirk") else (("as_medium", {}),):
            with m:
                apply_media_json(m, md, extra=thi[1])
                m.objective = "bio1"
                g = m.slim_optimize(error_value=float("nan"))
                row = {"medium": med, "thiamine": thi[0], "variant": nm, "growth_FBA": round(g, 6)}
                if RID in m.reactions:
                    sol = pfba(m)
                    row["rxn02228_pFBA_flux"] = round(float(sol.fluxes[RID]), 9)
                    ll = loopless_solution(m, fluxes=sol.fluxes)
                    row["rxn02228_loopless_flux"] = round(float(ll.fluxes[RID]), 9)
                    row["growth_loopless(CycleFreeFlux)"] = round(float(ll.fluxes["bio1"]), 6)
                    for frac in (1.0, 0.0):
                        f = fva(m, [RID], fraction_of_optimum=frac)
                        row[f"FVA@{frac}"] = f"[{f.loc[RID, 'minimum']:.6g}, {f.loc[RID, 'maximum']:.6g}]"
                    f = fva(m, [RID], fraction_of_optimum=0.0, loopless=True)
                    row["loopless_FVA@0"] = f"[{f.loc[RID, 'minimum']:.6g}, {f.loc[RID, 'maximum']:.6g}]"
                else:
                    sol = pfba(m); ll = loopless_solution(m, fluxes=sol.fluxes)
                    row["growth_loopless(CycleFreeFlux)"] = round(float(ll.fluxes["bio1"]), 6)
                fx.append(row)
# internal-cycle test: every exchange closed (and every exchange open), FVA of rxn02228 standard vs loopless
for lab, bnd in (("all_exchanges_closed", (0.0, 0.0)), ("all_exchanges_open", (-1000.0, 1000.0))):
    for nm in ("v2_gene_on",):
        m = VAR[nm]
        with m:
            for x in m.boundary:
                x.bounds = bnd
            m.reactions.bio1.bounds = (0, 0)
            f = fva(m, [RID], fraction_of_optimum=0.0)
            fl = fva(m, [RID], fraction_of_optimum=0.0, loopless=True)
            fx.append({"medium": lab, "variant": nm, "FVA@0": f"[{f.loc[RID, 'minimum']:.6g}, {f.loc[RID, 'maximum']:.6g}]",
                       "loopless_FVA@0": f"[{fl.loc[RID, 'minimum']:.6g}, {fl.loc[RID, 'maximum']:.6g}]"})
wtsv(fx, "t1_flux_fva_loopless.tsv")

# chain audits and ATP matrix per variant (the same functions as every pc_full stage row)
aud = []
for nm, m in VAR.items():
    mx = ps.matrix(m, f"t1_{nm}")
    wtsv(mx, f"t1_atp_matrix_{nm}.tsv")
    an = bt.atp_from_nothing_by_compartment(m)
    rx = bt.redox_creation_report(m)
    oo = ev.o2_h2o2_creation(m, bt)
    row = {"variant": nm, "n_reactions": len(m.reactions), "n_genes": len(m.genes),
           "atp_from_nothing_fail(of)": f"{sum(not x['pass'] for x in an)}/{len(an)}",
           "atp_from_nothing_max": max((x["max_ATP_no_carbon"] or 0) for x in an),
           "redox_creation_fail(of)": f"{sum(not x['pass'] for x in rx)}/{len(rx)}",
           "O2_H2O2_creation_fail(of)": f"{sum(not x['pass'] for x in oo)}/{len(oo)}"}
    for x in mx:
        row[f'ATP[{x.get("condition")}|{x.get("variant", x.get("etc_variant", ""))}]'] = x.get("ATP_per_carbon")
    # scenarios (s9 grid: bio1 and non-growth ATP, acetate on/off, 4 conditions)
    md = load_media_json("MaltExtract_aerobic")
    for cond in ("blank", "SACA", "GFCA", "cellulose"):
        for acu in (True, False):
            for obj in ("bio1", "atp_o2free"):
                with m:
                    ps._set(m, md, cond, acetate_uptake=acu, objective=obj)
                    v = m.slim_optimize(error_value=float("nan"))
                row[f"scen[{cond}|ac={int(acu)}|{obj}]"] = round(v, 6)
    aud.append(row)
wtsv(aud, "t1_variant_audits_atp_scenarios.tsv")
json.dump(ident, open(os.path.join(OUT, "t1_identity.json"), "w"), indent=1, default=str)
print(json.dumps(ident, indent=1, default=str)[:6000])
