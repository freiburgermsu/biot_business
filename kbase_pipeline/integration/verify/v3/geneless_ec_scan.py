"""v3 gene-less reaction census + EC-exact KOfam scan (T3), for any chain model of either organism.
Every reaction WITHOUT a GPR is listed (not only flux-carrying ones) with its category, whether it is closed (0,0), its
DB ECs, the EC-exact KOfam-ASSIGNED genes (score/threshold >= 1, any rank; 'primary' vs 'secondary_ec' as defined in
integration/pc/v3_gpr.py), the best sub-threshold KOfam hit, and its flux at the pFBA growth optimum. A dry run of the
attachment rule (on a copy) reports what pc_full.py s7 / the Cc rule would attach. The model file is not changed.

usage: python -I geneless_ec_scan.py --model M.json --org Phchr4_2|Caecom1 --biomass bio1 --medium MEDIUM.json
          [--supp '{"cpd00028": [-1, 1000]}'] --out OUT_PREFIX
"""
import argparse, collections, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))          # .../kbase_pipeline
sys.path.insert(0, os.path.join(PIPE, "integration", "pc"))
import cobra  # noqa: E402
import v3_gpr  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True); ap.add_argument("--org", required=True, choices=["Phchr4_2", "Caecom1"])
ap.add_argument("--biomass", default="bio1"); ap.add_argument("--medium", required=True)
ap.add_argument("--supp", default="{}"); ap.add_argument("--out", required=True)
ap.add_argument("--msdb", default=os.environ.get("BIOT_MSDB_DIR") or os.path.join(
    PIPE, "atp_harness", "cache", "ModelSEEDDatabase_5389554a", "Biochemistry"))
A = ap.parse_args()
FA = os.path.join(PIPE, "full_annotation", "pfam_kofam")
KW = dict(msdb_dir=A.msdb, gene_ko_tsv=os.path.join(FA, "results", f"gene_ko_{A.org}.tsv"),
          template_json=os.path.join(PIPE, "atp_harness", "cache", "12998_5_7.json"))
m = cobra.io.load_json_model(A.model)
try:
    m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4); m.solver.problem.setParam("OutputFlag", 0)
except Exception:  # noqa
    pass
gap = {r.id for r in m.reactions if any(k in (r.notes or {}) for k in ("gapfilled", "gapfill"))}
md = json.load(open(A.medium)); md = {c: (v["ex_lb"], v["ex_ub"]) for c, v in md.items()}
md.update({k: tuple(v) for k, v in json.loads(A.supp).items()})
fl = None
with m:
    for r in m.reactions:
        if r.id.startswith("EX_"):
            r.bounds = (0, 1000)
        if r.id.startswith("bio") and r.id != A.biomass:
            r.bounds = (0, 0)
    for c, b in md.items():
        if f"EX_{c}_e0" in m.reactions:
            m.reactions.get_by_id(f"EX_{c}_e0").bounds = b
    m.objective = A.biomass
    g = m.slim_optimize(error_value=float("nan"))
    if g == g and g > 1e-9:
        fl = cobra.flux_analysis.pfba(m, fraction_of_optimum=0.999).fluxes
rows = v3_gpr.census(m, kofam_hits_gz=os.path.join(FA, "results", f"kofam_hits_{A.org}.tsv.gz"),
                     ko_list_tsv=os.path.join(FA, "intermediate", "ko_list_2025-11-03.tsv"), org=A.org,
                     gapfilled_ids=gap, fluxes=fl, **KW)
mc = m.copy()
att = v3_gpr.attach_kofam_gprs(mc, stage="dry_run", org=A.org, gapfilled_ids=gap, **KW)
os.makedirs(os.path.dirname(os.path.abspath(A.out)), exist_ok=True)


def wtsv(rs, p):
    keys = []
    for r in rs:
        keys += [k for k in r if k not in keys]
    import csv
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, keys or ["empty"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rs)


wtsv(rows, A.out + "_geneless_census.tsv")
wtsv(att, A.out + "_attach_dry_run.tsv")
summ = {"model": A.model, "org": A.org, "growth": round(g, 6) if g == g else None,
        "n_reactions": len(m.reactions), "n_with_gpr": sum(1 for r in m.reactions if r.gene_reaction_rule.strip()),
        "n_geneless": len(rows),
        "geneless_by_category_open": dict(collections.Counter(r["category"] for r in rows if not r["closed_0_0"])),
        "geneless_by_category_closed": dict(collections.Counter(r["category"] for r in rows if r["closed_0_0"])),
        "ec_exact_open": sorted(f'{r["reaction"]}[{r["ec_match"]}]' for r in rows if r["ec_exact_assigned_genes"] and not r["closed_0_0"]),
        "ec_exact_closed": sorted(r["reaction"] for r in rows if r["ec_exact_assigned_genes"] and r["closed_0_0"]),
        "dry_run_attached": sorted(f'{r["reaction"]}[{r["ec_match"]}]={r["gpr_after"]}' for r in att if r["action"] == "GPR_attached"),
        "dry_run_actions": dict(collections.Counter(r["action"] for r in att))}
json.dump(summ, open(A.out + "_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(summ, indent=1, sort_keys=True))
