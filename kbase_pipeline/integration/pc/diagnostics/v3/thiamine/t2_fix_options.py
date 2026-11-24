"""T2 fix option (a) on a model COPY (the chain is not changed): block the reaction(s) that stand in for the missing
de novo steps and report growth with/without thiamine; salvage-route gene support. usage: t2_fix_options.py model out_dir"""
import csv, json, os, sys
import cobra
HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
MEDIA = os.path.join(PIPE, "media", "out")
m = cobra.io.load_json_model(sys.argv[1]); OUT = sys.argv[2]
m.solver = "gurobi"; m.solver.problem.setParam("Threads", 8)
THI_EX = ["cpd00305", "cpd00056", "cpd00793", "cpd02654", "cpd02636", "s-1364", "s-1366", "s-1369"]


def set_medium(name, closed=()):
    md = json.load(open(os.path.join(MEDIA, f"{name}.json")))
    for r in m.reactions:
        if r.id.startswith("EX_"):
            r.bounds = (0.0, 1000.0)
        if r.id.startswith("bio") and r.id != "bio1":
            r.bounds = (0, 0)
    for c, v in md.items():
        if f"EX_{c}_e0" in m.reactions:
            m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
    for c in closed:
        if f"EX_{c}_e0" in m.reactions:
            m.reactions.get_by_id(f"EX_{c}_e0").lower_bound = 0.0
    m.objective = "bio1"


def tpp_max():
    x = m.metabolites.get_by_id("cpd00056_c0")
    dm = cobra.Reaction("TEST_DM_TPP"); m.add_reactions([dm]); dm.add_metabolites({x: -1}); dm.bounds = (0, 1000)
    m.objective = dm
    v = m.slim_optimize(error_value=float("nan"))
    m.remove_reactions([dm])
    return v


variants = {"v2_as_is": {}, "a_block_r-14-hm_both": {"r__DASH__14__DASH__hm_c0": (0.0, 0.0)},
            "a_block_r-14-hm_TPP_forming_only": {"r__DASH__14__DASH__hm_c0": (0.0, 1000.0)}}
rows = []
for lab, kos in variants.items():
    for med in ("KirkDefined_aerobic", "MaltExtract_aerobic"):
        for cond, closed in (("thiamine_as_in_medium", ()), ("thiamine_family_closed", THI_EX)):
            with m:
                for rid, b in kos.items():
                    m.reactions.get_by_id(rid).bounds = b
                set_medium(med, closed)
                g = m.slim_optimize(error_value=float("nan"))
                with m:
                    t = tpp_max()
                thi_up = None
                if g == g and g > 1e-9:
                    fl = cobra.flux_analysis.pfba(m).fluxes
                    thi_up = round(float(fl.get("EX_cpd00305_e0", 0.0)), 8)
                    r14 = round(float(fl.get("r__DASH__14__DASH__hm_c0", 0.0)), 8)
                else:
                    r14 = None
            rows.append({"variant": lab, "blocked": json.dumps(kos), "medium": med, "condition": cond,
                         "growth": round(g, 6) if g == g else "infeasible", "max_TPP_c0_demand_no_growth": round(t, 6) if t == t else "nan",
                         "EX_thiamine_flux_pFBA": thi_up, "r-14-hm_flux_pFBA": r14})
            print(rows[-1])
# salvage route support
sal = []
for rid in ("rxn09657_c0", "rxn09632_e0", "rxn30439_e0", "rxn00440_c0", "rxn00436_c0", "rxn01539_c0", "rxn01537_c0",
            "rxn00437_c0", "rxn02342_m0", "r__DASH__14__DASH__hm_c0"):
    if rid in m.reactions:
        r = m.reactions.get_by_id(rid)
        n = r.notes or {}
        sal.append({"reaction": rid, "bounds": str(r.bounds), "gpr": r.gene_reaction_rule,
                    "origin": f"gapfill {n['gapfilled']}" if "gapfilled" in n else ("Track A draft" if "kbase_id" in n else str(n.get("added_by", ""))[:60]),
                    "name": r.name[:60], "equation": r.build_reaction_string(True)[:200]})
for name, rr in (("t2_fix_option_a_growth.tsv", rows), ("t2_salvage_reactions.tsv", sal)):
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rr[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rr)
for s in sal:
    print(s)
