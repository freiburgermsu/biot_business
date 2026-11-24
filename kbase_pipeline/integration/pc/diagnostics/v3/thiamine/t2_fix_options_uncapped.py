"""T2 option (a) addendum: bio1 TPP coefficient; growth with r-14-hm_c0 blocked and the thiamine uptake cap relaxed
(-1 mmol/gDW/h) on both media. usage: t2_fix_options_uncapped.py model out.tsv"""
import csv, json, os, sys
import cobra
PIPE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", ".."))
m = cobra.io.load_json_model(sys.argv[1]); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 8)
coef = -m.reactions.bio1.metabolites[m.metabolites.get_by_id("cpd00056_c0")]
rows = []
for med in ("KirkDefined_aerobic", "MaltExtract_aerobic"):
    md = json.load(open(os.path.join(PIPE, "media", "out", f"{med}.json")))
    for blk in (False, True):
        for cap in (md["cpd00305"]["ex_lb"], -1.0):
            with m:
                for r in m.reactions:
                    if r.id.startswith("EX_"): r.bounds = (0.0, 1000.0)
                    if r.id.startswith("bio") and r.id != "bio1": r.bounds = (0, 0)
                for c, v in md.items():
                    if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
                m.reactions.EX_cpd00305_e0.lower_bound = cap
                if blk: m.reactions.get_by_id("r__DASH__14__DASH__hm_c0").bounds = (0.0, 0.0)
                m.objective = "bio1"
                g = m.slim_optimize(error_value=float("nan"))
            rows.append({"medium": med, "r-14-hm_c0_blocked": blk, "thiamine_uptake_lb": cap, "growth": round(g, 6),
                         "bio1_TPP_coef_mmol_per_gDW": round(coef, 6), "thiamine_needed_at_growth": round(g * coef, 8)})
            print(rows[-1])
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
