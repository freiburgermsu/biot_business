"""Cysteine synthesis / growth-limiting uptakes on the simulation medium (own code)."""
import sys, json, logging, warnings
logging.disable(50); warnings.filterwarnings("ignore")
import cobra
from cobra import Reaction
sim = {k: (v["ex_lb"], v["ex_ub"]) for k, v in json.load(open(
    "/home/freiburger/Documents/biot_business/kbase_pipeline/media/out/MaltExtract_anaerobic.json")).items()}
SUP = {"ergosterol": "cpd01170", "hemin": "cpd00028"}
for p in sys.argv[1:]:
    m = cobra.io.load_json_model(p)
    var = [r.id for r in m.reactions if r.id.startswith("bio1_") and r.id in p]
    var = var[0]
    for r in m.boundary:
        if r.id.startswith("EX_"):
            r.bounds = (0, 1000)
        elif r.id.startswith(("SK_", "DM_")):
            r.bounds = (0, 0)
    for k, (lb, ub) in sim.items():
        if f"EX_{k}_e0" in m.reactions:
            m.reactions.get_by_id(f"EX_{k}_e0").bounds = (lb, ub)
    for key, c in SUP.items():
        if key in var and f"EX_{c}_e0" in m.reactions:
            m.reactions.get_by_id(f"EX_{c}_e0").bounds = (-1, 1000)
    m.reactions.SK_cpd11416_c0.bounds = (0, 1000)
    for r in m.reactions:
        if r.id.startswith("bio") and r.id != var:
            r.bounds = (0, 0)
    m.objective = var
    g = m.slim_optimize()
    f = cobra.flux_analysis.pfba(m).fluxes
    lim = [(r.id, round(f[r.id], 4)) for r in m.boundary if r.id.startswith("EX_") and r.lower_bound < -1e-9
           and abs(f[r.id] - r.lower_bound) < 1e-7]
    with m:
        m.reactions.EX_cpd00084_e0.bounds = (0, 1000)
        gnocys = m.slim_optimize()
        for r in m.reactions:
            if r.id.startswith("bio"):
                r.bounds = (0, 0)
        d = Reaction("DMcys"); d.add_metabolites({m.metabolites.cpd00084_c0: -1}); m.add_reactions([d]); m.objective = d
        cmax = m.slim_optimize()
    print(p.split("/")[-1], "growth", round(g, 6), "growth_no_cys_uptake", round(gnocys, 6), "max_cys_no_uptake_no_growth", cmax)
    print("   at-bound uptakes:", lim)
    print("   cys uptake", round(f["EX_cpd00084_e0"], 5), "met uptake", round(f["EX_cpd00060_e0"], 5),
          {k: round(f[k], 5) for k in ("rxn00953_c0", "r__DASH__0338_c0", "r__DASH__0339_c0", "r910_c0") if k in m.reactions})
