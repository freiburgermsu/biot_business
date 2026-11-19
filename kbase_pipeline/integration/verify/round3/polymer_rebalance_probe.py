"""What-if (round-3 verifier): growth on the simulation medium when the polymer-unit reactions are made carbon-balanced
(glycogen C24 = 4 glucosyl units + H2O; 1,6-beta-glucan / mannan C18 = 3 units + H2O). usage: probe.py model.json medium.json"""
import json, sys, cobra
m = cobra.io.load_json_model(sys.argv[1]); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
md = json.load(open(sys.argv[2]))
for r in m.reactions:
    if r.id.startswith("EX_"): r.bounds = (0, 1000)
for c, v in md.items():
    if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
M = m.metabolites.get_by_id
def setst(rid, st):
    if rid not in m.reactions: return
    r = m.reactions.get_by_id(rid); r.subtract_metabolites(dict(r.metabolites)); r.add_metabolites({M(k): v for k, v in st.items()})
g0 = m.slim_optimize()
with m:
    setst("rxn13300_c0", {"cpd00026_c0": -4, "cpd00001_c0": -1, "cpd00014_c0": 4, "cpd00155_c0": 1, "cpd00067_c0": 4})
    setst("rxn13297_c0", {"cpd00155_c0": -1, "cpd00001_c0": -3, "cpd00027_c0": 4})
    setst("r0217_c0", {"cpd00155_c0": -1, "cpd00001_c0": -3, "GLC_c0": 4})
    g1 = m.slim_optimize()
    s1 = cobra.flux_analysis.pfba(m, fraction_of_optimum=0.999).fluxes
    cin = -sum(s1[x.id] * (lambda f: f)(0) for x in [])
    setst("r__DASH__0007_c0", {"cpd00026_c0": -3, "cpd00001_c0": -1, "cpd00014_c0": 3, "cpd00067_c0": 3, "cpd12121_z0": 1})
    setst("r1050_e0", {"cpd11685_e0": -1, "cpd00001_e0": -2, "cpd00138_e0": 3})
    g2 = m.slim_optimize()
    s = cobra.flux_analysis.pfba(m, fraction_of_optimum=0.999).fluxes
    lim = sorted(((rid, s[rid]) for rid in s.index if rid.startswith("EX_") and s[rid] < -1e-9 and abs(s[rid] - m.reactions.get_by_id(rid).lower_bound) < 1e-6))
print(f"growth as model {g0:.6f}; glycogen (rxn13300, rxn13297, r0217) rebalanced {g1:.6f}; + glucan/mannan rebalanced {g2:.6f}")
print("uptakes at their bound (rebalanced):", [x[0] for x in lim][:30])
