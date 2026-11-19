"""Which s1 direction decisions block de novo Trp / Phe / Tyr / Arg (round-3 verifier)?
pFBA route of the target in the all-reversible s0 draft (target uptake closed, simulation medium); list the route
reactions whose used direction is forbidden in s1, with the s1 rule/layer that set them. Then test the target in s1
with only those reopened, and greedily find the minimal subset."""
import csv, json, sys, cobra
s0p, s1p, medp, logp, layp = sys.argv[1:6]
md = json.load(open(medp))
rule = {r["reaction"]: r.get("rule", "") for r in csv.DictReader(open(logp), delimiter="\t")}
lay = {}
for r in csv.DictReader(open(layp), delimiter="\t"):
    if r.get("bounds_before") != r.get("bounds_after"):
        lay.setdefault(r["reaction"], []).append(f'{r.get("layer")}:{r.get("action","")[:30]}')
def prep(p):
    m = cobra.io.load_json_model(p); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
    for r in m.reactions:
        if r.id.startswith("EX_"): r.bounds = (0, 1000)
        if r.id.startswith("bio"): r.bounds = (0, 0)
    for c, v in md.items():
        if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
    return m
m0, m1 = prep(s0p), prep(s1p)
for cpd, nm in (("cpd00065", "Trp"), ("cpd00066", "Phe"), ("cpd00069", "Tyr"), ("cpd00051", "Arg")):
    out = []
    for m in (m0, m1):
        if f"EX_{cpd}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{cpd}_e0").bounds = (0, 1000)
    with m0:
        d = cobra.Reaction("DM"); m0.add_reactions([d]); d.add_metabolites({m0.metabolites.get_by_id(f"{cpd}_c0"): -1}); m0.objective = d
        v0 = m0.slim_optimize()
        if v0 < 1e-9:
            print(nm, "s0 max", v0, "-> not producible in the draft"); continue
        d.bounds = (min(v0, 1.0) * 0.1, min(v0, 1.0) * 0.1)
        fl = cobra.flux_analysis.pfba(m0, objective=d, fraction_of_optimum=1.0).fluxes
    cand = []
    for rid, v in fl.items():
        if abs(v) < 1e-9 or rid == "DM" or rid not in m1.reactions: continue
        r1 = m1.reactions.get_by_id(rid)
        if (v > 0 and r1.upper_bound <= 0) or (v < 0 and r1.lower_bound >= 0):
            cand.append((rid, v))
    def test(ids):
        with m1:
            for rid in ids:
                m1.reactions.get_by_id(rid).bounds = m0.reactions.get_by_id(rid).bounds
            d = cobra.Reaction("DM"); m1.add_reactions([d]); d.add_metabolites({m1.metabolites.get_by_id(f"{cpd}_c0"): -1}); m1.objective = d
            return m1.slim_optimize(error_value=0.0)
    allv = test([c[0] for c in cand])
    need = [c[0] for c in cand]
    for rid in list(need):
        trial = [x for x in need if x != rid]
        if test(trial) > 1e-9:
            need = trial
    print(f"{nm}: s0 max {v0:.4g}; s1 max {test([]):.4g}; route reactions blocked in s1: {len(cand)}; reopening all -> {allv:.4g}; minimal set -> {test(need):.4g}")
    for rid in need:
        r = m1.reactions.get_by_id(rid); v = dict(cand)[rid]
        print(f"   {rid}\tflux_s0={v:.3g}\ts1_bounds={r.bounds}\trule={rule.get(rid,'')}\tlayers={lay.get(rid, [])}\tgpr={r.gene_reaction_rule[:40]}\t{r.build_reaction_string(True)[:150]}")
    for m in (m0, m1):
        if f"EX_{cpd}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{cpd}_e0").bounds = (md[cpd]["ex_lb"], md[cpd]["ex_ub"]) if cpd in md else (0, 1000)
