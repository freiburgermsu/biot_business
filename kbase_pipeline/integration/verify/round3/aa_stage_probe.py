"""Per-stage de novo capacity for the amino acids the Pc final needs from the medium (round-3 verifier).
usage: aa_stage_probe.py medium.json model1.json [model2.json ...]"""
import sys, json, cobra
medp = sys.argv[1]; md = json.load(open(medp))
AA = [("cpd00129","Pro"),("cpd00039","Lys"),("cpd00322","Ile"),("cpd00066","Phe"),("cpd00069","Tyr"),("cpd00051","Arg"),
      ("cpd00119","His"),("cpd00065","Trp"),("cpd00084","Cys"),("cpd00060","Met"),("cpd00156","Val"),("cpd00107","Leu"),("cpd00161","Thr")]
for mp in sys.argv[2:]:
    m = cobra.io.load_json_model(mp); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
    for r in m.reactions:
        if r.id.startswith("EX_"): r.bounds = (0, 1000)
        if r.id.startswith("bio"): r.bounds = (0, 0)
    for c, v in md.items():
        if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
    out = []
    for c, n in AA:
        with m:
            if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (0, 1000)
            x = m.metabolites.get_by_id(f"{c}_c0")
            d = cobra.Reaction("TEST_DM"); m.add_reactions([d]); d.add_metabolites({x: -1}); d.bounds = (0, 1000); m.objective = d
            v = m.slim_optimize(error_value=float("nan"))
        out.append(f"{n}={v:.3g}")
    print(mp.split("/")[-1], " ".join(out), flush=True)
