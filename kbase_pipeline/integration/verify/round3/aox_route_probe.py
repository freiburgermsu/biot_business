"""AOX+CIII-KO glucose aerobic ATP route on a Pc final model: which reactions carry the lactate -> Cyb2 bypass, and their
GPRs (round-3 verifier). Also: rxn09566 role in PLP synthesis, rxn01360 GPR."""
import sys, cobra
mp = sys.argv[1]
m = cobra.io.load_json_model(mp); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
INORG = ["cpd00001", "cpd00009", "cpd00011", "cpd00067", "cpd00013", "cpd00048", "cpd10515", "cpd00971", "cpd00205"]
for r in m.reactions:
    if r.id.startswith("EX_"): r.bounds = (0, 1000)
    if r.id.startswith("bio"): r.bounds = (0, 0)
for c in INORG + ["cpd00007"]:
    if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (-1000, 1000)
m.reactions.EX_cpd00027_e0.bounds = (-1, -1)
t = cobra.Reaction("TEST_ATPM"); m.add_reactions([t])
t.add_metabolites({m.metabolites.cpd00002_c0: -1, m.metabolites.cpd00001_c0: -1, m.metabolites.cpd00008_c0: 1, m.metabolites.cpd00009_c0: 1, m.metabolites.cpd00067_c0: 1})
m.objective = t
ciii = [r.id for r in m.reactions if "cpd00109_m0" in {x.id for x in r.metabolites} and any(x.id.startswith(("cpd15291", "cpd15290")) for x in r.metabolites)]
print("CIII-like:", ciii)
for kos, lab in (([], "full"), (ciii, "CIII_KO"), (ciii + ["rxn00145_m0"], "CIII_KO+Cyb2_KO")):
    with m:
        for k in kos: m.reactions.get_by_id(k).bounds = (0, 0)
        v = m.slim_optimize()
        print(lab, "ATP", round(v, 4))
        if lab == "CIII_KO":
            s = cobra.flux_analysis.pfba(m).fluxes
            for r in sorted(m.reactions, key=lambda z: z.id):
                if abs(s[r.id]) > 1e-7 and any(x.id.startswith(("cpd00159", "cpd00221", "cpd00109", "cpd00020_m0")) for x in r.metabolites):
                    print("  ", r.id, round(s[r.id], 4), r.bounds, "GPR:", r.gene_reaction_rule[:60] or "NONE", "|", r.build_reaction_string(True)[:120], "|", str(r.notes.get("added_by", ""))[:60])
for rid in ("rxn09566_c0", "rxn01360_c0", "rxn00333_c0"):
    if rid in m.reactions:
        r = m.reactions.get_by_id(rid); print(rid, r.bounds, r.gene_reaction_rule, r.build_reaction_string(True)[:120], {k: str(v)[:80] for k, v in r.notes.items()})
