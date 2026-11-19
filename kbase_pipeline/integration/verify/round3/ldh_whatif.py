"""What-if (round-3 verifier): un-fitted ATP matrix rows and growth with the cytosolic NAD-L-LDH rxn00499_c0 removed
(its only GPR gene_10045 is KOfam K00467 lactate 2-monooxygenase, not an NAD-dependent L-LDH; Phchr4_2 has no K00016)."""
import json, sys, cobra
m = cobra.io.load_json_model(sys.argv[1]); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
md = json.load(open(sys.argv[2]))
INORG = ["cpd00001", "cpd00009", "cpd00011", "cpd00067", "cpd00013", "cpd00048", "cpd10515", "cpd00971", "cpd00205"]
CI = [r.id for r in m.reactions if r.id.startswith("frxn13726")]
CIII = ["frxn35348_m0", "q__DASH__cyto__DASH__c_m0", "r__DASH__0471_m0"]
def atp(kos):
    with m:
        for r in m.reactions:
            if r.id.startswith("EX_"): r.bounds = (0, 1000)
            if r.id.startswith("bio"): r.bounds = (0, 0)
        for c in INORG + ["cpd00007"]:
            if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (-1000, 1000)
        m.reactions.EX_cpd00027_e0.bounds = (-1, -1)
        for k in kos:
            if k in m.reactions: m.reactions.get_by_id(k).bounds = (0, 0)
        t = cobra.Reaction("T"); m.add_reactions([t])
        t.add_metabolites({m.metabolites.cpd00002_c0: -1, m.metabolites.cpd00001_c0: -1, m.metabolites.cpd00008_c0: 1, m.metabolites.cpd00009_c0: 1, m.metabolites.cpd00067_c0: 1})
        m.objective = t
        return round(m.slim_optimize(), 4)
def growth(kos):
    with m:
        for r in m.reactions:
            if r.id.startswith("EX_"): r.bounds = (0, 1000)
        for c, v in md.items():
            if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
        for k in kos:
            if k in m.reactions: m.reactions.get_by_id(k).bounds = (0, 0)
        return round(m.slim_optimize(), 6)
print("CI ids", CI)
for lab, extra in (("as_model", []), ("rxn00499_c0_removed", ["rxn00499_c0"])):
    print(lab, "CI", atp(extra), "noCI", atp(extra + CI), "AOX+CIII-KO", atp(extra + CIII), "noCI+AOX+CIII-KO", atp(extra + CI + CIII), "growth", growth(extra))
