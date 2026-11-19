"""What-if probe on a final Pc model: growth on the simulation medium with/without Cys uptake after
 (a) namespace bridge s-0888_c0 -> cpd00424_c0 (r-0337, r-0339) and m252_c0 -> cpd00239_c0 (r910),
 (b) + ATP sulfurylase rxn00379_c0 forward allowed, (c) + MET17 O-acetylhomoserine sulfhydrylase (gene_2824)."""
import sys, json, cobra
mp, medp = sys.argv[1], sys.argv[2]
m = cobra.io.load_json_model(mp); m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
md = json.load(open(medp))
def setmed(mm, closed=()):
    for r in mm.reactions:
        if r.id.startswith("EX_"): r.bounds = (0, 1000)
    for c, v in md.items():
        if f"EX_{c}_e0" in mm.reactions: mm.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
    for c in closed:
        if f"EX_{c}_e0" in mm.reactions: mm.reactions.get_by_id(f"EX_{c}_e0").bounds = (0, 1000)
def swap(mm, rid, old, new):
    r = mm.reactions.get_by_id(rid); o = mm.metabolites.get_by_id(old); n = mm.metabolites.get_by_id(new)
    c = r.metabolites[o]; r.add_metabolites({o: -c, n: c})
for nm in ("rxn00379_c0", "rxn00649_c0", "rxn00651_c0"):
    if nm in m.reactions: r = m.reactions.get_by_id(nm); print(nm, r.bounds, r.gene_reaction_rule, r.build_reaction_string(True))
CYS = ("cpd00084", "cpd00381", "cpd00042", "cpd00111")
def report(tag, mm):
    for lab, cl in (("full", ()), ("noCys", CYS), ("noCys_noMet", CYS + ("cpd00060",))):
        with mm:
            setmed(mm, cl); g = mm.slim_optimize(error_value=float("nan"))
        print(f"{tag}\t{lab}\tgrowth={g:.6g}")
report("as_is", m)
with m:
    swap(m, "r__DASH__0339_c0", "s-0888_c0", "cpd00424_c0"); swap(m, "r__DASH__0337_c0", "s-0888_c0", "cpd00424_c0")
    swap(m, "r910_c0", "m252_c0", "cpd00239_c0")
    report("a_namespace", m)
    m.reactions.rxn00379_c0.bounds = (-1000, 1000)
    report("b_+ATPsulfurylase_rev", m)
    r = cobra.Reaction("TEST_MET17"); m.add_reactions([r])
    r.add_metabolites({m.metabolites.cpd00790_c0: -1, m.metabolites.cpd00239_c0: -1, m.metabolites.cpd00135_c0: 1, m.metabolites.cpd00029_c0: 1, m.metabolites.cpd00067_c0: 1})
    r.bounds = (0, 1000); r.gene_reaction_rule = "gene_2824"
    report("c_+MET17", m)
    # remaining auxotrophies after the cys fix
    setmed(m)
    base = m.slim_optimize()
    for aa, n in (("cpd00129","Pro"),("cpd00039","Lys"),("cpd00322","Ile"),("cpd00066","Phe"),("cpd00069","Tyr"),("cpd00051","Arg"),("cpd00119","His"),("cpd00065","Trp"),("cpd00084","Cys"),("cpd00060","Met")):
        with m:
            setmed(m, (aa,)); g = m.slim_optimize(error_value=float("nan"))
        print(f"after_fix\tomit {n}\tgrowth={g:.6g} (full {base:.6g})")
