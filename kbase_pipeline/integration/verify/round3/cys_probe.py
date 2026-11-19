"""Cysteine-route probe (round-3 verifier): demand of every sulfur-route intermediate with Cys/cystine/GSH uptake closed,
on the simulation medium; reactions touching cystathionine / homocysteine / H2S with bounds and GPR."""
import sys, json, cobra
mp, medp, out = sys.argv[1], sys.argv[2], sys.argv[3]
m = cobra.io.load_json_model(mp)
m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4)
md = json.load(open(medp))
for r in m.reactions:
    if r.id.startswith("EX_"):
        r.bounds = (0, 1000)
    if r.id.startswith("bio"):
        r.bounds = (0, 0)
for c, v in md.items():
    if f"EX_{c}_e0" in m.reactions:
        m.reactions.get_by_id(f"EX_{c}_e0").bounds = (v["ex_lb"], v["ex_ub"])
for c in ("cpd00084", "cpd00381", "cpd00042", "cpd00111"):
    if f"EX_{c}_e0" in m.reactions:
        m.reactions.get_by_id(f"EX_{c}_e0").bounds = (0, 1000)
L = []
ids = sorted({x.id for x in m.metabolites if x.compartment in ("c0", "m0") and any(k in (x.name or "").lower() for k in
       ("cystathionine", "homocysteine", "sulfide", "hydrogen sulfide", "h2s", "sulfite", "adenylyl", "phosphoadenylyl",
        "acetylserine", "acetyl-l-serine", "acetylhomoserine", "acetyl-l-homoserine", "cysteine", "s-adenosyl", "methionine", "serine"))}
      | {"m252_c0", "s__DASH__0888_c0"})
for mid in ids:
    if mid not in m.metabolites:
        L.append(f"{mid}\tABSENT"); continue
    x = m.metabolites.get_by_id(mid)
    with m:
        d = cobra.Reaction("TEST_DM"); m.add_reactions([d]); d.add_metabolites({x: -1}); d.bounds = (0, 1000); m.objective = d
        v = m.slim_optimize(error_value=float("nan"))
    L.append(f"{mid}\t{x.name}\t{x.formula}\tmax_demand={v:.4g}\tn_rxns={len(x.reactions)}")
L.append("")
for r in sorted(m.reactions, key=lambda z: z.id):
    nm = " ".join((x.name or "").lower() for x in r.metabolites)
    if any(k in nm for k in ("cystathionine", "homocysteine", "hydrogen sulfide", "h2s", "sulfide")) or any(x.id.startswith(("m252", "s__DASH__0888", "cpd00239", "cpd00424", "cpd00135")) for x in r.metabolites):
        L.append(f"{r.id}\t{r.bounds}\t{r.gene_reaction_rule[:50]}\t{r.build_reaction_string(True)[:170]}")
open(out, "w").write("\n".join(L) + "\n")
print("\n".join(L))
