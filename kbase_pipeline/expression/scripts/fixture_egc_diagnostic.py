#!/usr/bin/env python
"""Cheap LP diagnostics of energy-generating cycles (EGCs) in fixture 255060/31/1.
Writes ../out/fixture_egc_diagnostic.json. Read-only; uses the cached model JSON.
Optional --loopless adds ll-COBRA constraints (Gurobi MILP) and re-tests ATP yield."""
import collections, json, sys, warnings
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from cobra.flux_analysis import pfba
from gpr_expression import load_kbase_fbamodel
from test_fixture import set_medium, ATP_RXN

HERE = Path(__file__).resolve().parent
model, idmap = load_kbase_fbamodel("255060/31/1", HERE.parent / "cache", solver="glpk")
internal = [r for r in model.reactions if r not in model.boundary and r.id != "bio1"]
imb, nform, h_only = 0, 0, 0
for r in internal:
    if any(not m.formula or "R" in m.formula for m in r.metabolites):
        nform += 1
        continue
    el = {k: v for k, v in r.check_mass_balance().items() if k != "charge" and abs(v) > 1e-6}
    if el:
        imb += 1
        h_only += set(el) == {"H"}
out = {"n_internal": len(internal), "n_internal_reversible": sum(r.reversibility for r in internal),
       "n_with_formula_missing_or_R_group": nform, "n_element_imbalanced_of_checkable": imb, "n_H_only_imbalance": h_only}
model.objective = ATP_RXN
atp = model.reactions.get_by_id(ATP_RXN)
with model:
    for r in model.boundary:
        r.bounds = (0, 0)
    atp.bounds = (0, 1000)
    out["ATP_LP_all_boundary_closed"] = model.slim_optimize()
    atp.bounds = (1, 1)
    s = pfba(model)
    f = s.fluxes[s.fluxes.abs() > 1e-7].drop(ATP_RXN)
    out["min_cycle_at_ATP1_all_closed"] = {rid: [round(v, 4), model.reactions.get_by_id(rid).build_reaction_string()] for rid, v in f.items()}
with model:
    set_medium(model, 0.0, True)
    atp.bounds = (10, 10)
    s = pfba(model)
    ex = s.fluxes[[r.id for r in model.boundary]]
    out["boundary_fluxes_pFBA_ATP10_noC_aerobic"] = ex[ex.abs() > 1e-7].round(4).to_dict()
    out["n_active_pFBA_ATP10_noC_aerobic"] = int((s.fluxes.abs() > 1e-7).sum())
if "--loopless" in sys.argv:  # MILP; needs gurobi; ~70 s to add constraints + seconds per solve
    import cobra
    from cobra.flux_analysis.loopless import add_loopless
    model.solver = "gurobi"
    atp.bounds = (0, 1000)
    add_loopless(model)
    model.solver.configuration.timeout = 300
    model.solver.problem.Params.Threads = 4  # shared machine
    ll = {}
    for label, glc, aer in [("aerobic_glc1", 1, True), ("anaerobic_glc1", 1, False), ("aerobic_noC", 0, True)]:
        with model:
            set_medium(model, glc, aer)
            ll[label] = [model.slim_optimize(error_value=float("nan")), model.solver.status]
    out["ATP_loopless_MILP"] = ll
(HERE.parent / "out" / "fixture_egc_diagnostic.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
