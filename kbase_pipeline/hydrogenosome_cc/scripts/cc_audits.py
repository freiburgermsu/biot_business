"""cc_audits.py - energy / electron / carbon audits for the C. churrovis chain (cc_chain.py).

Every test here runs on a copy-safe `with model:` block and never changes the model.

audit_compartments(model)      high-energy phosphate from nothing in EVERY compartment that has the
                               metabolites: ATP, GTP and PPi hydrolysis test reactions, no carbon,
                               H+ exchange open and closed, O2 closed and offered (atp_harness only
                               tests c0 ATP; the round-1 review found m0 = 1000 in Caesom1_curated).
electron_creation(model)       no carbon, ATP free (c0 hydrolysis allowed in reverse up to 10):
                               max export of H2 / formate / acetate / ethanol / succinate / D-lactate.
growth_without_carbon(model)   biomass on inorganic ions + H2O + H+ only (no CO2, no organics).
substrate_scan(model)          anaerobic ATP yield of every e0 exchange whose metabolite has carbon.
stage_row(model, label)        the anaerobic ATP matrix plus the maxima of the three audits above
                               (one row of the stage table).
set_deterministic(model)       Gurobi Threads=1, Seed=0 (MILP/LP tie-breaking reproducible).
canonical(model)               model_from_dict(model_to_dict(m, sort=True)).
"""
import os
import sys
import json
import hashlib

import cobra
from cobra import Reaction
from cobra.io.dict import model_from_dict, model_to_dict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402

ATP, ADP, GTP, GDP, PI, PPI, H2O, HPLUS = ("cpd00002", "cpd00008", "cpd00038", "cpd00031", "cpd00009",
                                         "cpd00012", "cpd00001", "cpd00067")
HYDROLYSIS_TESTS = {          # kind -> {cpd: coef} without H2O / H+ (added when the species exists)
    "ATP": {ATP: -1, ADP: 1, PI: 1},
    "GTP": {GTP: -1, GDP: 1, PI: 1},
    "PPi": {PPI: -1, PI: 2},
}
REDUCED_PRODUCTS = {"cpd11640": "H2", "cpd00047": "formate", "cpd00029": "acetate", "cpd00363": "ethanol",
                    "cpd00036": "succinate", "cpd00221": "D-lactate"}
INORGANIC_NO_C = ["cpd00001", "cpd00067", "cpd00013", "cpd00009", "cpd00048", "cpd00205", "cpd00971",
                  "cpd00254", "cpd00063", "cpd00099", "cpd10515", "cpd10516", "cpd00030", "cpd00034",
                  "cpd00058", "cpd11574", "cpd00149"]
ANAEROBIC_MATRIX = [
    ("glucose_anaerobic", bt.GLUCOSE, False),
    ("glucose_O2_offered", bt.GLUCOSE, True),
    ("no_carbon_anaerobic", None, False),
    ("no_carbon_aerobic", None, True),
    ("acetate_anaerobic", bt.ACETATE, False),
]


# ------------------------------------------------------------------------------------------
# housekeeping
# ------------------------------------------------------------------------------------------
def set_deterministic(model, seed=0):
    """Single-threaded Gurobi with a fixed seed (no-op for other solvers)."""
    try:
        p = model.solver.problem.Params
        p.Threads = 1
        p.Seed = seed
    except AttributeError:
        pass
    return model


def canonical(model):
    """Sorted round trip (deterministic order of reactions/metabolites/genes)."""
    m = model_from_dict(model_to_dict(model, sort=True))
    return set_deterministic(m)


def load(path):
    m = cobra.io.load_json_model(path)
    return canonical(m)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compartments_with(model, cpds):
    return sorted(c for c in model.compartments if all(f"{x}_{c}" in model.metabolites for x in cpds))


# ------------------------------------------------------------------------------------------
# high-energy phosphate from nothing, every compartment
# ------------------------------------------------------------------------------------------
def _test_reaction(model, kind, cmp):
    st = {}
    for cpd, c in HYDROLYSIS_TESTS[kind].items():
        st[model.metabolites.get_by_id(f"{cpd}_{cmp}")] = c
    if f"{H2O}_{cmp}" in model.metabolites:
        st[model.metabolites.get_by_id(f"{H2O}_{cmp}")] = -1
    if kind != "PPi" and f"{HPLUS}_{cmp}" in model.metabolites:
        st[model.metabolites.get_by_id(f"{HPLUS}_{cmp}")] = 1
    r = Reaction(f"TEST_{kind}_hydrolysis_{cmp}", lower_bound=0, upper_bound=1000)
    r.add_metabolites(st)
    return r


def _route(model, fluxes, top=14, tol=1e-7):
    out = []
    for rid, v in sorted(fluxes.items(), key=lambda t: (-abs(t[1]), t[0])):
        if abs(v) < tol or rid.startswith("TEST_") or model.reactions.get_by_id(rid).boundary:
            continue
        out.append(f"{rid}:{round(float(v), 3)}")
        if len(out) >= top:
            break
    return " ".join(out)


def phosphate_from_nothing(model, kind="ATP", cmp="c0", h_exchange=True, aerobic=False, route=True):
    """Max flux of a {kind} hydrolysis test reaction in compartment `cmp` with no carbon (CFCMM ATP-test
    ions; O2 only if aerobic; EX_H+ closed if not h_exchange). Returns (vmax, route string)."""
    with model:
        atp_rxn, sign, _ = bt._setup_atp_problem(model, None, aerobic, 1.0, ())
        atp_rxn.bounds = (0, 0)          # the c0 objective reaction is replaced by the test reaction
        if not h_exchange and f"EX_{HPLUS}_e0" in model.reactions:
            model.reactions.get_by_id(f"EX_{HPLUS}_e0").bounds = (0, 0)
        t = _test_reaction(model, kind, cmp)
        model.add_reactions([t])
        model.objective = t
        v = model.slim_optimize(error_value=float("nan"))
        rt = ""
        if route and v == v and v > 1e-6:
            t.bounds = (1, 1)
            model.objective = model.problem.Objective(0)
            try:
                rt = _route(model, cobra.flux_analysis.pfba(model).fluxes)
            except Exception as e:  # pragma: no cover
                rt = f"pfba failed: {e}"
    return (0.0 if v != v else round(float(v), 6)), rt


def audit_compartments(model, kinds=("ATP", "GTP", "PPi"), h_modes=(True, False), aerobic_modes=(False, True),
                       route=True):
    """Rows: compartment x kind x H+ exchange x O2. A compartment is tested for a kind when all the
    kind's species exist there."""
    rows = []
    for kind in kinds:
        for cmp in compartments_with(model, list(HYDROLYSIS_TESTS[kind])):
            for h in h_modes:
                for aer in aerobic_modes:
                    v, rt = phosphate_from_nothing(model, kind, cmp, h, aer, route=route)
                    rows.append({"kind": kind, "compartment": cmp, "H_exchange_open": h, "O2_offered": aer,
                                 "max_flux_no_carbon": v, "artifact": v > 1e-6, "route_pFBA": rt})
    return rows


# ------------------------------------------------------------------------------------------
# electron creation, growth without carbon, ATP-per-carbon scan
# ------------------------------------------------------------------------------------------
def electron_creation(model, free_atp=10.0):
    """No carbon, up to `free_atp` ATP supplied (c0 hydrolysis reversed), max export of each reduced
    product. > 0 means electrons / H atoms are created inside the network."""
    out = {}
    for cpd in sorted(REDUCED_PRODUCTS):
        rid = f"EX_{cpd}_e0"
        if rid not in model.reactions:
            continue
        with model:
            atp_rxn, sign, _ = bt._setup_atp_problem(model, None, False, 1.0, ())
            atp_rxn.bounds = (-free_atp, 0) if sign > 0 else (0, free_atp)
            model.objective = model.reactions.get_by_id(rid)
            v = model.slim_optimize(error_value=float("nan"))
        out[REDUCED_PRODUCTS[cpd]] = 0.0 if v != v else round(float(v), 6)
    return out


def growth_without_carbon(model, target):
    """Biomass on inorganic ions, H2O and H+ only (no CO2/HCO3-, no organics). > 0 = mass created."""
    with model:
        for r in model.boundary:
            if r.id.startswith("EX_"):
                r.bounds = (0.0, 1000.0)
            elif r.id != "SK_cpd11416_c0":
                r.bounds = (0.0, 0.0)
        for c in INORGANIC_NO_C:
            rid = f"EX_{c}_e0"
            if rid in model.reactions:
                model.reactions.get_by_id(rid).bounds = (-1000.0, 1000.0)
        if "SK_cpd11416_c0" in model.reactions:
            model.reactions.get_by_id("SK_cpd11416_c0").bounds = (0, 1000)
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        v = model.slim_optimize(error_value=float("nan"))
    return 0.0 if v != v else round(float(v), 9)


def substrate_scan(model, aerobic=False, flag_atp_per_c=4.0 / 6.0 + 1e-6):
    """ATP yield (CFCMM test medium, uptake 1, anaerobic) of every e0 exchange whose metabolite has
    a carbon formula. ATP per C above glucose's 4/6 is flagged for inspection (not automatically an
    artifact: more reduced or phosphorylated substrates can legitimately exceed it)."""
    rows = []
    for r in sorted(model.exchanges, key=lambda x: x.id):
        met = list(r.metabolites)[0]
        if met.compartment != "e0" or not met.formula or "*" in met.formula:
            continue
        nc = met.elements.get("C", 0)
        if not nc:
            continue
        cpd = bt.base_id(met)
        if cpd in ("cpd00011", "cpd00242"):
            continue
        res = bt.atp_yield(model, cpd, aerobic, pfba=False)
        y = res.get("yield_")
        y = None if y is None or y != y else float(y)
        rows.append({"exchange": r.id, "metabolite": met.name, "formula": met.formula, "C": nc,
                     "status": res.get("status"), "ATP_per_mol": y,
                     "ATP_per_C": None if y is None else round(y / nc, 4),
                     "flag_above_glucose_per_C": bool(y is not None and y / nc > flag_atp_per_c)})
    return rows


# ------------------------------------------------------------------------------------------
# stage table row
# ------------------------------------------------------------------------------------------
def stage_row(model, label, full=False):
    """Anaerobic ATP matrix + audit maxima. full=True runs the H+-closed / O2-offered compartment
    audit too (slower)."""
    row = {"stage": label, "n_reactions": len(model.reactions),
           "n_open_reactions": sum(1 for r in model.reactions if r.bounds != (0, 0))}
    for cond, carbon, aer in ANAEROBIC_MATRIX:
        res = bt.atp_yield(model, carbon, aer, pfba=False)
        row[f"ATP_{cond}"] = res.get("yield_")
        if res.get("status", "").startswith("unbounded"):
            row[f"ATP_{cond}"] = f"{res.get('yield_')} ({res.get('status')})"
    aud = audit_compartments(model, h_modes=(True, False) if full else (True,),
                             aerobic_modes=(False, True) if full else (False,), route=False)
    for kind in HYDROLYSIS_TESTS:
        sub = [a for a in aud if a["kind"] == kind]
        mx = max((a["max_flux_no_carbon"] for a in sub), default=0.0)
        row[f"max_{kind}_from_nothing_any_compartment"] = mx
        row[f"{kind}_artifact_compartments"] = ";".join(sorted({a["compartment"] for a in sub if a["artifact"]}))
    ec = electron_creation(model)
    row["max_reduced_product_no_carbon_10ATP"] = max(ec.values()) if ec else 0.0
    return row, aud


def dumps(x):
    return json.dumps(x, sort_keys=True, default=str)
