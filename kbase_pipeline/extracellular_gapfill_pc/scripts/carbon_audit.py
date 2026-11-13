"""Carbon-conservation audit for the default_temp draft (found while checking growth yields).

Two problems in the base model (inherited from master_fungal_template_fix; NOT introduced here):

1. Class-pool ("isa") reactions in the yeast-GEM style, e.g.
       GABA <=> fatty acid (s-0666) <=> tetracosanoate,   Decanoate <=> short-chain fatty acid
   The generic class species has no formula. In yeast-GEM these are one-way pooling reactions
   (member -> class); the KBase draft stores them reversible (every master-template reaction is
   '='), so any member can be turned into any other member through the class: a C4 acid becomes a
   C24 acid, i.e. carbon is created. fix_class_pool_bridges() makes every 1:1 reaction between a
   known-formula C-containing species and a no-formula species one-way, member -> class.

2. Glycogen cpd00155 has the formula C24H42O21 (DB and model) but every glycogen reaction in the
   network (rxn13300 UDP-glucose -> UDP + glycogen, rxn13297/r0217 glycogen + H2O <=> glucose)
   treats it as ONE glucose unit. This does not create carbon inside the network; it means bio1's
   0.348 mmol glycogen is supplied as 0.348 glucose units, so 1 unit of bio1 contains less mass
   than its formula-based composition claims. carbon_residual() therefore counts glycogen as a C6
   unit (network-consistent) and reports the formula-based bio1 carbon alongside.
"""
from common import base_id, parse_formula

GLYCOGEN = "cpd00155"


CURRENCY = {"cpd00001", "cpd00067", "cpd00012", "cpd00009"}   # H2O, H+, PPi, Pi (carbon-free)
POLYMER_UNIT_C = {"cpd00155": 6.0, "cpd11685": 6.0}   # glycogen (C24 formula), mannan (C18 formula)


# round 2: 'Cellodextrins' cpd26683 (C24H40O19R2) is a defined oligomer used as C24 by the draft (R346.._e0:
# cellodextrins + 2 H2O -> 2 cellobiose); the name rule 'dextrin' wrongly counted it as one C6 unit.
OLIGOMER_EXACT = {"cpd26683"}

POLYMER_NAME_UNIT_C = [("xylan", 5.0), ("chitin", 8.0), ("glucan", 6.0), ("starch", 6.0), ("glycogen", 6.0),
                       ("mannan", 6.0), ("cellulose", 6.0), ("dextrin", 6.0), ("amylose", 6.0)]


def polymer_unit_c(met):
    """Monomer-unit carbon for polymer species stored with oligomer or mangled formulas, else None."""
    if met.id.startswith(("ca_unit_", "glucan_unit")):
        return None                      # pseudo-compounds carry exact per-unit formulas
    if base_id(met.id) in OLIGOMER_EXACT:
        return None                      # round 2: defined oligomer, its formula is used consistently
    if base_id(met.id) in POLYMER_UNIT_C:
        return POLYMER_UNIT_C[base_id(met.id)]
    nm = (met.name or "").lower()
    for key, c in POLYMER_NAME_UNIT_C:
        if key in nm:
            return c
    return None


def _formula_c(met, polymer_units=False):
    if polymer_units:
        pu = polymer_unit_c(met)
        if pu is not None:
            return pu
    pf = parse_formula(met.formula)
    if pf is None:
        return None
    return pf.get("C", 0.0)


def bio1_carbon(model, target="bio1", glycogen_as_unit=True):
    b = model.reactions.get_by_id(target)
    c_tot, unknown = 0.0, []
    for met, coef in b.metabolites.items():
        if glycogen_as_unit and base_id(met.id) == GLYCOGEN:
            c = 6.0
        else:
            c = _formula_c(met)
        if c is None:
            unknown.append(met.id)
            continue
        c_tot += -coef * c
    return c_tot, unknown


def carbon_residual(model, fluxes, target="bio1", glycogen_as_unit=True):
    """C taken up - C secreted - growth * C(bio1). < 0 means carbon was created in the network.
    Uses the model's own formulas. Exchanges whose species has no formula are listed."""
    cin = cout = 0.0
    unknown = []
    for r in model.boundary:
        v = float(fluxes[r.id])
        if abs(v) < 1e-9 or len(r.metabolites) != 1:
            continue
        met = next(iter(r.metabolites))
        c = _formula_c(met, True)
        if c is None:
            unknown.append(f"{r.id}:{v:.4g}")
            continue
        if r.metabolites[met] < 0:      # EX_: met -> ; v < 0 = uptake
            if v < 0:
                cin += -v * c
            else:
                cout += v * c
        else:
            if v > 0:
                cin += v * c
            else:
                cout += -v * c
    cb, _unk = bio1_carbon(model, target, glycogen_as_unit)
    mu = float(fluxes[target]) if target in fluxes.index else 0.0
    return {"C_in": round(cin, 4), "C_out": round(cout, 4), "C_biomass": round(mu * cb, 4),
            "C_residual": round(cin - cout - mu * cb, 4), "bio1_C_per_unit": round(cb, 3),
            "unknown_formula_boundary_fluxes": ";".join(unknown)}


def class_pool_bridges(model):
    """{generic species id: [(reaction, member, member C)]} for reactions that, ignoring carbon-free
    currency species (H2O, H+, PPi, Pi), link one no-formula species 1:1 to one known-formula
    C-containing species (e.g. 'GTP <=> PPi + RNA', 'Decanoate <=> short-chain fatty acid')."""
    pools = {}
    for r in model.reactions:
        if r.boundary:
            continue
        core = {m: c for m, c in r.metabolites.items() if base_id(m.id) not in CURRENCY}
        if len(core) != 2:
            continue
        (m1, c1), (m2, c2) = list(core.items())
        if abs(c1) != 1 or abs(c2) != 1 or c1 * c2 > 0:
            continue
        k1, k2 = _formula_c(m1, True), _formula_c(m2, True)
        if (k1 is None) == (k2 is None):
            continue
        member, cls = (m1, m2) if k1 is not None else (m2, m1)
        cm = _formula_c(member, True)
        if not cm:
            continue
        pools.setdefault(cls.id, []).append((r, member, cm))
    return pools


def fix_class_pool_bridges(model):
    """Only for TRUE class pools: a no-formula species bridged 1:1 to members with at least two
    different carbon counts (e.g. 'fatty acid' <=> C4..C24 acids), which is the mass-creating case.
    Same-C synonyms (custom-ID aliases such as a formula-less glucose-6-phosphate) are untouched.
    Each bridge is made one-way member -> class (yeast-GEM 'isa' convention). Returns a change log."""
    log = []
    for cls_id, bridges in sorted(class_pool_bridges(model).items()):
        cset = sorted({c for _r, _m, c in bridges})
        if len(cset) < 2:
            continue
        cls = model.metabolites.get_by_id(cls_id)
        for r, member, cm in bridges:
            before = r.bounds
            if r.metabolites[member] < 0:   # member is a substrate -> forward = member->class
                new = (max(0.0, r.lower_bound), r.upper_bound)
            else:
                new = (r.lower_bound, min(0.0, r.upper_bound))
            if new != before:
                r.bounds = new
                r.notes["carbon_audit"] = "class-pool bridge made one-way member->class"
                log.append({"reaction": r.id, "class": f"{cls.id} ({cls.name})",
                            "class_member_C_counts": ",".join(f"{c:g}" for c in cset),
                            "member": f"{member.id} ({member.name}, {member.formula})",
                            "bounds_before": str(before), "bounds_after": str(new),
                            "equation": r.build_reaction_string(use_metabolite_names=True)})
    return log


def max_biomass_carbon_excess(model, media, target="bio1", glycogen_as_unit=True, apply=None):
    """LP: maximise  growth * C(bio1) - C_in  over the medium (uptake bounds from `media`; every other
    exchange secretion-only; exports are NOT counted). With carbon-conserving stoichiometry the
    optimum is <= 0, because biomass carbon cannot exceed the carbon taken up. A positive optimum
    means carbon reaching biomass is created inside the network. Exports are ignored on purpose:
    polymer species whose formula is an oligomer (glycogen C24, mannan) but which the network makes
    from ONE monomer would otherwise dominate the test as pure bookkeeping."""
    from common import apply_media_json
    cb, _ = bio1_carbon(model, target, glycogen_as_unit)
    with model:
        (apply or apply_media_json)(model, media)
        coefs = {}
        for r in model.boundary:
            if len(r.metabolites) != 1:
                continue
            met = next(iter(r.metabolites))
            c = _formula_c(met)
            if not c:
                continue
            if r.metabolites[met] < 0:      # EX_ (met ->): uptake is the reverse direction
                coefs[r.reverse_variable] = -c
            else:
                coefs[r.forward_variable] = -c
        b = model.reactions.get_by_id(target)
        coefs[b.forward_variable] = cb
        model.objective = model.problem.Objective(0, direction="max")
        model.objective.set_linear_coefficients(coefs)
        sol = model.optimize()
        val = float(sol.objective_value) if sol.status == "optimal" else float("nan")
        mu = float(sol.fluxes[target]) if sol.status == "optimal" else float("nan")
    return val, mu


def detect_polymer_units(model, min_ratio=3):
    """1:1 reactions (ignoring H2O/H+) linking a species to one with an integer multiple (>= min_ratio)
    of its carbon: the larger one is a polymer stored with an oligomer formula."""
    out = {}
    for r in model.reactions:
        if r.boundary:
            continue
        mets = {x: c for x, c in r.metabolites.items() if base_id(x.id) not in ("cpd00001", "cpd00067")}
        if len(mets) != 2:
            continue
        (a, ca), (b, cb) = mets.items()
        if ca * cb > 0 or abs(ca) != 1 or abs(cb) != 1:
            continue
        A, B = _formula_c(a), _formula_c(b)
        if not A or not B or A == B:
            continue
        big, hi, lo = (a, A, B) if A > B else (b, B, A)
        ratio = hi / lo
        if ratio >= min_ratio and abs(ratio - round(ratio)) < 1e-9:
            out.setdefault(base_id(big.id), (big.name, hi, lo, r.id))
    return out


def _creation_objective(model, cb, polymer_units=True):
    coefs = {}
    for r in model.boundary:
        if len(r.metabolites) != 1:
            continue
        met = next(iter(r.metabolites))
        c = _formula_c(met, polymer_units)
        if not c:
            continue
        sgn = -r.metabolites[met]            # EX_ (met ->): forward = secretion
        coefs[r.forward_variable] = sgn * c
        coefs[r.reverse_variable] = -sgn * c
    return coefs


def max_carbon_creation(model, media, target="bio1", apply=None, return_fluxes=False):
    """LP: maximise C_out + growth*C(bio1) - C_in on the medium, with polymer species counted per
    monomer unit (POLYMER_UNIT_C) and no-formula exports counted as 0. Carbon-conserving
    stoichiometry gives <= 0; a positive optimum is carbon created inside the network."""
    from common import apply_media_json
    cb, _ = bio1_carbon(model, target, True)
    with model:
        (apply or apply_media_json)(model, media)
        coefs = _creation_objective(model, cb)
        b = model.reactions.get_by_id(target)
        coefs[b.forward_variable] = coefs.get(b.forward_variable, 0) + cb
        model.objective = model.problem.Objective(0, direction="max")
        model.objective.set_linear_coefficients(coefs)
        sol = model.optimize()
        if sol.status != "optimal":
            return (float("nan"), None) if return_fluxes else float("nan")
        val = float(sol.objective_value)
        if not return_fluxes:
            return val
        # parsimonious route at (almost) the optimum
        from optlang.symbolics import Zero
        cons = model.problem.Constraint(model.solver.objective.expression, lb=val * 0.999 if val > 0 else val)
        model.add_cons_vars(cons)
        model.objective = model.problem.Objective(Zero, direction="min")
        model.objective.set_linear_coefficients({v: 1 for r in model.reactions
                                                 for v in (r.forward_variable, r.reverse_variable)})
        s2 = model.optimize()
        return val, (s2.fluxes if s2.status == "optimal" else sol.fluxes)


def carbon_contributions(model, fluxes, tol=1e-6):
    """Per-reaction (C_products - C_substrates) * flux for reactions whose species all have
    formulas (polymers per unit). Returns (known_rows, unknown_rows)."""
    known, unknown = [], []
    for r in model.reactions:
        v = float(fluxes[r.id])
        if abs(v) < tol or r.boundary:
            continue
        dc, unk = 0.0, []
        for met, c in r.metabolites.items():
            x = _formula_c(met, True)
            if x is None:
                unk.append(met.id)
                continue
            dc += c * x
        row = {"reaction": r.id, "flux": round(v, 6), "dC_per_unit": round(dc, 4),
               "equation": r.build_reaction_string(use_metabolite_names=True)[:200]}
        if unk:
            row["no_formula_species"] = ";".join(unk[:4])
            unknown.append(row)
        else:
            row["C_created"] = round(dc * v, 6)
            known.append(row)
    known.sort(key=lambda x: -x["C_created"])
    return known, unknown
