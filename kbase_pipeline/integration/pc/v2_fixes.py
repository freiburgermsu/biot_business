"""Phchr4_2 chain, version 2 (2026-11-20): the user's decisions D1 (lactate GPR), D2 (glycogen carbon accounting) and the
species-namespace part of D3 (amino-acid pass), as logged, Pc-only model edits called from pc_full.py s1. The A1
reaction additions themselves are in aa_pass.py (s4). Nothing here touches KBase or the shared biot_model_tools tables.
"""
import re

import cobra

# ----------------------------------------------------------------------------------------------------------------------
# D1: rxn00499_c0 (cytosolic NAD-L-lactate dehydrogenase) loses gene_10045
# ----------------------------------------------------------------------------------------------------------------------
LDH_GENE_REMOVALS = {
    "rxn00499_c0": ("gene_10045",
                    "KOfam assigns gene_10045 K00467 lactate 2-monooxygenase (EC 1.13.12.4, L-lactate + O2 -> acetate + CO2 + "
                    "H2O), not an NAD-dependent L-LDH; Phchr4_2 has no K00016 (L-LDH) gene, and the CFCMM model has no "
                    "cytosolic NAD-L-LDH (user decision D1, 2026-11-20). Without the gene the reaction has no evidence in this "
                    "organism and is removed; it is also blacklisted for gapfill (atp_safe_gapfill.PC_EXTRA_BLACKLIST)."),
}
LDH_GAPFILL_BLACKLIST = {"rxn00499": "NAD-L-lactate dehydrogenase (EC 1.1.1.27): no K00016 gene in Phchr4_2; its draft gene "
                                     "gene_10045 is K00467 lactate 2-monooxygenase (v2 decision D1)"}


def ldh_gene_fix(m):
    rows = []
    for rid, (gene, why) in sorted(LDH_GENE_REMOVALS.items()):
        if rid not in m.reactions:
            rows.append({"reaction": rid, "action": "absent"})
            continue
        r = m.reactions.get_by_id(rid)
        before = r.gene_reaction_rule
        toks = [t.strip() for t in before.replace("(", " ").replace(")", " ").split(" or ")]
        if " and " in before or gene not in toks:
            rows.append({"reaction": rid, "action": "gpr_not_a_pure_or_with_gene(unchanged)", "gpr_before": before})
            continue
        left = [t for t in toks if t and t != gene]
        eq = r.build_reaction_string(use_metabolite_names=True)
        if left:
            r.gene_reaction_rule = " or ".join(left)
            rows.append({"reaction": rid, "action": "gene_removed", "gene": gene, "gpr_before": before,
                         "gpr_after": r.gene_reaction_rule, "bounds": str(r.bounds), "equation": eq, "justification": why})
        else:
            m.remove_reactions([r], remove_orphans=False)
            other = sorted(x.id for x in m.genes.get_by_id(gene).reactions) if gene in m.genes else []
            rows.append({"reaction": rid, "action": "gene_removed -> gene-less, reaction removed", "gene": gene,
                         "gpr_before": before, "gpr_after": "", "bounds": "removed", "equation": eq,
                         "gene_still_on": ";".join(other), "justification": why})
    return rows


# ----------------------------------------------------------------------------------------------------------------------
# D2: one glycogen unit (one glucosyl residue C6H10O5) everywhere; bio1 rescaled at constant glycogen mass
# ----------------------------------------------------------------------------------------------------------------------
GLYCOGEN = "cpd00155"
UNIT_FORMULA = "C6H10O5"            # anhydroglucose (glucosyl residue), as iMM904 / BiGG 'glycogen'
# charges are NOT changed: the Track A draft stores charge 1 on almost every species (3,000+ of them, water included),
# so charge balance is not informative in this model; element balance is checked instead
# custom draft species named glucose that the glycogen hydrolases make (no formula in the draft; charge 1)
GLUCOSE_SPECIES = {"GLC_c0": "alpha-D-glucose", "GLCe_e0": "alpha-D-glucose", "dglc-e_e0": "D-glucose"}
# glycogen hydrolases: hydrolysis direction only (glycogen + H2O -> glucose). Glycogen is made by glycogen synthase
# rxn13300 from UDP-glucose; the reverse of a glucosidase would polymerise free glucose without the UTP cost.
GLYCOGEN_HYDROLASES = {
    "rxn13297": ("cpd00027", "glucan 1,4-alpha-glucosidase (vacuolar, gene_3773): hydrolysis direction. ModelSEED DB '<' "
                             "(glucose -> glycogen + H2O) belongs to its mass-imbalanced entry (status MI:C:-18, glycogen as "
                             "C24): free glucose is not polymerised without UDP-glucose (v2 decision D2)."),
    "r0217": ("GLC", "glycogen glucosidase (custom template reaction, gene_11698 or gene_9640): hydrolysis direction only "
                     "(v2 decision D2)"),
    "r0206": ("GLCe", "extracellular glycogen glucosidase (custom, gene_11698): hydrolysis direction only (v2 decision D2)"),
    "r0441": ("dglc-e", "extracellular glycogen glucosidase (custom, gene_7884; written without H2O): hydrolysis direction "
                        "only (v2 decision D2)"),
}


def _balance(r):
    """element imbalance (products - substrates), charge ignored (see UNIT_FORMULA note)"""
    return {k: round(v, 9) for k, v in r.check_mass_balance().items() if abs(v) > 1e-9 and k != "charge"}


def glycogen_unit_fix(m, biomass="bio1"):
    """Returns (rows, summary). Every cpd00155 species gets the glucosyl-unit formula; every reaction that makes or uses
    glycogen is rebalanced by adding only H+ or H2O (no stoichiometric coefficient of a carbon species changes, because
    every glycogen reaction of the draft already treats glycogen as ONE glucose unit); bio1 is rescaled so that the
    glycogen MASS per gDW stays constant."""
    rows = []
    gly = sorted((x for x in m.metabolites if x.id.rsplit("_", 1)[0] == GLYCOGEN), key=lambda x: x.id)
    b = m.reactions.get_by_id(biomass)
    gc0 = m.metabolites.get_by_id(f"{GLYCOGEN}_c0")
    c_old = -b.metabolites[gc0]
    f_old, mw_old = gc0.formula, gc0.formula_weight
    for x in gly:
        rows.append({"item": "species", "id": x.id, "before": f"{x.formula}", "after": f"{UNIT_FORMULA}",
                     "note": "glycogen = one glucosyl residue (charge field unchanged)"})
        x.formula = UNIT_FORMULA
        x.notes["v2_D2"] = f"formula {rows[-1]['before']} -> {UNIT_FORMULA} (one glucosyl residue per unit)"
    mw_new = gc0.formula_weight
    c_new = c_old * mw_old / mw_new
    b.add_metabolites({gc0: -(c_new - c_old)})
    summary = {"bio1_glycogen_coef_before": c_old, "formula_before": f_old, "MW_before": mw_old,
               "mass_mg_per_gDW": c_old * mw_old, "bio1_glycogen_coef_after": c_new, "formula_after": UNIT_FORMULA,
               "MW_after": mw_new, "mass_mg_per_gDW_after": c_new * mw_new,
               "C_mmol_per_gDW_before_formula": c_old * 24, "C_mmol_per_gDW_before_as_supplied": c_old * 6,
               "C_mmol_per_gDW_after": c_new * 6,
               "arithmetic": f"{c_old:.6f} mmol/gDW x {mw_old:.4f} g/mol ({f_old}) = {c_old * mw_old:.4f} mg/gDW; "
                             f"/ {mw_new:.4f} g/mol ({UNIT_FORMULA}) = {c_new:.6f} mmol glucosyl/gDW"}
    rows.append({"item": "bio1", "id": f"{biomass}:{gc0.id}", "before": f"{c_old:.9g}", "after": f"{c_new:.9g}",
                 "note": summary["arithmetic"]})
    for mid, nm in sorted(GLUCOSE_SPECIES.items()):
        if mid in m.metabolites:
            x = m.metabolites.get_by_id(mid)
            rows.append({"item": "species", "id": mid, "before": f"{x.formula}", "after": "C6H12O6",
                         "note": f"custom draft species '{x.name}' (no formula): glucose (charge field unchanged)"})
            x.formula = "C6H12O6"
            x.notes["v2_D2"] = "formula None -> C6H12O6 (glucose; custom species of a glycogen hydrolase)"
    for r in sorted({r for x in gly for r in x.reactions}, key=lambda z: z.id):
        if r.id == biomass or r.boundary:
            continue
        before_eq, before_bal = r.build_reaction_string(), _balance(r)
        cmp_ = sorted(r.compartments)[0]
        bal = _balance(r)
        added = []
        if bal and set(bal) == {"H"}:
            h = m.metabolites.get_by_id(f"cpd00067_{cmp_}")
            r.add_metabolites({h: -bal["H"]})
            added.append(f"{-bal['H']:+g} H+")
        elif bal and set(bal) <= {"H", "O"} and bal.get("H", 0) == 2 * bal.get("O", 0):
            w = m.metabolites.get_by_id(f"cpd00001_{cmp_}")
            r.add_metabolites({w: -bal["O"]})
            added.append(f"{-bal['O']:+g} H2O")
        rows.append({"item": "reaction", "id": r.id, "before": before_eq, "after": r.build_reaction_string(),
                     "balance_after": str(_balance(r)) if _balance(r) else "balanced",
                     "added": ";".join(added), "bounds": str(r.bounds), "gpr": r.gene_reaction_rule,
                     "note": "rebalanced to the glucosyl unit" if added else ("balanced" if not _balance(r) else "UNBALANCED")})
    return rows, summary


def polymer_scan(m, fluxes=None):
    """Every non-boundary reaction with a polymer-like species (carbon_audit name rules: glycogen, glucan, chitin, mannan,
    starch, cellulose, xylan, dextrin, amylose) or trehalose; carbon balance under the model formulas; whether a
    carbon-creating direction is open; flux at the given optimum."""
    import carbon_audit as ca
    keys = [k for k, _ in ca.POLYMER_NAME_UNIT_C] + ["trehal", "trhl"]
    rows = []
    for r in sorted(m.reactions, key=lambda z: z.id):
        if r.boundary:
            continue
        pol = [x for x in r.metabolites if any(k in (x.name or "").lower() for k in keys)
               or x.id.rsplit("_", 1)[0] in ("cpd00155", "cpd00794")]
        if not pol:
            continue
        cs = []
        for x in r.metabolites:
            f = x.formula or ""
            if not f or re.search(r"R(?![bnhue])", f):
                cs = None
                break
            cs.append(x.elements.get("C", 0) * r.metabolites[x])
        dc = None if cs is None else round(sum(cs), 6)
        cre = [] if dc is None else [d for d, ok in (("fwd", r.upper_bound > 0 and dc > 1e-9), ("rev", r.lower_bound < 0 and dc < -1e-9)) if ok]
        rows.append({"reaction": r.id, "in_bio1": r.id.startswith("bio"), "polymer_species": ";".join(
                         f"{x.id}({x.name},{x.formula})" for x in pol)[:200], "C_products_minus_substrates": dc if dc is not None else "unknown formula",
                     "C_creating_direction_open": ",".join(cre), "bounds": str(r.bounds), "gpr": r.gene_reaction_rule[:60],
                     "flux_at_optimum": None if fluxes is None else round(float(fluxes.get(r.id, 0.0)), 8),
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


# ----------------------------------------------------------------------------------------------------------------------
# D3 (namespace part, s1): custom species that split an amino-acid route from the ModelSEED species
# ----------------------------------------------------------------------------------------------------------------------
AA_NAMESPACE = [
    ("r__DASH__0650_c0", "s-0861_c0", "cpd00705_c0",
     "L-2-aminoadipate (custom s-0861 'L-2-aminoadipate(2-)', no formula, in 2 reactions) = ModelSEED cpd00705 (KEGG C00956). "
     "r-0650/r-0651 are the lumped L-2-aminoadipate reductase (LYS2, gene_10117 KOfam K00143) of the fungal lysine route "
     "(KEGG M00030 R03098-R04863-R04390); the aminotransferase rxn01423 makes cpd00705."),
    ("r__DASH__0651_c0", "s-0861_c0", "cpd00705_c0",
     "as r-0650 (NADPH form of the same lumped L-2-aminoadipate reductase, gene_10117)"),
]


def namespace_fixes(m, table, note_key, label):
    rows = []
    for rid, old, new, why in table:
        if rid not in m.reactions or old not in m.metabolites or new not in m.metabolites:
            rows.append({"reaction": rid, "action": "skipped (reaction or species absent)", "old": old, "new": new})
            continue
        r = m.reactions.get_by_id(rid)
        o, n = m.metabolites.get_by_id(old), m.metabolites.get_by_id(new)
        if o not in r.metabolites:
            rows.append({"reaction": rid, "action": "skipped (species not in reaction)", "old": old, "new": new})
            continue
        before = r.build_reaction_string()
        c = r.metabolites[o]
        r.add_metabolites({o: -c, n: c})
        old_note = r.notes.get(note_key, "")
        r.notes[note_key] = (old_note + " | " if old_note else "") + f"s1: {old} -> {new} ({label})"
        rows.append({"reaction": rid, "action": "species_replaced", "old": old, "new": new, "justification": why,
                     "gpr": r.gene_reaction_rule, "equation_before": before, "equation_after": r.build_reaction_string(),
                     "balance_after": str(_balance(r)) if _balance(r) else "balanced"})
    return rows


def strict_carbon_creation(m, md, apply_media_json, biomass="bio1"):
    """LP on medium md: maximise (C secreted - C taken up) + growth x C(bio1), every species counted by its model formula
    (no polymer-unit convention; species without a formula count 0). Carbon-conserving stoichiometry gives <= 0 (equal to
    -(carbon lost to formula-less species)); > 0 is carbon created inside the network. Returns (value, growth)."""
    b = m.reactions.get_by_id(biomass)
    cb = sum(-c * (x.elements.get("C", 0) if x.formula and "R" not in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn)", "", x.formula) else 0)
             for x, c in b.metabolites.items() if not x.id.startswith("cpd11416"))
    with m:
        apply_media_json(m, md)
        coefs = {}
        for r in m.boundary:
            if len(r.metabolites) != 1:
                continue
            x = next(iter(r.metabolites))
            if not x.formula or "R" in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn)", "", x.formula):
                continue
            c = x.elements.get("C", 0)
            if not c:
                continue
            sgn = -r.metabolites[x]          # EX_ (x ->): forward = secretion
            coefs[r.forward_variable] = sgn * c
            coefs[r.reverse_variable] = -sgn * c
        coefs[b.forward_variable] = coefs.get(b.forward_variable, 0) + cb
        m.objective = m.problem.Objective(0, direction="max")
        m.objective.set_linear_coefficients(coefs)
        sol = m.optimize()
        if sol.status != "optimal":
            return float("nan"), float("nan")
        return float(sol.objective_value), float(sol.fluxes[biomass])


def strict_carbon_balance(m, fluxes, biomass="bio1"):
    """C in / out / biomass at a flux vector, every species by its model formula (the verifier's test F convention);
    residual < 0 = carbon created. Lists unbalanced reactions carrying flux and formula-less items with flux."""
    def cc(x):
        f = x.formula or ""
        if not f or "R" in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn)", "", f):
            return None
        return x.elements.get("C", 0)
    cin = cout = cbio = 0.0
    bad, unknown = [], []
    for r in sorted(m.reactions, key=lambda z: z.id):
        v = float(fluxes.get(r.id, 0.0))
        if abs(v) < 1e-12:
            continue
        if r.boundary:
            x = next(iter(r.metabolites))
            if x.id.startswith("cpd11416"):
                continue
            c = cc(x)
            if c is None:
                unknown.append(r.id)
                continue
            q = -r.metabolites[x] * v          # >0 secretion
            cout += max(q, 0) * c
            cin += max(-q, 0) * c
        elif r.id == biomass:
            for x, co in r.metabolites.items():
                if x.id.startswith("cpd11416"):
                    continue
                c = cc(x)
                if c is None:
                    unknown.append(f"{r.id}:{x.id}")
                    continue
                cbio += -co * c * v
        else:
            cs = [cc(x) for x in r.metabolites]
            if any(c is None for c in cs):
                unknown.append(r.id)
                continue
            imb = sum(co * cc(x) for x, co in r.metabolites.items())
            if abs(imb * v) > 1e-6:
                bad.append(f"{r.id}:{imb * v:.4g}")
    return {"C_in": round(cin, 6), "C_out": round(cout, 6), "C_biomass": round(cbio, 6),
            "C_residual_strict": round(cin - cout - cbio, 6),
            "C_created_pct_of_uptake": round(100 * max(0.0, -(cin - cout - cbio)) / cin, 4) if cin else None,
            "unbalanced_reactions_with_flux": ";".join(bad), "formula_less_items_with_flux": ";".join(sorted(set(unknown)))[:800]}
