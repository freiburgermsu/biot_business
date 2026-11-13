"""cc_curation.py - evidence-based edits of the C. churrovis chain, stages (a) and (b).

Stage (a)  apply_audit_fixes(model)        blocks the formula-less custom NAD(+) namespace reactions
                                           (the m0 ATP-from-nothing route of Caesom1_curated) and
                                           H-rebalances rxn09753_m0 (a matrix proton source).
Stage (b)  apply_direction_decisions(model) PEPCK / PFOR / PFL / acetoin-forming decarboxylase
                                           directions for an anaerobic gut fungus.
           restore_directions_cc(...)      atp_harness.restore_directions with the gut-fungal
                                           reactions EXCLUDED from every direction layer (CFCMM,
                                           template, ...) and then set by apply_direction_decisions.
           pk_pepck_evidence(...)          the pyruvate-kinase / PEPCK / PPDK domain evidence table.

Every edit is idempotent (an edit that is already in place is logged 'already_in_place') and is
written to reaction.notes['cc_chain'].
"""
import os
import sys
import json

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402

# ------------------------------------------------------------------------------------------
# stage (a): evidence-based blocks for the ATP-from-nothing audit
# ------------------------------------------------------------------------------------------
NAD_NAMESPACE = ("custom draft reaction on the formula-less 'NAD(+)' species {met} (namespace duplicate of "
                 "cpd00003, which the draft also has); ")
AUDIT_FIXES = [
    # id, mode, evidence class, justification
    ("U105_m0", "block", "element_unbalanced+namespace_duplicate",
     NAD_NAMESPACE.format(met="m36_m0") + "NADP <=> Pi + NAD(+) is an NADP phosphatase written WITHOUT H2O "
     "(element-unbalanced with any NAD formula) and has no GPR. Reversed, it phosphorylates NAD(+) with free Pi; "
     "with POS5-2_m0 reversed it is the m0 ATP-from-nothing cycle of Caesom1_curated (1000 in every condition; "
     "atp_harness review)."),
    ("U101_c0", "block", "element_unbalanced+namespace_duplicate",
     NAD_NAMESPACE.format(met="m63_c0") + "cytosolic copy of U105 (NADP <=> Pi + NAD(+), no H2O, no GPR). It also "
     "fed the electron-creating FNADH_c0 route (round-1 review)."),
    ("POS5__DASH__2_m0", "block", "namespace_duplicate(gene kept on rxn00077/rxn00078)",
     NAD_NAMESPACE.format(met="m36_m0") + "ATP + NAD(+) <=> NADP + ADP without H+: a duplicate of NAD kinase "
     "rxn00077_m0 (GPR gene_5648) and NADH kinase rxn00078_m0 (GPR gene_5039, the same POS5 gene), which use "
     "real NAD. Its reverse (ADP + NADP -> ATP) was the ATP-forming leg of the m0 cycle; round 1 only forbade "
     "that direction through a pFBA-tie-dependent audit pick."),
    ("POS5__DASH__1_c0", "block", "namespace_duplicate(gene kept on rxn00077/rxn00078)",
     NAD_NAMESPACE.format(met="m63_c0") + "cytosolic duplicate of NAD kinase rxn00077_c0 (GPR gene_5648 or "
     "gene_5039) on the formula-less NAD(+) pool."),
    ("U55_c0", "block", "element_unbalanced+namespace_duplicate",
     NAD_NAMESPACE.format(met="m63_c0") + "2-aminomuconate semialdehyde + NAD(+) <=> NADH + 2-aminomuconate is "
     "written without H2O (O -1 even with the cpd00003 formula); it converts the formula-less pool into real NADH "
     "(electron bridge). No GPR; the pathway (kynurenine/aminomuconate) is O2-dependent upstream."),
    ("U68_m0", "block", "element_unbalanced+namespace_duplicate",
     NAD_NAMESPACE.format(met="m36_m0") + "4-aminobutanal + NAD(+) <=> NADH + GABA is written without H2O "
     "(O -1 even with the cpd00003 formula); bridge from the formula-less pool to real NADH in m0. No GPR."),
]
H_REBALANCE = [
    ("rxn09753_m0", "m0", "H_unbalanced_model_formulas",
     "fumarate + FADH2 <=> FAD + succinate + H+ is H+1 / charge+1 unbalanced with the model's formulas; together "
     "with rxn00288_m0 (the same chemistry without the H+) it creates matrix protons from nothing (round-1 README; "
     "it was the hidden m0 H+ source before rxn08730_m0 was added, and with the F1Fo synthase open in "
     "Caesom1_curated it gives m0 ATP from nothing). H+ coefficient set so H balances; direction kept."),
]


def _note(r, text):
    old = r.notes.get("cc_chain", "")
    r.notes["cc_chain"] = (old + " | " if old else "") + text


def apply_audit_fixes(model, stage="A_audit"):
    log = []
    for rid, mode, cls, why in AUDIT_FIXES:
        row = {"stage": stage, "reaction": rid, "mode": mode, "evidence_class": cls, "justification": why}
        if rid not in model.reactions:
            row.update(action="absent_in_model")
            log.append(row)
            continue
        r = model.reactions.get_by_id(rid)
        row.update(bounds_before=str(r.bounds), gpr=r.gene_reaction_rule,
                   equation=r.build_reaction_string(use_metabolite_names=True)[:200])
        if r.bounds == (0, 0):
            row.update(action="already_in_place", bounds_after=str(r.bounds))
        else:
            r.bounds = (0, 0)
            _note(r, f"{stage}: blocked ({cls})")
            row.update(action="blocked", bounds_after=str(r.bounds))
        log.append(row)
    for rid, cmp, cls, why in H_REBALANCE:
        row = {"stage": stage, "reaction": rid, "mode": "H_rebalance", "evidence_class": cls, "justification": why}
        if rid not in model.reactions:
            row.update(action="absent_in_model")
            log.append(row)
            continue
        r = model.reactions.get_by_id(rid)
        h = r.check_mass_balance().get("H", 0.0)
        row.update(bounds_before=str(r.bounds), bounds_after=str(r.bounds), gpr=r.gene_reaction_rule,
                   equation_before=r.build_reaction_string()[:200])
        if abs(h) < 1e-9:
            row.update(action="already_in_place")
        else:
            hp = model.metabolites.get_by_id(f"{bt.HPLUS}_{cmp}")
            r.add_metabolites({hp: -h})
            _note(r, f"{stage}: H+ coefficient changed by {-h:+g} (model formulas)")
            row.update(action=f"H+_{cmp} coefficient {-h:+g}", equation=r.build_reaction_string()[:200])
        log.append(row)
    return log


# ------------------------------------------------------------------------------------------
# stage (b): directions
# ------------------------------------------------------------------------------------------
# reactions that the CFCMM (aerobic, gluconeogenic-capable core) direction layer must NOT set for
# an anaerobic gut fungus; base ids, every compartment.
CC_DIRECTION_EXCLUDE = ("rxn00247", "rxn00305", "rxn05938", "rxn34265", "rxn35453", "rxn00157", "rxn00151")
DIRECTION_DECISIONS = [
    # id, bounds, evidence class, justification
    ("rxn00305_c0", (-1000, 1000), "gene(PF00821/cd00819/COG1274 x4; JGI 'PEPCK [GTP]') + DB '='",
     "GTP-PEPCK kept REVERSIBLE (ModelSEED '='; iNlan20 R_PEPCK_re also '='). Carboxylation PEP + CO2 + GDP -> "
     "OAA + GTP is the catabolic, nucleotide-triphosphate-forming direction of gut fungi and replaces the "
     "missing pyruvate kinase; the CFCMM layer would force the gluconeogenic OAA -> PEP direction (CFCMM "
     "rxn00247_c0 is (0, 1000)), which would leave PEP without any catabolic exit (0 ATP)."),
    ("rxn00247_c0", (0, 0), "no_gene(PF01293/cd00484/COG1866 = 0)",
     "ATP-PEPCK BLOCKED: 0 ATP-dependent PEPCK domains in the KBase DomainAnnotation 255060/29/1 and all four "
     "PEPCK genes are GTP-type. Round 1 had added it (reversible, no GPR) because synthesis.md listed rxn00247; "
     "the GTP form plus NDK rxn00237_c0 (gene_6490 or gene_729) is energetically equivalent, so the ATP yield "
     "must not change (checked in the stage table)."),
    ("rxn05938_m0", (-1000, 0), "physiology + DB '?'",
     "PFOR oxidative direction only (pyruvate + CoA + 2 Fd(ox) -> acetyl-CoA + CO2 + 2 Fd(red)); hydrogenosomal "
     "pyruvate oxidation. Unchanged from round 1, now also excluded from the CFCMM layer."),
    ("rxn34265_c0", (0, 0), "no_gene + DB is_obsolete=1",
     "cytosolic PFOR copy: no GPR and obsolete in the ModelSEED DB. Unchanged from round 1."),
    ("rxn00157_m0", (-1000, 0), "physiology + DB '?'", "PFL pyruvate -> acetyl-CoA + formate only. Unchanged."),
    ("rxn00157_c0", (-1000, 0), "physiology + DB '?'", "PFL (cytosolic copy) pyruvate -> acetyl-CoA + formate only. Unchanged."),
    ("rxn13394_c0", (0, 1000), "biochemistry (ThDP decarboxylative ligation)",
     "pyruvate + acetaldehyde -> acetoin + CO2 (pyruvate decarboxylase side reaction) forward only: the reverse "
     "is a carboxylation of acetoin to pyruvate, which no ThDP enzyme catalyses. Round-1 review: the reversible "
     "copy let c0 acetaldehyde + CO2 form pyruvate, shuttling cytosolic NADH into m0 ferredoxin (FRD-off formate "
     "range 0.5 vs 0; PEPCK-off products)."),
]


def apply_direction_decisions(model, stage="B_directions"):
    log = []
    for rid, bounds, cls, why in DIRECTION_DECISIONS:
        row = {"stage": stage, "reaction": rid, "bounds_target": str(bounds), "evidence_class": cls,
               "justification": why}
        if rid not in model.reactions:
            row.update(action="absent_in_model")
            log.append(row)
            continue
        r = model.reactions.get_by_id(rid)
        row.update(bounds_before=str(r.bounds), gpr=r.gene_reaction_rule,
                   equation=r.build_reaction_string(use_metabolite_names=True)[:200])
        if tuple(r.bounds) == tuple(bounds):
            row.update(action="already_in_place", bounds_after=str(r.bounds))
        else:
            r.bounds = bounds
            _note(r, f"{stage}: bounds {bounds} ({cls})")
            row.update(action="set", bounds_after=str(r.bounds))
        log.append(row)
    return log


def restore_directions_cc(model, cfcmm=None, template=None, **kw):
    """bt.restore_directions with every CC_DIRECTION_EXCLUDE reaction (any compartment) protected from
    ALL layers (they stay as in the draft), then apply_direction_decisions. Returns (restore_log,
    decision_log, excluded_ids)."""
    excl = sorted(r.id for r in model.reactions if r.id.rsplit("_", 1)[0] in CC_DIRECTION_EXCLUDE)
    protect = set(kw.pop("protect", ())) | set(excl)
    rlog = bt.restore_directions(model, cfcmm=cfcmm, template=template, protect=protect, **kw)
    for rid in excl:
        rlog.append({"reaction": rid, "rule": "cc_chain:excluded_from_direction_layers(gut-fungal PEPCK/PFOR/PFL/PPDK)",
                     "direction": "(set by apply_direction_decisions)",
                     "bounds_before": str(model.reactions.get_by_id(rid).bounds), "bounds_after": ""})
    dlog = apply_direction_decisions(model)
    return rlog, dlog, excl


def cfcmm_layer_report(cfcmm_model, model):
    """What the CFCMM layer stores for each excluded id, and whether the current model has it."""
    rows = []
    cf = {r.id: r for r in cfcmm_model.reactions}
    for b in CC_DIRECTION_EXCLUDE:
        hits = sorted(rid for rid in cf if rid.rsplit("_", 1)[0] == b)
        mids = sorted(r.id for r in model.reactions if r.id.rsplit("_", 1)[0] == b)
        rows.append({"base_id": b, "in_CFCMM_251530/2/2": ";".join(f"{h}{tuple(cf[h].bounds)}" for h in hits) or "absent",
                     "in_current_model": ";".join(f"{m}{tuple(model.reactions.get_by_id(m).bounds)}" for m in mids) or "absent"})
    return rows


# ------------------------------------------------------------------------------------------
# pyruvate kinase / PEPCK / PPDK evidence
# ------------------------------------------------------------------------------------------
PK_PEPCK_QUERIES = {
    "pyruvate_kinase": ["PF00224", "PF02887", "cd00288", "PRK05826", "PRK06247", "PRK06354", "TIGR01064", "COG0469"],
    "PEPCK_GTP": ["PF00821", "cd00819", "COG1274", "PRK04210"],
    "PEPCK_ATP": ["PF01293", "cd00484", "COG1866", "PRK09344"],
    "PPDK_specific": ["PRK09279", "TIGR01828"],
    "PPS_specific": ["PRK06241", "PRK06464", "TIGR01418"],
    "PEP_utilizer_shared_PPDK_N(PF01326)/COG0574": ["PF01326", "COG0574"],
    "NDK": ["PF00334", "COG0105", "cd04413"],
}


def _domain_hits(path=hy.DOMAIN_ANNOTATION):
    data = json.load(open(path))["data"]
    out = {}
    for _contig, feats in data.items():
        for gid, _s, _e, _d, doms in feats:
            for d, hits in doms.items():
                best = max(h[3] for h in hits) if hits and isinstance(hits, list) else None
                out.setdefault(gid, {})[d.split(".")[0]] = best
    return out


def pk_pepck_evidence(inlan20_model=None):
    idx = _domain_hits()
    rows = []
    for role, doms in PK_PEPCK_QUERIES.items():
        genes = sorted({g for g, d in idx.items() if set(d) & set(doms)}, key=hy._gkey)
        detail = []
        for g in genes:
            detail.append(g + "[" + ",".join(f"{k}:{idx[g][k]}" for k in doms if k in idx[g]) + "]")
        rows.append({"role": role, "domains_queried": ";".join(doms), "n_genes": len(genes),
                     "genes(best bitscore per queried domain)": " ".join(detail),
                     "source": "KBase DomainAnnotation 255060/29/1 (Caecom1_domain; KBasePublicGeneDomains/All-1.0.10)"})
    if inlan20_model is not None:
        for b, name in (("rxn35242", "pyruvate kinase (CFCMM variant id)"), ("rxn00148", "pyruvate kinase"),
                        ("rxn00247", "ATP-PEPCK"), ("rxn00305", "GTP-PEPCK"), ("rxn00151", "PPDK"),
                        ("rxn00147", "PPS")):
            hits = [r for r in inlan20_model.reactions if r.id.rsplit("_", 1)[0] == b]
            rows.append({"role": f"iNlan20_KBase1:{name}", "domains_queried": b, "n_genes": sum(len(r.genes) for r in hits),
                         "genes(best bitscore per queried domain)": "; ".join(
                             f"{r.id} {tuple(r.bounds)} GPR='{r.gene_reaction_rule}'" for r in hits) or "absent",
                         "source": "iNlan20_KBase1 25992/306/1"})
    return rows


# ------------------------------------------------------------------------------------------
# polymer carbon repair (found by the stage-(d) carbon balance; applied in stages (a) and (c))
# ------------------------------------------------------------------------------------------
FORMULA_REPAIRS = {
    "cpd11735": ("C6H10O5", "Amylose: the draft formula 'C6H10O52' is the ModelSEED polymer-unit formula C6H10O5R2 with the "
                            "R dropped and its '2' fused onto O; set to one anhydroglucose unit C6H10O5"),
}
POLYMER_REPAIRS = {
    # base id: ({cpd: coef}, justification). Glycogen cpd00155 is stored as C24H42O21 (4 glucose units +
    # H2O); the template branching enzyme rxn09399 'Amylose <=> Glycogen' turns ONE C6 unit into one C24
    # glycogen (ModelSEED status MI:C:18/H:32/O:16/R:-2): 18 C created per flux unit. The only glycogen
    # route in the gapfilled models; at max growth it created 0.345 C-mmol/gDW/h (~19 % of biomass C).
    "rxn09399": ({"cpd11735": -4.0, "cpd00001": -1.0, "cpd00155": 1.0},
                 "4 anhydroglucose units (amylose) + H2O -> glycogen (C24H42O21): carbon- and element-balanced "
                 "with the model's glycogen formula; the branching enzyme itself is mass-neutral"),
}


def apply_polymer_repairs(model, stage="polymer_repair"):
    log = []
    for cpd, (formula, why) in FORMULA_REPAIRS.items():
        for m in sorted(model.metabolites, key=lambda x: x.id):
            if bt.base_id(m) == cpd and m.formula != formula:
                log.append({"stage": stage, "id": m.id, "action": f"formula {m.formula} -> {formula}", "justification": why})
                m.notes["cc_chain"] = f"{stage}: formula {m.formula} -> {formula}"
                m.formula = formula
    for base, (st, why) in POLYMER_REPAIRS.items():
        for r in sorted(model.reactions, key=lambda x: x.id):
            if r.id.rsplit("_", 1)[0] != base:
                continue
            cmp = r.id.rsplit("_", 1)[1]
            want = {model.metabolites.get_by_id(f"{c}_{cmp}") if f"{c}_{cmp}" in model.metabolites else None: v
                    for c, v in st.items()}
            if None in want:
                continue
            if {m.id: c for m, c in r.metabolites.items()} == {m.id: c for m, c in want.items()}:
                continue
            before = r.build_reaction_string()
            r.subtract_metabolites(dict(r.metabolites))
            r.add_metabolites(want)
            _note(r, f"{stage}: stoichiometry repaired ({why[:60]})")
            log.append({"stage": stage, "id": r.id, "action": f"{before} -> {r.build_reaction_string()}", "justification": why})
    return log
