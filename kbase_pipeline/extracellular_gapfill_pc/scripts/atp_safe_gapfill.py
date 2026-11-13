"""Local, queue-independent gapfilling with ModelSEEDpy MSGapfill against the legacy Fungi
NewModelTemplate 12998/5/7, wrapped in an ATP-safe accept/reject loop (synthesis.md step 6).

  tpl, tpl_data = load_fungi_template()                 # cached read-only KBase object
  bl_rows = build_blacklist(tpl, tpl_data)              # bacterial ETC, obsolete, cytosolic H+-pumping
  res = atp_safe_gapfill(model, tpl, media, blacklist=[...], target="bio1", minimum_obj=0.1)

Protection of curated directions: MSGapfill's template extension re-opens every existing model
reaction whose lb or ub is 0 when the template reaction is reversible (all 9,892 Fungi template
reactions have GapfillDirection '='). That would silently undo the atp_harness direction
curation. By default those re-openings are reverted in the gapfilling model before solving
(allow_reversals=False), so gapfill can only ADD template reactions.

ATP-safe check: after every gapfill solution the candidate reactions are added to a copy of the
model and the ATP tests are run (glucose aerobic with CI and without CI, glucose anaerobic,
no-carbon aerobic and anaerobic, acetate aerobic). A set is accepted only if no yield exceeds the
pre-gapfill baseline (acetate: CFCMM 8.25 cap, since acetate is 0 = not catabolised before
gapfill). Offending reactions are isolated by recursive bisection (add halves in turn on top of the
accepted set), blocked in the gapfilling model in the offending direction, and gapfill is re-run.
"""
import json
import re
import logging
import time

import cobra

from common import TEMPLATE_CACHE, bt, msdb_reactions

log = logging.getLogger("atp_safe_gapfill")

BACTERIAL_ETC = {"rxn10122", "rxn10806", "rxn10042", "rxn10113", "rxn13726", "rxn06108"}
ETC_CARRIERS = {"cpd15290", "cpd15291", "cpd11665", "cpd11669", "cpd15560", "cpd15561", "cpd15500",
                "cpd15499", "cpd15352", "cpd15353", "cpd11451", "cpd01351", "cpd25914",
                "cpd00109", "cpd00110", "cpd00007", "cpd00004", "cpd00005", "cpd00003", "cpd00006",
                "cpd00982", "cpd00015", "cpd11620", "cpd11621"}

ATP_CHECKS = [  # (label, carbon, aerobic, kos)
    ("glucose_aerobic", bt.GLUCOSE, True, ()),
    ("glucose_aerobic_noCI", bt.GLUCOSE, True, ("frxn13726_m0",)),
    ("glucose_anaerobic", bt.GLUCOSE, False, ()),
    ("no_carbon_aerobic", None, True, ()),
    ("no_carbon_anaerobic", None, False, ()),
    ("acetate_aerobic", bt.ACETATE, True, ()),
]
ACETATE_CAP = 8.25


def load_fungi_template():
    from modelseedpy.core.mstemplate import MSTemplateBuilder
    with open(TEMPLATE_CACHE) as fh:
        data = json.load(fh)["data"]
    return MSTemplateBuilder.from_dict(data).build(), data


# round 2 (pc_chain): reactions blacklisted for P. chrysosporium with the evidence for each (checked in the
# Phchr4_2 DomainAnnotation 255060/27/1 and the JGI product names; see README 'pc_chain')
PC_EXTRA_BLACKLIST = {
    "rxn00399": "NO synthase (animal type): no PF02898 NO_synthase domain in Phchr4_2; was forced only by bio1's Q8 demand",
    "rxn03990": "NO dioxygenase: no flavohemoglobin architecture in Phchr4_2 (only a lone PF00042 globin, gene_10653, "
                "42 bits; no PF00970/PF00175 reductase domains in the same protein); only disposed of NO from rxn00399",
    "rxn13647": "bacterial nitrite reductase (ubiquinol-8, periplasm); Q8 is not the respiratory quinone (Q6/m0 strategy)",
    "rxn00551": "PPi-dependent PFK: the only PF00365 gene (gene_9707, '6-phosphofructokinase') is the ATP-PFK; with FBPase "
                "it formed the round-1 pyrophosphatase surrogate cycle",
    "rxn34265": "pyruvate synthase / PFOR (ferredoxin): obsolete in the ModelSEED DB, no PF01558/PF01855 gene; anaerobe-type",
}
BACTERIAL_QUINONES = {"cpd15560", "cpd15561", "cpd15500", "cpd15499", "cpd15352", "cpd15353"}  # Q8, MK8, DMK8 (+ reduced)


def build_blacklist(tpl, tpl_data, pc_extra=False):
    """Rows {reference_id, template_id, reason, ...}. Reasons: listed bacterial ETC; obsolete in the
    ModelSEED DB; cytosolic (plasma-membrane) proton-pumping respiration (H+ moved between c and e
    together with a quinone/cyt c/O2/NAD(P)H/FAD/ferredoxin); H+-translocating ATPase/ATP synthase
    in c (H+ c<->e coupled to ATP/ADP).
    pc_extra=True (round 2, P. chrysosporium chain) adds: PC_EXTRA_BLACKLIST; every template reaction using a
    bacterial respiratory quinone (ubiquinone-8, menaquinone-8, demethylmenaquinone-8 and their reduced forms;
    the model keeps one Q6 pool in m0); every template reaction that is carbon-unbalanced under template
    formulas (R groups tolerated; 'carbon-creating polymer reactions', e.g. one C6 cellulose unit -> C24
    cellodextrin)."""
    db = msdb_reactions()
    cpd_formula = {c["id"]: c.get("formula", "") for c in tpl_data["compounds"]}
    rows = []
    for r in tpl_data["reactions"]:
        tid = r["id"]
        ref = tid.rsplit("_", 1)[0]
        reag = {x["templatecompcompound_ref"].split("/")[-1]: x["coefficient"] for x in r["templateReactionReagents"]}
        reasons = []
        if ref in BACTERIAL_ETC:
            reasons.append("bacterial_ETC_listed(synthesis step 3)")
        if db.get(ref, {}).get("is_obsolete") == "1":
            reasons.append("obsolete_in_ModelSEED_DB")
        status = db.get(ref, {}).get("status", "")
        if status.startswith("MI") or status.startswith("EMPTY") or "|MI" in status:
            reasons.append(f"mass_imbalanced_in_ModelSEED_DB({status.split('|')[0][:40]})")
        elif ref not in db:
            el = _template_element_imbalance(reag, cpd_formula)
            if el is None:
                reasons.append("no_formula_for_a_reagent(template)")
            elif any(k != "H" for k in el):
                reasons.append(f"mass_imbalanced_template_formulas({el})")
        he, hc = reag.get("cpd00067_e", 0), reag.get("cpd00067_c", 0)
        h_moves = he != 0 and hc != 0 and he * hc < 0
        if h_moves and any(k.rsplit("_", 1)[0] in ETC_CARRIERS for k in reag):
            reasons.append("cytosolic_proton_pumping_respiration")
        if h_moves and "cpd00002_c" in reag and "cpd00008_c" in reag:
            reasons.append("H+-translocating_ATPase/ATP_synthase_in_c")
        if pc_extra:
            if ref in PC_EXTRA_BLACKLIST:
                reasons.append("pc_chain:" + PC_EXTRA_BLACKLIST[ref])
            if any(k.rsplit("_", 1)[0] in BACTERIAL_QUINONES for k in reag):
                reasons.append("pc_chain:bacterial_respiratory_quinone(Q8/MK8)")
            dc = _template_carbon_imbalance(reag, cpd_formula)
            if dc is not None and abs(dc) > 1e-6:
                reasons.append(f"pc_chain:carbon_unbalanced_template_formulas(dC={dc:g})")
        if reasons:
            rows.append({"reference_id": ref, "template_id": tid, "type": r["type"], "name": r["name"][:80],
                         "reason": ";".join(reasons)})
    return rows


def _template_carbon_imbalance(reag, cpd_formula):
    """Carbon balance (products - substrates) under template formulas, counting C even when a formula has R
    groups; None if any reagent has no formula."""
    tot = 0.0
    for cc, coef in reag.items():
        f = cpd_formula.get(cc.rsplit("_", 1)[0], "") or ""
        if not f or "*" in f:
            return None
        n = sum(int(x) if x else 1 for x in re.findall(r"C(\d*)(?![a-z])", f))
        tot += coef * n
    return round(tot, 6)


def _template_element_imbalance(reag, cpd_formula):
    from common import parse_formula
    tot = {}
    for cc, coef in reag.items():
        pf = parse_formula(cpd_formula.get(cc.rsplit("_", 1)[0], ""))
        if pf is None:
            return None
        for k, v in pf.items():
            tot[k] = tot.get(k, 0) + coef * v
    return {k: round(v, 4) for k, v in tot.items() if abs(v) > 1e-6}


# ---------------------------------------------------------------------------------------
# ATP tests
# ---------------------------------------------------------------------------------------
INORGANIC_NO_C = ["cpd00001", "cpd00067", "cpd00007", "cpd00013", "cpd00009", "cpd00048", "cpd00205",
                  "cpd00971", "cpd00254", "cpd00063", "cpd00099", "cpd10515", "cpd10516", "cpd00030",
                  "cpd00034", "cpd00058", "cpd11574", "cpd00149"]


def growth_without_carbon(model, target="bio1"):
    """bio1 with only inorganic ions, water, H+ and O2 available (no CO2/HCO3-, no organic
    compound). Any growth > 0 means carbon/mass is created inside the network."""
    with model:
        for r in model.boundary:
            if r.id.startswith("EX_"):
                r.bounds = (0.0, 1000.0)
        for c in INORGANIC_NO_C:
            rid = f"EX_{c}_e0"
            if rid in model.reactions:
                model.reactions.get_by_id(rid).bounds = (-1000.0, 1000.0)
        model.objective = target
        v = model.slim_optimize(error_value=float("nan"))
    return 0.0 if v != v else float(v)


C_RESIDUAL_TOL = 0.05   # mmol C/gDW/h tolerated (no-formula exports are counted as 0 C)


def growth_carbon_residual(model, growth_media, target="bio1"):
    """pFBA growth on `growth_media` (media-JSON dict) and its network-consistent carbon residual
    (carbon_audit.carbon_residual; < 0 = carbon created)."""
    from cobra.flux_analysis import pfba
    from carbon_audit import carbon_residual
    from common import apply_media_json
    with model:
        apply_media_json(model, growth_media)
        model.objective = target
        g = model.slim_optimize(error_value=float("nan"))
        if not (g == g) or g < 1e-9:
            return 0.0, 0.0
        f = pfba(model, fraction_of_optimum=1.0).fluxes
        return float(g), carbon_residual(model, f, target)["C_residual"]


# round 2: joint co-feeding / carbon-creation screens (biot_model_tools.joint_screens) added to every profile
# when SCREEN is configured (pc_chain sets po_e = the network's own NADH P/O / 2, and a polymer-aware carbon
# counter). Their values are compared with the pre-gapfill baseline (not with any benchmark).
SCREEN = {}


def atp_profile(model, checks=ATP_CHECKS, mass_check=True, growth_media=None):
    out = {}
    if SCREEN:
        for aer in (True, False):
            js = bt.joint_screens(model, SCREEN["po_e"], carbon_count=SCREEN.get("carbon_count"), aerobic=aer,
                                  pseudo=SCREEN.get("pseudo"))
            out[f"joint_atp_excess_{'aerobic' if aer else 'anaerobic'}"] = js["atp_excess"]
            if aer:
                out["joint_carbon_excess"] = js["carbon_excess"]
    if mass_check:
        out["growth_no_carbon"] = round(growth_without_carbon(model), 9)
    if growth_media is not None:
        g, res = growth_carbon_residual(model, growth_media)
        out["growth_on_gapfill_medium"] = round(g, 6)
        out["C_residual_on_gapfill_medium"] = round(res, 6)
    for label, carbon, aerobic, kos in checks:
        r = bt.atp_yield(model, carbon, aerobic, kos=kos, pfba=False)
        y = r.get("yield_")
        out[label] = float("nan") if y is None else float(y)
    return out


def atp_violations(prof, baseline, tol=1e-6):
    bad = {}
    for k, v in prof.items():
        if v is None or v != v or k == "growth_on_gapfill_medium":
            continue
        if k.startswith("C_residual"):
            if v < -C_RESIDUAL_TOL:
                bad[k] = (v, -C_RESIDUAL_TOL)
            continue
        if k.startswith("joint_"):
            ref = baseline.get(k)
            cap = max(0.0, ref if (ref is not None and ref == ref) else 0.0)
            if v is not None and v > cap + 1e-6:
                bad[k] = (v, cap)
            continue
        cap = ACETATE_CAP if k.startswith("acetate") else baseline.get(k, 0.0)
        if cap != cap:
            cap = 0.0
        if v > cap + tol:
            bad[k] = (v, cap)
    return bad


def _add_candidates(model, gfmodel, items, bound=1000.0):
    """items: [(rxn_id, '>'|'<', kind)]. Must be called inside `with model:` for a temporary add."""
    new = []
    for rid, d, kind in items:
        if rid in model.reactions:
            r = model.reactions.get_by_id(rid)
            if d == ">":
                r.upper_bound = max(r.upper_bound, bound)
            else:
                r.lower_bound = min(r.lower_bound, -bound)
            continue
        src = gfmodel.reactions.get_by_id(rid)
        r = src.copy()
        r.bounds = (0.0, bound) if d == ">" else (-bound, 0.0)
        new.append(r)
    if new:
        model.add_reactions(new)


def atp_safe_filter(model, gfmodel, items, baseline, accepted=None, log_rows=None, depth=0, growth_media=None):
    """Recursive bisection. Returns (accepted_items, rejected_items)."""
    accepted = list(accepted or [])
    if not items:
        return [], []
    with model:
        _add_candidates(model, gfmodel, accepted + list(items))
        prof = atp_profile(model, growth_media=growth_media)
    bad = atp_violations(prof, baseline)
    if log_rows is not None:
        log_rows.append({"depth": depth, "n_tested": len(items), "n_base_accepted": len(accepted),
                         "violations": json.dumps({k: [round(a, 4), b] for k, (a, b) in bad.items()}),
                         "items": ";".join(f"{i[0]}{i[1]}" for i in items[:12]) + (" ..." if len(items) > 12 else "")})
    if not bad:
        return list(items), []
    if len(items) == 1:
        return [], list(items)
    mid = len(items) // 2
    acc_a, rej_a = atp_safe_filter(model, gfmodel, items[:mid], baseline, accepted, log_rows, depth + 1, growth_media)
    acc_b, rej_b = atp_safe_filter(model, gfmodel, items[mid:], baseline, accepted + acc_a, log_rows, depth + 1,
                                   growth_media)
    return acc_a + acc_b, rej_a + rej_b


# ---------------------------------------------------------------------------------------
# MSGapfill wrapper
# ---------------------------------------------------------------------------------------
def make_gapfiller(model, tpl, blacklist, target="bio1", minimum_obj=0.1, allow_reversals=False):
    from modelseedpy.core.msgapfill import MSGapfill
    t0 = time.time()
    gf = MSGapfill(model, default_gapfill_templates=[tpl], blacklist=sorted(blacklist), default_target=target,
                   minimum_obj=minimum_obj, default_excretion=1000, default_uptake=0)
    pkg = gf.gfpkgmgr.getpkg("GapfillingPkg")
    reverted = []
    if not allow_reversals:
        for rid, pen in list(pkg.base_gapfilling_penalties.items()):
            if pen.get("reversed") and rid in model.reactions:
                gf.gfmodel.reactions.get_by_id(rid).bounds = model.reactions.get_by_id(rid).bounds
                del pkg.base_gapfilling_penalties[rid]
                reverted.append(rid)
        pkg.compute_gapfilling_penalties()
        pkg.build_gapfilling_objective_function()
    n_cand = len(pkg.base_gapfilling_penalties)
    log.info("MSGapfill built in %.1fs: %d gapfill-model reactions, %d candidates, %d re-openings reverted",
             time.time() - t0, len(gf.gfmodel.reactions), n_cand, len(reverted))
    return gf, {"build_s": round(time.time() - t0, 1), "gf_model_reactions": len(gf.gfmodel.reactions),
                "candidates": n_cand, "reopenings_reverted": len(reverted)}


def gapfill_ceiling(gf, media, target="bio1"):
    """Max target flux with the whole (filtered) database available."""
    pkg = gf.gfpkgmgr.getpkg("GapfillingPkg")
    pkg.set_base_objective(target, None)
    pkg.set_media(media)
    with gf.gfmodel:
        gf.gfmodel.objective = gf.gfmodel.reactions.get_by_id(target)
        sol = gf.gfmodel.optimize()
    return sol.status, (sol.objective_value if sol.status == "optimal" else None)


def solution_items(sol):
    items = [(rid, d, "new") for rid, d in sorted(sol.get("new", {}).items())]
    items += [(rid, d, "reversed") for rid, d in sorted(sol.get("reversed", {}).items())]
    return items


def block_in_gfmodel(gf, items):
    pkg = gf.gfpkgmgr.getpkg("GapfillingPkg")
    for rid, d, _k in items:
        r = gf.gfmodel.reactions.get_by_id(rid)
        if d == ">":
            r.upper_bound = 0
            pkg.base_gapfilling_penalties.get(rid, {}).pop("forward", None)
        else:
            r.lower_bound = 0
            pkg.base_gapfilling_penalties.get(rid, {}).pop("reverse", None)
    pkg.compute_gapfilling_penalties()
    pkg.build_gapfilling_objective_function()


def atp_safe_gapfill(model, gf, media, baseline, target="bio1", minimum_obj=0.1, max_rounds=8,
                     binary_check=True, protected_ids=(), growth_media=None):
    """Iterate MSGapfill + ATP-safe bisection. Does NOT modify `model`; returns a dict with the
    accepted solution items, every rejection and per-round logs."""
    rounds, rejected_all, bis_log = [], [], []
    accepted = None
    for rnd in range(1, max_rounds + 1):
        t0 = time.time()
        sol = gf.run_gapfilling(media, target, minimum_obj=minimum_obj, binary_check=binary_check, prefilter=False)
        if sol is None:
            rounds.append({"round": rnd, "status": "no_solution", "seconds": round(time.time() - t0, 1)})
            break
        items = solution_items(sol)
        # belt and braces: never re-open a curated / protected reaction
        prot = [i for i in items if i[2] == "reversed" and i[0] in protected_ids]
        acc, rej = atp_safe_filter(model, gf.gfmodel, [i for i in items if i not in prot], baseline,
                                   log_rows=bis_log, growth_media=growth_media)
        rej = rej + prot
        rounds.append({"round": rnd, "status": "solution", "n_items": len(items),
                       "n_new": sum(1 for i in items if i[2] == "new"),
                       "n_reversed": sum(1 for i in items if i[2] == "reversed"),
                       "n_rejected": len(rej), "rejected": ";".join(f"{i[0]}{i[1]}" for i in rej),
                       "seconds": round(time.time() - t0, 1)})
        log.info("gapfill round %d: %d items, %d rejected (%.1fs)", rnd, len(items), len(rej), time.time() - t0)
        if not rej:
            accepted = acc
            break
        for i in rej:
            rejected_all.append({"round": rnd, "reaction": i[0], "direction": i[1], "kind": i[2],
                                 "name": gf.gfmodel.reactions.get_by_id(i[0]).name,
                                 "equation": gf.gfmodel.reactions.get_by_id(i[0]).build_reaction_string()})
        block_in_gfmodel(gf, rej)
    return {"accepted": accepted, "rounds": rounds, "rejected": rejected_all, "bisection_log": bis_log}


def integrate(model, gfmodel, items, bound=1000.0, tag="gapfill"):
    """Add accepted items permanently (direction-restricted, as KBase does)."""
    rows = []
    for rid, d, kind in items:
        if rid in model.reactions:
            r = model.reactions.get_by_id(rid)
            before = r.bounds
            if d == ">":
                r.upper_bound = bound
            else:
                r.lower_bound = -bound
        else:
            src = gfmodel.reactions.get_by_id(rid)
            r = src.copy()
            r.bounds = (0.0, bound) if d == ">" else (-bound, 0.0)
            model.add_reactions([r])
            before = None
        r.notes.update({"gapfilled": tag, "gf_direction": d, "gf_kind": kind})
        comps = sorted({m.compartment for m in r.metabolites})
        rows.append({"reaction": rid, "kind": kind, "direction": d, "name": r.name,
                     "seed_id": r.annotation.get("seed.reaction", rid.rsplit("_", 1)[0]),
                     "compartments": ",".join(comps), "bounds": str(r.bounds), "bounds_before": str(before),
                     "equation": r.build_reaction_string(),
                     "equation_names": r.build_reaction_string(use_metabolite_names=True)[:300]})
    return rows
