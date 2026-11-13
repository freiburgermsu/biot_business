"""cc_gapfill.py - ATP-safe local gapfill of the C. churrovis model (stage c of cc_chain.py).

Pool: NewKBaseModelTemplates/Fungi 12998/5/7 (cache/12998_5_7.json) through ModelSEEDpy MSGapfill.
READ-ONLY with respect to KBase.

What differs from round 1 (gapfill_cc.py):
  * medium MaltExtract_anaerobic_gapfill (vitamins/trace organics opened to 1; media component);
  * gapfill can only ADD reactions: MSGapfill re-opens every blocked/irreversible model reaction whose
    template counterpart has GapfillDirection '=' (round 1's 'rxn00953_c0 reversed' was this); those
    re-openings are reverted in the gapfilling model (same idea as extracellular_gapfill_pc, own code);
  * blacklist adds ModelSEED-obsolete ids, DB/template element-imbalanced reactions, the
    electron-creating ATP->dGDP mis-mappings rxn38902/rxn38903, and every curated (blocked or module)
    reaction id;
  * candidate directions that contradict the ModelSEED DB '>'/'<' (orientation-checked) are removed
    from the gapfilling model (round 1 added rxn02948 and rxn02743 against the DB direction - the
    reversed meta-cleavage NAD route - and rxn09532 against its DB direction);
  * ATP-safe accept/reject: every solution is tested (anaerobic ATP matrix, ATP/GTP/PPi from nothing in
    every compartment, electron creation, growth without carbon); offending reactions are isolated by
    bisection, removed from the gapfilling model, and gapfill is re-run.
"""
import os
import re
import sys
import json
import time

import cobra

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402
import cc_audits as ca  # noqa: E402

TEMPLATE_JSON = os.path.join(hy.ROOT, "cache", "12998_5_7.json")
DMS_JSON = os.path.join(hy.PIPE, "cazyme_gating", "cache", "dms_2959_59_2.json")
O2 = "cpd00007"
CYTC = {"cpd00109", "cpd00110"}
QUIN = set(bt.ETC_QUINONES) | {"cpd15499", "cpd15500", "cpd15352", "cpd15353", "cpd11451", "cpd15560", "cpd15561"}
ELECTRON_CREATING = {"rxn38902": "ChlamyCyc NTPase mis-mapping H2O + dGTP <= ADP + Pi (ADP/dGDP isomer swap)",
                     "rxn38903": "ChlamyCyc NTPase mis-mapping ATP + H2O -> dGDP + Pi (creates electrons via RNR; round-1 review)"}
PSEUDO_TOKENS = {"rxn13782": "protein token", "rxn13783": "DNA token", "rxn13784": "RNA token"}


def load_template():
    from modelseedpy.core.mstemplate import MSTemplateBuilder
    data = json.load(open(TEMPLATE_JSON))["data"]
    return MSTemplateBuilder.from_dict(data).build(), data


def _formula_counts(f):
    if not f or "*" in f:
        return None
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out


def _template_imbalance(r, cpd_formula):
    tot = {}
    for x in r["templateReactionReagents"]:
        cpd = x["templatecompcompound_ref"].split("/")[-1].rsplit("_", 1)[0]
        fc = _formula_counts(cpd_formula.get(cpd, ""))
        if fc is None:
            return None
        for k, v in fc.items():
            tot[k] = tot.get(k, 0) + x["coefficient"] * v
    return {k: round(v, 4) for k, v in tot.items() if abs(v) > 1e-6 and (k != "H" or abs(v) >= 2 - 1e-9)}


def build_blacklist(tpl_data, model):
    """Rows (reference_id, template_id, reason). Returns (sorted ids, rows)."""
    rxn_db, _ = hy.load_msdb()
    cpd_formula = {c["id"]: c.get("formula", "") for c in tpl_data["compounds"]}
    rows = {}
    tpl_ids = {r["id"].rsplit("_", 1)[0] for r in tpl_data["reactions"]}

    def add(ref, tid, reason, name=""):
        rows.setdefault(ref, {"reference_id": ref, "template_id": tid, "reasons": [], "name": name[:80]})
        if reason not in rows[ref]["reasons"]:
            rows[ref]["reasons"].append(reason)

    for r in tpl_data["reactions"]:
        tid = r["id"]
        ref = tid.rsplit("_", 1)[0]
        reag = {}
        for x in r["templateReactionReagents"]:
            cc = x["templatecompcompound_ref"].split("/")[-1]
            reag[cc] = reag.get(cc, 0) + x["coefficient"]
        bases = {k.rsplit("_", 1)[0] for k in reag}
        if O2 in bases:
            add(ref, tid, "O2-dependent (contains O2)", r["name"])
        if bases & QUIN:
            add(ref, tid, "respiratory quinone", r["name"])
        if bases & CYTC:
            add(ref, tid, "cytochrome c", r["name"])
        hcomps = {k.rsplit("_", 1)[1] for k in reag if k.startswith("cpd00067_")}
        if {"cpd00002", "cpd00008", "cpd00009"} <= bases and len(hcomps) >= 2:
            add(ref, tid, "H+-coupled ATP synthase/ATPase", r["name"])
        if ref in bt.BACTERIAL_ETC_BASE:
            add(ref, tid, "bacterial ETC id (synthesis.md step 3)", r["name"])
        if ref in ELECTRON_CREATING:
            add(ref, tid, "electron-creating mis-mapping: " + ELECTRON_CREATING[ref], r["name"])
        db = rxn_db.get(ref)
        if db is not None:
            if db["is_obsolete"] == "1":
                # blacklisted only when a non-obsolete linked reaction is itself in the template (gapfill can
                # use the current id instead); otherwise the obsolete id is the template's ONLY route (e.g. the
                # Co2+/Cl- diffusion and lysine/H+ symport ids) and stays allowed, flagged in the evidence table
                linked = [x for x in (db.get("linked_reaction") or "").split(";") if x]
                if any(rxn_db.get(x, {}).get("is_obsolete") == "0" and x in tpl_ids for x in linked):
                    add(ref, tid, "obsolete in ModelSEED DB (non-obsolete linked reaction is in the template)", r["name"])
            st = db.get("status", "")
            segs = st.split("MI:")[1].split("|")[0].split("/") if "MI:" in st else []
            # H-only imbalances are protonation bookkeeping; imbalances that involve R are polymer
            # bookkeeping (e.g. glycogen branching rxn09399, the only glycogen route) - neither is blacklisted
            # an H imbalance of >= 2 is not a protonation difference but a missing/extra hydride pair, i.e.
            # electrons created or destroyed (round-1 review: template rxf00009 H -4, NADPH used as oxidant)
            h_big = any(sg.startswith("H:") and abs(float(sg[2:])) >= 2 for sg in segs)
            if segs and not any(sg.startswith("R:") for sg in segs) and (h_big or any(not sg.startswith("H:") for sg in segs)):
                add(ref, tid, f"ModelSEED DB mass imbalance ({st[:40]})", r["name"])
        else:
            el = _template_imbalance(r, cpd_formula)
            if el is None:
                add(ref, tid, "not in ModelSEED DB and a reagent has no formula", r["name"])
            elif el:
                add(ref, tid, f"not in ModelSEED DB; template formulas unbalanced {el} (non-H, or H >= 2 = electrons)", r["name"])
    for ref, why in ELECTRON_CREATING.items():
        add(ref, "", "electron-creating mis-mapping: " + why)
    for b in bt.BACTERIAL_ETC_BASE:
        add(b, "", "bacterial ETC id (synthesis.md step 3)")
    # curated ids: S1 blocks, module reactions and every cc_chain edit (never re-added/re-opened)
    for rx in sorted(model.reactions, key=lambda x: x.id):
        if any(k in rx.notes for k in ("hydrogenosome_block", "hydrogenosome_role", "cc_chain")):
            base = rx.id.rsplit("_", 1)[0]
            if base.startswith("rxn"):
                add(base, "", "curated in hydrogenosome_cc (blocked, module or cc_chain edit)", rx.name)
    out = []
    for ref in sorted(rows):
        r = rows[ref]
        out.append({"reference_id": ref, "template_id": r["template_id"], "reason": "; ".join(r["reasons"]),
                    "name": r["name"]})
    return sorted(rows), out


# ------------------------------------------------------------------------------------------
# gapfiller construction
# ------------------------------------------------------------------------------------------
def _orientation_vs_db(rxn, db_stoich):
    """+1 / -1 / 0. Compartment index 0 = c0 if present else the first compartment."""
    cmps = sorted({m.compartment for m in rxn.metabolites})
    primary = "c0" if "c0" in cmps else cmps[0]
    others = [c for c in cmps if c != primary]
    idx_map = {0: primary}
    for i, c in enumerate(others, start=1):
        idx_map[i] = c
    mk = {m.id: c for m, c in rxn.metabolites.items() if bt.base_id(m) != bt.HPLUS}
    dk = {}
    for coef, cpd, idx in db_stoich:
        if cpd == bt.HPLUS:
            continue
        if idx not in idx_map:
            return 0
        dk[f"{cpd}_{idx_map[idx]}"] = dk.get(f"{cpd}_{idx_map[idx]}", 0) + coef
    if set(mk) != set(dk) or not mk:
        return 0
    votes = {1 if (mk[k] > 0) == (dk[k] > 0) else -1 for k in mk}
    return votes.pop() if len(votes) == 1 else 0


def db_direction(rxn):
    """Allowed direction of a model/gfmodel reaction according to the ModelSEED DB: '>', '<', '=' or
    '' (unknown / orientation undetermined)."""
    base = rxn.id.rsplit("_", 1)[0]
    rxn_db, _ = hy.load_msdb()
    rec = rxn_db.get(base)
    if not rec or rec["reversibility"] not in (">", "<"):
        return "=" if rec and rec["reversibility"] == "=" else ""
    try:
        st = hy.db_stoich(base)
    except Exception:
        return ""
    o = _orientation_vs_db(rxn, st)
    if o == 0:
        return ""
    d = rec["reversibility"]
    return d if o == 1 else {">": "<", "<": ">"}[d]


def make_gapfiller(model, tpl, blacklist, target, minimum_obj, db_direction_filter=True):
    from modelseedpy.core.msgapfill import MSGapfill
    t0 = time.time()
    gf = MSGapfill(model, default_gapfill_templates=[tpl], blacklist=sorted(blacklist), default_target=target,
                   minimum_obj=minimum_obj, default_excretion=100, default_uptake=0)
    ca.set_deterministic(gf.gfmodel)
    pkg = gf.gfpkgmgr.getpkg("GapfillingPkg")
    reverted, db_restricted = [], []
    for rid in sorted(pkg.base_gapfilling_penalties):
        pen = pkg.base_gapfilling_penalties[rid]
        if pen.get("reversed") and rid in model.reactions:
            # undo MSGapfill's re-opening of curated/irreversible model reactions
            gf.gfmodel.reactions.get_by_id(rid).bounds = model.reactions.get_by_id(rid).bounds
            del pkg.base_gapfilling_penalties[rid]
            reverted.append(rid)
            continue
        if db_direction_filter and pen.get("added") and rid in gf.gfmodel.reactions and not rid.startswith(("EX_", "DM_")):
            r = gf.gfmodel.reactions.get_by_id(rid)
            d = db_direction(r)
            if d == ">" and "reverse" in pen:
                r.lower_bound = 0
                del pen["reverse"]
                db_restricted.append(f"{rid}>")
            elif d == "<" and "forward" in pen:
                r.upper_bound = 0
                del pen["forward"]
                db_restricted.append(f"{rid}<")
    import cc_curation
    polymer_log = cc_curation.apply_polymer_repairs(gf.gfmodel, stage="C_gapfill_pool")
    pkg.compute_gapfilling_penalties()
    pkg.build_gapfilling_objective_function()
    info = {"polymer_repairs_in_pool": ";".join(x["id"] for x in polymer_log), "build_s": round(time.time() - t0, 1), "gf_model_reactions": len(gf.gfmodel.reactions),
            "candidates": len(pkg.base_gapfilling_penalties), "reopenings_reverted": len(reverted),
            "reopenings_reverted_ids": ";".join(reverted), "db_direction_restricted": len(db_restricted)}
    return gf, info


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


def _add_items(model, gfmodel, items, bound=1000.0):
    new = []
    for rid, d, _k in items:
        if rid in model.reactions:
            r = model.reactions.get_by_id(rid)
            if d == ">":
                r.upper_bound = max(r.upper_bound, bound)
            else:
                r.lower_bound = min(r.lower_bound, -bound)
            continue
        r = gfmodel.reactions.get_by_id(rid).copy()
        r.bounds = (0.0, bound) if d == ">" else (-bound, 0.0)
        new.append(r)
    if new:
        model.add_reactions(new)


# ------------------------------------------------------------------------------------------
# ATP-safe acceptance
# ------------------------------------------------------------------------------------------
def safety_profile(model, target):
    """Fast acceptance profile (H+ open, anaerobic compartment audit)."""
    out = {}
    for cond, carbon, aer in ca.ANAEROBIC_MATRIX:
        r = bt.atp_yield(model, carbon, aer, pfba=False)
        y = r.get("yield_")
        out[f"ATP_{cond}"] = float("nan") if y is None else float(y)
    for a in ca.audit_compartments(model, h_modes=(True,), aerobic_modes=(False,), route=False):
        k = f"{a['kind']}_from_nothing_max"
        out[k] = max(out.get(k, 0.0), a["max_flux_no_carbon"])
    ec = ca.electron_creation(model)
    out["reduced_product_no_carbon_max"] = max(ec.values()) if ec else 0.0
    out["growth_without_carbon"] = ca.growth_without_carbon(model, target)
    return out


def violations(prof, baseline, tol=1e-6):
    bad = {}
    for k, v in prof.items():
        if v != v:
            continue
        # ATP yields may not exceed the pre-gapfill baseline (glucose 4, no carbon 0, acetate 0); every
        # from-nothing / electron-creation / carbon-free-growth test must stay 0
        cap = baseline.get(k, 0.0) if k.startswith("ATP_") else 0.0
        cap = 0.0 if cap != cap else cap
        if v > cap + tol:
            bad[k] = (round(v, 6), cap)
    return bad


def atp_safe_filter(model, gfmodel, items, baseline, target, accepted=None, log_rows=None, depth=0):
    accepted = list(accepted or [])
    if not items:
        return [], []
    with model:
        _add_items(model, gfmodel, accepted + list(items))
        prof = safety_profile(model, target)
    bad = violations(prof, baseline)
    if log_rows is not None:
        log_rows.append({"depth": depth, "n_tested": len(items), "n_base_accepted": len(accepted),
                         "violations": json.dumps(bad, sort_keys=True),
                         "items": ";".join(f"{i[0]}{i[1]}" for i in items[:12]) + (" ..." if len(items) > 12 else "")})
    if not bad:
        return list(items), []
    if len(items) == 1:
        return [], list(items)
    mid = len(items) // 2
    a1, r1 = atp_safe_filter(model, gfmodel, items[:mid], baseline, target, accepted, log_rows, depth + 1)
    a2, r2 = atp_safe_filter(model, gfmodel, items[mid:], baseline, target, accepted + a1, log_rows, depth + 1)
    return a1 + a2, r1 + r2


def atp_safe_gapfill(model, gf, msmedia, baseline, target, minimum_obj, max_rounds=8):
    rounds, rejected_all, bis = [], [], []
    accepted = None
    for rnd in range(1, max_rounds + 1):
        t0 = time.time()
        sol = gf.run_gapfilling(msmedia, target, minimum_obj=minimum_obj, binary_check=False, prefilter=False)
        if sol is None:
            rounds.append({"round": rnd, "status": "no_solution", "seconds": round(time.time() - t0, 1)})
            break
        items = solution_items(sol)
        acc, rej = atp_safe_filter(model, gf.gfmodel, items, baseline, target, log_rows=bis)
        rounds.append({"round": rnd, "status": "solution", "n_items": len(items),
                       "n_new": sum(1 for i in items if i[2] == "new"),
                       "n_reversed": sum(1 for i in items if i[2] == "reversed"), "n_rejected": len(rej),
                       "rejected": ";".join(f"{i[0]}{i[1]}" for i in rej), "seconds": round(time.time() - t0, 1)})
        if not rej:
            accepted = acc
            break
        for i in rej:
            r = gf.gfmodel.reactions.get_by_id(i[0])
            rejected_all.append({"round": rnd, "reaction": i[0], "direction": i[1], "kind": i[2], "name": r.name,
                                 "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
        block_in_gfmodel(gf, rej)
    return {"accepted": accepted, "rounds": rounds, "rejected": rejected_all, "bisection_log": bis}


# ------------------------------------------------------------------------------------------
# integration + evidence class
# ------------------------------------------------------------------------------------------
_EC_INDEX = {}


def _ec_gene_index():
    """EC number -> sorted Caecom1 genes whose domain description (CDD/Pfam/TIGR) quotes that EC."""
    if _EC_INDEX:
        return _EC_INDEX
    desc = json.load(open(DMS_JSON))["domain_accession_to_description"]
    data = json.load(open(hy.DOMAIN_ANNOTATION))["data"]
    for _c, feats in data.items():
        for gid, _s, _e, _d, doms in feats:
            for d in doms:
                for ec in re.findall(r"EC[ :]*(\d+\.\d+\.\d+\.\d+)", desc.get(d, "")):
                    _EC_INDEX.setdefault(ec, set()).add(gid)
    return _EC_INDEX


def evidence_class(rxn, tpl_types, model_before):
    base = rxn.id.rsplit("_", 1)[0]
    cmps = sorted({m.compartment for m in rxn.metabolites})
    rxn_db, _ = hy.load_msdb()
    ecs = [e for e in (rxn_db.get(base, {}).get("ec_numbers", "") or "").split("|") if e]
    idx = _ec_gene_index()
    ec_genes = sorted({g for e in ecs for g in idx.get(e, ())}, key=hy._gkey)
    if rxn.id.startswith("EX_"):
        cls = "exchange (medium compound with no e0 exchange in the draft)"
    elif base in PSEUDO_TOKENS:
        cls = f"template_pseudo_token ({PSEUDO_TOKENS[base]})"
    elif len(cmps) > 1:
        cls = "transporter_no_gene"
    elif tpl_types.get(base) == "spontaneous":
        cls = "spontaneous (template)"
    elif ec_genes:
        cls = "domain_EC_match (a Caecom1 gene carries a domain whose description quotes this EC; not a GPR)"
    else:
        cls = "enzymatic_no_gene_evidence"
    return cls, ";".join(ecs), " or ".join(ec_genes[:12]) + (" ..." if len(ec_genes) > 12 else "")


def integrate(model, gfmodel, items, tpl_types, tag, bound=1000.0):
    rows = []
    for rid, d, kind in items:
        before = None
        if rid in model.reactions:
            r = model.reactions.get_by_id(rid)
            before = r.bounds
            if d == ">":
                r.upper_bound = bound
            else:
                r.lower_bound = -bound
        else:
            r = gfmodel.reactions.get_by_id(rid).copy()
            r.bounds = (0.0, bound) if d == ">" else (-bound, 0.0)
            model.add_reactions([r])
            r = model.reactions.get_by_id(rid)
        cls, ecs, ec_genes = evidence_class(r, tpl_types, model)
        r.notes.update({"gapfill": f"{kind} {d} ({tag})", "gpr_status": "gapfilled_no_gene", "gapfill_evidence_class": cls})
        rxn_db, _ = hy.load_msdb()
        base = rid.rsplit("_", 1)[0]
        obs = rxn_db.get(base, {}).get("is_obsolete", "") == "1"
        rows.append({"reaction": rid, "kind": kind, "direction": d, "evidence_class": cls, "ec": ecs,
                     "db_is_obsolete": obs, "db_linked_reaction": rxn_db.get(base, {}).get("linked_reaction", "") if obs else "",
                     "domain_EC_genes(not used as GPR)": ec_genes, "template_type": tpl_types.get(base, ""),
                     "db_reversibility": rxn_db.get(base, {}).get("reversibility", ""),
                     "db_direction_oriented": db_direction(r), "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "compartments": ",".join(sorted({m.compartment for m in r.metabolites})),
                     "name": (r.name or "")[:80], "equation": r.build_reaction_string(use_metabolite_names=True)[:220]})
    return rows
