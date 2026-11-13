"""cc_chain.py - C. churrovis sequential fix chain (round 2), run AFTER build_cc_model.py.

  (a) AUDIT       high-energy phosphate (ATP, GTP, PPi) from nothing in EVERY compartment, H+ exchange
                  open/closed, O2 closed/offered, on the pinned atp_harness base, the round-1 models and
                  the current build; evidence-based blocks (cc_curation.AUDIT_FIXES).
  (b) DIRECTIONS  PEPCK / PFOR / PFL excluded from the CFCMM direction layer; ATP-PEPCK blocked (no
                  gene), GTP-PEPCK reversible; pyruvate-kinase gap evidence; rebuild-path check.
  (c) GAPFILL     once, on MaltExtract_anaerobic_gapfill, ATP-safe (cc_gapfill), both biomass variants.
  (d) ACCEPTANCE  audits on the final models (compartments, electron creation, carbon-free growth,
                  ATP-per-carbon scan, carbon balance, glucose ATP yield, product spectrum).
  (e) SCENARIOS   MaltExtract_anaerobic (simulation medium) blank / +dextrin layer / +cellulose with
                  the cellulosome-gated CAZyme GPRs (cc_cazy).
The anaerobic ATP matrix (plus the audit maxima) is re-run after every step -> results/CC_stage_table.tsv.

usage: ~/Documents/py_venv/bin/python cc_chain.py [--min-obj 0.01] [--repeat-gapfill] [--skip-rebuild-check]
READ-ONLY with respect to KBase.
"""
import os
import sys
import json
import time
import shutil
import argparse
import logging
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
warnings.filterwarnings("ignore")

import cobra  # noqa: E402
import pandas as pd  # noqa: E402
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402
import build_cc_model as bm  # noqa: E402
import cc_audits as ca  # noqa: E402
import cc_curation as cc  # noqa: E402
import cc_gapfill as cg  # noqa: E402
import cc_cazy as cz  # noqa: E402

RES = os.path.join(hy.ROOT, "results")
CACHE = os.path.join(hy.ROOT, "cache")
PINNED = os.path.join(CACHE, "Caesom1_curated.pinned.json")
UPSTREAM = os.path.join(hy.PIPE, "atp_harness", "results", "Caesom1_curated.json")
ROUND1 = os.path.join(CACHE, "round1_models")
BUILD = os.path.join(RES, "Caecom1_hydrogenosome.json")
VARIANTS = ("bio1_nosterol", "bio1_ergosterol")
ERGOSTEROL_SUPPLEMENT = {"cpd01170": (-1.0, 1000)}   # NOT in the malt-extract profile (assumption)
VITAMINS = {"cpd00305": "thiamin", "cpd00220": "riboflavin", "cpd00218": "niacin", "cpd00644": "pantothenate",
            "cpd00263": "pyridoxol", "cpd00104": "biotin", "cpd00393": "folate", "cpd00121": "myo-inositol",
            "cpd00098": "choline"}
KNOWN_PRODUCTS = {  # anaerobic gut fungi (synthesis.md step 10; background knowledge, not measured for C. churrovis here)
    "H2": "yes", "formate": "yes (major in Neocallimastigomycota)", "acetate": "yes", "ethanol": "yes",
    "D-lactate": "yes (D-isomer)", "L-lactate": "not expected (D-LDH genes)", "succinate": "yes (minor)", "CO2": "yes"}

stage_rows, audit_rows = [], []


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def media(name, variant):
    m = bm.load_media_bounds(name)
    if variant == "bio1_ergosterol":
        m.update(ERGOSTEROL_SUPPLEMENT)
    return m


def growth(model, medium, target):
    v = bm.growth(model, medium, target)
    return 0.0 if v != v else round(float(v), 6)


def record(model, label, note="", full=True):
    t0 = time.time()
    row, aud = ca.stage_row(model, label, full=full)
    for a in aud:
        if a["artifact"]:
            _, a["route_pFBA"] = ca.phosphate_from_nothing(model, a["kind"], a["compartment"], a["H_exchange_open"],
                                                           a["O2_offered"], route=True)
        a["stage"] = label
    audit_rows.extend(aud)
    for v in VARIANTS:
        if v in model.reactions:
            row[f"growth_{v}_MaltExtract_anaerobic"] = growth(model, media("MaltExtract_anaerobic", v), v)
            row[f"growth_{v}_MaltExtract_anaerobic_gapfill"] = growth(model, media("MaltExtract_anaerobic_gapfill", v), v)
            row[f"C_created_{v}_max_growth_gapfill_medium"] = round(sum(
                x["C_created"] for x in carbon_unbalanced_flux(model, media("MaltExtract_anaerobic_gapfill", v), v)), 5)
    row["note"] = note
    stage_rows.append(row)
    bt.write_tsv(stage_rows, os.path.join(RES, "CC_stage_table.tsv"))
    log(f"[stage] {label}: glc_an={row['ATP_glucose_anaerobic']} noC={row['ATP_no_carbon_anaerobic']} "
        f"ATP0={row['max_ATP_from_nothing_any_compartment']} GTP0={row['max_GTP_from_nothing_any_compartment']} "
        f"PPi0={row['max_PPi_from_nothing_any_compartment']} e-={row['max_reduced_product_no_carbon_10ATP']} ({time.time() - t0:.0f}s)")
    return row


def pin_base(repin=False):
    os.makedirs(CACHE, exist_ok=True)
    if repin or not os.path.exists(PINNED):
        shutil.copyfile(UPSTREAM, PINNED)
    return {"pinned": os.path.relpath(PINNED, hy.ROOT), "pinned_md5": ca.md5(PINNED),
            "upstream": os.path.relpath(UPSTREAM, hy.ROOT),
            "upstream_md5_now": ca.md5(UPSTREAM) if os.path.exists(UPSTREAM) else None}


# ------------------------------------------------------------------------------------------
# (b) helpers
# ------------------------------------------------------------------------------------------
def pepck_sensitivity(model):
    rows = []
    cases = {"as_curated(GTP-PEPCK reversible, ATP-PEPCK blocked)": {},
             "GTP-PEPCK carboxylating only": {"rxn00305_c0": (-1000, 0)},
             "GTP-PEPCK gluconeogenic only (CFCMM-style)": {"rxn00305_c0": (0, 1000)},
             "both PEPCK off": {"rxn00305_c0": (0, 0), "rxn00247_c0": (0, 0)},
             "ATP-PEPCK re-opened (round-1 state)": {"rxn00247_c0": (-1000, 1000)},
             "NDK rxn00237_c0 off": {"rxn00237_c0": (0, 0)},
             "bifurcating hydrogenase off": {"rxn16350_m0": (0, 0)}}
    for name, b in cases.items():
        with model:
            for rid, bb in b.items():
                if rid in model.reactions:
                    model.reactions.get_by_id(rid).bounds = bb
            s, _ = hy.product_profile(model, bt.GLUCOSE, aerobic=False, kos=(), fractions=())
        rows.append({"case": name, "bounds": json.dumps({k: list(v) for k, v in b.items()}),
                     "ATP_per_glucose_anaerobic": s.get("ATP_per_carbon"), "status": s.get("status"),
                     **{k: v for k, v in s.items() if k.startswith("pFBA_")}})
    return rows


def rebuild_path_check(model_b):
    """Raw draft 255060/34/1 (atp_harness cache) with copies of the gut-fungal reactions injected as
    reversible draft reactions: plain bt.restore_directions vs cc.restore_directions_cc."""
    ids = ["rxn00247_c0", "rxn00305_c0", "rxn05938_m0", "rxn00157_m0"]
    out = []
    cf = bt.load_kbase_model("251530/2/2")
    cfd = bt.cfcmm_directions(cf)
    tpl = bt.load_template_directions()
    res = {}
    for mode in ("plain_restore_directions", "restore_directions_cc"):
        raw = bt.load_kbase_model("255060/34/1")
        for rid in ids:
            if rid not in raw.reactions:
                r = model_b.reactions.get_by_id(rid).copy()
                r.bounds = (-1000, 1000)
                raw.add_reactions([r])
        if mode == "plain_restore_directions":
            rlog = bt.restore_directions(raw, cfcmm=cfd, template=tpl)
        else:
            rlog, _dlog, _excl = cc.restore_directions_cc(raw, cfcmm=cfd, template=tpl)
        rules = {x["reaction"]: x["rule"] for x in rlog}
        res[mode] = {rid: (raw.reactions.get_by_id(rid).bounds, rules.get(rid, "")) for rid in ids + ["rxn34265_c0", "rxn00147_c0"]
                     if rid in raw.reactions}
    for rid in sorted(res["plain_restore_directions"]):
        p, q = res["plain_restore_directions"][rid], res["restore_directions_cc"][rid]
        out.append({"reaction": rid, "plain_bounds": str(p[0]), "plain_rule": p[1], "cc_bounds": str(q[0]), "cc_rule": q[1]})
    return out


# ------------------------------------------------------------------------------------------
# (c) gapfill
# ------------------------------------------------------------------------------------------
def prepare_for_gapfill(m, target, medium):
    for r in m.boundary:
        if not r.id.startswith("EX_") and r.id != "SK_cpd11416_c0":
            r.bounds = (0, 0)
    for r in m.reactions:
        if r.id.startswith("bio") and r.id != target:
            r.bounds = (0, 0)
    bm.apply_growth_media(m, medium)
    m.objective = target


def run_gapfill(model_b, tpl, tpl_types, blacklist, target, min_obj, tag):
    from modelseedpy.core.msmedia import MSMedia
    med = media("MaltExtract_anaerobic_gapfill", target)
    mg = ca.canonical(model_b)
    prepare_for_gapfill(mg, target, med)
    g0 = mg.slim_optimize(error_value=float("nan"))
    msmedia = MSMedia.from_dict({k: tuple(v) for k, v in sorted(med.items())})
    msmedia.id = msmedia.name = "MaltExtract_anaerobic_gapfill" + ("+ergosterol" if target == "bio1_ergosterol" else "")
    t0 = time.time()
    gf, info = cg.make_gapfiller(mg, tpl, blacklist, target, min_obj)
    filt = ca.canonical(model_b)
    baseline = cg.safety_profile(filt, target)
    res = cg.atp_safe_gapfill(filt, gf, msmedia, baseline, target, min_obj)
    final = ca.canonical(model_b)
    rows = []
    if res["accepted"] is not None:
        rows = cg.integrate(final, gf.gfmodel, res["accepted"], tpl_types, tag)
        info["polymer_repairs_after_integration"] = len(cc.apply_polymer_repairs(final, stage="C_integrate"))
    info.update({"biomass": target, "medium": msmedia.id, "growth_before_on_gapfill_medium": g0,
                 "seconds": round(time.time() - t0, 1), "baseline": json.dumps(baseline, sort_keys=True),
                 "status": "solved" if res["accepted"] is not None else "no_accepted_solution",
                 "n_added": len(rows), "n_rounds": len(res["rounds"]), "n_rejected": len(res["rejected"])})
    return final, rows, info, res


def round1_db_direction_check():
    rows = []
    for v in VARIANTS:
        p = os.path.join(ROUND1, f"Caecom1_hydrogenosome_gapfilled_{v}.json")
        # [run_all rerun] the round-1 gapfill lists are pinned next to the round-1 models (cache/round1_models);
        # results/G_* is a round-1 record that nothing regenerates any more (gapfill_cc.py is superseded)
        t = os.path.join(ROUND1, f"G_{v}_gapfilled_reactions.tsv")
        if not os.path.exists(t):
            t = os.path.join(RES, f"G_{v}_gapfilled_reactions.tsv")
        if not (os.path.exists(p) and os.path.exists(t)):
            continue
        g = cobra.io.load_json_model(p)
        for x in pd.read_csv(t, sep="\t").to_dict("records"):
            r = g.reactions.get_by_id(x["reaction"])
            d = cg.db_direction(r)
            rows.append({"variant": v, "reaction": x["reaction"], "kind": x["kind"], "direction_added": x["direction"],
                         "db_direction_oriented": d,
                         "contradicts_db": bool(d in (">", "<") and d != x["direction"]),
                         "name": str(x.get("name", ""))[:70]})
    return rows


# folate: EC -> pathway-SPECIFIC domain models (shared-family models such as COG0147, which also covers
# anthranilate synthase TrpE, do not count)
FOLATE_STEP_DOMAINS = {
    "3.5.4.16": ("GTP cyclohydrolase I (FolE)", ["PF01227", "TIGR00063", "cd00642"]),
    "4.1.2.25": ("dihydroneopterin aldolase (FolB)", ["PF02152", "TIGR00525", "TIGR00526"]),
    "2.7.6.3": ("HPPK (FolK)", ["PF01288", "TIGR01498"]),
    "2.5.1.15": ("dihydropteroate synthase (FolP)", ["PF00809", "TIGR01496", "cd00739"]),
    "6.3.2.12": ("dihydrofolate synthase (FolC)", ["TIGR01499"]),
    "6.3.2.17": ("folylpolyglutamate synthase (FolC)", ["TIGR01499"]),
    "1.5.1.3": ("dihydrofolate reductase", ["PF00186", "cd00209"]),
    "2.6.1.85": ("aminodeoxychorismate synthase (PabB/ABZ1)", ["TIGR00553"]),
    "4.1.3.38": ("aminodeoxychorismate lyase (PabC)", ["TIGR03461", "cd01559"]),
    "3.6.1.67": ("dihydroneopterin triphosphate pyrophosphohydrolase (FolQ)", ["TIGR02705"]),
}


def folate_completion_check(final, tpl, blacklist, target):
    """Folate uptake closed, THF demand as the target: minimal template additions (MSGapfill, same
    blacklist and DB-direction filter), then a pathway-specific domain test for every added step. The
    completion is ACCEPTED only if every step has a specific domain hit in Caecom1."""
    from modelseedpy.core.msmedia import MSMedia
    med = media("MaltExtract_anaerobic_gapfill", target)
    med["cpd00393"] = (0.0, 100.0)
    mg = ca.canonical(final)
    dm = cobra.Reaction("TEST_DM_THF_c0", lower_bound=0, upper_bound=1000)
    dm.add_metabolites({mg.metabolites.get_by_id("cpd00087_c0"): -1})
    mg.add_reactions([dm])
    prepare_for_gapfill(mg, target, med)
    mg.reactions.get_by_id(target).bounds = (0, 0)
    dm.bounds = (0, 1000)
    mg.objective = dm.id
    msm = MSMedia.from_dict({k: tuple(x) for k, x in sorted(med.items())})
    gf, _ = cg.make_gapfiller(mg, tpl, blacklist, dm.id, 0.001)
    sol = gf.run_gapfilling(msm, dm.id, minimum_obj=0.001, binary_check=True, prefilter=False)
    idx = cc._domain_hits()
    rxn_db, _ = hy.load_msdb()
    rows = []
    for rid, d, kind in (cg.solution_items(sol) if sol else []):
        r = gf.gfmodel.reactions.get_by_id(rid)
        ecs = [e for e in (rxn_db.get(rid.rsplit("_", 1)[0], {}).get("ec_numbers", "") or "").split("|") if e]
        step, genes = "", []
        for e in ecs:
            if e in FOLATE_STEP_DOMAINS:
                step, doms = FOLATE_STEP_DOMAINS[e]
                genes += [g for g, dd in idx.items() if set(dd) & set(doms)]
        rows.append({"biomass": target, "reaction": rid, "direction": d, "kind": kind, "ec": ";".join(ecs),
                     "step": step or "no pathway-specific domain model for this EC",
                     "specific_domain_genes": " or ".join(sorted(set(genes), key=hy._gkey)),
                     "gene_supported": bool(genes), "name": (r.name or "")[:70],
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    accepted = bool(rows) and all(x["gene_supported"] for x in rows)
    for x in rows:
        x["completion_accepted"] = accepted
    if not rows:
        rows.append({"biomass": target, "reaction": "", "step": "no solution (THF not producible from the template)",
                     "completion_accepted": False})
    return rows, accepted


# ------------------------------------------------------------------------------------------
# (d) acceptance helpers
# ------------------------------------------------------------------------------------------
def biomass_carbon(model, target):
    """C atoms consumed per unit biomass flux (formula-known reactants minus products; None-formula
    species counted 0 and listed)."""
    r = model.reactions.get_by_id(target)
    c, unknown = 0.0, []
    for m, coef in r.metabolites.items():
        if not m.formula or "*" in m.formula:
            unknown.append(m.id)
            continue
        c += -coef * m.elements.get("C", 0)
    return c, unknown


def growth_report(model, medium, target, label, fva_fracs=(1.0, 0.9), extra_bounds=None, report_rxns=()):
    out, frows = {"scenario": label, "biomass": target}, []
    with model:
        bm.apply_growth_media(model, medium)
        for rid, b in (extra_bounds or {}).items():
            model.reactions.get_by_id(rid).bounds = b
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        mu = model.slim_optimize(error_value=float("nan"))
        out["growth_h-1"] = 0.0 if mu != mu else round(float(mu), 6)
        if mu == mu and mu > 1e-9:
            pf = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes
            c_in, c_out, unk = 0.0, 0.0, []
            for r in model.boundary:
                v = float(pf[r.id])
                if abs(v) < 1e-9:
                    continue
                met = list(r.metabolites)[0]
                if not met.formula or "*" in met.formula:
                    unk.append(r.id)
                    continue
                n = met.elements.get("C", 0)
                c_in += -v * n if v < 0 else 0.0
                c_out += v * n if v > 0 else 0.0
            cb, cb_unknown = biomass_carbon(model, target)
            out.update({"C_uptake": round(c_in, 4), "C_secreted": round(c_out, 4), "C_to_biomass": round(mu * cb, 4),
                        "C_residual(in-out-biomass)": round(c_in - c_out - mu * cb, 4),
                        "biomass_formula_less_species": len(cb_unknown), "formula_less_boundary_flux": ";".join(unk),
                        "organic_C_uptake_glc_eq": round(sum(-float(pf[r.id]) * list(r.metabolites)[0].elements.get("C", 0)
                                                             for r in model.boundary if float(pf[r.id]) < -1e-9
                                                             and list(r.metabolites)[0].formula
                                                             and bt.base_id(list(r.metabolites)[0]) not in ("cpd00011", "cpd00242")) / 6.0, 4)})
            pex = hy.product_exchanges(model)
            for name, rid in pex.items():
                out[f"pFBA_{name}"] = round(float(pf[rid]), 5)
            for rid in report_rxns:
                if rid in model.reactions:
                    out[f"flux_{rid}"] = round(float(pf[rid]), 5)
            out["uptakes"] = ";".join(f"{r.id}:{round(float(pf[r.id]), 4)}" for r in sorted(model.boundary, key=lambda x: x.id)
                                      if pf[r.id] < -1e-6)
            out["secretions"] = ";".join(f"{r.id}:{round(float(pf[r.id]), 4)}" for r in sorted(model.boundary, key=lambda x: x.id)
                                         if pf[r.id] > 1e-6)
            for frac in fva_fracs:
                fva = cobra.flux_analysis.flux_variability_analysis(model, sorted(pex.values()), fraction_of_optimum=frac)
                for name, rid in pex.items():
                    frows.append({"scenario": label, "biomass": target, "fraction_of_max_growth": frac, "product": name,
                                  "pFBA_at_max": out.get(f"pFBA_{name}"), "FVA_min": round(float(fva.loc[rid, "minimum"]), 5),
                                  "FVA_max": round(float(fva.loc[rid, "maximum"]), 5)})
    return out, frows


def carbon_unbalanced_flux(model, medium, target):
    """Reactions that are carbon-unbalanced with the model's own formulas and carry flux in the pFBA
    max-growth solution; C_created = flux x (C products - C reactants)."""
    out = []
    with model:
        bm.apply_growth_media(model, medium)
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        if model.slim_optimize(error_value=0.0) < 1e-9:
            return out
        f = cobra.flux_analysis.pfba(model).fluxes
    for rid, val in sorted(f.items()):
        r = model.reactions.get_by_id(rid)
        if abs(val) < 1e-9 or r.boundary or rid.startswith("bio"):
            continue
        if any(not m.formula or "*" in m.formula for m in r.metabolites):
            continue
        dc = sum(c * m.elements.get("C", 0) for m, c in r.metabolites.items())
        if abs(dc) > 1e-9:
            out.append({"reaction": rid, "flux": round(float(val), 5), "dC": dc, "C_created": round(float(dc * val), 5)})
    return out


def vitamin_route_check(model, target):
    """Per opened vitamin: growth on the gapfill medium with that vitamin's uptake closed (> 0 means a
    de novo route exists in the model), and the pFBA uptake at max growth on the simulation medium."""
    rows = []
    gm = media("MaltExtract_anaerobic_gapfill", target)
    sm = media("MaltExtract_anaerobic", target)
    base_g = growth(model, gm, target)
    sim, _ = growth_report(model, sm, target, "sim", fva_fracs=())
    upt = dict(x.split(":") for x in sim.get("uptakes", "").split(";") if x)
    for cpd, name in VITAMINS.items():
        g = dict(gm)
        g[cpd] = (0.0, 1000)
        rows.append({"biomass": target, "vitamin": name, "cpd": cpd, "growth_gapfill_medium": base_g,
                     "growth_gapfill_medium_vitamin_closed": growth(model, g, target),
                     "de_novo_route_present": growth(model, g, target) > 1e-6,
                     "pFBA_uptake_on_simulation_medium": float(upt.get(f"EX_{cpd}_e0", 0.0))})
    return rows


# ------------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-obj", type=float, default=0.01, help="gapfill minimum biomass flux (round 1: 0.01)")
    ap.add_argument("--repeat-gapfill", action="store_true", help="run each gapfill twice and compare (determinism)")
    ap.add_argument("--skip-rebuild-check", action="store_true")
    ap.add_argument("--repin", action="store_true", help="re-copy atp_harness Caesom1_curated.json into cache/")
    a = ap.parse_args()
    os.makedirs(RES, exist_ok=True)
    t_start = time.time()
    meta = {"started": time.strftime("%Y-%m-%d %H:%M:%S"), "min_obj": a.min_obj, "cobra": cobra.__version__,
            "solver": str(cobra.Configuration().solver.__name__), "pin": pin_base(a.repin)}
    if meta["pin"]["upstream_md5_now"] and meta["pin"]["upstream_md5_now"] != meta["pin"]["pinned_md5"]:
        log("WARNING: atp_harness Caesom1_curated.json differs from the pinned copy (use --repin to update)")
    meta["build_model_md5"] = ca.md5(BUILD)

    # ----------------------------------------------------------------- (a) AUDIT
    log("(a) audit: inputs")
    base = ca.load(PINNED)
    record(base, "R0_atp_harness_Caesom1_curated(pinned)", "input of build_cc_model.py; c0-only audits in atp_harness")
    base_a = ca.load(PINNED)
    cc.apply_audit_fixes(base_a, stage="A_on_base")
    record(base_a, "R0+A_base_with_stage_A_blocks_only", "evidence blocks alone, without the round-1 S3 pFBA-tie audit pick")
    for v in VARIANTS:
        p = os.path.join(ROUND1, f"Caecom1_hydrogenosome_gapfilled_{v}.json")
        if os.path.exists(p):
            record(ca.load(p), f"R1g_round1_gapfilled_{v}", "round-1 final model (cache/round1_models)")
    m = ca.load(BUILD)
    record(m, "S4_build_cc_model_output", "Caecom1_hydrogenosome.json from this run's build_cc_model.py (round-1 module)")
    alog = cc.apply_audit_fixes(m)
    alog += cc.apply_polymer_repairs(m, stage="A_audit")
    bt.write_tsv(alog, os.path.join(RES, "CC_A_audit_fixes.tsv"))
    record(m, "A_audit_fixes", "custom NAD(+) namespace blocked; rxn09753_m0 H-rebalanced")

    # ----------------------------------------------------------------- (b) DIRECTIONS
    log("(b) directions")
    dlog = cc.apply_direction_decisions(m)
    bt.write_tsv(dlog, os.path.join(RES, "CC_B_direction_decisions.tsv"))
    cf = bt.load_kbase_model("251530/2/2")
    bt.write_tsv(cc.cfcmm_layer_report(cf, m), os.path.join(RES, "CC_B_cfcmm_exclusion.tsv"))
    try:
        import compare_inlan20 as ci
        inl = ci.load_inlan20()
    except Exception as e:  # report, do not hide
        log(f"iNlan20 not loaded: {e}")
        inl = None
    bt.write_tsv(cc.pk_pepck_evidence(inl), os.path.join(RES, "CC_B_pk_pepck_evidence.tsv"))
    bt.write_tsv(pepck_sensitivity(m), os.path.join(RES, "CC_B_pepck_sensitivity.tsv"))
    if not a.skip_rebuild_check:
        try:
            bt.write_tsv(rebuild_path_check(m), os.path.join(RES, "CC_B_rebuild_path_check.tsv"))
        except Exception as e:
            log(f"rebuild-path check skipped: {type(e).__name__}: {e}")
    record(m, "B_directions", "ATP-PEPCK blocked (no gene), GTP-PEPCK reversible, acetoin decarboxylase forward only")
    m_b = ca.canonical(m)
    cobra.io.save_json_model(m_b, os.path.join(RES, "Caecom1_cc_AB_pregapfill.json"), sort=True)

    # ----------------------------------------------------------------- (c) GAPFILL
    log("(c) gapfill: template")
    tpl, tpl_data = cg.load_template()
    tpl_types = {r["id"].rsplit("_", 1)[0]: r["type"] for r in tpl_data["reactions"]}
    blacklist, bl_rows = cg.build_blacklist(tpl_data, m_b)
    bt.write_tsv(bl_rows, os.path.join(RES, "CC_C_gapfill_blacklist.tsv"))
    bt.write_tsv(round1_db_direction_check(), os.path.join(RES, "CC_C_round1_db_direction_check.tsv"))
    log(f"blacklist {len(blacklist)} ids")
    finals, gsum, all_rounds, all_rej, all_bis = {}, [], [], [], []
    for v in VARIANTS:
        log(f"(c) gapfill {v}")
        final, rows, info, res = run_gapfill(m_b, tpl, tpl_types, blacklist, v, a.min_obj, f"cc_chain C, {v}")
        if a.repeat_gapfill:
            final2, rows2, info2, _ = run_gapfill(m_b, tpl, tpl_types, blacklist, v, a.min_obj, f"cc_chain C, {v}")
            s1 = sorted((r["reaction"], r["direction"]) for r in rows)
            s2 = sorted((r["reaction"], r["direction"]) for r in rows2)
            info["repeat_identical"] = s1 == s2
            info["repeat_symmetric_difference"] = ";".join(f"{x}{y}" for x, y in sorted(set(s1) ^ set(s2)))
        for r in rows:
            r["biomass"] = v
        bt.write_tsv(rows, os.path.join(RES, f"CC_C_{v}_gapfilled_reactions.tsv"))
        for x in res["rounds"]:
            x["biomass"] = v
        for x in res["rejected"]:
            x["biomass"] = v
        for x in res["bisection_log"]:
            x["biomass"] = v
        all_rounds += res["rounds"]
        all_rej += res["rejected"]
        all_bis += res["bisection_log"]
        info["growth_after_gapfill_medium"] = growth(final, media("MaltExtract_anaerobic_gapfill", v), v)
        info["growth_after_simulation_medium"] = growth(final, media("MaltExtract_anaerobic", v), v)
        info["evidence_classes"] = json.dumps(pd.Series([r["evidence_class"].split(" (")[0] for r in rows]).value_counts().to_dict()
                                              if rows else {}, sort_keys=True)
        gsum.append(info)
        finals[v] = ca.canonical(final)
        record(finals[v], f"C_gapfilled_{v}", f"{info['n_added']} reactions added")
    fol = []
    for v in VARIANTS:
        rows_f, accepted = folate_completion_check(finals[v], tpl, blacklist, v)
        fol += rows_f
        log(f"(c2) folate gene-gated completion {v}: {len(rows_f)} missing step(s), accepted={accepted}")
        # accepted completions would be integrated here with their domain GPRs; with any step lacking a
        # pathway-specific domain the model is left as gapfilled (no gene-less vitamin pathway is added)
    bt.write_tsv(fol, os.path.join(RES, "CC_C2_folate_completion_check.tsv"))
    bt.write_tsv(gsum, os.path.join(RES, "CC_C_gapfill_summary.tsv"))
    bt.write_tsv(all_rounds, os.path.join(RES, "CC_C_gapfill_rounds.tsv"))
    bt.write_tsv(all_rej, os.path.join(RES, "CC_C_gapfill_rejected.tsv"))
    bt.write_tsv(all_bis, os.path.join(RES, "CC_C_gapfill_bisection.tsv"))

    # ----------------------------------------------------------------- (d) ACCEPTANCE
    log("(d) acceptance")
    acc, spec, scan_sum, vit = [], [], [], []
    for v, g in finals.items():
        cobra.io.save_json_model(g, os.path.join(RES, f"Caecom1_cc_final_{v}.json"), sort=True)
        ec = ca.electron_creation(g)
        aud = [x for x in audit_rows if x["stage"] == f"C_gapfilled_{v}"]
        acc += [
            {"biomass": v, "test": "ATP/GTP/PPi from nothing, every compartment, H+ open/closed, O2 closed/offered (max)",
             "value": max(x["max_flux_no_carbon"] for x in aud), "expected": 0, "n_tests": len(aud)},
            {"biomass": v, "test": "electron creation: no carbon + 10 free ATP, max reduced-product export",
             "value": max(ec.values()), "expected": 0, "n_tests": len(ec), "detail": json.dumps(ec, sort_keys=True)},
            {"biomass": v, "test": "growth on inorganic ions only (no CO2, no organics)",
             "value": ca.growth_without_carbon(g, v), "expected": 0, "n_tests": 1},
        ]
        mx = bt.atp_yield(g, bt.GLUCOSE, False)
        acc.append({"biomass": v, "test": "anaerobic glucose ATP yield (CFCMM ATP test)", "value": mx.get("yield_"),
                    "expected": "2-4 (>4 = artifact; 4 = 4 H2 + 2 acetate ceiling)", "n_tests": 1,
                    "detail": f"C_in-C_out={mx.get('C_balance')}; {mx.get('exchanges', '')}"})
        with g:
            g.reactions.get_by_id("rxn16350_m0").bounds = (0, 0)
            mx3 = bt.atp_yield(g, bt.GLUCOSE, False)
        acc.append({"biomass": v, "test": "anaerobic glucose ATP yield without the (inferred) bifurcating hydrogenase",
                    "value": mx3.get("yield_"), "expected": "3", "n_tests": 1, "detail": mx3.get("exchanges", "")})
        scan = ca.substrate_scan(g)
        bt.write_tsv(scan, os.path.join(RES, f"CC_D_{v}_substrate_scan.tsv"))
        ok = [s for s in scan if s["ATP_per_C"] is not None]
        top = sorted(ok, key=lambda s: -s["ATP_per_C"])[:5]
        acc.append({"biomass": v, "test": "ATP-per-carbon scan (every C-containing e0 exchange, anaerobic, uptake 1)",
                    "value": max((s["ATP_per_C"] for s in ok), default=None), "expected": "<= 0.667 (glucose 4/6) unless chemically justified",
                    "n_tests": len(scan), "detail": "top5: " + "; ".join(f"{s['exchange']} {s['ATP_per_mol']}/{s['C']}C" for s in top)
                    + f"; n_flagged={sum(s['flag_above_glucose_per_C'] for s in scan)}; n_catabolised={sum(1 for s in ok if s['ATP_per_mol'] > 1e-6)}"})
        # product spectrum: max ATP (pFBA, FVA 100/50 %) and growth (pFBA, FVA 100/90 %)
        s, rows = hy.product_profile(g, bt.GLUCOSE, aerobic=False, kos=(), fractions=(1.0, 0.5))
        for r in rows:
            spec.append({"biomass": v, "objective": "max ATP (glucose 1, ATP-test medium)", "fraction": r["fraction_of_max_ATP"],
                         "product": r["product"], "pFBA": r["pFBA_at_max"], "FVA_min": r["FVA_min"], "FVA_max": r["FVA_max"],
                         "known_in_anaerobic_gut_fungi": KNOWN_PRODUCTS.get(r["product"], "")})
        sm = media("MaltExtract_anaerobic", v)
        gr, frows = growth_report(g, sm, v, "growth_MaltExtract_anaerobic")
        for r in frows:
            spec.append({"biomass": v, "objective": "max growth (MaltExtract_anaerobic)", "fraction": r["fraction_of_max_growth"],
                         "product": r["product"], "pFBA": r["pFBA_at_max"], "FVA_min": r["FVA_min"], "FVA_max": r["FVA_max"],
                         "known_in_anaerobic_gut_fungi": KNOWN_PRODUCTS.get(r["product"], "")})
        acc.append({"biomass": v, "test": "carbon balance at max ATP (glucose; C_in - C_out)", "value": mx.get("C_balance"),
                    "expected": 0, "n_tests": 1})
        acc.append({"biomass": v, "test": "carbon balance at max growth, pFBA (C_in - C_out - mu x biomass C)",
                    "value": gr.get("C_residual(in-out-biomass)"), "expected": "~0 (formula-less species not counted)",
                    "n_tests": 1, "detail": json.dumps({k: gr.get(k) for k in ("growth_h-1", "C_uptake", "C_secreted", "C_to_biomass",
                                                                                 "biomass_formula_less_species", "formula_less_boundary_flux")})})
        cu = carbon_unbalanced_flux(g, media("MaltExtract_anaerobic_gapfill", v), v)
        acc.append({"biomass": v, "test": "carbon created by C-unbalanced reactions at max growth (pFBA, gapfill medium)",
                    "value": round(sum(x["C_created"] for x in cu), 5), "expected": "~0", "n_tests": len(cu),
                    "detail": "; ".join(f"{x['reaction']}:{x['C_created']}" for x in cu)})
        vit += vitamin_route_check(g, v)
    bt.write_tsv(acc, os.path.join(RES, "CC_D_acceptance.tsv"))
    bt.write_tsv(spec, os.path.join(RES, "CC_D_product_spectrum.tsv"))
    bt.write_tsv(vit, os.path.join(RES, "CC_D_vitamin_route_check.tsv"))

    # ----------------------------------------------------------------- (e) SCENARIOS
    log("(e) scenarios")
    sc_rows, sc_fva, layer_rows = [], [], []
    rep = ["CELLULASE_e0", "BGLU_e0"] + [f"DEXEXO_DP{n}_e0" for n in (2, 3, 4, 5, 6)] + ["EX_glucan_unit_e0", "EX_cpd00027_e0",
                                                                                         "EX_cpd00179_e0", "EX_cpd00076_e0"]
    for v, g in finals.items():
        sm = media("MaltExtract_anaerobic", v)
        row, fr = growth_report(g, sm, v, "blank (no extracellular layer)", report_rxns=rep)
        sc_rows.append(row)
        sc_fva += fr
        gz = ca.canonical(g)
        lrows, closed, created = cz.add_cazyme_layer(gz, gpr_mode="cellulosome")
        for r in lrows:
            r["biomass"] = v
        for r in closed:
            r["biomass"] = v
            r["action"] = "closed_carbon_unbalanced_polymer_reaction"
        layer_rows += lrows + closed
        record(gz, f"E_{v}_with_CAZyme_layer", "ATP/electron audits after adding the extracellular layer")
        cobra.io.save_json_model(gz, os.path.join(RES, f"Caecom1_cc_final_{v}_cazy.json"), sort=True)
        closed_glucan = {"EX_glucan_unit_e0": (0, 1000)}
        row, fr = growth_report(gz, sm, v, "blank + extracellular dextrin layer", extra_bounds=closed_glucan, report_rxns=rep)
        sc_rows.append(row)
        sc_fva += fr
        row, fr = growth_report(gz, sm, v, "+cellulose (glucan_unit uptake <= 10 glc-eq/gDW/h, PLACEHOLDER)",
                                extra_bounds={"EX_glucan_unit_e0": (-10.0, 1000)}, report_rxns=rep)
        sc_rows.append(row)
        sc_fva += fr
        with gz:
            for rid in [r.id for r in gz.reactions if r.id.startswith("DEXEXO_")]:
                gz.reactions.get_by_id(rid).bounds = (0, 0)
            row, fr = growth_report(gz, sm, v, "+cellulose, dextrin layer off", extra_bounds={"EX_glucan_unit_e0": (-10.0, 1000)},
                                    report_rxns=rep)
        sc_rows.append(row)
        sc_fva += fr
        # DIAGNOSTIC (not the primary result): vitamins at the gapfill-medium bound (MaltExtract_anaerobic_gapfill
        # differs from the simulation medium ONLY in the 9 vitamin uptake bounds), so the carbon-side effect of
        # dextrin / cellulose is visible despite the folate import ceiling of the simulation medium
        dm_ = media("MaltExtract_anaerobic_gapfill", v)
        for lab, eb, dex_on in (("DIAGNOSTIC vitamins@1: blank (no extracellular layer)", None, None),
                                ("DIAGNOSTIC vitamins@1: blank + dextrin layer", {"EX_glucan_unit_e0": (0, 1000)}, True),
                                ("DIAGNOSTIC vitamins@1: +cellulose (<= 10 glc-eq, PLACEHOLDER)", {"EX_glucan_unit_e0": (-10.0, 1000)}, True),
                                ("DIAGNOSTIC vitamins@1: +cellulose, dextrin layer off", {"EX_glucan_unit_e0": (-10.0, 1000)}, False)):
            mdl = g if eb is None else gz
            with mdl:
                if dex_on is False:
                    for rid in [r.id for r in mdl.reactions if r.id.startswith("DEXEXO_")]:
                        mdl.reactions.get_by_id(rid).bounds = (0, 0)
                row, fr = growth_report(mdl, dm_, v, lab, extra_bounds=eb, report_rxns=rep)
            sc_rows.append(row)
            sc_fva += fr
    bt.write_tsv(layer_rows, os.path.join(RES, "CC_E_cazyme_layer.tsv"))
    bt.write_tsv(sc_rows, os.path.join(RES, "CC_E_scenarios.tsv"))
    bt.write_tsv(sc_fva, os.path.join(RES, "CC_E_scenario_product_fva.tsv"))
    bt.write_tsv(audit_rows, os.path.join(RES, "CC_A_compartment_audit.tsv"))
    meta["seconds"] = round(time.time() - t_start)
    meta["outputs"] = sorted(f for f in os.listdir(RES) if f.startswith(("CC_", "Caecom1_cc_")))
    json.dump(meta, open(os.path.join(RES, "CC_meta.json"), "w"), indent=1, sort_keys=True, default=str)
    cols = ["stage", "ATP_glucose_anaerobic", "ATP_glucose_O2_offered", "ATP_no_carbon_anaerobic", "ATP_acetate_anaerobic",
            "max_ATP_from_nothing_any_compartment", "max_GTP_from_nothing_any_compartment",
            "max_PPi_from_nothing_any_compartment", "max_reduced_product_no_carbon_10ATP"]
    print(pd.DataFrame(stage_rows)[cols].to_string())
    print(pd.DataFrame(sc_rows)[["scenario", "biomass", "growth_h-1"]].to_string())
    log(f"done in {meta['seconds']} s")


if __name__ == "__main__":
    main()
