"""End-to-end ATP-yield harness run (READ-ONLY w.r.t. KBase).

usage:
  ~/Documents/py_venv/bin/python run_atp_tests.py                 # everything (default fixtures)
  ~/Documents/py_venv/bin/python run_atp_tests.py --only validate # CFCMM validation only
  ~/Documents/py_venv/bin/python run_atp_tests.py --phchr REF --caecom REF   # other (e.g. Track A) models
  ~/Documents/py_venv/bin/python run_atp_tests.py --greedy        # ALSO run the round-1 greedy fit (diagnostic)
  ~/Documents/py_venv/bin/python run_atp_tests.py --skip-caecom --results-dir DIR   # leave Caesom1 outputs alone

Stages
  A  validation: CFCMM 251530/2/2 (+ the local S11-derived MSTemplate) -> 30/22/12/4/2/0/8.25/0
  B  fixtures as stored in KBase (raw)  -> matrix + top energy fluxes
  C  direction restoration + cycle / redox-sink / shuttle audits ("curated, pre-graft")
  D  P. chrysosporium only: CFCMM ETC graft + quarantine + audits -> 4 ETC variants
  E  P. chrysosporium only (round 2 default, UN-FITTED): global matrix H+ bookkeeping
     (biot_model_tools.rebalance_h_compartment) + the audits again + the PPi-energy audit; no benchmark target
     -> results/<label>_curated_grafted_unfitted.json
  E' only with --greedy (OPT-IN DIAGNOSTIC, round-1 behaviour): suspect-restricted greedy over-yield fix that
     uses the CFCMM values as targets -> *_Hfix.json etc. Everything it produces is FITTED, not validated.
     The P. chrysosporium chain (../pc_pipeline.py) never uses it.
Outputs: results/*.tsv, results/summary.md, results/*.json (cobra models)
"""
import os
import sys
import json
import time
import argparse
import logging
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
warnings.filterwarnings("ignore")

import cobra  # noqa: E402
import pandas as pd  # noqa: E402
import biot_model_tools as bt  # noqa: E402

warnings.simplefilter("ignore")

RES = os.path.join(HERE, "results")   # overridden by --results-dir
S11_TEMPLATE = os.path.join(os.path.dirname(HERE), "research_out", "CFCMM_from_S11.mstemplate.json")
GLC_AER = ("glucose_aerobic", bt.GLUCOSE, True)
GLC_AN = ("glucose_anaerobic", bt.GLUCOSE, False)


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def energy_rows(details, label, conds=("glucose_aerobic", "glucose_anaerobic", "no_carbon_aerobic")):
    out = []
    for d in details:
        if d["condition"] in conds:
            for e in d.get("energy_fluxes", []):
                out.append({"model": label, "variant": d["variant"], "condition": d["condition"], **e})
    return out


def etc_variants(aox):
    return {
        "CI": {"kos": []},
        "noCI": {"kos": ["frxn13726_m0"]},
        "AOX_CIIIko": {"kos": ["frxn35348_m0"], "add": [aox]},
        "noCI_AOX_CIIIko": {"kos": ["frxn13726_m0", "frxn35348_m0"], "add": [aox]},
    }


def aox_reaction():
    src = bt.load_kbase_model("251530/107/1").reactions.get_by_id(bt.AOX_ID).copy()
    src.bounds = (0, 1000)   # stored '=' in 251530/107/1; irreversible here (synthesis.md step 10)
    return src


def add_testonly(m, cf, ids):
    """Copy CFCMM reactions `ids` into m with a '_TESTONLY' suffix; returns the new ids."""
    new = []
    for rid in ids:
        src = cf.reactions.get_by_id(rid)
        st = {}
        for met, c in src.metabolites.items():
            if met.id not in m.metabolites:
                m.add_metabolites([cobra.Metabolite(met.id, compartment=met.compartment, name=met.name,
                                                    formula=met.formula, charge=met.charge)])
            st[m.metabolites.get_by_id(met.id)] = c
        rr = cobra.Reaction(rid + "_TESTONLY", lower_bound=src.lower_bound, upper_bound=src.upper_bound)
        rr.add_metabolites(st)
        m.add_reactions([rr])
        new.append(rr.id)
    return new


# --------------------------------------------------------------------------------------
def stage_validate():
    log("A: CFCMM validation")
    cf = bt.load_kbase_model("251530/2/2", sort=True)   # canonical order: pFBA ties (reported routes) reproducible
    aox = aox_reaction()
    variants = {"CI(full CFCMM)": {"kos": []}, "noCI": {"kos": ["frxn13726_m0"]},
                "noCI_noTH": {"kos": ["frxn13726_m0", "rxn00083_m0"]},
                "AOX_CIIIko": {"kos": ["frxn35348_m0"], "add": [aox]},
                "noCI_AOX_CIIIko": {"kos": ["frxn13726_m0", "frxn35348_m0"], "add": [aox]}}
    rows, det = bt.run_atp_matrix(cf, label="CFCMM_251530/2/2", variants=variants)
    if os.path.exists(S11_TEMPLATE):
        try:
            s11 = bt.sort_model(bt.model_from_mstemplate(S11_TEMPLATE))
            r2, _ = bt.run_atp_matrix(s11, label="CFCMM_from_S11.mstemplate", variants=variants)
            rows += r2
        except Exception as e:  # pragma: no cover
            log(f"S11 template comparison failed: {e}")
    expected = {("CI(full CFCMM)", "glucose_aerobic"): 30, ("noCI", "glucose_aerobic"): 22,
                ("noCI_noTH", "glucose_aerobic"): 22, ("AOX_CIIIko", "glucose_aerobic"): 12,
                ("noCI_AOX_CIIIko", "glucose_aerobic"): 4, ("CI(full CFCMM)", "glucose_anaerobic"): 2,
                ("CI(full CFCMM)", "no_carbon_aerobic"): 0, ("CI(full CFCMM)", "acetate_aerobic"): 8.25,
                ("CI(full CFCMM)", "acetate_anaerobic"): 0}
    for r in rows:
        exp = expected.get((r["variant"], r["condition"]))
        r["paper_value"] = exp if exp is not None else ""
        r["reproduced"] = "" if exp is None else (abs((r["ATP_per_carbon"] or 0) - exp) < 1e-3)
    bt.write_tsv(rows, os.path.join(RES, "A_validation_cfcmm.tsv"))
    bt.write_tsv(energy_rows(det, "CFCMM_251530/2/2"), os.path.join(RES, "A_validation_cfcmm_energy_fluxes.tsv"))
    return rows, cf, aox


def stage_unfitted(m, label, protect, var, out):
    """Round-2 default stage E: benchmark-free mechanistic fixes only (see module docstring)."""
    hrows = bt.rebalance_h_compartment(m, "m0")
    a = bt.audit_energy_cycles(m, protect=protect) + bt.audit_redox_sinks(m, protect=protect) \
        + bt.audit_redox_shuttles(m, protect=protect) + bt.audit_ppi_energy(m, protect=protect)
    bt.write_tsv(hrows, os.path.join(RES, f"E_{label}_unfitted_m0_H_rebalance.tsv"))
    bt.write_tsv(a, os.path.join(RES, f"E_{label}_unfitted_audit_log.tsv"))
    rows, det = bt.run_atp_matrix(m, label=f"{label}_unfitted", variants=var)
    bt.write_tsv(rows, os.path.join(RES, f"E_{label}_unfitted_matrix.tsv"))
    out["unfitted_matrix"] = rows
    out["unfitted_changes"] = {"H_rebalanced": sum(1 for x in hrows if x.get("action") == "rebalanced"),
                               "audit_fixes": sum(1 for x in a if x.get("reaction"))}
    cobra.io.save_json_model(m, os.path.join(RES, f"{label}_curated_grafted_unfitted.json"), sort=True)
    return out


def stage_fixture(ref, label, cf, template, do_graft, aox, greedy=False):
    out = {}
    m = bt.load_kbase_model(ref, sort=True)   # round 2: sorted ids + deterministic solver settings
    out["n_reactions"] = len(m.reactions)
    out["kbase_direction_counts"] = pd.Series([r.notes.get("kbase_direction", "") for r in m.reactions
                                               if "kbase_direction" in r.notes]).value_counts().to_dict()
    log(f"B: {label} raw ({len(m.reactions)} reactions; KBase directions {out['kbase_direction_counts']})")
    raw_rows, raw_det = bt.run_atp_matrix(m, label=f"{label}_raw")
    bt.write_tsv(raw_rows, os.path.join(RES, f"B_{label}_raw_matrix.tsv"))
    bt.write_tsv(energy_rows(raw_det, f"{label}_raw"), os.path.join(RES, f"B_{label}_raw_energy_fluxes.tsv"))
    # minimal ATP-from-nothing route in the raw model (illustrates the artifact)
    vmax, fl = bt._minimal_atp_route(m, ("no_carbon_aerobic", None, True))
    route = [{"reaction": k, "flux": round(float(v), 4), "kbase_direction": m.reactions.get_by_id(k).notes.get("kbase_direction", ""),
              "equation": m.reactions.get_by_id(k).build_reaction_string()[:200]}
             for k, v in (fl.items() if fl is not None else []) if abs(v) > 1e-7]
    bt.write_tsv(route, os.path.join(RES, f"B_{label}_raw_minimal_atp_from_nothing_route.tsv"))
    out["raw_matrix"] = raw_rows
    bt.write_tsv(bt.respiration_inventory(m), os.path.join(RES, f"B_{label}_respiration_inventory.tsv"))
    bt.write_tsv(bt.quinone_inventory(m), os.path.join(RES, f"B_{label}_quinone_inventory.tsv"))

    log(f"C: {label} direction restoration + audits")
    rlog = bt.restore_directions(m, cfcmm=bt.cfcmm_directions(cf), template=template)
    bt.write_tsv(rlog, os.path.join(RES, f"C_{label}_direction_log.tsv"))
    out["direction_rules"] = pd.Series([x["rule"] for x in rlog]).value_counts().to_dict()
    rest_rows, _ = bt.run_atp_matrix(m, label=f"{label}_directions_restored")
    protect = {x["reaction"] for x in rlog if x["rule"].startswith(("cfcmm_", "etc_redox", "pump_rule", "hydrolysis_rule"))}
    a = bt.audit_energy_cycles(m, protect=protect)
    a += bt.audit_redox_sinks(m, protect=protect)
    a += bt.audit_redox_shuttles(m, protect=protect)
    for x in a:
        x["stage"] = "pre-graft"
    cur_rows, cur_det = bt.run_atp_matrix(m, label=f"{label}_curated_pregraft")
    bt.write_tsv(rest_rows + cur_rows, os.path.join(RES, f"C_{label}_restored_and_curated_matrix.tsv"))
    bt.write_tsv(energy_rows(cur_det, f"{label}_curated"), os.path.join(RES, f"C_{label}_curated_energy_fluxes.tsv"))
    out["restored_matrix"], out["curated_matrix"] = rest_rows, cur_rows
    audit_all = list(a)
    if not do_graft:
        bt.write_tsv(audit_all, os.path.join(RES, f"C_{label}_audit_log.tsv"))
        cobra.io.save_json_model(m, os.path.join(RES, f"{label}_curated.json"), sort=True)
        return out

    log(f"D: {label} CFCMM ETC graft")
    g = bt.graft_cfcmm_etc(m, cf, gene_map=None, add_aox=False)
    glog = []
    for k in ("added", "replaced", "quinone", "quarantined", "constrained", "support_transport"):
        for x in g[k]:
            glog.append({"step": k, **x})
    bt.write_tsv(glog, os.path.join(RES, f"D_{label}_graft_log.tsv"))
    out["graft_counts"] = {k: len(v) for k, v in g.items()}
    protect |= set(bt.CFCMM_ETC_GRAFT) | {x["reaction"] for x in g["support_transport"] if x["action"] == "added"}
    a2 = bt.audit_energy_cycles(m, protect=protect)
    a2 += bt.audit_redox_sinks(m, protect=protect)
    a2 += bt.audit_redox_shuttles(m, protect=protect)
    for x in a2:
        x["stage"] = "post-graft"
    audit_all += a2
    bt.write_tsv(audit_all, os.path.join(RES, f"C_D_{label}_audit_log.tsv"))
    var = etc_variants(aox)
    post_rows, post_det = bt.run_atp_matrix(m, label=f"{label}_grafted", variants=var)
    fva = bt.check_grafted_flux(m, list(bt.CFCMM_ETC_GRAFT) + ["rxn09121_c0"])
    bt.write_tsv([{"reaction": k, "min": v[0], "max": v[1]} for k, v in fva.items()],
                 os.path.join(RES, f"D_{label}_grafted_reaction_fva_glucose_aerobic.tsv"))
    out["post_graft_matrix"] = post_rows
    cobra.io.save_json_model(m, os.path.join(RES, f"{label}_curated_grafted.json"), sort=True)
    if not greedy:
        log(f"E: {label} un-fitted mechanistic fixes (no benchmark target; --greedy for the round-1 fit)")
        return stage_unfitted(m, label, protect, var, out)

    log(f"E': {label} suspect-restricted greedy over-yield fix (OPT-IN DIAGNOSTIC; FITTED to CFCMM values)")
    targets = [(GLC_AN, 2.0, "CI"), (GLC_AER, 30.0, "CI"), (GLC_AER, 22.0, "noCI"),
               (GLC_AER, 12.0, "AOX_CIIIko"), (GLC_AER, 4.0, "noCI_AOX_CIIIko")]
    greedy_log = []
    for cond, tg, vname in targets:
        v = var[vname]
        gl = bt.greedy_overyield_fix(m, cond, tg, protect=protect, kos=v.get("kos", []), extra=v.get("add"))
        for x in gl:
            x["variant"] = vname
            x["target"] = tg
        greedy_log += gl
    bt.write_tsv(greedy_log, os.path.join(RES, f"E_{label}_greedy_overyield_log.tsv"))
    fin_rows, fin_det = bt.run_atp_matrix(m, label=f"{label}_final", variants=var)
    bt.write_tsv(post_rows + fin_rows, os.path.join(RES, f"D_E_{label}_grafted_matrix.tsv"))
    bt.write_tsv(energy_rows(post_det, f"{label}_grafted") + energy_rows(fin_det, f"{label}_final"),
                 os.path.join(RES, f"D_E_{label}_grafted_energy_fluxes.tsv"))
    out["final_matrix"] = fin_rows

    # diagnostic only (NOT applied): which single unrestricted change would reach each target
    diag = []
    for cond, tg, vname in targets[1:]:
        v = var[vname]
        with m:
            gl = bt.greedy_overyield_fix(m, cond, tg, protect=protect, kos=v.get("kos", []), extra=v.get("add"),
                                         suspect_only=False, max_steps=3)
        for x in gl:
            x["variant"] = vname
            x["target"] = tg
            x["NOTE"] = "diagnostic only - not applied"
        diag += gl
    bt.write_tsv(diag, os.path.join(RES, f"E_{label}_residual_overyield_diagnostic.tsv"))
    # diagnostic only: matrix-proton bookkeeping errors (H-unbalanced m0 reactions) on the route
    himb = bt.matrix_h_imbalances(m)
    bt.write_tsv(himb, os.path.join(RES, f"E_{label}_matrix_H_imbalances_glucose_aerobic.tsv"))
    cobra.io.save_json_model(m, os.path.join(RES, f"{label}_curated_grafted.json"), sort=True)
    # the KBase objects use one internally consistent (older) protonation convention; judge H balance
    # with the model's OWN formulas (DB formulas differ for NAD(H), FADH2, G3P, DHAP, ... and would
    # flag every NAD-dependent reaction)
    bad = [x["reaction"] for x in himb if x["H_imbalance_model_formulas"] not in (None, 0, 0.0)]
    ac_ids = [r.id for r in cf.reactions if any(x.id.startswith("cpd00029_") for x in r.metabolites)
              and r.id not in m.reactions and not r.boundary]
    ppase_ids = [r.id for r in cf.reactions if r.id.startswith("rxn00001_") and r.id not in m.reactions]
    # H-fix model: (1) H-rebalance m0 reactions on the glucose route; (2) with the TEST-ONLY CFCMM
    # acetate module present, H-rebalance m0 reactions on the acetate route and run the
    # suspect-restricted greedy against the CFCMM acetate values; then remove the test-only reactions.
    with m:
        ch = bt.rebalance_h(m, bad, use_db=False)
        for x in ch:
            x["evidence"] = "H-unbalanced (model formulas) m0 reaction on the glucose route"
        t_ids = add_testonly(m, cf, ac_ids + ppase_ids)
        himb_ac = bt.matrix_h_imbalances(m, ("acetate_aerobic", bt.ACETATE, True))
        bad_ac = [x["reaction"] for x in himb_ac if x["H_imbalance_model_formulas"] not in (None, 0, 0.0)
                  and x["reaction"] not in t_ids]
        ch2 = bt.rebalance_h(m, bad_ac, use_db=False)
        for x in ch2:
            x["evidence"] = "H-unbalanced (model formulas) m0 reaction on the acetate route"
        ch += ch2
        gl_ac = []
        for vname, tg in (("CI", 8.25), ("noCI", 5.25), ("AOX_CIIIko", 2.25), ("noCI_AOX_CIIIko", 0.0)):
            v = var[vname]
            gl = bt.greedy_overyield_fix(m, ("acetate_aerobic", bt.ACETATE, True), tg, protect=protect | set(t_ids),
                                         kos=v.get("kos", []), extra=v.get("add"))
            for x in gl:
                x["variant"] = vname
                x["target"] = tg
            gl_ac += gl
        hrows_ac, _ = bt.run_atp_matrix(m, label=f"{label}_Hfix +CFCMM acetate module +PPase (TEST-ONLY)", variants=var,
                                        conditions=[("acetate_aerobic", bt.ACETATE, True),
                                                    ("acetate_anaerobic", bt.ACETATE, False)])
        m.remove_reactions([m.reactions.get_by_id(x) for x in t_ids])
        hrows, _ = bt.run_atp_matrix(m, label=f"{label}_Hfix", variants=var)
        cobra.io.save_json_model(m, os.path.join(RES, f"{label}_curated_grafted_Hfix.json"), sort=True)
    hlog = [{"step": "H_rebalance", **x} for x in ch] + [{"step": "acetate_greedy", **x} for x in gl_ac]
    bt.write_tsv(hlog, os.path.join(RES, f"E_{label}_Hfix_changes.tsv"))
    bt.write_tsv(hrows + hrows_ac, os.path.join(RES, f"E_{label}_Hfix_matrix.tsv"))
    out["h_rebalance_testonly"] = hrows
    out["h_acetate"] = hrows_ac
    out["h_rebalanced_reactions"] = ch
    out["h_acetate_greedy"] = [x for x in gl_ac if x.get("reaction")]

    # acetate: the draft has no acetate uptake route (and no cytosol->matrix acetate route) and no
    # inorganic pyrophosphatase; TEST-ONLY: add CFCMM reactions touching acetate (+ PPase) absent by id
    ac_rows = []
    out["missing_ppase_added_testonly"] = ppase_ids
    for tag, ids in (("+ACtr_c0 only", [i for i in ac_ids if i == "ACtr_c0"]),
                     ("+CFCMM acetate module", ac_ids),
                     ("+CFCMM acetate module +PPase", ac_ids + ppase_ids)):
        with m:
            add_testonly(m, cf, ids)
            rows_ac, _ = bt.run_atp_matrix(m, label=f"{label}_final {tag} (test-only: {';'.join(ids)})", variants=var,
                                           conditions=[("acetate_aerobic", bt.ACETATE, True),
                                                       ("acetate_anaerobic", bt.ACETATE, False),
                                                       ("no_carbon_aerobic", None, True)])
            for r in rows_ac:
                r["testonly_set"] = tag
            ac_rows += rows_ac
    bt.write_tsv(ac_rows, os.path.join(RES, f"E_{label}_acetate_with_testonly_transport.tsv"))
    out["acetate_testonly"] = [r for r in ac_rows if r["testonly_set"] == "+CFCMM acetate module +PPase"]
    cobra.io.save_json_model(m, os.path.join(RES, f"{label}_curated_grafted_greedy_FITTED.json"), sort=True)
    return out


def fmt(v):
    if v is None or v != v:
        return "n/a"
    return f"{v:g}"


def pick(rows, cond, variant=None):
    for r in rows:
        if r["condition"] == cond and (variant is None or r["variant"] == variant):
            return r["ATP_per_carbon"], r["status"], r["flag"]
    return None, None, None


def write_summary(val, fx, keep_sections=()):
    L = ["# ATP-yield harness results", "",
         "All values: mmol ATP hydrolysed (c0) per mmol carbon source taken up, CFCMM ATP-test medium "
         "(H2O, Pi, CO2, H+, NH3, sulfate, Fe2+, Na+, K+ open both ways; carbon fixed at 1; O2 only aerobic). "
         "1000 = capped/unbounded.", "",
         "## A. Validation on CFCMM 251530/2/2 (and the S11-derived template)", "",
         "| model | variant | condition | ATP/C | paper | reproduced |", "|---|---|---|---|---|---|"]
    for r in val:
        if r["paper_value"] != "":
            L.append(f"| {r['model']} | {r['variant']} | {r['condition']} | {fmt(r['ATP_per_carbon'])} | "
                     f"{r['paper_value']} | {r['reproduced']} |")
    for label, o in fx.items():
        L += ["", f"## {label}", "", f"Reactions: {o['n_reactions']}. KBase `direction` field counts: {o['kbase_direction_counts']}.", ""]
        L += ["| stage | glc aer | glc anaer | no C aer | acetate aer | acetate anaer |", "|---|---|---|---|---|---|"]
        for key, name in (("raw_matrix", "B raw (as in KBase)"), ("restored_matrix", "C directions restored"),
                          ("curated_matrix", "C curated (audits), pre-graft")):
            rows = o.get(key, [])
            vals = [fmt(pick(rows, c)[0]) for c in ("glucose_aerobic", "glucose_anaerobic", "no_carbon_aerobic",
                                                     "acetate_aerobic", "acetate_anaerobic")]
            L.append(f"| {name} | " + " | ".join(vals) + " |")
        if "post_graft_matrix" in o:
            L += ["", "ETC variants after the CFCMM graft (D), after the un-fitted mechanistic stage E (default: global m0 "
                  "H+ bookkeeping + audits + PPi-energy audit, no benchmark target) and, only with --greedy, after the "
                  "FITTED greedy stage E' (targets = CFCMM values):", "",
                  "| stage | variant | glc aer (target) | glc anaer | no C aer | acetate aer* | acetate anaer* |",
                  "|---|---|---|---|---|---|---|"]
            tg = {"CI": 30, "noCI": 22, "AOX_CIIIko": 12, "noCI_AOX_CIIIko": 4}
            for key, name in (("post_graft_matrix", "D graft+audits"), ("unfitted_matrix", "E un-fitted (default)"),
                              ("final_matrix", "E' greedy FITTED (--greedy)")):
                if key not in o:
                    continue
                for v in tg:
                    rows = o[key]
                    ga = pick(rows, "glucose_aerobic", v)[0]
                    gn = pick(rows, "glucose_anaerobic", v)[0]
                    nc = pick(rows, "no_carbon_aerobic", v)[0]
                    aa = pick(o.get("acetate_testonly", []), "acetate_aerobic", v)[0] if key == "final_matrix" else None
                    an = pick(o.get("acetate_testonly", []), "acetate_anaerobic", v)[0] if key == "final_matrix" else None
                    L.append(f"| {name} | {v} | {fmt(ga)} ({tg[v]}) | {fmt(gn)} | {fmt(nc)} | {fmt(aa)} | {fmt(an)} |")
            L += ["", "*acetate after adding, TEST-ONLY, the CFCMM acetate module (every CFCMM reaction on cpd00029 absent from the model: "
                  "ACtr_c0 uptake, c0<->m0 transport, ACS) PLUS the CFCMM inorganic pyrophosphatase rxn00001 (absent from the draft); "
                  "the draft itself has no acetate uptake route (0 = substrate not catabolized). See E_*_acetate_with_testonly_transport.tsv."]
            if o.get("h_rebalance_testonly"):
                L += ["", "H-fixed model (`Phch4_2_curated_grafted_Hfix.json`): matrix H-unbalanced route reactions "
                      f"rebalanced {[x['reaction'] for x in o.get('h_rebalanced_reactions', [])]} and acetate-route greedy "
                      f"constraints {[(x['reaction'], x['action']) for x in o.get('h_acetate_greedy', [])]} "
                      "(see E_*_Hfix_changes.tsv):", "",
                      "| variant | glc aer (target) | glc anaer | no C aer | acetate aer* (CFCMM) | acetate anaer* |",
                      "|---|---|---|---|---|---|"]
                tg = {"CI": 30, "noCI": 22, "AOX_CIIIko": 12, "noCI_AOX_CIIIko": 4}
                tga = {"CI": 8.25, "noCI": 5.25, "AOX_CIIIko": 2.25, "noCI_AOX_CIIIko": 0}
                for v in tg:
                    rows = o["h_rebalance_testonly"]
                    ra = o.get("h_acetate", [])
                    L.append(f"| {v} | {fmt(pick(rows, 'glucose_aerobic', v)[0])} ({tg[v]}) | "
                             f"{fmt(pick(rows, 'glucose_anaerobic', v)[0])} | {fmt(pick(rows, 'no_carbon_aerobic', v)[0])} | "
                             f"{fmt(pick(ra, 'acetate_aerobic', v)[0])} ({tga[v]}) | {fmt(pick(ra, 'acetate_anaerobic', v)[0])} |")
            L += ["", f"Graft counts: {o.get('graft_counts')}"]
        L += ["", f"Direction rules applied: {o.get('direction_rules')}"]
    for sec in keep_sections:
        L += ["", sec]
    with open(os.path.join(RES, "summary.md"), "w") as fh:
        fh.write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["validate", "fixtures", "all"], default="all")
    ap.add_argument("--phchr", default="255060/31/1", help="P. chrysosporium FBAModel ref (graft applied)")
    ap.add_argument("--caecom", default="255060/34/1", help="C. churrovis FBAModel ref (no graft)")
    ap.add_argument("--skip-caecom", action="store_true",
                    help="do not rebuild Caesom1 (hydrogenosome_cc reads results/Caesom1_curated.json)")
    ap.add_argument("--greedy", action="store_true",
                    help="OPT-IN DIAGNOSTIC: also run the round-1 greedy over-yield fit (targets = CFCMM values)")
    ap.add_argument("--results-dir", default=None, help="write results here instead of ./results")
    a = ap.parse_args()
    global RES
    if a.results_dir:
        RES = os.path.abspath(a.results_dir)
    os.makedirs(RES, exist_ok=True)
    val, cf, aox = stage_validate()
    if a.only == "validate":
        write_summary(val, {})
        return
    template = bt.load_template_directions()
    fx = {}
    fx["Phch4_2"] = stage_fixture(a.phchr, "Phch4_2", cf, template, True, aox, greedy=a.greedy)
    keep = []
    if not a.skip_caecom:
        fx["Caesom1"] = stage_fixture(a.caecom, "Caesom1", cf, template, False, aox)
    else:
        old = os.path.join(RES, "summary.md")
        if os.path.exists(old):
            with open(old) as fh:
                txt = fh.read()
            if "## Caesom1" in txt:
                keep.append("## Caesom1 (copied from the previous summary.md; not re-run: --skip-caecom)\n"
                            + txt.split("## Caesom1", 1)[1].split("\n", 1)[1])
    write_summary(val, fx, keep)
    with open(os.path.join(RES, "run_info.json"), "w") as fh:
        json.dump({"phchr": a.phchr, "caecom": a.caecom, "cobra": cobra.__version__, "greedy": a.greedy,
                   "skip_caecom": a.skip_caecom,
                   "solver": str(cobra.Configuration().solver.__name__),
                   "finished": time.strftime("%Y-%m-%d %H:%M:%S")}, fh, indent=1)
    log("done; see results/summary.md")


if __name__ == "__main__":
    main()
