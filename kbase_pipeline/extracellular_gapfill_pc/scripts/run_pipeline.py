"""End-to-end run for P. chrysosporium (fixture 255060/31/1 via the atp_harness curated + grafted model).

Stages (results/ and models/ are rewritten on every run):
  0  load atp_harness Phch4_2_curated_grafted_Hfix.json (CFCMM ETC graft already applied there);
     close the two auxiliary reversible biomass reactions; class-pool carbon fix; ATP matrix
  1  extracellular CAZyme reactions (extracellular.py), balance report
  2  medium connectivity audit; e0 species/EX for every medium compound; evidence-based transporters
  3  ATP matrix (4 ETC variants) + pseudo-substrate ATP tests + deacetylation inequality
  4A ATP-safe MSGapfill on MaltExtract_aerobic (task as specified)
  4B ATP-safe MSGapfill on a defined minimal glucose medium (+thiamine) for prototrophy (EXTENSION)
  5  FBA / enzyme-capacity / E-Flux scenarios on both gapfilled models

ROUND-1 LEGACY FLOW (superseded by ../../pc_pipeline.py). Its default base (Hfix) is produced only by
../../atp_harness/run_atp_tests.py --greedy (FITTED). Round 2 changed the --aa9-mode default to 'oxidative'.

Usage:  ~/Documents/py_venv/bin/python run_pipeline.py [--base Hfix|noHfix] [--aa9-mode or|oxidative]
        [--ds SACA=2.45,GFCA=1.8] [--min-growth 0.1] [--skip-stage-b] [--no-acetate-transport]
"""
import argparse
import json
import math
import time

import cobra
from modelseedpy.core.msmedia import MSMedia

from common import (GATING_TSV, RESULTS, apply_media_json, atp_matrix, bt, etc_variants, load_base_model,
                    load_media_json, log, msdb_git_rev, save_model, write_tsv)
import atp_safe_gapfill as asg
import carbon_audit as ca
import extracellular as xc
import media_connect as mc
import simulate as sim

MINIMAL_INORGANIC = ["cpd00001", "cpd00067", "cpd00011", "cpd00007", "cpd00013", "cpd00009", "cpd00048",
                     "cpd00205", "cpd00971", "cpd00254", "cpd00063", "cpd00099", "cpd10515", "cpd10516",
                     "cpd00030", "cpd00034", "cpd00058", "cpd11574", "cpd00149", "cpd00242"]


def minimal_medium():
    """Kirk-type defined medium (ASSUMPTION, background knowledge): glucose + NH4+ + salts/trace
    metals + thiamine. Same JSON shape as the media deliverable (ex_lb/ex_ub = cobra bounds)."""
    md = {c: {"ex_lb": -100.0, "ex_ub": 100.0, "name": c} for c in MINIMAL_INORGANIC}
    md["cpd00027"] = {"ex_lb": -10.0, "ex_ub": 100.0, "name": "D-Glucose"}
    md["cpd00305"] = {"ex_lb": -0.01, "ex_ub": 100.0, "name": "Thiamin"}
    return md


def to_msmedia(md, mid):
    m = MSMedia.from_dict({c: (v["ex_lb"], v["ex_ub"]) for c, v in md.items()})
    m.id = mid
    m.name = mid
    return m


EXTRA_ATP = [  # label, carbon, aerobic, glc-eq per molecule
    ("glucose_aerobic", "cpd00027", True, 1), ("glucose_anaerobic", "cpd00027", False, 1),
    ("maltose_aerobic", "cpd00179", True, 2), ("maltotriose_aerobic", "cpd01262", True, 3),
    ("maltohexaose_aerobic", "cpd01329", True, 6), ("cellobiose_aerobic", "cpd00158", True, 2),
    ("glucan_unit_aerobic", "glucan_unit", True, 1), ("glucan_unit_anaerobic", "glucan_unit", False, 1),
    ("ca_unit_GFCA_aerobic", "ca_unit_GFCA", True, 1), ("ca_unit_GFCA_anaerobic", "ca_unit_GFCA", False, 1),
    ("ca_unit_SACA_aerobic", "ca_unit_SACA", True, 1), ("ca_unit_SACA_anaerobic", "ca_unit_SACA", False, 1),
    ("acetate_aerobic", "cpd00029", True, 0), ("acetate_anaerobic", "cpd00029", False, 0),
    ("no_carbon_aerobic", None, True, 0),
]


def substrate_atp(model, label, ds):
    rows = []
    y = {}
    for cond, carbon, aer, neq in EXTRA_ATP:
        r = bt.atp_yield(model, carbon, aer, pfba=False)
        v = r.get("yield_")
        y[cond] = v
        rows.append({"model": label, "condition": cond, "carbon": carbon or "none", "aerobic": aer,
                     "ATP_per_molecule": v, "glc_eq_per_molecule": neq,
                     "ATP_per_glc_eq": (round(v / neq, 4) if (neq and v is not None and v == v) else None),
                     "status": r.get("status"), "C_in_minus_out": r.get("C_balance")})
    checks = []
    for sub, d in ds.items():
        for aer in ("aerobic", "anaerobic"):
            yc, yg, ya = y.get(f"ca_unit_{sub}_{aer}"), y.get(f"glucan_unit_{aer}"), y.get(f"acetate_{aer}")
            if None in (yc, yg, ya) or any(x != x for x in (yc, yg, ya)):
                continue
            # primary reference: 1 glucan unit + DS acetate supplied TOGETHER (no deacetylation step)
            # acetate available up to DS (uptake <= DS, secretion allowed) = exactly what deacetylation provides
            co = bt.atp_yield(model, "glucan_unit", aer == "aerobic", extra_media={"cpd00029": (-d, 1000.0)},
                              pfba=False).get("atp")
            lhs_co = yc - co if co is not None and co == co else float("nan")
            lhs = yc - yg - d * max(ya, 0.0)
            checks.append({"model": label, "substrate": sub, "DS(PLACEHOLDER)": d, "condition": aer,
                           "ATP(ca_unit)": yc, "ATP(glucan_unit + DS acetate co-fed)": co,
                           "PRIMARY: ATP(ca)-ATP(co-fed)": round(lhs_co, 6),
                           "deacetylation_generates_no_ATP": bool(lhs_co == lhs_co and lhs_co <= 1e-6),
                           "ATP(glucan_unit alone)": yg, "ATP(acetate alone)": ya,
                           "secondary: ATP(ca)-ATP(glucan)-DS*ATP(acetate alone)": round(lhs, 6),
                           "note": "secondary > 0 = co-feeding synergy (acetate alone needs anaplerosis), "
                                   "not ATP from deacetylation" if lhs > 1e-6 >= lhs_co else ""})
    return rows, checks


def matrix_rows(model, label):
    rows = atp_matrix(model, label)
    for r in rows:
        r.pop("unknown_formula_secreted", None)
    return rows


def gapfill_stage(model, tpl, blids, growth_md, media_id, min_growth, tag, protected):
    media = to_msmedia(growth_md, media_id)
    baseline = asg.atp_profile(model, growth_media=None)
    gf, info = asg.make_gapfiller(model, tpl, blids, minimum_obj=min_growth)
    t0 = time.time()
    res = asg.atp_safe_gapfill(model, gf, media, baseline, minimum_obj=min_growth, max_rounds=25,
                               protected_ids=protected, growth_media=growth_md)
    info["seconds_gapfill"] = round(time.time() - t0, 1)
    info["baseline_profile"] = baseline
    rows = []
    if res["accepted"] is not None:
        rows = asg.integrate(model, gf.gfmodel, res["accepted"], tag=tag)
    # provenance of every rejection: re-add on top of the final model
    diag = []
    for rj in res["rejected"]:
        item = (rj["reaction"], rj["direction"], rj["kind"])
        with model:
            asg._add_candidates(model, gf.gfmodel, [item])
            prof = asg.atp_profile(model, growth_media=growth_md)
            bad = asg.atp_violations(prof, baseline)
            route = ""
            for k in bad:
                cond = next((c for c in asg.ATP_CHECKS if c[0] == k), None)
                if cond:
                    yr = bt.atp_yield(model, cond[1], cond[2], kos=cond[3], pfba=True, top=12)
                    route = " | ".join(f"{e['reaction']}:{e['flux']}" for e in yr.get("energy_fluxes", [])[:12])
                    break
        diag.append({**rj, "violations_on_final_model": json.dumps({k: [round(a, 4), b] for k, (a, b) in bad.items()}),
                     "still_violates_on_final_model": bool(bad), "energy_route_pFBA": route})
    return res, rows, diag, info


def classify_gapfilled(rows):
    suspects = {"rxn01313": "animal-type tetrahydrobiopterin (BH4) recycling",
                "rxn01315": "phenylalanine 4-hydroxylase (BH4): animal-type, not typical of fungi",
                "rxn03393": "bacterial-type ubiquinone-8 (UbiD) route; needed only because bio1 demands Q8 in c0",
                "rxn03394": "bacterial-type ubiquinone-8 route (UbiH)", "rxn03395": "bacterial-type UQ8 route (UbiG)",
                "rxn03893": "octaprenyl-4-hydroxybenzoate transferase (UQ8; fungi make UQ9/UQ10)",
                "rxn13647": "nitrite reductase (ubiquinol-8, periplasm): bacterial respiratory reaction",
                "rxn13782": "KBase massless macromolecule flag (Protein biosynthesis); required by bio1",
                "rxn13783": "KBase massless macromolecule flag (DNA replication); required by bio1",
                "rxn13784": "KBase massless macromolecule flag (RNA transcription); required by bio1",
                "rxn05514": "Ca2+/H+ antiporter run as Ca2+ uptake (no fungal uptake evidence)",
                "rxn00399": "nitric-oxide synthase (Arg + NADPH + O2): animal-type, not expected in fungi",
                "rxn03990": "NO dioxygenase; only needed to dispose of NO from rxn00399",
                "rxn13477": "hexaprenyl-diphosphate synthase (EC 2.5.1.83, FPP + 3 IPP -> C30; COQ1-type, Q6 side chain; no GPR although PF00348 genes exist)"}
    for r in rows:
        r["fungal_evidence"] = suspects.get(r["seed_id"], "not_checked")
        r["gpr"] = "none (template gapfill, no gene assigned)"
    return rows


def limitation_table(model, md, label, top=12):
    """Exchanges at their uptake bound in the blank growth optimum with non-zero reduced cost."""
    out = []
    with model:
        apply_media_json(model, md)
        sol = model.optimize()
        if sol.status != "optimal":
            return out
        rc = sol.reduced_costs
        for r in model.exchanges:
            v = sol.fluxes[r.id]
            if r.lower_bound < 0 and abs(v - r.lower_bound) < 1e-7 and abs(rc[r.id]) > 1e-7:
                out.append({"model": label, "exchange": r.id, "uptake": round(-v, 8), "reduced_cost": round(float(rc[r.id]), 4),
                            "name": next(iter(r.metabolites)).name})
    out.sort(key=lambda x: x["reduced_cost"])
    return out[:top]


def prototrophy_checks(model, md, label):
    rows = []
    with model:
        apply_media_json(model, md)
        g0 = model.slim_optimize()
    for cpd, v in md.items():
        if v["ex_lb"] >= 0 or cpd in ("cpd00001", "cpd00067"):
            continue
        with model:
            apply_media_json(model, md)
            model.reactions.get_by_id(f"EX_{cpd}_e0").lower_bound = 0
            g = model.slim_optimize(error_value=0.0)
        if g < g0 * 0.999:
            rows.append({"model": label, "omitted": cpd, "name": v.get("name", ""), "growth_full": round(g0, 6),
                         "growth_without": round(g, 6), "essential": g < 1e-6})
    return rows


def scenario_block(model, label, md, expr, ds):
    fba_rows, fva_rows, cap_rows, ef_rows = [], [], [], []
    caps = sim.capacity_caps(model, expr)
    for acet in (True, False):
        extra = None if acet else {"rxn05488_c0": (0.0, 0.0)}
        tag = "" if acet else "_noAcetateUptake"
        if not acet and "rxn05488_c0" not in model.reactions:
            continue
        for cond in sim.CONDITIONS:
            o = sim.run_fba(model, md, cond, fva=acet, extra=extra, label="fba" + tag)
            row = o["row"]
            if "fluxes" in o:
                row.update({k: v for k, v in ca.carbon_residual(model, o["fluxes"]).items()
                            if k in ("C_in", "C_out", "C_biomass", "C_residual")})
            row["model"] = label
            fba_rows.append(row)
            for x in o.get("fva", []):
                x["model"] = label
                fva_rows.append(x)
            r = sim.run_capacity(model, md, cond, caps, extra=extra)
            r["layer"] += tag
            r["model"] = label
            cap_rows.append(r)
            for vmax in (100.0, 1000.0, 10000.0):
                for norm in ("condition", "global"):
                    e = sim.run_eflux_layer(model, md, cond, expr, vmax, extra=extra, norm=norm)
                    e["layer"] += tag
                    e["model"] = label
                    ef_rows.append(e)
    return fba_rows, fva_rows, cap_rows, ef_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default="Hfix", choices=["Hfix", "noHfix"])
    ap.add_argument("--aa9-mode", default="oxidative", choices=["or", "oxidative"])   # round 2: was "or"
    ap.add_argument("--ds", default=None, help="SACA=2.45,GFCA=1.8 (PLACEHOLDERS by default)")
    ap.add_argument("--min-growth", type=float, default=0.1)
    ap.add_argument("--skip-stage-b", action="store_true")
    ap.add_argument("--no-acetate-transport", action="store_true")
    a = ap.parse_args()
    ds = dict(xc.DEFAULT_DS) if not a.ds else {k: float(v) for k, v in (x.split("=") for x in a.ds.split(","))}
    T0 = time.time()
    meta = {"base_model": a.base, "aa9_mode": a.aa9_mode, "DS": ds, "DS_status": xc.DS_PLACEHOLDER_NOTE,
            "substrate_cap_glc_eq": sim.SUBSTRATE_CAP, "capacity_ref": sim.CAP_REF, "min_growth": a.min_growth,
            "modelseed_db_rev": msdb_git_rev(), "cobra": cobra.__version__}
    malt = load_media_json("MaltExtract_aerobic")

    # ---------------- stage 0 ----------------
    model, closed = load_base_model(a.base)
    write_tsv(closed, f"{RESULTS}/00_closed_auxiliary_biomass.tsv")
    m0 = matrix_rows(model, "00_base_as_loaded")
    cp_log = ca.fix_class_pool_bridges(model)
    write_tsv(cp_log, f"{RESULTS}/00_class_pool_bridges_fixed.tsv")
    write_tsv([{"species": k, "name": v[0], "formula_C": v[1], "unit_C": v[2], "evidence_reaction": v[3]}
               for k, v in ca.detect_polymer_units(model).items()], f"{RESULTS}/00_polymer_formula_units.tsv")
    m0b = matrix_rows(model, "00b_after_class_pool_fix")
    meta["class_pool_bridges_fixed"] = len(cp_log)

    # ---------------- stage 1 ----------------
    rep = xc.add_extracellular_reactions(model, GATING_TSV, ds, aa9_mode=a.aa9_mode)
    write_tsv(rep, f"{RESULTS}/01_extracellular_reactions.tsv")
    write_tsv(xc.gating_summary(GATING_TSV), f"{RESULTS}/01_gating_summary.tsv")
    # review fix: carbon-creating draft cellulose reactions closed inside add_extracellular_reactions
    write_tsv(model.notes["extracellular"].get("closed_draft_reactions", []),
              f"{RESULTS}/01_closed_draft_carbon_creating.tsv")

    # ---------------- stage 2 ----------------
    before = mc.audit_routes(model, malt)
    write_tsv(before, f"{RESULTS}/02_media_routes_before_transport.tsv")
    ex_added = mc.ensure_exchanges(model, malt)
    added, cands = mc.add_evidence_transporters(model, before, include_acetate=not a.no_acetate_transport)
    after = mc.audit_routes(model, malt)
    write_tsv(added, f"{RESULTS}/02_transporters_added.tsv")
    write_tsv(cands, f"{RESULTS}/02_transport_gapfill_candidates.tsv")
    write_tsv(after, f"{RESULTS}/02_media_routes_after_transport.tsv")
    meta["exchanges_added"] = ex_added

    # ---------------- stage 3 ----------------
    m3 = matrix_rows(model, "03_after_extracellular+transport")
    s3, c3 = substrate_atp(model, "03_after_extracellular+transport", ds)
    save_model(model, "Phch4_2_stage3_extracellular_transport")

    # ---------------- stage 4 ----------------
    tpl, td = asg.load_fungi_template()
    bl = asg.build_blacklist(tpl, td)
    write_tsv(bl, f"{RESULTS}/04_gapfill_blacklist.tsv")
    blids = {r["reference_id"] for r in bl}
    protected = {r.id for r in model.reactions}
    resA, rowsA, diagA, infoA = gapfill_stage(model, tpl, blids, malt, "MaltExtract_aerobic", a.min_growth,
                                              "gapfill_A_MaltExtract_aerobic", protected)
    rowsA = classify_gapfilled(rowsA)
    write_tsv(rowsA, f"{RESULTS}/04A_gapfilled_reactions.tsv")
    write_tsv(resA["rounds"], f"{RESULTS}/04A_gapfill_rounds.tsv")
    write_tsv(diagA, f"{RESULTS}/04A_gapfill_rejected.tsv")
    write_tsv(resA["bisection_log"], f"{RESULTS}/04A_bisection_log.tsv")
    gA, resA_c = asg.growth_carbon_residual(model, malt)
    mA = matrix_rows(model, "04A_after_gapfill_malt")
    sA, cA = substrate_atp(model, "04A_after_gapfill_malt", ds)
    limA = limitation_table(model, malt, "04A")
    protA = prototrophy_checks(model, malt, "04A")
    pathA = save_model(model, "Phch4_2_gapfilled_A_maltextract")
    modelA = model.copy()

    stageB = {}
    mB, sB, cB, limB, protB, rowsB = [], [], [], [], [], []
    if not a.skip_stage_b:
        mmd = minimal_medium()
        json.dump(mmd, open(f"{RESULTS}/04B_minimal_medium.json", "w"), indent=1)
        protected = {r.id for r in model.reactions}
        resB, rowsB, diagB, infoB = gapfill_stage(model, tpl, blids, mmd, "MinimalGlc_thiamine", a.min_growth,
                                                  "gapfill_B_minimal_glucose_thiamine", protected)
        rowsB = classify_gapfilled(rowsB)
        write_tsv(rowsB, f"{RESULTS}/04B_gapfilled_reactions.tsv")
        write_tsv(resB["rounds"], f"{RESULTS}/04B_gapfill_rounds.tsv")
        write_tsv(diagB, f"{RESULTS}/04B_gapfill_rejected.tsv")
        write_tsv(resB["bisection_log"], f"{RESULTS}/04B_bisection_log.tsv")
        gB, resB_c = asg.growth_carbon_residual(model, malt)
        gBmin, _ = asg.growth_carbon_residual(model, mmd)
        mB = matrix_rows(model, "04B_after_gapfill_malt+minimal")
        sB, cB = substrate_atp(model, "04B_after_gapfill_malt+minimal", ds)
        limB = limitation_table(model, malt, "04B")
        protB = prototrophy_checks(model, malt, "04B")
        save_model(model, "Phch4_2_gapfilled_B_malt_minimal")
        stageB = {"info": infoB, "rounds": resB["rounds"], "n_added": len(rowsB), "growth_malt": gB,
                  "C_residual_malt": resB_c, "growth_minimal": gBmin, "n_rejected": len(diagB)}
    write_tsv(m0 + m0b + m3 + mA + mB, f"{RESULTS}/03_04_atp_matrix_by_stage.tsv")
    write_tsv(s3 + sA + sB, f"{RESULTS}/03_04_atp_substrates.tsv")
    write_tsv(c3 + cA + cB, f"{RESULTS}/03_04_deacetylation_atp_check.tsv")
    write_tsv(limA + limB, f"{RESULTS}/04_growth_limiting_exchanges_blank.tsv")
    write_tsv(protA + protB, f"{RESULTS}/04_nutrient_requirement_checks.tsv")

    # ---------------- stage 5 ----------------
    expr = sim.load_expression()
    allf, allv, allc, alle = [], [], [], []
    for lbl, mdl in (("A_maltextract_gapfill", modelA), ("B_malt+minimal_gapfill", model if stageB else None)):
        if mdl is None:
            continue
        f, v, c, e = scenario_block(mdl, lbl, malt, expr, ds)
        allf += f
        allv += v
        allc += c
        alle += e
    write_tsv(allf, f"{RESULTS}/05_fba_scenarios.tsv")
    write_tsv(allv, f"{RESULTS}/05_fba_fva_extracellular.tsv")
    write_tsv(allc, f"{RESULTS}/05_capacity_scenarios.tsv")
    write_tsv(alle, f"{RESULTS}/05_eflux_scenarios.tsv")
    caps = sim.capacity_caps(model, expr)
    write_tsv([{"condition": c, "reaction": r, "cap": round(v[0], 4), "GPR_expression_linear": v[1]}
               for (c, r), v in caps.items()], f"{RESULTS}/05_capacity_caps.tsv")

    meta.update({"stageA": {"info": infoA, "rounds": resA["rounds"], "n_added": len(rowsA), "growth_malt": gA,
                            "C_residual_malt": resA_c, "n_rejected": len(diagA)},
                 "stageB": stageB, "transporters_added": [x["reaction"] for x in added],
                 "runtime_s": round(time.time() - T0, 1), "final_model": "models/Phch4_2_gapfilled_B_malt_minimal.json"
                 if stageB else pathA})
    json.dump(meta, open(f"{RESULTS}/run_meta.json", "w"), indent=1, default=str)
    log.info("done in %.1fs", time.time() - T0)


if __name__ == "__main__":
    main()
