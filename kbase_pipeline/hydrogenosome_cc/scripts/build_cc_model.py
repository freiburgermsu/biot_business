"""Build the C. churrovis hydrogenosome model and run the ATP / fermentation-product tests.

usage:
  ~/Documents/py_venv/bin/python build_cc_model.py                       # default fixture
  ~/Documents/py_venv/bin/python build_cc_model.py --base <cobra.json>   # another curated model
  ~/Documents/py_venv/bin/python build_cc_model.py --rebuild 255060/34/1 # redo atp_harness stage C first

Stages (every number goes to ../results/):
  S0  base = atp_harness curated Caesom1 (directions restored + audits; 0 ATP everywhere)
  S1  block mitochondrial / bacterial respiration (+ 4 justified extra blocks)
  S2  add the hydrogenosome module (synthesis.md section 3)
  S3  re-run energy-cycle / redox-sink audits, protecting the module
  S4  biomass variants (i) no sterols, (ii) ergosterol uptake
  S5  ATP matrix per stage; fermentation-product profile at max ATP (+ KO sensitivity)
  S6  bio1 precursor producibility on MaltExtract_anaerobic (pre-gapfill)
Outputs: results/Caecom1_hydrogenosome.json (cobra JSON) and TSV/JSON tables (see README).
READ-ONLY with respect to KBase.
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
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402

ROOT = hy.ROOT
RES = os.path.join(ROOT, "results")
DEFAULT_BASE = os.path.join(hy.PIPE, "atp_harness", "results", "Caesom1_curated.json")
MEDIA_DIR = os.path.join(hy.PIPE, "media", "out")

CONDITIONS = [
    ("glucose_anaerobic", bt.GLUCOSE, False),
    ("glucose_aerobic(O2 offered)", bt.GLUCOSE, True),
    ("no_carbon_anaerobic", None, False),
    ("no_carbon_aerobic", None, True),
    ("acetate_anaerobic", bt.ACETATE, False),
]
REDOX_CARRIERS = bt.REDOX_TEST_CARRIERS + [
    ("cpd11621_m0", "cpd11620_m0", False),   # ferredoxin, hydrogenosome
    ("cpd00006_m0", "cpd00005_m0", True),    # NADP+/NADPH, hydrogenosome
]
# KO sensitivity for the product profile (anaerobic glucose)
SENSITIVITY = {
    "full_module": [],
    "PFOR_off(PFL_only)": ["rxn05938_m0"],
    "PFL_off(PFOR_only)": ["rxn00157_m0", "rxn00157_c0"],
    "bifurcating_Hyd_off": ["rxn16350_m0"],
    "all_hydrogenases_off": ["rxn16350_m0", "rxn05759_m0"],
    "FRD_placeholder_off": ["rxn00284_m0"],
    "ASCT_off": ["rxn25164_m0"],
    "SCS_off": ["rxn00285_m0"],
    "PEPCK_off(both)": ["rxn00247_c0", "rxn00305_c0"],
    "D-LDH_off": ["rxn00500_c0"],
    "ADHE_off": ["rxn00171_c0", "rxn00543_c0"],
}


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def matrix(m, label):
    rows, det = bt.run_atp_matrix(m, conditions=CONDITIONS, label=label)
    for r in rows:
        r["flag"] = bt.flag_yield(r["condition"].split("(")[0], r["ATP_per_carbon"], r["status"])
    return rows, det


def energy_rows(det, label):
    out = []
    for d in det:
        for e in d.get("energy_fluxes", []):
            out.append({"model": label, "condition": d["condition"], **e})
    return out


def load_media_bounds(name):
    """media/out/<name>.json -> {cpd: (ex_lb, ex_ub)} (cobra sign convention)."""
    d = json.load(open(os.path.join(MEDIA_DIR, f"{name}.json")))
    return {c: (v["ex_lb"], v["ex_ub"]) for c, v in d.items()}


def open_biomass_sink(m):
    """bt.apply_media closes every SK_/DM_; the biomass pseudo-metabolite cpd11416_c0 needs its sink."""
    for rid in ("SK_cpd11416_c0",):
        if rid in m.reactions:
            m.reactions.get_by_id(rid).bounds = (0, 1000)


def apply_growth_media(m, media):
    """Growth-media setup: every EX_ closed for uptake (secretion open), media bounds applied,
    SK_/DM_ closed except the biomass sink. Single-metabolite pseudo-reactions that are not
    exchanges/sinks (template 'universal'/'conditional' rxn13782/3/4 = protein/DNA/RNA token
    producers added by gapfilling) are left as they are (bt.apply_media would close them)."""
    for r in m.boundary:
        if r.id.startswith("EX_"):
            r.bounds = (0, 1000)
        elif r.id.startswith(("SK_", "DM_")):
            r.bounds = (0, 0)
    missing = []
    for cpd, (lb, ub) in media.items():
        rid = f"EX_{cpd}_e0"
        if rid in m.reactions:
            m.reactions.get_by_id(rid).bounds = (lb, ub)
        else:
            missing.append(cpd)
    open_biomass_sink(m)
    return missing


def precursor_producibility(m, media, biomass="bio1"):
    """Max demand flux for each bio1 reactant on `media` (all boundaries closed except media +
    secretion; O2 per media). 0 means the precursor cannot be made / taken up."""
    rows = []
    b = m.reactions.get_by_id(biomass)
    with m:
        apply_growth_media(m, media)
        for r in m.reactions:
            if r.id.startswith("bio"):
                r.bounds = (0, 0)
        bt.relax_maintenance(m)
        for met, c in sorted(b.metabolites.items(), key=lambda t: t[0].id):
            if c >= 0:
                continue
            with m:
                dm = cobra.Reaction("DMTEST_" + met.id, lower_bound=0, upper_bound=1000)
                dm.add_metabolites({met: -1})
                m.add_reactions([dm])
                m.objective = dm
                v = m.slim_optimize(error_value=float("nan"))
            note = ""
            if hy.bt.base_id(met) in ("cpd17041", "cpd17042", "cpd17043"):
                note = "pseudo-metabolite; produced only by template 'universal/conditional' rxn13782/3/4 (absent from the draft)"
            elif hy.bt.base_id(met) == "cpd11493":
                note = "ACP is recycled (bio1 returns apo-ACP); a net-demand test cannot succeed without biomass flux"
            rows.append({"biomass": biomass, "metabolite": met.id, "name": met.name, "coef": c,
                         "max_demand": None if v != v else round(v, 6),
                         "producible": (v == v and v > 1e-6), "note": note})
    return rows


def growth(m, media, biomass):
    with m:
        apply_growth_media(m, media)
        for r in m.reactions:
            if r.id.startswith("bio") and r.id != biomass:
                r.bounds = (0, 0)
        m.objective = biomass
        v = m.slim_optimize(error_value=float("nan"))
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", default=DEFAULT_BASE, help="curated cobra JSON (atp_harness Caesom1_curated.json)")
    ap.add_argument("--rebuild", default=None, help="KBase ref: rerun atp_harness stage C (restore + audits) from the raw draft")
    ap.add_argument("--strict-evidence", action="store_true", help="GPRs only from energy_markers_Caecom1.tsv")
    ap.add_argument("--ppdk", action="store_true", help="also add PPDK rxn00151_c0 (gene-supported extra)")
    ap.add_argument("--out", default=os.path.join(RES, "Caecom1_hydrogenosome.json"))
    a = ap.parse_args()
    os.makedirs(RES, exist_ok=True)
    meta = {"base": a.base, "rebuild": a.rebuild, "strict_evidence": a.strict_evidence, "ppdk": a.ppdk,
            "cobra": cobra.__version__, "solver": str(cobra.Configuration().solver.__name__)}

    # ---------------- S0 base
    if a.rebuild:
        log(f"S0: rebuilding curated base from {a.rebuild} (atp_harness stage C)")
        m = bt.load_kbase_model(a.rebuild)
        cf = bt.load_kbase_model("251530/2/2")
        rlog = bt.restore_directions(m, cfcmm=bt.cfcmm_directions(cf), template=bt.load_template_directions())
        protect = {x["reaction"] for x in rlog if x["rule"].startswith(("cfcmm_", "etc_redox", "pump_rule", "hydrolysis_rule"))}
        aud = bt.audit_energy_cycles(m, protect=protect) + bt.audit_redox_sinks(m, protect=protect) \
            + bt.audit_redox_shuttles(m, protect=protect)
        bt.write_tsv(aud, os.path.join(RES, "S0_rebuild_audit_log.tsv"))
    else:
        log(f"S0: loading curated base {a.base}")
        m = cobra.io.load_json_model(a.base)
    m.id = "Caecom1_hydrogenosome"
    meta["base_counts"] = {"reactions": len(m.reactions), "metabolites": len(m.metabolites), "genes": len(m.genes)}
    all_rows, energy = [], []
    r0, d0 = matrix(m, "S0_base_curated")
    all_rows += r0

    # ---------------- gene evidence
    ev, ev_table = hy.load_gene_evidence(supplement=not a.strict_evidence)
    bt.write_tsv(ev_table, os.path.join(RES, "gene_evidence_Caecom1.tsv"))
    json.dump(ev, open(os.path.join(RES, "gene_evidence_Caecom1.json"), "w"), indent=1)
    log(f"gene evidence: {len(ev)} roles with a GPR")

    # ---------------- S1 block respiration
    blog = hy.block_aerobic_respiration(m)
    bt.write_tsv(blog, os.path.join(RES, "S1_blocked_respiration.tsv"))
    log(f"S1: {sum(1 for x in blog if x.get('mode') not in ('absent_in_model',))} reactions blocked/constrained")
    r1, d1 = matrix(m, "S1_respiration_blocked")
    all_rows += r1

    # ---------------- S2 hydrogenosome module
    alog = hy.add_hydrogenosome(m, ev, include_optional=("ppdk",) if a.ppdk else ())
    module_ids = [x["id"] for x in alog if x.get("action", "").startswith(("added", "existing_reaction_updated"))
                  and x["id"] in m.reactions]
    bt.write_tsv(alog, os.path.join(RES, "S2_hydrogenosome_edit_log.tsv"))
    log(f"S2: {sum(1 for x in alog if x.get('action') == 'added')} reactions added, "
        f"{sum(1 for x in alog if str(x.get('action','')).startswith('existing'))} updated, "
        f"{sum(1 for x in alog if x.get('action') == 'added_exchange')} exchanges added")
    r2, d2 = matrix(m, "S2_module_added")
    all_rows += r2

    # ---------------- S3 audits (module protected)
    protect = set(module_ids) | {"rxn00062_c0"}
    aud = bt.audit_energy_cycles(m, protect=protect)
    # Redox-sink audit: H2 evolution (H+ as electron acceptor) is a LEGITIMATE electron sink of this
    # organism, so H2 export is closed while the audit looks for electron sinks WITHOUT an acceptor
    # (otherwise the audit 'fixes' the hydrogenase route itself). Restored afterwards.
    h2_out = hy._transports_between(m, "cpd11640", hy.CYT, hy.EXT)
    saved = {r.id: r.bounds for r in h2_out}
    for r in h2_out:
        r.bounds = (0, 0)
    aud += bt.audit_redox_sinks(m, carriers=REDOX_CARRIERS, protect=protect)
    for rid, b in saved.items():
        m.reactions.get_by_id(rid).bounds = b
    for x in aud:
        x["stage"] = "S3"
    bt.write_tsv(aud, os.path.join(RES, "S3_audit_log.tsv"))
    log(f"S3: {sum(1 for x in aud if x.get('reaction'))} audit fixes")
    r3, d3 = matrix(m, "S3_final")
    all_rows += r3
    energy += energy_rows(d3, "S3_final")

    # ---------------- S4 biomass variants
    blg = hy.make_biomass_variants(m)
    bt.write_tsv(blg, os.path.join(RES, "S4_biomass_variants.tsv"))

    # ATP matrix after S4 (new transport/exchange must not change it)
    r4, d4 = matrix(m, "S4_with_biomass_variants")
    all_rows += r4
    bt.write_tsv(all_rows, os.path.join(RES, "atp_matrix.tsv"))
    bt.write_tsv(energy, os.path.join(RES, "atp_energy_fluxes_final.tsv"))

    # ---------------- S5 product profiles
    prof_rows, summ_rows = [], []
    for name, kos in SENSITIVITY.items():
        s, rows = hy.product_profile(m, bt.GLUCOSE, aerobic=False, kos=kos, fractions=(1.0, 0.5))
        s["scenario"] = name
        summ_rows.append(s)
        for r in rows:
            r["scenario"] = name
        prof_rows += rows
    s, rows = hy.product_profile(m, bt.GLUCOSE, aerobic=True, kos=[], fractions=(1.0,))
    s["scenario"] = "full_module_O2_offered"
    summ_rows.append(s)
    for r in rows:
        r["scenario"] = "full_module_O2_offered"
    prof_rows += rows
    bt.write_tsv(summ_rows, os.path.join(RES, "S5_product_profile_maxATP_summary.tsv"))
    bt.write_tsv(prof_rows, os.path.join(RES, "S5_product_profile_maxATP_fva.tsv"))

    # flux table of the module at max ATP (full module, anaerobic glucose)
    res = bt.atp_yield(m, bt.GLUCOSE, False)
    fl = res.get("_fluxes")
    mod_rows = []
    for row in hy.reaction_table(m, module_ids + [x["reaction"] for x in blog if x.get("reaction") in m.reactions]):
        row["flux_maxATP_glc_anaerobic_pFBA"] = round(float(fl[row["id"]]), 4) if fl is not None else None
        mod_rows.append(row)
    bt.write_tsv(mod_rows, os.path.join(RES, "S5_module_reactions_and_fluxes.tsv"))
    # diagnostic: elementally unbalanced reactions (model formulas) carrying flux at max ATP
    unb = []
    with m:
        atp_rxn, sign, _ = bt._setup_atp_problem(m, bt.GLUCOSE, False, 1.0, ())
        m.slim_optimize()
        pf = cobra.flux_analysis.pfba(m, fraction_of_optimum=1.0).fluxes
    for rid, v in pf.items():
        r = m.reactions.get_by_id(rid)
        if abs(v) < 1e-6 or r.boundary or any(not x.formula for x in r.metabolites):
            continue
        mb = {k: c for k, c in r.check_mass_balance().items() if k not in ("charge", "R") and abs(c) > 1e-9}
        if mb:
            unb.append({"reaction": rid, "flux_pFBA_maxATP_glc_anaerobic": round(float(v), 4), "imbalance_model_formulas": json.dumps(mb),
                        "compartments": ",".join(sorted(bt.reaction_compartments(r))), "gpr": r.gene_reaction_rule[:60],
                        "equation": r.build_reaction_string()[:200]})
    bt.write_tsv(unb, os.path.join(RES, "S5_unbalanced_reactions_in_maxATP_flux.tsv"))

    # ---------------- S6 precursor producibility and growth (pre-gapfill)
    gr_rows, pre_rows = [], []
    me_an = load_media_bounds("MaltExtract_anaerobic")
    me_an_erg = dict(me_an)
    me_an_erg["cpd01170"] = (-1.0, 1000)   # ergosterol supplement (NOT in the malt-extract profile)
    for bm, media, mname in [("bio1", me_an, "MaltExtract_anaerobic"),
                             ("bio1_nosterol", me_an, "MaltExtract_anaerobic"),
                             ("bio1_ergosterol", me_an_erg, "MaltExtract_anaerobic+ergosterol")]:
        v = growth(m, media, bm)
        gr_rows.append({"stage": "pre-gapfill", "biomass": bm, "media": mname, "growth": v})
        pre = precursor_producibility(m, media, bm)
        for p in pre:
            p["media"] = mname
        pre_rows += pre
    bt.write_tsv(gr_rows, os.path.join(RES, "S6_growth_pregapfill.tsv"))
    bt.write_tsv(pre_rows, os.path.join(RES, "S6_precursor_producibility_pregapfill.tsv"))
    meta["not_producible_pregapfill"] = {bm: [p["metabolite"] for p in pre_rows if p["biomass"] == bm and not p["producible"]]
                                         for bm in ("bio1", "bio1_nosterol", "bio1_ergosterol")}

    meta["final_counts"] = {"reactions": len(m.reactions), "metabolites": len(m.metabolites), "genes": len(m.genes)}
    meta["module_ids"] = module_ids
    m.notes["hydrogenosome_build"] = json.dumps({k: meta[k] for k in ("base", "strict_evidence", "ppdk")})
    cobra.io.save_json_model(m, a.out)
    json.dump(meta, open(os.path.join(RES, "build_meta.json"), "w"), indent=1, default=str)
    log(f"saved {a.out}")
    # console summary
    df = pd.DataFrame(all_rows)
    print(df.pivot_table(index="model", columns="condition", values="ATP_per_carbon", aggfunc="first").to_string())
    print(pd.DataFrame(summ_rows)[["scenario", "ATP_per_carbon", "status"] +
                                  [c for c in pd.DataFrame(summ_rows).columns if c.startswith("pFBA_")]].to_string())
    print(pd.DataFrame(gr_rows).to_string())


if __name__ == "__main__":
    main()
