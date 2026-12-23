"""cc_full.py - C. churrovis (Caecom1) integration chain on the FULL-GENE Track A v2 draft.

Stages (a stage-table row - anaerobic ATP matrix, no-carbon tests, ATP/GTP/PPi from nothing and reductant drains in
EVERY compartment, electron creation, O2/H2O2 creation with O2 closed, DB-direction violations, growth per biomass
variant - is written after EVERY stage):
  s0  load Track A v2 full-gene draft (276551/10/1 genome; 830 rxns, 387 genes) + direction_report
  s1  restore_directions (gut-fungal exclusions) + GLOBAL ModelSEED-DB direction enforcement with whitelist (C1)
      + oxidant irreversibility rule (C1) + custom-NAD namespace blocks + energy-cycle / redox-sink audits
  s2  block aerobic respiration and the spurious CI/CIII/CIV/F1Fo copies (C3; KOfam evidence table)
  s3  hydrogenosome module with evidence GPRs (C3: Piromyces-anchored + KOfam + Pfam; GTP-PEPCK, no PK, no PPDK)
  s4  vitamin biosynthesis genes (V1): KOfam genes -> missing Fungi-template reactions added with GPRs
  s5  extracellular CAZyme layer (X1: full_annotation/dbcan GPRs, cellulosome-aware, truncated models flagged)
  s6  biomass variants sterol {none, ergosterol} x heme {none, hemin} (C2)
  s7  ATP-safe anaerobic gapfill on the vitamin-open medium MaltExtract_anaerobic_gapfill, per variant
  s8  gapfill of the remainder on the SIMULATION medium MaltExtract_anaerobic, per variant (V1)
  s9  acceptance audits incl. the O2/H2O2 creation test, vitamin classification
  s10 scenarios on MaltExtract_anaerobic (blank / +cellulose), max-ATP product spectrum, glucose ATP yield
v2 (2026-11-20; see README 'Version 2'):
  C-D2 glycogen = one anhydroglucosyl residue (formula C6H10O5, every glycogen reaction on that basis, bio coefficient
       rescaled at constant mass); ACP family in the DB convention (phosphopantetheine arm explicit, carrier R omitted);
       s9 STRICT carbon balance (carbon atoms as written, no unit allowance)
  C-4a s4 KEGG-module pass (vitamin/precursor/amino-acid modules of the Pc chain + terpenoid M00095/M00849/M00367):
       missing module steps with an assigned module-KO gene added before gapfill (template, then DB, then module direction)
  C-4b s7/s8 gapfilled reactions get a GPR only from KOfam-assigned genes whose KO EC equals the reaction's DB EC
  C-5  tetrahymanol: HMGR (class II gene_1025, NADPH form, reductive) + squalene-tetrahymanol cyclase rxn02064 (gene_7790)
       at s4; biomass variant bio1_tetrahymanol_hemin at s6 (recommended); coefficient sensitivity in s10
usage (poplar): BIOT_MSDB_DIR=<snapshot>/Biochemistry python -I cc_full.py --out <dir> [--min-obj 0.01]
READ-ONLY with respect to KBase (no fetch: cached public objects only).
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
import cc_full_lib as L  # noqa: E402

# v2: FVA worker processes capped (poplar is shared; cobra's default is one process per CPU)
cobra.Configuration().processes = int(os.environ.get("BIOT_PROCESSES", "4"))
from cc_full_lib import bt, hy, ca, cg  # noqa: E402
import cc_curation as cc  # noqa: E402
sys.path.append(os.path.join(os.path.dirname(HERE), "pc"))
import v4_links as v4  # noqa: E402  (approved KEGG-reaction gene links, shared with the Phchr4_2 chain)

# v2 C-D2: the residue-basis polymer / ACP-family repair replaces cc_curation.apply_polymer_repairs everywhere it is
# called (s1 here, the gapfill candidate pool in cc_gapfill.make_gapfiller, and after every gapfill integration)
cc.apply_polymer_repairs = L.apply_polymer_units

ap = argparse.ArgumentParser()
ap.add_argument("--out", default=os.path.join(HERE, "results"))
ap.add_argument("--min-obj", type=float, default=0.01)
ap.add_argument("--stop-after", default="s10")
A = ap.parse_args()
OUT = A.out
MOD = os.path.join(OUT, "models")
os.makedirs(MOD, exist_ok=True)
T0 = time.time()
STAGES = ["s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8", "s9", "s10"]
STAGE_ROWS, AUDIT_ROWS, REDOX_ROWS, OX_ROWS = [], [], [], []
VARIANTS = L.VARIANTS
GLUCAN_EX = "EX_glucan_unit_e0"


def log(msg):
    print(time.strftime("%H:%M:%S"), f"[{round(time.time() - T0)}s]", msg, flush=True)


def w(rows, name):
    bt.write_tsv(rows, os.path.join(OUT, name))


def save(model, name):
    cobra.io.save_json_model(model, os.path.join(MOD, name), sort=True)


def ox_media():
    g = L.load_media_bounds("MaltExtract_anaerobic_gapfill")
    for v in VARIANTS:
        g.update(L.variant_supplements(v))
    return {"MaltExtract_anaerobic_gapfill+ergosterol+heme": g, "ALL_UPTAKES_OPEN_except_O2/H2O2/O2-": "ALL_OPEN"}


OXMED = ox_media()


def stage_row(model, label, note="", variants=None):
    t0 = time.time()
    row, aud = ca.stage_row(model, label, full=True)
    for a in aud:
        a["stage"] = label
        if a["artifact"]:
            _, a["route_pFBA"] = ca.phosphate_from_nothing(model, a["kind"], a["compartment"], a["H_exchange_open"],
                                                           a["O2_offered"], route=True)
    AUDIT_ROWS.extend(aud)
    red = L.redox_report_full(model)
    for x in red:
        x["stage"] = label
    REDOX_ROWS.extend(red)
    vals = [x["max_flux_no_carbon"] for x in red if x["max_flux_no_carbon"] is not None]
    row["max_reductant_drain_or_H2/formate_no_carbon(every compartment, incl. Fd)"] = max(vals) if vals else 0.0
    row["n_redox_tests"] = len(red)
    row["redox_failures"] = ";".join(sorted({x["test"] for x in red if not x["pass"]}))[:400]
    ox = L.oxidant_creation_test(model, OXMED)
    for x in ox:
        x["stage"] = label
    OX_ROWS.extend(ox)
    row["max_O2_production_O2_closed"] = max([x["max_production"] for x in ox if x["species"] == "O2"], default=0.0)
    row["max_H2O2_production_O2_closed"] = max([x["max_production"] for x in ox if x["species"] == "H2O2"], default=0.0)
    row["max_superoxide_production_O2_closed"] = max([x["max_production"] for x in ox if x["species"] == "superoxide"], default=0.0)
    row["n_oxidant_tests"] = len(ox)
    row["n_db_direction_violations(excl. whitelist)"] = len(L.db_violations(model))
    r_ = bt.atp_yield(model, bt.GLUCOSE, False, kos=[k for k in HYD_KO if k in model.reactions], pfba=False)
    row["ATP_glucose_anaerobic_PFOR_PFL_off(cytosolic guard)"] = r_.get("yield_")
    row["n_genes"] = len(model.genes)
    for v in (variants or [x for x in VARIANTS if x in model.reactions]):
        row[f"growth_{v}_MaltExtract_anaerobic"] = L.growth(model, L.variant_media("MaltExtract_anaerobic", v), v)
        row[f"growth_{v}_MaltExtract_anaerobic_gapfill"] = L.growth(model, L.variant_media("MaltExtract_anaerobic_gapfill", v), v)
    row["note"] = note
    row["seconds"] = round(time.time() - t0)
    STAGE_ROWS.append(row)
    w(STAGE_ROWS, "CCF_stage_table.tsv")
    w(AUDIT_ROWS, "CCF_compartment_audit.tsv")
    w(REDOX_ROWS, "CCF_redox_audit.tsv")
    w(OX_ROWS, "CCF_oxidant_creation_test.tsv")
    log(f"[stage] {label}: glc_an={row['ATP_glucose_anaerobic']} glc_O2={row['ATP_glucose_O2_offered']} "
        f"noC={row['ATP_no_carbon_anaerobic']}/{row['ATP_no_carbon_aerobic']} ATP0={row['max_ATP_from_nothing_any_compartment']} "
        f"GTP0={row['max_GTP_from_nothing_any_compartment']} PPi0={row['max_PPi_from_nothing_any_compartment']} "
        f"e-={row['max_reduced_product_no_carbon_10ATP']} red={row['max_reductant_drain_or_H2/formate_no_carbon(every compartment, incl. Fd)']} "
        f"O2={row['max_O2_production_O2_closed']} H2O2={row['max_H2O2_production_O2_closed']} "
        f"DBviol={row['n_db_direction_violations(excl. whitelist)']} ({row['seconds']}s)")
    return row


def done(stage):
    return STAGES.index(stage) >= STAGES.index(A.stop_after)


# ---------------------------------------------------------------------------------------------- gapfill helpers
_orig_safety = cg.safety_profile


def safety_profile_cc(model, target):
    """round-2 acceptance profile + O2/H2O2 creation (gapfill medium + supplements, O2 closed) must stay 0."""
    out = _orig_safety(model, target)
    ox = L.oxidant_creation_test(model, {"gf": OXMED["MaltExtract_anaerobic_gapfill+ergosterol+heme"]}, route=False)
    out["O2_H2O2_creation_max"] = max((x["max_production"] for x in ox), default=0.0)
    # cytosolic over-yield guard: with pyruvate entry into acetyl-CoA blocked (PFOR, PFL) the glucose ATP yield may not
    # rise above the pre-gapfill value (catches NTP-forming loops that keep the overall maximum at 4)
    r = bt.atp_yield(model, bt.GLUCOSE, False, kos=[k for k in HYD_KO if k in model.reactions], pfba=False)
    y = r.get("yield_")
    out["ATP_glucose_anaerobic_PFOR_PFL_off"] = float("nan") if y is None else float(y)
    return out


HYD_KO = ("rxn05938_m0", "rxn00157_m0", "rxn00157_c0")


cg.safety_profile = safety_profile_cc


def prepare_for_gapfill(m, target, medium):
    # only SK_/DM_ pseudo-boundaries are closed (not the template protein/DNA/RNA token reactions rxn13782/3/4, which
    # are single-metabolite 'boundary' reactions added by the s7 gapfill and needed by the biomass)
    for r in m.boundary:
        if r.id.startswith(("SK_", "DM_")) and r.id != "SK_cpd11416_c0":
            r.bounds = (0, 0)
    for r in m.reactions:
        if r.id.startswith("bio") and r.id != target:
            r.bounds = (0, 0)
    L.apply_growth_media(m, medium)
    m.objective = target


def run_gapfill(model_b, tpl, tpl_types, blacklist, target, min_obj, medium, medium_id, tag):
    from modelseedpy.core.msmedia import MSMedia
    mg = ca.canonical(model_b)
    prepare_for_gapfill(mg, target, medium)
    g0 = mg.slim_optimize(error_value=float("nan"))
    msm = MSMedia.from_dict({k: tuple(v) for k, v in sorted(medium.items())})
    msm.id = msm.name = medium_id
    t0 = time.time()
    gf, info = cg.make_gapfiller(mg, tpl, blacklist, target, min_obj)
    pool_rows = L.restrict_gapfill_pool(gf)
    info["pool_direction_rule_restrictions"] = ";".join(f"{x['reaction']}:{x['rule']}:-{x['removed']}" for x in pool_rows)
    filt = ca.canonical(model_b)
    baseline = cg.safety_profile(filt, target)
    res = cg.atp_safe_gapfill(filt, gf, msm, baseline, target, min_obj)
    final = ca.canonical(model_b)
    rows = []
    att = []
    if res["accepted"] is not None:
        rows = cg.integrate(final, gf.gfmodel, res["accepted"], tpl_types, tag)
        cc.apply_polymer_repairs(final, stage=f"{tag}_integrate")
        # v2 C-4b: GPRs from EC-exact KOfam-assigned genes on the gapfilled reactions
        att = L.attach_kofam_gprs_to_gapfilled(final, rows, tag, target)
        # v3 (2026-12-23): the user-approved KEGG-reaction gene links (integration/pc/v4_links.py; MTHFR gene_1119)
        res["kegg_rn_links"] = [dict(x, biomass=target) for x in v4.attach_links(
            final, gene_ko_tsv=L.GENE_KO, stage=tag, org="Caecom1")]
        by = {x["reaction"]: x for x in att}
        for r in rows:
            x = by.get(r["reaction"], {})
            r["kofam_ec_exact_action"] = x.get("action", "")
            r["gpr_after(C-4b)"] = x.get("gpr_after", "")
            r["kofam_ec_exact_evidence"] = x.get("evidence", "")
            rr = final.reactions.get_by_id(r["reaction"]) if r["reaction"] in final.reactions else None
            dc = L.reaction_carbon_imbalance(rr) if rr is not None else None
            r["C_imbalance_explicit_atoms"] = "" if dc is None else round(dc, 6)
    added = [r["reaction"] for r in rows]
    post_db = L.enforce_db_directions(final, tag, only_ids=set(added))
    post_ox = L.apply_oxidant_rule(final, tag, only_ids=set(added))
    post_ox += [dict(x, action="carboxylase_" + x["action"]) for x in L.apply_carboxylase_rule(final, tag, only_ids=set(added))]
    post_ox += [dict(x, action="hydrolysis_" + x["action"]) for x in L.apply_hydrolysis_rule(final, tag, only_ids=set(added))]
    info.update({"biomass": target, "medium": medium_id, "growth_before": g0, "seconds": round(time.time() - t0, 1),
                 "baseline": json.dumps(baseline, sort_keys=True),
                 "status": "solved" if res["accepted"] is not None else "no_accepted_solution",
                 "n_added": len(rows), "n_rounds": len(res["rounds"]), "n_rejected": len(res["rejected"]),
                 "n_kofam_gpr_attached(C-4b)": sum(1 for x in att if x["action"] == "GPR_attached"),
                 "post_db_direction_changes": sum(1 for x in post_db if x["action"] != "whitelisted_kept"),
                 "post_oxidant_rule_changes": sum(1 for x in post_ox if x["action"] not in ("already_oxidant_consuming", "carboxylase_already_carboxylating", "hydrolysis_already_hydrolysis"))})
    for x in res["rounds"] + res["rejected"] + res["bisection_log"]:
        x["biomass"], x["tag"] = target, tag
    res["kofam_attachments"] = att
    return ca.canonical(final), rows, info, res


# ---------------------------------------------------------------------------------------------- V1 classification
def reaction_tier(model, rid, s4_added, s4_gpr_set, stage_of):
    """v2 gene-support tier of a reaction: gapfilled gene-less (s7/s8) | gapfilled + KOfam GPR (s7/s8, C-4b) |
    s4 addition (vitamin EC pass, KEGG-module pass, C-5) | s4 GPR set on a gene-less model reaction | model (draft, s1-s3, s5)."""
    r = model.reactions.get_by_id(rid)
    if rid in stage_of:
        if r.notes.get("gpr_status") == L.GAPFILL_KOFAM_STATUS:
            return f"gapfill_kofam_{stage_of[rid]}"
        return f"gapfill_geneless_{stage_of[rid]}" if not r.gene_reaction_rule.strip() else f"gapfill_with_gpr_{stage_of[rid]}"
    if rid in s4_added:
        return "s4_added"
    if rid in s4_gpr_set:
        return "s4_gpr_set"
    return "model"


def vitamin_classification(model, target, s4_added, gapfilled_ids, s4_gpr_set=()):
    """Per vitamin on the SIMULATION medium (+ variant supplements) with the vitamin's uptake closed: max demand of its
    cofactor form (a) with the GENE-LESS gapfill additions blocked, (b) with them open.
    Gene-less = no GPR after C-4b: every s8 addition without GPR, plus the s7 additions without GPR whose DB EC is one of
    THIS vitamin's VITAMIN_ECS (verification fix 3, 2026-11-13). v2: gapfilled reactions that received a KOfam GPR
    (C-4b, EC-exact) are NOT blocked; they are a separate tier in the route counts.
    Case: (a) > 0 -> 'genes (...)' naming the gene-supported tiers that carry the route (own s4 additions, gapfilled
    reactions with KOfam GPR); only (b) > 0 -> 'gapfilled gene-less (stages)'; else 'uptake only'."""
    rows = []
    med = L.variant_media("MaltExtract_anaerobic", target)
    stage_of = dict(gapfilled_ids)
    s4_gpr_set = set(s4_gpr_set)
    rxn_db = L.hy.load_msdb()[0]

    def _ecs(rid):
        rec = rxn_db.get(rid.rsplit("_", 1)[0]) or {}
        return {e for e in str(rec.get("ec_numbers") or "").split("|") if e and e != "null"}

    cand = [r for r in sorted(stage_of) if r in model.reactions and not model.reactions.get_by_id(r).boundary
            and not model.reactions.get_by_id(r).gene_reaction_rule]
    for vit, ex in L.VITAMIN_EXCHANGE.items():
        tgt = f"{L.VITAMIN_TARGET[vit]}_c0"
        vit_ecs = set(L.VITAMIN_ECS.get(vit, ()))
        geneless = [r for r in cand if stage_of[r] == "s8" or (_ecs(r) & vit_ecs)]
        res = {}
        for mode in ("geneless_gapfill_blocked", "all_open"):
            with model:
                m2 = dict(med)
                m2[ex] = (0.0, 1000.0)
                L.apply_growth_media(model, m2)
                for r in model.reactions:
                    if r.id.startswith("bio"):
                        r.bounds = (0, 0)
                if mode == "geneless_gapfill_blocked":
                    for rid in geneless:
                        model.reactions.get_by_id(rid).bounds = (0, 0)
                if tgt not in model.metabolites:
                    res[mode] = (0.0, {})
                    continue
                dm = cobra.Reaction(f"TEST_DM_{tgt}", lower_bound=0, upper_bound=1000)
                dm.add_metabolites({model.metabolites.get_by_id(tgt): -1})
                model.add_reactions([dm])
                model.objective = dm
                v = model.slim_optimize(error_value=float("nan"))
                v = 0.0 if v != v else float(v)
                tiers = {}
                if v > 1e-7:
                    dm.bounds = (min(v, 1.0), min(v, 1.0))
                    model.objective = model.problem.Objective(0)
                    f = cobra.flux_analysis.pfba(model).fluxes
                    for k, x in f.items():
                        if abs(x) > 1e-9 and not k.startswith("TEST_") and not model.reactions.get_by_id(k).boundary:
                            tiers.setdefault(reaction_tier(model, k, s4_added, s4_gpr_set, stage_of), []).append(k)
                res[mode] = (round(v, 6), {t: sorted(x) for t, x in tiers.items()})
        own_s4 = {r for r in s4_added if r in model.reactions and model.reactions.get_by_id(r).notes.get("vitamin") == vit}
        ta, tb = res["geneless_gapfill_blocked"][1], res["all_open"][1]
        if res["geneless_gapfill_blocked"][0] > 1e-7:
            parts = []
            if any(x in own_s4 for x in ta.get("s4_added", [])):
                parts.append("s4 additions")
            kof = sorted({t.rsplit("_", 1)[1] for t in ta if t.startswith("gapfill_kofam_")})
            if kof:
                parts.append(f"gapfilled with KOfam GPR ({'+'.join(kof)})")
            case = "genes + " + " + ".join(parts) if parts else "genes (draft route)"
            if case == "genes + s4 additions":
                case = "genes + added reactions (s4)"      # v1 label
            sec = sorted(x for t in ta if t.startswith("gapfill_kofam_") for x in ta[t]
                         if model.reactions.get_by_id(x).notes.get("kofam_ec_exact_multi_ec"))
            if sec:
                case += f" [KOfam GPR via a secondary EC of a multi-EC DB record: {';'.join(sec)}]"
        elif res["all_open"][0] > 1e-7:
            # stages of the BLOCKED gene-less candidates (s8, s7 vitamin-EC) that carry the route (v1 convention)
            st = sorted({stage_of[x] for t in tb if t.startswith("gapfill_geneless_") for x in tb[t] if x in geneless})
            case = f"gapfilled gene-less ({'+'.join(st) or 's7/s8'})"
        else:
            case = "uptake only"
        with model:
            m2 = dict(med)
            m2[ex] = (0.0, 1000.0)
            g_closed = L.growth(model, m2, target)
        route = tb if res["all_open"][0] > 1e-7 else {}
        rows.append({"biomass": target, "vitamin": vit, "uptake_exchange": f"EX_{ex}_e0", "cofactor_demand_target": tgt,
                     "max_demand_vitamin_closed_geneless_blocked(s8 + s7 vitamin-EC)": res["geneless_gapfill_blocked"][0],
                     "blocked_geneless": ";".join(geneless) if len(geneless) <= 40 else f"{len(geneless)} reactions",
                     "max_demand_vitamin_closed_all_open": res["all_open"][0],
                     "case": case,
                     "n_geneless_candidates_s7(vitamin EC)": sum(1 for r in geneless if stage_of[r] == "s7"),
                     "n_geneless_candidates_s8": sum(1 for r in geneless if stage_of[r] == "s8"),
                     # v2: route (all open, pFBA) by gene-support tier
                     "n_route_s4_added": len(route.get("s4_added", [])),
                     "n_route_s4_gpr_set": len(route.get("s4_gpr_set", [])),
                     "n_route_s7_kofam_gpr": len(route.get("gapfill_kofam_s7", [])),
                     "n_route_s8_kofam_gpr": len(route.get("gapfill_kofam_s8", [])),
                     "n_route_s7_geneless": len(route.get("gapfill_geneless_s7", [])),
                     "n_route_s8_geneless": len(route.get("gapfill_geneless_s8", [])),
                     "route_s4_added": ";".join(route.get("s4_added", [])),
                     "route_gapfill_kofam_gpr": ";".join(route.get("gapfill_kofam_s7", []) + route.get("gapfill_kofam_s8", [])),
                     "route_gapfill_geneless": ";".join(route.get("gapfill_geneless_s7", []) + route.get("gapfill_geneless_s8", [])),
                     "growth_simulation_medium_vitamin_closed": g_closed,
                     "growth_simulation_medium": L.growth(model, med, target)})
    return rows


# ==============================================================================================================
def main():
    meta = {"started": time.strftime("%Y-%m-%d %H:%M:%S"), "cobra": cobra.__version__, "min_obj": A.min_obj,
            "msdb_dir": hy.MSDB_DIR, "msdb_revision": open(os.path.join(hy.MSDB_DIR, "REVISION")).read().strip()
            if os.path.exists(os.path.join(hy.MSDB_DIR, "REVISION")) else "unknown",
            "solver": str(cobra.Configuration().solver.__name__), "input": os.path.relpath(L.TRACKA_CC, L.PIPE)}
    # ------------------------------------------------------------------------------------------- s0
    log("s0 load Track A v2 full-gene draft")
    m, data = L.load_trackA_draft()
    dr = bt.direction_report(data)
    meta["s0_direction_report"] = dr
    meta["s0_counts"] = {"reactions": len(m.reactions), "metabolites": len(m.metabolites), "genes": len(m.genes),
                         "modelreactions": len(data["modelreactions"])}
    meta["s0_orphan_metabolites_dropped"] = L.drop_orphan_metabolites(m)
    m = ca.canonical(m)
    w([dr], "CCF_s0_direction_report.tsv")
    stage_row(m, "s0_trackA_full_draft(all reversible)", f"direction_report flag {dr['flag']}")
    save(m, "Caecom1_s0.json")
    if done("s0"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s1
    log("s1 restore_directions + global DB enforcement + oxidant rule + audits")
    cf = bt.load_kbase_model("251530/2/2")
    # integration round 2 (verifier fix F1): the shared hydrolysis guard uses the Caecom1 KOfam ECs of the GPR genes for
    # custom reactions without a DB EC (r910 / r-0338 cystathionine beta-synthase, K01697 4.2.1.22)
    rlog, dlog, excl = cc.restore_directions_cc(m, cfcmm=bt.cfcmm_directions(cf), template=bt.load_template_directions(),
                                                gene_ec=bt.load_kofam_gene_ec(L.GENE_KO))
    w(rlog, "CCF_s1_restore_directions.tsv")
    corl = L.apply_direction_corrections(m, "s1")   # verification fix: condensations mis-oriented by the hydrolysis rule
    w(corl, "CCF_s1_direction_corrections.tsv")
    dbl = L.enforce_db_directions(m, "s1")
    w(dbl, "CCF_s1_db_direction_enforcement.tsv")
    oxl = L.apply_oxidant_rule(m, "s1")
    w(oxl, "CCF_s1_oxidant_rule.tsv")
    glyc = L.rescale_glycogen_biomass(m, "s1")       # v2 C-D2: before apply_polymer_units changes the glycogen formula
    w(glyc, "CCF_s1_glycogen_unit_rescale.tsv")
    alog = cc.apply_audit_fixes(m, stage="s1") + cc.apply_polymer_repairs(m, stage="s1")
    elog = L.block_electron_creating(m, "s1") + L.block_mismapped(m, "s1")
    plog = L.apply_polymer_token_rule(m, "s1") + L.apply_carboxylase_rule(m, "s1")
    w(alog + elog + plog, "CCF_s1_namespace_polymer_fixes.tsv")
    protect = {x["reaction"] for x in rlog if str(x["rule"]).startswith(("cfcmm_", "etc_redox", "pump_rule", "hydrolysis_rule", "cc_chain"))}
    protect |= {x["reaction"] for x in dbl if x["action"] != "whitelisted_kept"}
    protect |= {x["reaction"] for x in corl}
    protect |= {x["reaction"] for x in oxl}
    protect |= set(excl) | {"rxn00062_c0"} | {x["reaction"] for x in plog}
    aud = bt.audit_energy_cycles(m, protect=protect) + bt.audit_redox_sinks(m, protect=protect)
    for x in aud:
        x["stage"] = "s1"
    w(aud, "CCF_s1_audit_log.tsv")
    meta["s1"] = {"glycogen_rescale": glyc,
                  "restore_rules": pd.Series([str(x["rule"]).split(":")[0] for x in rlog]).value_counts().to_dict(),
                  "db_enforcement": pd.Series([x["action"] for x in dbl]).value_counts().to_dict() if dbl else {},
                  "oxidant_rule": pd.Series([x["action"] for x in oxl]).value_counts().to_dict() if oxl else {},
                  "audit_fixes": sum(1 for x in aud if x.get("reaction")),
                  "redox_shuttle_audit": "not run: aerobic NDE/P:O bookkeeping test; no respiratory chain in C. churrovis"}
    m = ca.canonical(m)
    stage_row(m, "s1_directions+DB+oxidant+audits",
              f"{meta['s1']['db_enforcement']} | oxidant {meta['s1']['oxidant_rule']} | {meta['s1']['audit_fixes']} audit fixes")
    save(m, "Caecom1_s1.json")
    if done("s1"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s2
    log("s2 block aerobic respiration / spurious ETC")
    blog = hy.block_aerobic_respiration(m)
    w(blog, "CCF_s2_blocked_respiration.tsv")
    blocked = {x["reaction"] for x in blog if x.get("mode") not in (None, "absent_in_model")}
    etc_rows, etc_summ = L.etc_kofam_report(m, blocked)
    w(etc_rows, "CCF_s2_etc_kofam_evidence.tsv")
    meta["s2"] = {"n_blocked_or_constrained": len(blocked), "caecom1_genes_with_ETC_KO": etc_summ}
    m = ca.canonical(m)
    stage_row(m, "s2_respiration_blocked", f"{len(blocked)} blocked/constrained; ETC KO genes {json.dumps({k: len(v) for k, v in etc_summ.items()})}")
    save(m, "Caecom1_s2.json")
    if done("s2"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s3
    log("s3 hydrogenosome module with evidence GPRs")
    gprs, grows = L.hydrogenosome_gprs()
    w(grows, "CCF_s3_hydrogenosome_gene_evidence.tsv")
    mlog = hy.add_hydrogenosome(m, {})
    dif = [L.ensure_diffusion(m, "cpd00011", "m0", "c0", "s3",
                              "CO2 crosses membranes by passive diffusion; PFOR and malic enzyme release CO2 in the "
                              "hydrogenosome and the Track A draft has no CO2 route m0<->c0 (hydrogenosome.py only checks it)"),
           L.ensure_diffusion(m, "cpd00011", "c0", "e0", "s3",
                              "CO2 crosses the plasma membrane by passive diffusion; the Track A draft has no CO2 route "
                              "c0<->e0, so fermentative CO2 (PFOR, malic enzyme) could not leave the cell and the ATP test "
                              "was forced onto CO2-neutral formate/succinate routes (3.33 ATP/glucose)")]
    for x in dif:
        mlog.append({"id": x.get("reaction", "CO2_diffusion"), "action": x["action"], "role": "CO2 diffusion",
                     "detail": x.get("equation", x.get("detail", ""))})
    module_ids = sorted({x["id"] for x in mlog if str(x.get("action", "")).startswith(("added", "existing_reaction_updated"))
                         and x["id"] in m.reactions})
    gset = []
    for rid, g in sorted(gprs.items()):
        if rid not in m.reactions:
            gset.append({"reaction": rid, "action": "absent_in_model", "gpr_evidence": g})
            continue
        r = m.reactions.get_by_id(rid)
        before = r.gene_reaction_rule
        if g:
            r.gene_reaction_rule = g
            r.notes["gpr_status"] = "evidence_gpr(cc_full s3)"
        else:
            r.notes["gpr_status"] = "no_gene_evidence(cc_full s3)"
        gset.append({"reaction": rid, "action": "gpr_set" if g else "no_supported_gene(gpr kept)", "gpr_before": before[:200],
                     "gpr_after": r.gene_reaction_rule[:300], "bounds": str(r.bounds), "n_genes": len(r.genes)})
    w(mlog, "CCF_s3_hydrogenosome_edit_log.tsv")
    w(gset, "CCF_s3_module_gprs.tsv")
    ddec = cc.apply_direction_decisions(m, stage="s3")
    w(ddec, "CCF_s3_direction_decisions.tsv")
    dbl3 = L.enforce_db_directions(m, "s3")
    oxl3 = L.apply_oxidant_rule(m, "s3")
    w(dbl3 + oxl3, "CCF_s3_db_oxidant_enforcement.tsv")
    protect3 = set(module_ids) | {"rxn00062_c0"} | {x["reaction"] for x in ddec}
    aud3 = bt.audit_energy_cycles(m, protect=protect3)
    h2_out = hy._transports_between(m, "cpd11640", "c0", "e0")
    saved = {r.id: r.bounds for r in h2_out}
    for r in h2_out:
        r.bounds = (0, 0)
    carriers = bt.REDOX_TEST_CARRIERS + [("cpd11621_m0", "cpd11620_m0", False), ("cpd00006_m0", "cpd00005_m0", True)]
    aud3 += bt.audit_redox_sinks(m, carriers=carriers, protect=protect3)
    for rid, b in saved.items():
        m.reactions.get_by_id(rid).bounds = b
    for x in aud3:
        x["stage"] = "s3"
    w(aud3, "CCF_s3_audit_log.tsv")
    a = L.annotation()
    pk = []
    for role, kos in (("pyruvate kinase", ["K00873", "K12406"]), ("PPDK", ["K01006"]), ("PEP synthase", ["K01007"]),
                      ("PEPCK GTP", ["K01596"]), ("PEPCK ATP", ["K01610"]), ("PPi-PFK", ["K00895", "K21071"]),
                      ("ATP-PFK", ["K00850", "K16370"]), ("NDK", ["K00940"])):
        genes = sorted({g for k in kos for g in a["ko_genes"].get(k, set())}, key=L.gkey)
        best = sorted(((r, g, k) for (g, k), r in a["ratio"].items() if k in kos), reverse=True)[:2]
        model_rx = {"pyruvate kinase": ["rxn00148", "rxn35242"], "PPDK": ["rxn00151"], "PEP synthase": ["rxn00147"],
                    "PEPCK GTP": ["rxn00305"], "PEPCK ATP": ["rxn00247"], "PPi-PFK": ["rxn00786", "rxn01116"],
                    "ATP-PFK": ["rxn00545"], "NDK": ["rxn00237"]}[role]
        inm = [f"{r.id}{tuple(r.bounds)}" for r in m.reactions if r.id.rsplit("_", 1)[0] in model_rx]
        pk.append({"role": role, "kos": ";".join(kos), "kofam_assigned_genes": " ".join(genes),
                   "best_hits(score/threshold)": " ".join(f"{g}:{k}@{round(r, 3)}" for r, g, k in best),
                   "model_reactions(bounds)": " ".join(inm) or "absent"})
    w(pk, "CCF_s3_pk_pepck_ppdk_evidence.tsv")
    meta["s3"] = {"module_ids": module_ids, "audit_fixes": sum(1 for x in aud3 if x.get("reaction")),
                  "db_changes": sum(1 for x in dbl3 if x["action"] != "whitelisted_kept"),
                  "oxidant_changes": sum(1 for x in oxl3 if x["action"] != "already_oxidant_consuming")}
    m = ca.canonical(m)
    stage_row(m, "s3_hydrogenosome_module", f"{len(module_ids)} module reactions; {meta['s3']['audit_fixes']} audit fixes")
    save(m, "Caecom1_s3.json")
    if done("s3"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s4
    log("s4 vitamin biosynthesis genes (KOfam) -> template reactions")
    tpl, tpl_data = cg.load_template()
    tpl_types = {r["id"].rsplit("_", 1)[0]: r["type"] for r in tpl_data["reactions"]}
    vrows, s4_vit = L.vitamin_gene_additions(m, tpl_data)
    # v2 C-4a: KEGG-module pass (Pc F4 approach) after the curated vitamin-EC pass
    krows, s4_mod, s4_gpr_set = L.kegg_module_additions(m, tpl_data)
    # v2 C-5: HMG-CoA reductase (class II, one cofactor form) + squalene-tetrahymanol cyclase
    trows = L.add_tetrahymanol_route(m)
    s4_c5 = [x["reaction"] for x in trows if x["action"] == "added"]
    s4_added = s4_vit + s4_mod + s4_c5
    dbl4 = L.enforce_db_directions(m, "s4", only_ids=set(s4_added))
    oxl4 = L.apply_oxidant_rule(m, "s4", only_ids=set(s4_added))
    oxl4 += L.apply_hydrolysis_rule(m, "s4", only_ids=set(s4_added))   # integration round 2
    oxl4 += L.apply_carboxylase_rule(m, "s4", only_ids=set(s4_added))  # v2: as on the draft and the gapfill pool
    w(vrows, "CCF_s4_vitamin_gene_additions.tsv")
    for x in krows:
        if x.get("model_ids") in m.reactions:
            x["bounds_after_s4_rules"] = str(m.reactions.get_by_id(x["model_ids"]).bounds)
    w(krows, "CCF_s4_kegg_module_pass.tsv")
    for x in trows:
        if x["reaction"] in m.reactions:
            x["bounds_after_s4_rules"] = str(m.reactions.get_by_id(x["reaction"]).bounds)
    w(trows, "CCF_s4_tetrahymanol_route.tsv")
    w(dbl4 + oxl4, "CCF_s4_db_oxidant_enforcement.tsv")
    meta["s4"] = {"added": s4_added, "added_vitamin_ec_pass": s4_vit, "added_kegg_module_pass": s4_mod,
                  "added_tetrahymanol_route": s4_c5, "gpr_set_kegg_module_pass": s4_gpr_set,
                  "kegg_module_decisions": pd.Series([x["decision"].split("(")[0] for x in krows]).value_counts().to_dict()}
    m = ca.canonical(m)
    stage_row(m, "s4_vitamin_gene_additions+kegg_modules+tetrahymanol",
              f"{len(s4_vit)} vitamin-EC + {len(s4_mod)} KEGG-module + {len(s4_c5)} C-5 reactions added; "
              f"{len(s4_gpr_set)} gene-less model reactions got module-KO GPRs")
    save(m, "Caecom1_s4.json")
    if done("s4"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s5
    log("s5 extracellular CAZyme layer")
    rep, cell, trunc = L.add_cazyme_layer_full(m)
    w(rep + ([cell] if cell else []), "CCF_s5_cazyme_layer.tsv")
    w(trunc, "CCF_s5_truncated_model_genes.tsv")
    meta["s5"] = {"reactions": [x["reaction"] for x in rep if x["reaction"] in m.reactions] + (["CELLULASE_e0"] if cell else []),
                  "closed_draft_reactions": m.notes.get("extracellular", {}).get("closed_draft_reactions", []),
                  "n_truncated_model_rows": len(trunc)}
    m.notes.pop("extracellular", None)
    m = ca.canonical(m)
    stage_row(m, "s5_cazyme_layer", f"{len(meta['s5']['reactions'])} extracellular reactions; {len(trunc)} truncated-model rows")
    save(m, "Caecom1_s5.json")
    if done("s5"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s6
    log("s6 biomass variants 2x2")
    blog6 = L.make_biomass_variants_2x2(m, tpl_data)
    blog6 += L.make_tetrahymanol_variant(m)            # v2 C-5
    blog6 += L.enforce_db_directions(m, "s6") + L.apply_oxidant_rule(m, "s6", only_ids={x["id"] for x in blog6 if x.get("id")})
    w(blog6, "CCF_s6_biomass_variants.tsv")
    m = ca.canonical(m)
    r6 = stage_row(m, "s6_biomass_variants(pre-gapfill)", f"{len(VARIANTS)} variants")
    save(m, "Caecom1_s6_pregapfill.json")
    if r6["max_O2_production_O2_closed"] > 1e-7 or r6["max_H2O2_production_O2_closed"] > 1e-7:
        log("STOP: O2/H2O2 creation before gapfill (C1 not satisfied)")
        meta["stopped"] = "O2/H2O2 creation at s6"
        return finish(meta)
    if done("s6"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s7 / s8
    blacklist, bl_rows = cg.build_blacklist(tpl_data, m)
    extra = {}
    for r in tpl_data["reactions"]:
        bases = {x["templatecompcompound_ref"].split("/")[-1].rsplit("_", 1)[0] for x in r["templateReactionReagents"]}
        if bases & {L.H2O2, L.SUPEROX}:
            extra.setdefault(r["id"].rsplit("_", 1)[0], "H2O2/superoxide chemistry (no oxidant source in an anaerobe; C1)")
    for x in aud + aud3:
        rid = x.get("reaction") or ""
        if rid.startswith("rxn"):
            extra.setdefault(rid.rsplit("_", 1)[0], "audit-constrained reaction (cc_full s1/s3)")
    for cof, rb in L.HMGR_FORMS.items():      # v2 C-5: only the chosen HMGR cofactor form may exist (else transhydrogenase)
        if cof != L.HMGR_COFACTOR:
            extra.setdefault(rb, f"HMG-CoA reductase {cof} form: C-5 added the {L.HMGR_COFACTOR} form (gene_1025 sequence); "
                                 "both forms together = net NAD(P)H transhydrogenase")
    blacklist = sorted(set(blacklist) | set(extra))
    bl_rows += [{"reference_id": k, "template_id": "", "reason": v, "name": ""} for k, v in sorted(extra.items())]
    w(bl_rows, "CCF_s7_gapfill_blacklist.tsv")
    log(f"blacklist {len(blacklist)} ids")
    s7, s8, gsum, grows_all, rounds, rej, bis, katt, klink = {}, {}, [], [], [], [], [], [], []
    for v in VARIANTS:
        log(f"s7 gapfill {v} on MaltExtract_anaerobic_gapfill")
        med = L.variant_media("MaltExtract_anaerobic_gapfill", v)
        g7, rows, info, res = run_gapfill(m, tpl, tpl_types, blacklist, v, A.min_obj, med,
                                          "MaltExtract_anaerobic_gapfill+" + "+".join(sorted(L.variant_supplements(v))), "s7")
        for r in rows:
            r.update(biomass=v, stage="s7")
        grows_all += rows
        rounds += res["rounds"]
        rej += res["rejected"]
        bis += res["bisection_log"]
        katt += res["kofam_attachments"]
        klink += res.get("kegg_rn_links", [])
        info.update(stage="s7", growth_after_gapfill_medium=L.growth(g7, med, v),
                    growth_after_simulation_medium=L.growth(g7, L.variant_media("MaltExtract_anaerobic", v), v))
        gsum.append(info)
        s7[v] = g7
        save(g7, f"Caecom1_s7_{v}.json")
        stage_row(g7, f"s7_gapfill_vitamin_open_{v}", f"{info['n_added']} added; {info['status']}", variants=[v])
        w(gsum, "CCF_s7_s8_gapfill_summary.tsv")
        w(grows_all, "CCF_s7_s8_gapfilled_reactions.tsv")
    if not done("s7"):
        for v in VARIANTS:
            log(f"s8 gapfill {v} on MaltExtract_anaerobic (simulation medium)")
            med = L.variant_media("MaltExtract_anaerobic", v)
            g8, rows, info, res = run_gapfill(s7[v], tpl, tpl_types, blacklist, v, A.min_obj, med,
                                              "MaltExtract_anaerobic+" + "+".join(sorted(L.variant_supplements(v))), "s8")
            for r in rows:
                r.update(biomass=v, stage="s8")
            grows_all += rows
            rounds += res["rounds"]
            rej += res["rejected"]
            bis += res["bisection_log"]
            katt += res["kofam_attachments"]
            klink += res.get("kegg_rn_links", [])
            info.update(stage="s8", growth_after_simulation_medium=L.growth(g8, med, v),
                        growth_after_gapfill_medium=L.growth(g8, L.variant_media("MaltExtract_anaerobic_gapfill", v), v))
            gsum.append(info)
            s8[v] = g8
            save(g8, f"Caecom1_cc_full_final_{v}.json")
            stage_row(g8, f"s8_gapfill_simulation_medium_{v}", f"{info['n_added']} added; {info['status']}", variants=[v])
            w(gsum, "CCF_s7_s8_gapfill_summary.tsv")
            w(grows_all, "CCF_s7_s8_gapfilled_reactions.tsv")
    w(rounds, "CCF_s7_s8_gapfill_rounds.tsv")
    w(katt, "CCF_s7_s8_kofam_gpr_attachments.tsv")
    w(klink, "CCF_s7_s8_kegg_rn_gpr_links.tsv")
    w(rej, "CCF_s7_s8_gapfill_rejected.tsv")
    w(bis, "CCF_s7_s8_gapfill_bisection.tsv")
    if done("s8"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s9
    log("s9 acceptance")
    import cc_chain as cch      # growth_report / carbon_unbalanced_flux helpers (round 2, unchanged)
    acc, vit, scans, strict, o2open, thchk = [], [], [], [], [], []
    for v, g in s8.items():
        gap_ids = [r["reaction"] for r in grows_all if r["biomass"] == v and r["stage"] == "s8"]
        # verification fix: s7 (vitamin-open medium) also adds vitamin-pathway steps (e.g. gene-less panD rxn00346 in the
        # verified run), so the V1 classification blocks the gene-less additions of BOTH gapfill passes
        gap_stage = {r["reaction"]: r["stage"] for r in grows_all if r["biomass"] == v and r["stage"] in ("s7", "s8")}
        srow = [x for x in STAGE_ROWS if x["stage"] == f"s8_gapfill_simulation_medium_{v}"][0]
        oxr = [x for x in OX_ROWS if x["stage"] == srow["stage"]]
        acc += [
            {"biomass": v, "test": "ATP/GTP/PPi from nothing, every compartment, H+ open/closed, O2 closed/offered (max)",
             "value": max(srow[f"max_{k}_from_nothing_any_compartment"] for k in ("ATP", "GTP", "PPi")), "expected": 0},
            {"biomass": v, "test": "reductant drains (NAD(P)H, quinols, FADH2, reduced Fd) + H2/formate export, no carbon, every compartment",
             "value": srow["max_reductant_drain_or_H2/formate_no_carbon(every compartment, incl. Fd)"], "expected": 0,
             "n_tests": srow["n_redox_tests"]},
            {"biomass": v, "test": "electron creation: no carbon + 10 free ATP (H2/formate/acetate/ethanol/succinate/D-lactate)",
             "value": srow["max_reduced_product_no_carbon_10ATP"], "expected": 0},
            {"biomass": v, "test": "O2 production, O2/H2O2/O2- exchange closed, every compartment (2 media)",
             "value": srow["max_O2_production_O2_closed"], "expected": 0, "n_tests": sum(1 for x in oxr if x["species"] == "O2")},
            {"biomass": v, "test": "H2O2 production, O2/H2O2/O2- exchange closed, every compartment (2 media)",
             "value": srow["max_H2O2_production_O2_closed"], "expected": 0, "n_tests": sum(1 for x in oxr if x["species"] == "H2O2")},
            {"biomass": v, "test": "superoxide production, O2/H2O2/O2- exchange closed, every compartment (2 media) [v2]",
             "value": srow["max_superoxide_production_O2_closed"], "expected": 0,
             "n_tests": sum(1 for x in oxr if x["species"] == "superoxide")},
            {"biomass": v, "test": "reactions open in a DB-forbidden direction (excl. whitelist)",
             "value": srow["n_db_direction_violations(excl. whitelist)"], "expected": 0,
             "detail": ";".join(L.db_violations(g))},
            {"biomass": v, "test": "growth on inorganic ions only (no CO2, no organics)",
             "value": ca.growth_without_carbon(g, v), "expected": 0},
        ]
        scan = ca.substrate_scan(g)
        for s in scan:
            s["biomass"] = v
        scans += scan
        ok = [s for s in scan if s["ATP_per_C"] is not None]
        acc.append({"biomass": v, "test": "ATP-per-carbon scan (every C-containing e0 exchange, anaerobic, uptake 1)",
                    "value": max((s["ATP_per_C"] for s in ok), default=None), "expected": "<= 0.667 (glucose 4/6)",
                    "n_tests": len(scan), "detail": f"n_flagged={sum(s['flag_above_glucose_per_C'] for s in scan)}; "
                    f"n_catabolised={sum(1 for s in ok if s['ATP_per_mol'] > 1e-6)}; top: " + "; ".join(
                        f"{s['exchange']} {s['ATP_per_mol']}/{s['C']}C" for s in sorted(ok, key=lambda s: -s['ATP_per_C'])[:5])})
        sm = L.variant_media("MaltExtract_anaerobic", v)
        gr, _ = cch.growth_report(g, sm, v, "max growth", fva_fracs=())
        acc.append({"biomass": v, "test": "carbon balance at max growth, simulation medium (C_in - C_out - mu x biomass C)",
                    "value": gr.get("C_residual(in-out-biomass)"), "expected": "~0",
                    "detail": json.dumps({k: gr.get(k) for k in ("growth_h-1", "C_uptake", "C_secreted", "C_to_biomass",
                                                                   "biomass_formula_less_species")})})
        cu = cch.carbon_unbalanced_flux(g, sm, v)
        acc.append({"biomass": v, "test": "carbon created by C-unbalanced reactions at max growth (pFBA, simulation medium)",
                    "value": round(sum(x["C_created"] for x in cu), 5), "expected": "~0",
                    "detail": "; ".join(f"{x['reaction']}:{x['C_created']}" for x in cu)})
        # v2 C-D2: STRICT carbon balance (carbon atoms as written in every formula; glycogen residue C6; no unit allowance)
        scb = L.strict_carbon_balance(g, sm, v)
        strict.append(scb)
        acc.append({"biomass": v, "test": "STRICT carbon balance at max growth, simulation medium (C atoms as written; no "
                    "unit allowance) [v2]", "value": scb.get("residual"), "expected": 0,
                    "detail": json.dumps({k: scb.get(k) for k in ("growth", "C_in", "C_out", "C_biomass",
                                                                   "C_unbalanced_reactions_with_flux", "unknown_formula_items")})})
        # v2: net O2 production with O2 uptake open
        oo = L.net_o2_production_o2_open(g, sm, v)
        o2open.append(oo)
        acc.append({"biomass": v, "test": "net O2 production with O2 uptake open (max net O2 secretion, biomass closed; "
                    "and max O2 export at max growth) [v2]",
                    "value": max(oo.get("max_net_O2_secretion_biomass_closed", 0.0), oo.get("O2_exchange_FVA_max_at_max_growth", 0.0)),
                    "expected": "<= 0", "detail": json.dumps(oo)})
        if v == L.TETRAHYMANOL_VARIANT:
            th = L.tetrahymanol_route_checks(g, sm, v)
            thchk += th
            acc.append({"biomass": v, "test": "tetrahymanol route (C-5): O2-free synthesis, nothing from nothing, ATP cost >= 0, "
                        "no reductant creation [v2]", "value": sum(1 for x in th if not x["pass"]), "expected": "0 failures",
                        "n_tests": len(th), "detail": "; ".join(f"{x['test'][:40]}={x['value']}" for x in th)})
        vit += vitamin_classification(g, v, set(meta["s4"]["added"]), gap_stage, meta["s4"].get("gpr_set_kegg_module_pass", ()))
    w(acc, "CCF_s9_acceptance.tsv")
    w(strict, "CCF_s9_strict_carbon_balance.tsv")
    w(o2open, "CCF_s9_o2_open.tsv")
    w(thchk, "CCF_s9_tetrahymanol_route_checks.tsv")
    w(vit, "CCF_s9_vitamin_cases.tsv")
    w(scans, "CCF_s9_substrate_scan.tsv")
    if done("s9"):
        return finish(meta)

    # ------------------------------------------------------------------------------------------- s10
    log("s10 scenarios")
    sc, fva, atp_rows, spec = [], [], [], []
    rep_r = ["CELLULASE_e0", "BGL_e0", GLUCAN_EX, "EX_cpd00027_e0", "EX_cpd00179_e0", "rxn05938_m0", "rxn00157_m0",
             "rxn00157_c0", "rxn16350_m0", "rxn05759_m0", "rxn00285_m0", "rxn00305_c0", "rxn00500_c0", "rxn00543_c0",
             "rxn00284_m0"]
    for v, g in s8.items():
        sm = L.variant_media("MaltExtract_anaerobic", v)
        for lab, eb in (("blank", {GLUCAN_EX: (0.0, 1000.0)}),
                        ("+cellulose (glucan_unit uptake <= 10 glc-eq/gDW/h, PLACEHOLDER)", {GLUCAN_EX: (-10.0, 1000.0)})):
            row, fr = cch.growth_report(g, sm, v, lab, fva_fracs=(1.0, 0.9), extra_bounds=eb, report_rxns=rep_r)
            row["model"] = "s8 final (gapfilled on simulation medium)"
            sc.append(row)
            fva += fr
        g7 = s7[v]
        row, _ = cch.growth_report(g7, sm, v, "blank, s7 model (vitamin-open gapfill only; reference)", fva_fracs=(),
                                   extra_bounds={GLUCAN_EX: (0.0, 1000.0)})
        row["model"] = "s7"
        sc.append(row)
        # max-ATP product spectrum + ATP yield sensitivities
        s, rows = hy.product_profile(g, bt.GLUCOSE, aerobic=False, kos=(), fractions=(1.0, 0.5))
        for r in rows:
            r["biomass"] = v
        spec += rows
        cases = {"as built": {}, "bifurcating hydrogenase rxn16350_m0 off": {"ko": ["rxn16350_m0"]},
                 "all hydrogenases off": {"ko": ["rxn16350_m0", "rxn05759_m0"]},
                 "PFOR off (PFL only)": {"ko": ["rxn05938_m0"]},
                 "Fd convention: PFOR Fd coefficients halved (2-e- Fd on PFOR only)": {"fd_half": ["rxn05938_m0"]},
                 "Fd convention: all Fd coefficients halved (consistent 2-e- Fd)": {"fd_half": "ALL"}}
        for name, c in cases.items():
            with g:
                for rid in c.get("ko", []):
                    if rid in g.reactions:
                        g.reactions.get_by_id(rid).bounds = (0, 0)
                fh = c.get("fd_half")
                if fh:
                    ids = [r.id for r in g.reactions if any(bt.base_id(x) in (L.FD_RED, L.FD_OX) for x in r.metabolites)] \
                        if fh == "ALL" else fh
                    for rid in ids:
                        r = g.reactions.get_by_id(rid)
                        r.add_metabolites({x: -c_ / 2.0 for x, c_ in r.metabolites.items() if bt.base_id(x) in (L.FD_RED, L.FD_OX)})
                res = bt.atp_yield(g, bt.GLUCOSE, False)
                fd_rx = {r.id: {x.id: c_ for x, c_ in r.metabolites.items() if bt.base_id(x) in (L.FD_RED, L.FD_OX)}
                         for r in g.reactions if r.id in ("rxn05938_m0", "rxn05759_m0", "rxn16350_m0")}
            atp_rows.append({"biomass": v, "case": name, "ATP_per_glucose_anaerobic": res.get("yield_"),
                             "status": res.get("status"), "C_balance": res.get("C_balance"),
                             "exchanges": res.get("exchanges", ""), "Fd_coefficients": json.dumps(fd_rx, sort_keys=True)})
    w(sc, "CCF_s10_scenarios.tsv")
    w(fva, "CCF_s10_scenario_product_fva.tsv")
    w(spec, "CCF_s10_maxATP_product_spectrum.tsv")
    w(atp_rows, "CCF_s10_glucose_atp_yield.tsv")
    # v2 C-5: tetrahymanol coefficient and HMGR cofactor sensitivity (final tetrahymanol model, no re-gapfill)
    tv = L.TETRAHYMANOL_VARIANT
    if tv in s8:
        sens = L.tetrahymanol_sensitivity(s8[tv], L.variant_media("MaltExtract_anaerobic", tv),
                                          L.variant_media("MaltExtract_anaerobic_gapfill", tv))
        w(sens, "CCF_s10_tetrahymanol_sensitivity.tsv")
    return finish(meta)


def finish(meta):
    meta["seconds"] = round(time.time() - T0)
    meta["outputs"] = sorted(os.listdir(OUT))
    json.dump(meta, open(os.path.join(OUT, "CCF_meta.json"), "w"), indent=1, sort_keys=True, default=str)
    cols = ["stage", "n_reactions", "n_open_reactions", "ATP_glucose_anaerobic", "ATP_glucose_O2_offered",
            "ATP_no_carbon_anaerobic", "max_ATP_from_nothing_any_compartment", "max_O2_production_O2_closed",
            "max_H2O2_production_O2_closed"]
    print(pd.DataFrame(STAGE_ROWS)[[c for c in cols if c in pd.DataFrame(STAGE_ROWS).columns]].to_string())
    log("done")


if __name__ == "__main__":
    main()
