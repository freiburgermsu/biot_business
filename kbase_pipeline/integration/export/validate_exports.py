"""Local validation of the integration-round FBAModel exports (NO KBase write, no job; KBase reads are read-only:
get_object_info3 of genome_ref, cached type info / genome feature ids / template).

  ~/Documents/py_venv/bin/python -I validate_exports.py --org Phchr4_2
  ~/Documents/py_venv/bin/python -I validate_exports.py --org Caecom1
(separate processes: the two chains' helper modules are imported side by side otherwise)

Per exported object (out/<name>.fbamodel.json, built by build_exports.py):
 1. round trip: rebuild with cobrakbase (biot_model_tools.load_kbase_model path, kbase_export/validate_export.py),
    compare reactions / bounds / stoichiometry / GPRs / biomass / drains / exchanges / formula / charge with the
    model actually exported (<name>.fbamodel.curated_input.json; Caecom1: variant biomass kept as bio1);
 2. typespec: jsonschema (KBaseFBA.FBAModel-15.0, Workspace.get_type_info, read-only) + intra-object refs + feature
    refs checked against the genome's `features` list (the typespec's subws target) + genome_ref resolvable;
 3. chain-native numbers on curated vs round-tripped model, and against the chain's own result tables:
    Phchr4_2: pc_steps.matrix (ETC variants x STAGE_CONDITIONS) vs results_round3/s9_atp_matrix.tsv; the s9 scenario
      grid (pc_steps._set: both media x {bio1, ATP_nongrowth, ATP_nongrowth_gas_not_limiting} x acetate x 4
      conditions) vs results_round3/s9_pfba_scenarios.tsv;
    Caecom1: cc_audits.stage_row anaerobic ATP matrix + compartment maxima vs the s8 row of CCF_stage_table.tsv;
      growth of the variant (cc_full_lib.growth, variant_media) on MaltExtract_anaerobic(_gapfill) vs CCF_stage_table,
      blank / +cellulose vs CCF_s10_scenarios.tsv; glucose anaerobic ATP yield vs CCF_s10_glucose_atp_yield.tsv;
 4. KBase-semantics checks with the Media dicts of media/ (EX lb = -maxFlux, ub = -minFlux, unlisted: no uptake):
    growth on the simulation / gapfill (Caecom1: +supplement) Media and max ATP hydrolysis on the ATP-test Media,
    on the round-tripped model.
Writes results/<name>_validation.json, results/<name>_*.tsv and results/validation_summary_<org>.json.
"""
import argparse
import csv
import json
import math
import os
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
os.environ.setdefault("BIOT_MSDB_DIR", os.path.join(PIPE, "atp_harness", "cache", "ModelSEEDDatabase_5389554a",
                                                    "Biochemistry"))
os.environ.setdefault("BIOT_TPM_ANNO", os.path.join(os.path.dirname(PIPE), "P_chrysosporium", "Pchry_transcriptomics_data",
                                                    "TPM_filtered_DESeq_cazyme_anno_08272025.csv"))
os.environ.setdefault("BIOT_DOMAIN_SOURCE", "full")
sys.path.insert(0, os.path.join(PIPE, "kbase_export"))
warnings.filterwarnings("ignore")
import export_fbamodel as ex  # noqa: E402
import validate_export as ve  # noqa: E402
from export_fbamodel import bt, cobra  # noqa: E402

OUT = os.path.join(HERE, "out")
MEDIA = os.path.join(HERE, "media")
RES = os.path.join(HERE, "results")
PC_RES = os.environ.get("PC_EXPORT_RESULTS") or os.path.join(PIPE, "integration", "pc", "results_v4")   # v4 (2026-12-23); v3 = results_v3, v2 = results_v2, v1 = results_round3
CC_RES = os.path.join(PIPE, "integration", "cc", "results")
TOL = 1e-6


def wtsv(rows, path):
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def same(a, b, tol=TOL):
    if a is None or b is None:
        return a is None and b is None
    a, b = float(a), float(b)
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return abs(a - b) <= tol


def kbase_media_bounds(name):
    with open(os.path.join(MEDIA, f"{name}.media.json")) as fh:
        md = json.load(fh)
    return {c["id"]: (-float(c["maxFlux"]), -float(c["minFlux"])) for c in md["mediacompounds"]}


def kbase_atp(model, media_name):
    """max ATP hydrolysis (c0) on an ATP-test Media dict (no fixed uptake: the Media caps carbon at 1)."""
    with model:
        bt.relax_maintenance(model)
        atp, sign = bt.find_or_add_atp_hydrolysis(model, compartment="c0", rxn_id="rxn00062_c0")
        atp.bounds = (0, 1000) if sign > 0 else (-1000, 0)
        for r in model.reactions:
            if r is not atp and (r.id.startswith("bio") or "biomass" in (r.name or "").lower()):
                r.bounds = (0, 0)
        bt.apply_media(model, kbase_media_bounds(media_name), close_sinks=True)
        model.objective = model.problem.Objective(sign * atp.flux_expression, direction="max")
        v = model.slim_optimize(error_value=float("nan"))
    return None if v != v else round(sign * v if sign < 0 else v, 6)


def common_checks(name, source_path, label):
    """round trip + typespec; returns (cur, rt, out, source, rows, res)."""
    cur = ex.load_curated(os.path.join(OUT, f"{name}.fbamodel.curated_input.json"))
    source = ex.load_source(source_path, label)
    with open(os.path.join(OUT, f"{name}.fbamodel.json")) as fh:
        out = json.load(fh)
    rt = ve.rebuild_cobra(out, source["info"])
    rt_res, rt_rows = ve.compare_roundtrip(cur, rt, out, "remove")
    template = ex.template_index("NewKBaseModelTemplates/Fungi")
    gids = ex.genome_feature_ids(out["genome_ref"])
    # genome_ref type/name from the cached read-only get_object_info3 of kbase_readonly_checks.py (same values as a
    # live call; lets run_full.sh validate on poplar, where there is no KBase token)
    with open(os.path.join(HERE, "checks", "kbase_readonly_checks.json")) as fh:
        oi = json.load(fh)["object_info"].get(out["genome_ref"])
    ginfo = [None, oi["name"], oi["type"]] if oi else None
    ts = ve.typespec_check(out, source, gids, template, genome_info=ginfo)
    gpath = os.path.join(PIPE, "kbase_export", "cache", f"genome_ids_{out['genome_ref'].replace('/', '_')}.json")
    with open(gpath) as fh:
        feats_only = {x["id"] for x in json.load(fh)["data"]["features"]}
    frefs = {f.split("/")[-1] for r in out["modelreactions"] for p in r["modelReactionProteins"]
             for s in p["modelReactionProteinSubunits"] for f in s["feature_refs"]}
    ts["feature_refs_not_in_genome_features_list"] = sorted(frefs - feats_only)
    ts["feature_refs_all_gene_N"] = all(f.startswith("gene_") for f in frefs)
    open_genes = {g.id for r in cur.reactions if r.bounds != (0.0, 0.0) and not r.boundary for g in r.genes}
    zero_only = {g.id for g in cur.genes} - open_genes
    ts["curated_genes"] = len(cur.genes)
    ts["genes_of_open_curated_reactions_missing_from_export"] = sorted(open_genes - frefs)
    ts["genes_only_on_removed_zero_bound_reactions"] = sorted(zero_only)
    ts["export_features_not_in_curated_open_genes"] = sorted(frefs - open_genes)
    ts["template_ref_exported"] = out["template_ref"]
    ts["PASS"] = (ts["PASS"] and not ts["feature_refs_not_in_genome_features_list"] and ts["feature_refs_all_gene_N"]
                  and not ts["genes_of_open_curated_reactions_missing_from_export"]
                  and not ts["export_features_not_in_curated_open_genes"])
    wtsv(rt_rows, os.path.join(RES, f"{name}_roundtrip_diffs.tsv"))
    return cur, rt, out, source, {"roundtrip": rt_res, "typespec": ts}


# ---------------------------------------------------------------------------------------------------------------
def validate_pc(job):
    sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts"))
    import pc_steps as ps
    from common import load_media_json
    name = job["name"]
    cur, rt, out, source, res = common_checks(name, os.path.join(PIPE, job["source"]), "trackA_v2_full/Phchr4_2_full/1")
    # ATP matrix (chain function) on curated and round trip, vs the chain's s9 table
    ref = {(r["variant"], r["condition"]): r for r in read_tsv(os.path.join(PC_RES, "s9_atp_matrix.tsv"))}
    ra, rb = ps.matrix(cur, "curated"), ps.matrix(rt, "roundtrip")
    atp_rows = []
    for a, b in zip(ra, rb):
        k = (a["variant"], a["condition"])
        c = ref.get(k, {})
        atp_rows.append({"variant": k[0], "condition": k[1], "curated": a["ATP_per_carbon"],
                         "roundtrip": b["ATP_per_carbon"], "chain_s9": c.get("ATP_per_carbon"),
                         "status_curated": a["status"], "status_roundtrip": b["status"],
                         "identical": same(a["ATP_per_carbon"], b["ATP_per_carbon"]) and a["status"] == b["status"],
                         "equals_chain_s9": same(a["ATP_per_carbon"], c.get("ATP_per_carbon"))})
    wtsv(atp_rows, os.path.join(RES, f"{name}_atp_matrix.tsv"))
    # s9 scenario grid
    ref9 = {(r["medium"], r["objective"], r["acetate_uptake"], r["condition"]): r["objective_value"]
            for r in read_tsv(os.path.join(PC_RES, "s9_pfba_scenarios.tsv"))}
    sc_rows = []
    for mkey, mname in ps.G_MEDIA.items():
        md = load_media_json(mname)
        for obj in ("bio1", "ATP_nongrowth(rxn00062_c0)", "ATP_nongrowth_gas_exchange_not_limiting"):
            mode = {"bio1": "bio1", "ATP_nongrowth(rxn00062_c0)": "atp"}.get(obj, "atp_o2free")
            for acet in (True, False):
                for cond in ps.SCEN:
                    vals = []
                    for m in (cur, rt):
                        with m:
                            ps._set(m, md, cond, acet, mode)
                            g = m.slim_optimize(error_value=float("nan"))
                        vals.append(None if g != g else round(g, 6))
                    c = ref9.get((mkey, obj, str(acet), cond))
                    sc_rows.append({"medium": mkey, "objective": obj, "acetate_uptake": acet, "condition": cond,
                                    "curated": vals[0], "roundtrip": vals[1], "chain_s9": c,
                                    "identical": same(vals[0], vals[1]),
                                    "equals_chain_s9": same(vals[0], c if c not in ("", None) else None, 1e-6)})
    wtsv(sc_rows, os.path.join(RES, f"{name}_s9_scenarios.tsv"))
    # KBase Media semantics on the round-tripped model
    kb_rows = []
    for mname in ("MaltExtract_aerobic", "MaltExtract_aerobic_gapfill"):
        b = kbase_media_bounds(mname)
        md = {c: {"ex_lb": lb, "ex_ub": ub} for c, (lb, ub) in b.items()}
        with rt:
            ps._set(rt, md, "blank", True, "bio1")
            g = rt.slim_optimize(error_value=float("nan"))
        chain = ref9.get((next(k for k, v in ps.G_MEDIA.items() if v == mname), "bio1", "True", "blank"))
        kb_rows.append({"media_object": mname, "test": "growth bio1 (SK_/DM_ at model bounds, as the chain)",
                        "roundtrip_on_kbase_media": round(g, 6), "chain": chain, "equal": same(g, chain)})
    # v2: the amino-acid-free defined medium: round trip on the KBase Media dict vs the curated model on the chain JSON
    if os.path.exists(os.path.join(MEDIA, "KirkDefined_aerobic.media.json")):
        b = kbase_media_bounds("KirkDefined_aerobic")
        md = {c: {"ex_lb": lb, "ex_ub": ub} for c, (lb, ub) in b.items()}
        with rt:
            ps._set(rt, md, "blank", True, "bio1")
            g = rt.slim_optimize(error_value=float("nan"))
        with cur:
            ps._set(cur, load_media_json("KirkDefined_aerobic"), "blank", True, "bio1")
            gc = cur.slim_optimize(error_value=float("nan"))
        kb_rows.append({"media_object": "KirkDefined_aerobic", "test": "growth bio1, amino-acid-free defined medium (v2)",
                        "roundtrip_on_kbase_media": round(g, 6), "chain": round(gc, 6), "equal": same(g, gc)})
    mx = {(r["variant"], r["condition"]): r["roundtrip"] for r in atp_rows if r["variant"] == "CI"}
    for mname, cond in (("ATP_glc_aerobic", "glucose_aerobic"), ("ATP_glc_anaerobic", "glucose_anaerobic"),
                        ("ATP_nocarbon", "no_carbon_aerobic"), ("ATP_acetate_aerobic", "acetate_aerobic"),
                        ("ATP_acetate_anaerobic", "acetate_anaerobic")):
        v = kbase_atp(rt, mname)
        kb_rows.append({"media_object": mname, "test": "max ATP hydrolysis c0 (carbon <= 1)",
                        "roundtrip_on_kbase_media": v, "chain": mx.get(("CI", cond)), "equal": same(v, mx.get(("CI", cond)))})
    wtsv(kb_rows, os.path.join(RES, f"{name}_kbase_media_checks.tsv"))
    res["atp_matrix"] = {"n": len(atp_rows), "non_identical": sum(not r["identical"] for r in atp_rows),
                         "not_equal_chain_s9": sum(not r["equals_chain_s9"] for r in atp_rows),
                         "CI_glucose_aerobic": mx.get(("CI", "glucose_aerobic"))}
    res["scenarios"] = {"n": len(sc_rows), "non_identical": sum(not r["identical"] for r in sc_rows),
                        "not_equal_chain_s9": sum(not r["equals_chain_s9"] for r in sc_rows),
                        "growth_simulation_blank": next(r["roundtrip"] for r in sc_rows if r["objective"] == "bio1"
                                                        and r["condition"] == "blank" and r["medium"].startswith("simulation"))}
    res["kbase_media"] = {"n": len(kb_rows), "not_equal": sum(not r["equal"] for r in kb_rows)}
    return res


def validate_cc(job):
    sys.path.insert(0, os.path.join(PIPE, "integration", "cc"))
    import cc_full_lib as L
    from cc_full_lib import ca
    name, v = job["name"], job["variant"]
    cur, rt, out, source, res = common_checks(name, os.path.join(PIPE, job["source"]), "trackA_v2_full/Caecom1_full/1")
    orig = ex.load_curated(os.path.join(PIPE, job["curated_input"]))          # unmodified chain model (variant id)
    stage = [r for r in read_tsv(os.path.join(CC_RES, "CCF_stage_table.tsv"))
             if r["stage"] == f"s8_gapfill_simulation_medium_{v}"][0]
    # ATP matrix + compartment maxima (chain function)
    keys = ["ATP_glucose_anaerobic", "ATP_glucose_O2_offered", "ATP_no_carbon_anaerobic", "ATP_no_carbon_aerobic",
            "ATP_acetate_anaerobic", "max_ATP_from_nothing_any_compartment", "max_GTP_from_nothing_any_compartment",
            "max_PPi_from_nothing_any_compartment", "max_reduced_product_no_carbon_10ATP"]
    ra, _ = ca.stage_row(cur, "curated", full=False)
    rb, _ = ca.stage_row(rt, "roundtrip", full=False)
    atp_rows = [{"quantity": k, "curated": ra.get(k), "roundtrip": rb.get(k), "chain_s8": stage.get(k),
                 "identical": str(ra.get(k)) == str(rb.get(k)), "equals_chain_s8": same(ra.get(k), stage.get(k))}
                for k in keys]
    # glucose ATP yield (s10 'as built')
    y = {lab: bt.atp_yield(m, bt.GLUCOSE, False, pfba=False).get("yield_") for lab, m in (("cur", cur), ("rt", rt))}
    s10y = [r for r in read_tsv(os.path.join(CC_RES, "CCF_s10_glucose_atp_yield.tsv"))
            if r["biomass"] == v and r["case"] == "as built"][0]["ATP_per_glucose_anaerobic"]
    atp_rows.append({"quantity": "ATP_per_glucose_anaerobic (s10 as built)", "curated": y["cur"], "roundtrip": y["rt"],
                     "chain_s8": s10y, "identical": same(y["cur"], y["rt"]), "equals_chain_s8": same(y["cur"], s10y)})
    wtsv(atp_rows, os.path.join(RES, f"{name}_atp_matrix.tsv"))
    # growth
    s10 = {r["scenario"]: r["growth_h-1"] for r in read_tsv(os.path.join(CC_RES, "CCF_s10_scenarios.tsv"))
           if r["biomass"] == v and r.get("model", "").startswith("s8")}
    gl = "EX_glucan_unit_e0"
    g_rows = []
    for med in ("MaltExtract_anaerobic", "MaltExtract_anaerobic_gapfill"):
        for lab, eb in (("blank", {gl: (0.0, 1000.0)}), ("+cellulose", {gl: (-10.0, 1000.0)})):
            mb = L.variant_media(med, v)
            vals = {}
            for tag, m, tgt in (("chain_model", orig, v), ("curated_export_input", cur, "bio1"), ("roundtrip", rt, "bio1")):
                with m:
                    for rid, bb in eb.items():
                        if rid in m.reactions:
                            m.reactions.get_by_id(rid).bounds = bb
                    vals[tag] = L.growth(m, mb, tgt)
            kbname = med + ("_" + "_".join(s for s in ("ergosterol", "hemin") if s in v) if ("ergosterol" in v or "hemin" in v) else "")
            kb = kbase_media_bounds(kbname)
            with rt:
                for rid, bb in eb.items():
                    if rid in rt.reactions:
                        rt.reactions.get_by_id(rid).bounds = bb
                vals["roundtrip_on_kbase_media"] = L.growth(rt, kb, "bio1")
            if med == "MaltExtract_anaerobic":
                chain = stage.get(f"growth_{v}_{med}") if lab == "blank" else \
                    next((g for s, g in s10.items() if s.startswith("+cellulose")), None)
            else:
                chain = stage.get(f"growth_{v}_{med}") if lab == "blank" else None
            g_rows.append({"medium": med, "kbase_media_object": kbname, "scenario": lab, **vals, "chain_table": chain,
                           "identical": len({round(x, 6) for x in vals.values()}) == 1,
                           "equals_chain": chain in (None, "") or same(vals["chain_model"], chain, 1e-6)})
    wtsv(g_rows, os.path.join(RES, f"{name}_growth.tsv"))
    kb_rows = []
    for mname, key in (("ATP_glc_anaerobic", "ATP_glucose_anaerobic"), ("ATP_nocarbon", None),
                       ("ATP_glc_aerobic", "ATP_glucose_O2_offered"), ("ATP_acetate_anaerobic", "ATP_acetate_anaerobic")):
        val = kbase_atp(rt, mname)
        chain = float(stage[key]) if key else 0.0
        kb_rows.append({"media_object": mname, "test": "max ATP hydrolysis c0 (carbon <= 1)",
                        "roundtrip_on_kbase_media": val, "chain": chain, "equal": same(val, chain)})
    wtsv(kb_rows, os.path.join(RES, f"{name}_kbase_media_checks.tsv"))
    res["atp_matrix"] = {"n": len(atp_rows), "non_identical": sum(not r["identical"] for r in atp_rows),
                         "not_equal_chain": sum(not r["equals_chain_s8"] for r in atp_rows),
                         "ATP_glucose_anaerobic": rb.get("ATP_glucose_anaerobic")}
    res["growth"] = {"n": len(g_rows), "non_identical": sum(not r["identical"] for r in g_rows),
                     "not_equal_chain": sum(not r["equals_chain"] for r in g_rows),
                     "simulation_blank": next(r["roundtrip"] for r in g_rows if r["medium"] == "MaltExtract_anaerobic"
                                              and r["scenario"] == "blank")}
    res["kbase_media"] = {"n": len(kb_rows), "not_equal": sum(not r["equal"] for r in kb_rows)}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--org", choices=["Phchr4_2", "Caecom1"], required=True)
    a = ap.parse_args()
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(OUT, "build_manifest.json")) as fh:
        jobs = [j for j in json.load(fh) if j["org"] == a.org]
    summary = []
    for j in jobs:
        if a.org == "Caecom1":
            j["variant"] = j["name"].replace("Caecom1_cc_full_final_", "")
            res = validate_cc(j)
        else:
            res = validate_pc(j)
        rt = res["roundtrip"]
        ok = (rt["PASS"] and res["typespec"]["PASS"] and res["atp_matrix"]["non_identical"] == 0
              and res.get("scenarios", res.get("growth"))["non_identical"] == 0 and res["kbase_media"]["not_equal"] == 0)
        res["PASS"] = bool(ok)
        res["name"] = j["name"]
        with open(os.path.join(RES, f"{j['name']}_validation.json"), "w") as fh:
            json.dump(res, fh, indent=1, sort_keys=True, default=str)
        short = {"name": j["name"], "PASS": res["PASS"], "roundtrip_PASS": rt["PASS"],
                 "typespec_PASS": res["typespec"]["PASS"], "jsonschema_errors": res["typespec"]["jsonschema_errors"],
                 "atp": res["atp_matrix"], "growth_or_scenarios": res.get("scenarios", res.get("growth")),
                 "kbase_media": res["kbase_media"]}
        summary.append(short)
        print(json.dumps(short, default=str))
    with open(os.path.join(RES, f"validation_summary_{a.org}.json"), "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True, default=str)


if __name__ == "__main__":
    main()
