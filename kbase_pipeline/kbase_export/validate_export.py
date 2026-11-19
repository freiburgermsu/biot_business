#!/usr/bin/env python
"""Local validation of an exported KBaseFBA.FBAModel dict (NO KBase write, no job).

    ~/Documents/py_venv/bin/python validate_export.py <curated cobra.json> <source_ref> <exported.json>
        [--atp phchr|caecom|default|none] [--label NAME]

Checks
 (1) round trip: rebuild a cobra model from the exported dict with cobrakbase, through
     biot_model_tools.load_kbase_model (the loader every pipeline model came from, so the id
     rewrite is identical), then compare reaction ids, bounds, stoichiometry, GPRs, biomass,
     drains, exchanges and metabolite formula/charge with the curated model;
 (2) ATP matrix (biot_model_tools.run_atp_matrix, import only) on curated and round-tripped
     model; yields and statuses must be identical. Also: max biomass with the curated model's
     own exchange bounds on both;
 (3) typespec: jsonschema validation of the dict against Workspace.get_type_info(
     'KBaseFBA.FBAModel')['json_schema'] (read-only; cached by fetch_typespec.py), plus the
     checks the schema cannot do: intra-object '~/...' references, feature refs vs genome feature
     ids, template refs vs template ids, genome_ref resolvable (get_object_info3, read-only),
     unique ids, no None/NaN values.
Writes results/<label>_validation.json and results/<label>_*.tsv.
"""
import argparse
import copy
import warnings
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import export_fbamodel as ex  # noqa: E402
from export_fbamodel import bt, cobra  # noqa: E402

RESULTS = os.path.join(HERE, "results")
warnings.filterwarnings("ignore", message="Solver status is 'infeasible'")
TOL = 1e-9

# hydrogenosome_cc/scripts/build_cc_model.py CONDITIONS (copied, not imported: that module runs on import)
CAECOM_CONDITIONS = [
    ("glucose_anaerobic", bt.GLUCOSE, False),
    ("glucose_aerobic(O2 offered)", bt.GLUCOSE, True),
    ("no_carbon_anaerobic", None, False),
    ("no_carbon_aerobic", None, True),
    ("acetate_anaerobic", bt.ACETATE, False),
]


def rebuild_cobra(data, info):
    """cobrakbase build of an FBAModel dict via biot_model_tools.load_kbase_model (its object
    fetch is substituted by the in-memory dict; nothing is read from or written to KBase)."""
    orig = bt.fetch_kbase_object
    bt.fetch_kbase_object = lambda *a, **k: {"info": list(info), "data": copy.deepcopy(data)}
    try:
        m = bt.load_kbase_model("in_memory_export")
    finally:
        bt.fetch_kbase_object = orig
    return cobra.io.model_from_dict(cobra.io.model_to_dict(m, sort=True))


def _cat(r, bio_ids):
    if r.id in bio_ids:
        return "biomass"
    if r.boundary and r.id.startswith("EX_"):
        return "exchange"
    if r.boundary and r.id.startswith(("SK_", "DM_")):
        return "drain"
    return "reaction"


def _st(r):
    return {m.id: c for m, c in r.metabolites.items()}


def _st_diff(a, b):
    keys = set(a) | set(b)
    return {k: (a.get(k, 0), b.get(k, 0)) for k in keys if abs(a.get(k, 0) - b.get(k, 0)) > TOL}


def compare_roundtrip(cur, rt, out, quarantine="remove"):
    bio_ids = {b["id"] for b in out["biomasses"]}
    rows = []
    res = {}

    def add(kind, rid, cur_v, rt_v, note=""):
        rows.append({"kind": kind, "id": rid, "curated": str(cur_v)[:500], "roundtrip": str(rt_v)[:500], "note": note})

    cc = {r.id: _cat(r, bio_ids) for r in cur.reactions}
    rc = {r.id: _cat(r, bio_ids) for r in rt.reactions}
    cur_rx = {k for k, v in cc.items() if v == "reaction"}
    zero = {k for k in cur_rx if cur.reactions.get_by_id(k).bounds == (0.0, 0.0)}
    exp_rx = cur_rx - zero if quarantine == "remove" else cur_rx
    rt_rx = {k for k, v in rc.items() if v == "reaction"}
    res["curated_reactions_nonboundary"] = len(cur_rx)
    res["curated_zero_bound"] = len(zero)
    res["expected_in_roundtrip"] = len(exp_rx)
    res["roundtrip_reactions_nonboundary"] = len(rt_rx)
    res["missing_in_roundtrip"] = sorted(exp_rx - rt_rx)
    res["extra_in_roundtrip"] = sorted(rt_rx - exp_rx)
    for k in res["missing_in_roundtrip"]:
        add("reaction_missing", k, "", "")
    for k in res["extra_in_roundtrip"]:
        add("reaction_extra", k, "", "")
    nb = ns = ng = ngs = nclip = 0
    for k in sorted(exp_rx & rt_rx):
        a, b = cur.reactions.get_by_id(k), rt.reactions.get_by_id(k)
        exp_b = ex.kbase_bounds_roundtrip(*a.bounds)
        if a.bounds != exp_b:
            nclip += 1
        if tuple(map(float, b.bounds)) != exp_b:
            nb += 1
            add("bounds", k, a.bounds, b.bounds, f"expected {exp_b}")
        d = _st_diff(_st(a), _st(b))
        if d:
            ns += 1
            add("stoichiometry", k, _st(a), _st(b), str(d))
        if ex.gpr_dnf(a.gene_reaction_rule) != ex.gpr_dnf(b.gene_reaction_rule):
            ng += 1
            add("gpr", k, a.gene_reaction_rule, b.gene_reaction_rule)
        elif a.gene_reaction_rule != b.gene_reaction_rule:
            ngs += 1
    res.update({"bounds_mismatch": nb, "bounds_intentionally_normalised(>1000 -> 1000)": nclip,
                "stoichiometry_mismatch": ns, "gpr_logic_mismatch": ng, "gpr_string_only_differs": ngs})
    # biomass
    nbio = 0
    for bid in sorted(bio_ids):
        a = cur.reactions.get_by_id(bid) if bid in cur.reactions else None
        b = rt.reactions.get_by_id(bid) if bid in rt.reactions else None
        if a is None or b is None:
            nbio += 1
            add("biomass_missing", bid, a is not None, b is not None)
            continue
        d = _st_diff(_st(a), _st(b))
        if d:
            nbio += 1
            add("biomass_stoichiometry", bid, "", "", str(d))
        if a.bounds != b.bounds:
            add("biomass_bounds(not exportable)", bid, a.bounds, b.bounds, "KBase biomass has no bounds")
    res["biomass_mismatch"] = nbio
    # drains: effective bounds (absent == (0,0))
    def drains(m, cat):
        return {r.id: tuple(map(float, r.bounds)) for r in m.reactions if cat[r.id] == "drain"}
    dc, dr = drains(cur, cc), drains(rt, rc)
    nd = 0
    for k in sorted(set(dc) | set(dr)):
        if dc.get(k, (0.0, 0.0)) != dr.get(k, (0.0, 0.0)):
            nd += 1
            add("drain", k, dc.get(k), dr.get(k))
    res["drain_mismatch"] = nd
    # exchanges: ids and bounds (bounds are media, not model content)
    ec = {r.id: r.bounds for r in cur.reactions if cc[r.id] == "exchange"}
    er = {r.id: r.bounds for r in rt.reactions if rc[r.id] == "exchange"}
    res["exchange_ids_missing_in_roundtrip"] = sorted(set(ec) - set(er))
    res["exchange_ids_extra_in_roundtrip"] = sorted(set(er) - set(ec))
    res["exchange_bounds_differ(media; not exported)"] = sum(1 for k in set(ec) & set(er) if ec[k] != er[k])
    for k in res["exchange_ids_missing_in_roundtrip"] + res["exchange_ids_extra_in_roundtrip"]:
        add("exchange_id", k, k in ec, k in er)
    # metabolites
    mc = {m.id: m for m in cur.metabolites}
    mr = {m.id: m for m in rt.metabolites}
    res["metabolites_missing_in_roundtrip"] = sorted(set(mc) - set(mr))
    res["metabolites_extra_in_roundtrip"] = sorted(set(mr) - set(mc))
    nf = nq = 0
    for k in sorted(set(mc) & set(mr)):
        fa, fb = mc[k].formula or None, mr[k].formula or None
        if fa != fb:
            nf += 1
            add("formula", k, fa, fb)
        if (mc[k].charge or 0) != (mr[k].charge or 0):
            nq += 1
            add("charge", k, mc[k].charge, mr[k].charge)
    res["formula_mismatch"], res["charge_mismatch"] = nf, nq
    res["metabolite_compartment_mismatch"] = sum(1 for k in set(mc) & set(mr) if mc[k].compartment != mr[k].compartment)
    res["PASS"] = not (res["missing_in_roundtrip"] or res["extra_in_roundtrip"] or nb or ns or ng or nbio or nd
                       or res["metabolites_missing_in_roundtrip"] or res["metabolites_extra_in_roundtrip"] or nf or nq
                       or res["exchange_ids_missing_in_roundtrip"] or res["exchange_ids_extra_in_roundtrip"])
    return res, rows


# --------------------------------------------------------------------------------------
def atp_compare(cur, rt, mode, aox=None):
    if mode == "none":
        return {"skipped": True}, []
    conditions = CAECOM_CONDITIONS if mode == "caecom" else bt.DEFAULT_CONDITIONS
    variants = None
    if mode == "phchr":
        variants = {"CI": {"kos": []}, "noCI": {"kos": ["frxn13726_m0"]},
                    "AOX_CIIIko": {"kos": ["frxn35348_m0"], "add": [aox]},
                    "noCI_AOX_CIIIko": {"kos": ["frxn13726_m0", "frxn35348_m0"], "add": [aox]}}
    ra, _ = bt.run_atp_matrix(cur, conditions=conditions, label="curated", variants=variants)
    rb, _ = bt.run_atp_matrix(rt, conditions=conditions, label="roundtrip", variants=variants)
    rows, n_diff = [], 0
    for a, b in zip(ra, rb):
        ya, yb = a["ATP_per_carbon"], b["ATP_per_carbon"]
        same = (a["status"] == b["status"]) and ((ya is None and yb is None) or
                                                  (ya is not None and yb is not None and abs(ya - yb) <= 1e-6))
        n_diff += not same
        rows.append({"variant": a["variant"], "condition": a["condition"], "curated_ATP": ya, "roundtrip_ATP": yb,
                     "curated_status": a["status"], "roundtrip_status": b["status"], "identical": same,
                     "flag_curated": a["flag"]})
    return {"conditions": len(rows), "non_identical": n_diff, "PASS": n_diff == 0}, rows


def load_media(path):
    """{cpd: (lb, ub)} from a media JSON: {cpd: {ex_lb, ex_ub}} (media/ and extracellular_gapfill_pc
    format), {cpd: uptake} or {cpd: [lb, ub]}."""
    with open(path) as fh:
        d = json.load(fh)
    out = {}
    for k, v in sorted(d.items()):
        if isinstance(v, dict):
            out[k] = (float(v["ex_lb"]), float(v["ex_ub"]))
        elif isinstance(v, (list, tuple)):
            out[k] = (float(v[0]), float(v[1]))
        else:
            out[k] = float(v)
    return out


def biomass_compare(cur, rt, out, media=None, media_label=""):
    """max of each biomass on curated and round-tripped model. media=None: the curated model's
    own EX_/SK_/DM_ bounds are copied onto the round-tripped model (EX_ bounds are media, which
    the FBAModel does not carry). media given: biot_model_tools.apply_media on both (SK_/DM_
    kept at their model bounds, secretion open)."""
    rows = []
    for b in out["biomasses"]:
        bid = b["id"]
        vals = []
        for m, copy_ex in ((cur, False), (rt, True)):
            with m:
                if media is not None:
                    # SK_/DM_ stay as exported (drain_list is model content; bio1 -> cpd11416 leaves
                    # only through SK_cpd11416_c0), as extracellular_gapfill_pc apply_media_json does
                    bt.apply_media(m, media, close_sinks=False)
                elif copy_ex:
                    for r in cur.reactions:
                        if r.boundary and r.id.startswith(("EX_", "SK_", "DM_")) and r.id in m.reactions:
                            m.reactions.get_by_id(r.id).bounds = r.bounds
                m.objective = bid
                m.reactions.get_by_id(bid).bounds = (0, 1000)
                s = m.slim_optimize(error_value=float("nan"))
                vals.append(s)
        a, c = vals
        same = (math.isnan(a) and math.isnan(c)) or abs(a - c) <= 1e-6
        rows.append({"biomass": bid, "bounds": media_label or "curated model's stored EX_/SK_/DM_ bounds",
                     "curated_max": a, "roundtrip_max": c, "identical": same})
    return rows


# --------------------------------------------------------------------------------------
def _walk_bad(x, path="", out=None):
    out = [] if out is None else out
    if x is None:
        out.append(path)
    elif isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        out.append(path)
    elif isinstance(x, dict):
        for k, v in x.items():
            _walk_bad(v, f"{path}/{k}", out)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            _walk_bad(v, f"{path}[{i}]", out)
    return out


def typespec_check(out, source, genome_ids, template, check_genome_ref=True, genome_info=None):
    from fetch_typespec import fetch_type_info
    import jsonschema
    ti = fetch_type_info("KBaseFBA.FBAModel")
    schema = json.loads(ti["json_schema"])
    # KIDL-generated schemas are draft-04 style ('id' keys, tuple 'items' arrays, no '$schema')
    V = jsonschema.Draft4Validator
    errs = sorted(V(schema).iter_errors(out), key=lambda e: list(e.absolute_path))
    res = {"type": ti["type_def"], "validator": "jsonschema.Draft4Validator", "jsonschema_errors": len(errs),
           "jsonschema_first_errors": [f"{'/'.join(map(str, e.absolute_path))}: {e.message[:200]}" for e in errs[:10]]}
    res["missing_required_top"] = [k for k in schema["required"] if k not in out]
    bad = _walk_bad(out)
    res["none_or_nan_values"] = len(bad)
    res["none_or_nan_examples"] = bad[:10]
    cpd = {c["id"] for c in out["modelcompounds"]}
    cmp = {c["id"] for c in out["modelcompartments"]}
    rx_ids = [r["id"] for r in out["modelreactions"]]
    res["duplicate_reaction_ids"] = len(rx_ids) - len(set(rx_ids))
    res["duplicate_compound_ids"] = len(out["modelcompounds"]) - len(cpd)
    dangling = {"reagent_compound": 0, "reaction_compartment": 0, "compound_compartment": 0,
                "biomass_compound": 0, "drain_compound": 0}
    for r in out["modelreactions"]:
        for x in r["modelReactionReagents"]:
            dangling["reagent_compound"] += x["modelcompound_ref"].split("/")[-1] not in cpd
        dangling["reaction_compartment"] += r["modelcompartment_ref"].split("/")[-1] not in cmp
    for c in out["modelcompounds"]:
        dangling["compound_compartment"] += c["modelcompartment_ref"].split("/")[-1] not in cmp
    for b in out["biomasses"]:
        for x in b["biomasscompounds"]:
            dangling["biomass_compound"] += x["modelcompound_ref"].split("/")[-1] not in cpd
    for k in out.get("drain_list", {}):
        dangling["drain_compound"] += k not in cpd
    res["dangling_internal_refs"] = dangling
    feats = {f.split("/")[-1] for r in out["modelreactions"] for p in r["modelReactionProteins"]
             for s in p["modelReactionProteinSubunits"] for f in s["feature_refs"]}
    res["feature_refs"] = len(feats)
    res["feature_refs_not_in_genome"] = sorted(feats - genome_ids)[:20] if genome_ids is not None else "not checked"
    # template refs: new vs inherited from the source object
    src_ids = {r["id"] for r in source["data"]["modelreactions"]}
    src_cids = {c["id"] for c in source["data"]["modelcompounds"]}
    tr = template["reactions"]
    tc = template["compounds"]
    dr_new = sorted({r["reaction_ref"].split("/")[-1] for r in out["modelreactions"] if r["id"] not in src_ids}
                    - tr - {f"rxn00000_{x}" for x in "cemxgvzrnbp"})
    dr_src = len([r for r in out["modelreactions"] if r["id"] in src_ids and
                  r["reaction_ref"].split("/")[-1] not in tr and not r["reaction_ref"].endswith(
                      tuple(f"rxn00000_{x}" for x in "cemxgvzrnbp"))])
    dc_new = sorted({c["compound_ref"].split("/")[-1] for c in out["modelcompounds"] if c["id"] not in src_cids}
                    - tc - {"cpd00000"})
    res["template_reaction_refs_dangling_new"] = dr_new
    res["template_reaction_refs_dangling_inherited_from_source"] = dr_src
    res["template_compound_refs_dangling_new"] = dc_new
    res["template_ref"] = out["template_ref"]
    res["template_ref_resolved"] = "/".join(str(template["info"][i]) for i in (6, 0, 4))
    if check_genome_ref:
        if genome_info is not None:      # cached read-only object_info (offline runs, e.g. run_full.sh on poplar)
            info = genome_info
        else:
            api = bt._kbase_api()
            info = api.ws_client.get_object_info3({"objects": [{"ref": out["genome_ref"]}]})["infos"][0]  # read-only
        res["genome_ref"] = out["genome_ref"]
        res["genome_ref_type"] = info[2]
        res["genome_ref_name"] = info[1]
    res["json_bytes"] = len(json.dumps(out))
    res["PASS"] = (not errs and not res["missing_required_top"] and not bad and not res["duplicate_reaction_ids"]
                   and not res["duplicate_compound_ids"] and not any(dangling.values())
                   and (genome_ids is None or not res["feature_refs_not_in_genome"])
                   and not dr_new and not dc_new)
    return res


def aox_from_kbase():
    """frxn16346_m0 from 251530/107/1 (read-only, cached here), irreversible as in
    atp_harness run_atp_tests.aox_reaction (stored '=' there; made '>' per synthesis.md step 10)."""
    src = ex.fetch_object("251530/107/1")
    m = rebuild_cobra(src["data"], src["info"])
    r = m.reactions.get_by_id(bt.AOX_ID).copy()
    r.bounds = (0, 1000)
    return r


def validate(curated_json, source_ref, exported_json, atp="default", label=None, quarantine="remove",
             media_jsons=()):
    os.makedirs(RESULTS, exist_ok=True)
    label = label or os.path.basename(exported_json).replace(".fbamodel.json", "").replace(".json", "")
    cur = ex.load_curated(curated_json)
    source = ex.load_source(source_ref)
    with open(exported_json) as fh:
        out = json.load(fh)
    rt = rebuild_cobra(out, source["info"])
    rt_res, rt_rows = compare_roundtrip(cur, rt, out, quarantine)
    aox = aox_from_kbase() if atp == "phchr" else None
    atp_res, atp_rows = atp_compare(cur, rt, atp, aox)
    bio_rows = biomass_compare(cur, rt, out)
    for mj in media_jsons:
        bio_rows += biomass_compare(cur, rt, out, load_media(mj), os.path.relpath(mj, HERE))
    template = ex.template_index(source["data"]["template_ref"])
    gids = ex.genome_feature_ids(source["data"]["genome_ref"])
    ts = typespec_check(out, source, gids, template)
    summary = {"label": label, "curated": os.path.relpath(curated_json, HERE), "source_ref": source_ref,
               "exported": os.path.relpath(exported_json, HERE),
               "roundtrip": rt_res, "atp_matrix": atp_res, "biomass_max": bio_rows, "typespec": ts,
               "PASS": bool(rt_res["PASS"] and atp_res.get("PASS", True) and ts["PASS"]
                            and all(r["identical"] for r in bio_rows))}
    with open(os.path.join(RESULTS, f"{label}_validation.json"), "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True, default=str)
    ex.write_tsv(rt_rows, os.path.join(RESULTS, f"{label}_roundtrip_diffs.tsv"),
                 ["kind", "id", "curated", "roundtrip", "note"])
    if atp_rows:
        ex.write_tsv(atp_rows, os.path.join(RESULTS, f"{label}_atp_matrix_compare.tsv"),
                     ["variant", "condition", "curated_ATP", "roundtrip_ATP", "curated_status", "roundtrip_status",
                      "identical", "flag_curated"])
    ex.write_tsv(bio_rows, os.path.join(RESULTS, f"{label}_biomass_compare.tsv"),
                 ["biomass", "bounds", "curated_max", "roundtrip_max", "identical"])
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("curated_json")
    ap.add_argument("source_ref")
    ap.add_argument("exported_json")
    ap.add_argument("--atp", choices=["phchr", "caecom", "default", "none"], default="default")
    ap.add_argument("--label")
    ap.add_argument("--quarantine", choices=["remove", "zero_bounds"], default="remove")
    ap.add_argument("--media-json", action="append", default=[],
                    help="also compare max biomass under this medium (repeatable)")
    a = ap.parse_args(argv)
    s = validate(a.curated_json, a.source_ref, a.exported_json, a.atp, a.label, a.quarantine, a.media_json)
    short = {"label": s["label"], "PASS": s["PASS"],
             "roundtrip": {k: v for k, v in s["roundtrip"].items() if not isinstance(v, list) or v},
             "atp": s["atp_matrix"], "biomass": s["biomass_max"],
             "typespec": {k: s["typespec"][k] for k in ("PASS", "jsonschema_errors", "dangling_internal_refs",
                                                        "feature_refs_not_in_genome",
                                                        "template_reaction_refs_dangling_inherited_from_source")}}
    print(json.dumps(short, indent=1, default=str))


if __name__ == "__main__":
    main()
