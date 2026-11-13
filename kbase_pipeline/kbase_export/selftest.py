#!/usr/bin/env python
"""Self-tests for export_fbamodel / validate_export (no KBase write). Run after run_all.sh's
Phch4_2 export (uses out/Phch4_2_curated_grafted_Hfix.fbamodel.json). Writes results/selftest.tsv."""
import copy
import hashlib
import json
import os
import re
import sys
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import export_fbamodel as ex  # noqa: E402
import validate_export as va  # noqa: E402

warnings.filterwarnings("ignore")
CUR = os.path.join(HERE, "..", "atp_harness", "results", "Phch4_2_curated_grafted_Hfix.json")
SRC = "255060/31/1"
OUT = os.path.join(HERE, "out", "Phch4_2_curated_grafted_Hfix.fbamodel.json")
rows = []


def check(name, ok, detail=""):
    rows.append({"test": name, "pass": bool(ok), "detail": str(detail)[:400]})
    print(("PASS " if ok else "FAIL ") + name + (f"  [{detail}]" if detail else ""))


# 1. bounds encoding vs cobrakbase's own reader
from cobrakbase.core.kbasefba.fbamodel_reaction import _get_reaction_constraints, _get_gpr, _get_gpr_string  # noqa
cases = [(0, 1000), (-1000, 0), (-1000, 1000), (0, 999999), (0, 50), (-100, 100), (-1000, 50), (5, 10),
         (-10, -5), (-0.5, 1000)]
bad = []
for lb, ub in cases:
    d, f, r, _ = ex.bounds_to_kbase(lb, ub)
    got = tuple(map(float, _get_reaction_constraints({"direction": d, "maxforflux": f, "maxrevflux": r})))
    if got != ex.kbase_bounds_roundtrip(lb, ub):
        bad.append((lb, ub, got))
    if (f == ex.SENTINEL) != (r == ex.SENTINEL):
        bad.append((lb, ub, "one-sided sentinel"))
check("bounds_to_kbase == cobrakbase reader, never one-sided sentinel", not bad, bad or f"{len(cases)} cases")
check("bounds (0,0) -> None", ex.bounds_to_kbase(0, 0) is None)
check("direction symbols", [ex.bounds_to_kbase(*c)[0] for c in [(0, 1000), (-1000, 0), (-1000, 1000)]] == [">", "<", "="])

# 2. GPR logic
check("gpr_dnf order-insensitive", ex.gpr_dnf("(a and b) or c") == ex.gpr_dnf("c or (b and a)"))
check("gpr_dnf absorption", ex.gpr_dnf("a or (a and b)") == ex.gpr_dnf("a"))
check("gpr_dnf distributes", ex.gpr_dnf("a and (b or c)") == ex.gpr_dnf("(a and b) or (a and c)"))
g = "(gene_1 and gene_2) or gene_3 or (gene_4 and (gene_5 or gene_6))"
pr = ex.proteins_from_dnf(ex.gpr_dnf(g), "t")
back = _get_gpr_string(_get_gpr({"modelReactionProteins": pr}))
check("proteins_from_dnf -> cobrakbase GPR equivalent", ex.gpr_dnf(back) == ex.gpr_dnf(g), back)

# 3. id maps
src = ex.fetch_object(SRC)
rxn_c2k, met_c2k = ex.kbase_id_maps(src["data"])
check("reaction id map bijective", len(set(rxn_c2k.values())) == len(rxn_c2k) == len(src["data"]["modelreactions"]),
      len(rxn_c2k))
cur = ex.load_curated(CUR)
mism = [r.id for r in cur.reactions if "kbase_id" in r.notes and rxn_c2k.get(r.id) != r.notes["kbase_id"]]
check("id map agrees with notes['kbase_id'] of every curated reaction", not mism, mism[:5])
check("compound map covers M- prefix", met_c2k.get("c140car-c_c0") == "M-c140car-c_c0")

# 4. determinism: export twice, identical bytes
tpl = ex.template_index(src["data"]["template_ref"])
o1, _ = ex.export_model(ex.load_curated(CUR), src, tpl, None, "x", "x")
o2, _ = ex.export_model(ex.load_curated(CUR), src, tpl, None, "x", "x")
h1, h2 = (hashlib.md5(json.dumps(o, sort_keys=True).encode()).hexdigest() for o in (o1, o2))
check("deterministic export", h1 == h2, h1)

# 5. negative controls: the checks must fail on corrupted exports
with open(OUT) as fh:
    out = json.load(fh)
gids = ex.genome_feature_ids(src["data"]["genome_ref"])
bad_out = copy.deepcopy(out)
del bad_out["modelreactions"][0]["direction"]
bad_out["modelcompounds"][0]["charge"] = "x"
bad_out["modelreactions"][1]["modelReactionReagents"][0]["modelcompound_ref"] = "~/modelcompounds/id/nope_c0"
ts = va.typespec_check(bad_out, src, gids, tpl, check_genome_ref=False)
check("typespec check catches missing field + wrong type", ts["jsonschema_errors"] >= 2, ts["jsonschema_first_errors"][:2])
check("typespec check catches dangling compound ref", ts["dangling_internal_refs"]["reagent_compound"] == 1)
ts_ok = va.typespec_check(out, src, gids, tpl, check_genome_ref=False)
check("typespec check passes the real export", ts_ok["PASS"], ts_ok["jsonschema_errors"])

pert = copy.deepcopy(out)
rx = {r["id"]: r for r in pert["modelreactions"]}
rx["rxn00616_m0"]["modelReactionReagents"][0]["coefficient"] *= 2
rx["frxn13726_m0"]["direction"] = "="
withgene = next(r for r in pert["modelreactions"] if any(s["feature_refs"] for p in r["modelReactionProteins"]
                                                         for s in p["modelReactionProteinSubunits"]))
for p in withgene["modelReactionProteins"]:
    for s in p["modelReactionProteinSubunits"]:
        s["feature_refs"] = []
rt = va.rebuild_cobra(pert, src["info"])
res, _ = va.compare_roundtrip(cur, rt, pert)
check("round-trip compare catches stoichiometry/direction/GPR corruption",
      res["stoichiometry_mismatch"] == 1 and res["bounds_mismatch"] == 1 and res["gpr_logic_mismatch"] == 1
      and not res["PASS"], {k: res[k] for k in ("stoichiometry_mismatch", "bounds_mismatch", "gpr_logic_mismatch")})

# 6. quarantine as zero bounds
oz, rz = ex.export_model(ex.load_curated(CUR), src, tpl, None, "z", "z", quarantine="zero_bounds")
zr = [r for r in oz["modelreactions"] if r["maxforflux"] == 0 and r["maxrevflux"] == 0]
rtz = va.rebuild_cobra(oz, src["info"])
resz, _ = va.compare_roundtrip(cur, rtz, oz, quarantine="zero_bounds")
check("--quarantine zero_bounds: (0,0) kept and round-trips", len(zr) == 28 and resz["PASS"],
      f"{len(zr)} zero-bound reactions; roundtrip PASS={resz['PASS']}")


# 7. edit_metabolic_model route, simulated locally on the SOURCE object (fba_tools FBAModel.pm order)
def apply_edits(source_data, p, template):
    d = copy.deepcopy(source_data)
    cpds = {c["id"] for c in d["modelcompounds"]}
    for c in p["compounds_to_add"]:
        cid = c["add_compound_id"] + "_" + c["add_compartment_id"]
        d["modelcompounds"].append({"id": cid, "formula": c["add_compound_formula"], "charge": float(c["add_compound_charge"]),
                                    "modelcompartment_ref": "~/modelcompartments/id/" + c["add_compartment_id"]})
        cpds.add(cid)
    rem = set(x for x in p["reactions_to_remove"].split(",") if x)
    d["modelreactions"] = [r for r in d["modelreactions"] if r["id"] not in rem]
    rx = {r["id"]: r for r in d["modelreactions"]}
    for a in p["reactions_to_add"]:
        rid = re.sub(r"_[a-z]\d+$", "", a["add_reaction_id"]) + "_" + a["reaction_compartment_id"]
        tid = re.sub(r"_[a-z]\d+$", "", a["add_reaction_id"]) + "_" + a["reaction_compartment_id"][0]
        idx = a["reaction_compartment_id"][1:]
        base = re.sub(r"_[a-z]\d+$", "", a["add_reaction_id"])
        if tid in template["reactions"]:
            reag = [{"modelcompound_ref": "~/modelcompounds/id/" + c + idx, "coefficient": v}
                    for c, v in template["reaction_reagents"].get(tid, {}).items()]
        elif re.search(r"rxn\d+", base) and base in template["biochem_reagents"]:
            # FBAModel.pm: $self->template()->biochemistry()->getObject("reactions", id) fallback;
            # reagent id = compound id . "_" . biochem compartment id . compartment index
            reag = [{"modelcompound_ref": f"~/modelcompounds/id/{c}_{l}{idx}", "coefficient": v}
                    for c, l, v in template["biochem_reagents"][base]]
        else:
            reag = []
        rx[rid] = {"id": rid, "direction": a["add_reaction_direction"], "modelReactionReagents": reag,
                   "modelReactionProteins": ex.proteins_from_dnf(ex.gpr_dnf(a["add_reaction_gpr"]), "")}
    for c in p["reactions_to_change"]:
        r = rx[c["change_reaction_id"]]
        if "change_reaction_direction" in c:
            r["direction"] = c["change_reaction_direction"]
        if "change_reaction_gpr" in c:
            r["modelReactionProteins"] = ex.proteins_from_dnf(ex.gpr_dnf(c["change_reaction_gpr"]), "")
    for s in p["edit_compound_stoichiometry"]:
        r = rx[s["stoich_reaction_id"]]
        coef = float(s["stoich_coefficient"])
        ref = "~/modelcompounds/id/" + s["stoich_compound_id"]
        hit = [x for x in r["modelReactionReagents"] if x["modelcompound_ref"] == ref]
        if hit:
            if coef == 0:
                r["modelReactionReagents"].remove(hit[0])
            else:
                hit[0]["coefficient"] = coef
        elif coef != 0:
            r["modelReactionReagents"].append({"modelcompound_ref": ref, "coefficient": coef})
    return rx


# [run_all rerun] the round-1 B model (legacy run_pipeline.py) is no longer regenerated; the gapfilled + extracellular
# Phch4_2 case is now the round-2 final model (exported by run_all.sh step 5)
EXTRA = os.path.join(HERE, "..", "extracellular_gapfill_pc", "models", "Phch4_2_pc_final.json")
CAEC = os.path.join(HERE, "..", "hydrogenosome_cc", "results", "Caecom1_hydrogenosome.json")


def _sim_diffs(sim, out_k):
    exp = {r["id"]: r for r in out_k["modelreactions"]}
    diffs = []
    for k in sorted(set(sim) | set(exp)):
        a, b = sim.get(k), exp.get(k)
        if a is None or b is None:
            diffs.append((k, "presence"))
            continue
        if ex.norm_direction(a["direction"]) != b["direction"]:
            diffs.append((k, "direction"))
        sa = {x["modelcompound_ref"]: x["coefficient"] for x in a["modelReactionReagents"]}
        sb = {x["modelcompound_ref"]: x["coefficient"] for x in b["modelReactionReagents"]}
        if sa != sb:
            diffs.append((k, "stoich"))
        if ex.gpr_dnf(_get_gpr_string(_get_gpr(a))) != ex.gpr_dnf(_get_gpr_string(_get_gpr(b))):
            diffs.append((k, "gpr"))
    return exp, diffs


# Phch4_2 models on 255060/31/1; Caecom1 on 255060/34/1 (its biomass variants are not simulated:
# biomasses_to_add is listed as a limitation; reactions are compared)
for cur_json, out_json, sref in ((CUR, OUT, SRC),
                                 (EXTRA, os.path.join(HERE, "out", "Phch4_2_pc_final.fbamodel.json"), SRC),
                                 (CAEC, os.path.join(HERE, "out", "Caecom1_hydrogenosome.fbamodel.json"), "255060/34/1")):
    if not (os.path.exists(cur_json) and os.path.exists(out_json)):
        check(f"edit route simulation {os.path.basename(cur_json)}", False, "input missing (run run_all.sh)")
        continue
    with open(out_json) as fh:
        out_k = json.load(fh)
    s_obj = ex.fetch_object(sref)
    s_tpl = ex.template_index(s_obj["data"]["template_ref"])
    s_gids = ex.genome_feature_ids(s_obj["data"]["genome_ref"])
    _, rep = ex.export_model(ex.load_curated(cur_json), s_obj, s_tpl, s_gids, out_k["id"], out_k["name"])
    params, notes = ex.edit_metabolic_model_params(out_k, rep)
    sim = apply_edits(s_obj["data"], params, s_tpl)
    exp, diffs = _sim_diffs(sim, out_k)
    n_tpl = sum(1 for x in rep["edit"].get("added", []) if x[4])
    bio_added = sorted(x[0] for x in rep["edit"].get("added", []) if not x[4]
                       and re.search(r"rxn\d+", x[2]) and x[2] in s_tpl["biochem_reagents"])
    check(f"edit_metabolic_model params applied to the source == full export (direction/stoich/GPR): "
          f"{os.path.basename(cur_json)}", not diffs,
          diffs[:5] or f"{len(exp)} reactions; {len(params['reactions_to_add'])} added ({n_tpl} template-backed, "
                       f"{len(bio_added)} biochemistry-preloaded), "
                       f"{len(params['reactions_to_change'])} changed, {len(params['edit_compound_stoichiometry'])} "
                       f"stoich rows, {len(params['compounds_to_add'])} compounds added")
    # negative control (round-2 review): without the zero rows for biochemistry-preloaded reagents the
    # simulated fba_tools result must differ from the export on exactly those reactions
    if bio_added:
        p2 = copy.deepcopy(params)
        p2["edit_compound_stoichiometry"] = [x for x in p2["edit_compound_stoichiometry"]
                                             if not (x["stoich_reaction_id"] in bio_added and float(x["stoich_coefficient"]) == 0)]
        _, d2 = _sim_diffs(apply_edits(s_obj["data"], p2, s_tpl), out_k)
        bad_ids = sorted({k for k, _ in d2})
        check(f"edit route negative control: biochemistry pre-load without zero rows is detected: "
              f"{os.path.basename(cur_json)}", bad_ids and set(bad_ids) <= set(bio_added),
              f"{len(bad_ids)}/{len(bio_added)} biochemistry-preloaded adds wrong without the zero rows: {bad_ids[:8]}")

ex.write_tsv(rows, os.path.join(HERE, "results", "selftest.tsv"), ["test", "pass", "detail"])
print(f"{sum(r['pass'] for r in rows)}/{len(rows)} pass")
sys.exit(0 if all(r["pass"] for r in rows) else 1)
