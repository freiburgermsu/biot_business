"""KBaseBiochem.Media data dicts (+ staging TSVs) for narrative 276551. NO KBase write.

  ~/Documents/py_venv/bin/python -I build_media.py
Inputs: ../../media/out/<name>.json (cobra EX bounds, the files every chain used) and <name>.tsv (staging format).
Outputs (media/):
  <name>.media.json      KBaseBiochem.Media-4.2 data dict; compound_ref = 489/6/15/compounds/id/<cpd> (the default
                         Biochemistry a TSV import stamps; every id checked against the 489/6/15 compound list)
  <name>.tsv             staging TSV for import_tsv_excel_as_media_from_staging (only for the 6 new Caecom1
                         supplement media; the 9 standard media use ../../media/out/<name>.tsv unchanged)
  media_manifest.json    per medium: use, n compounds, md5, KBase<->cobra bound round trip result
Conventions (media/FORMAT.md): maxFlux = max UPTAKE, minFlux = -(max excretion); cobra EX bounds lb = -maxFlux,
ub = -minFlux; unlisted compounds: no uptake, excretion allowed.
Caecom1 C2 supplement media (new): the chain (integration/cc/cc_full_lib.SUPPLEMENTS) adds ergosterol cpd01170 and/or
heme cpd00028 (stands for hemin; the DB has no hemin compound) as EX bounds (-1, 1000) on top of MaltExtract_anaerobic
or MaltExtract_anaerobic_gapfill. Here: maxFlux 1, minFlux -100 (the media files' excretion convention; the
excretion cap differs from the chain's 1000 and is checked to leave growth unchanged in validate_exports.py),
concentration 0.001 mM = PLACEHOLDER (importer default; only dFBA would read it).
"""
import csv
import hashlib
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
MEDIA_OUT = os.path.join(PIPE, "media", "out")
BIOCHEM_IDS = os.path.join(PIPE, "media", "kbase_cache", "biochem_489_6_15_ids.json")
OUT = os.path.join(HERE, "media")
BIOCHEM_REF = "489/6/15"
STANDARD = {"MaltExtract_aerobic": "simulation", "MaltExtract_anaerobic": "simulation",
            "MaltExtract_aerobic_gapfill": "gapfill", "MaltExtract_anaerobic_gapfill": "gapfill",
            "ATP_glc_aerobic": "atp_test", "ATP_glc_anaerobic": "atp_test", "ATP_nocarbon": "atp_test",
            "ATP_acetate_aerobic": "atp_test", "ATP_acetate_anaerobic": "atp_test",
            # v2 (2026-11-20): amino-acid-free defined medium (media/scripts/build_defined_media.py, Kirk et al. 1978)
            "KirkDefined_aerobic": "simulation"}
SUPPLEMENTS = {"ergosterol": ("cpd01170", "Ergosterol", "C28H44O"), "hemin": ("cpd00028", "Heme", "C34H30FeN4O4")}
SUPP_MEDIA = {}
for base in ("MaltExtract_anaerobic", "MaltExtract_anaerobic_gapfill"):
    for combo in (("ergosterol",), ("hemin",), ("ergosterol", "hemin")):
        SUPP_MEDIA[f"{base}_{'_'.join(combo)}"] = (base, combo)
PLACEHOLDER_CONC = 0.001


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def num(x):
    x = float(x)
    return int(x) if x.is_integer() and abs(x) < 1e15 else x


def media_dict(name, rows, aerobic):
    mc = [{"compound_ref": f"{BIOCHEM_REF}/compounds/id/{r['cpd']}", "id": r["cpd"], "name": r["name"],
           "concentration": float(r["conc"]), "minFlux": float(r["minFlux"]), "maxFlux": float(r["maxFlux"])}
          for r in sorted(rows, key=lambda r: r["cpd"])]
    return {"id": name, "name": name, "source_id": name, "source": "biot_business kbase_pipeline/media (+ integration/export)",
            "type": "custom", "isDefined": 0, "isMinimal": 0, "isAerobic": int(aerobic), "mediacompounds": mc}


def rows_from_json(name):
    with open(os.path.join(MEDIA_OUT, f"{name}.json")) as fh:
        d = json.load(fh)
    rows = []
    for cpd, v in d.items():
        # KBase (minFlux, maxFlux) from the cobra bounds the chains used: maxFlux = -lb, minFlux = -ub
        rows.append({"cpd": cpd, "name": v["name"], "conc": v["conc_mM"], "minFlux": -v["ex_ub"], "maxFlux": -v["ex_lb"]})
    return rows, d


def kbase_to_cobra(md):
    return {c["id"]: (-c["maxFlux"], -c["minFlux"]) for c in md["mediacompounds"]}


def main():
    os.makedirs(OUT, exist_ok=True)
    with open(BIOCHEM_IDS) as fh:
        known = {c["id"] for c in json.load(fh)["compounds"]}      # 489/6/15 compound ids (media/kbase_cache)
    formulas = {}
    manifest = []
    for name, use in sorted(STANDARD.items()):
        rows, d = rows_from_json(name)
        aerobic = d.get("cpd00007", {}).get("ex_lb", 0) < 0
        md = media_dict(name, rows, aerobic)
        # cross-check against the round-2 .kbase_media.json and the staging TSV (same numbers, other biochem ref)
        with open(os.path.join(MEDIA_OUT, f"{name}.kbase_media.json")) as fh:
            old = {c["id"]: (c["concentration"], c["minFlux"], c["maxFlux"]) for c in json.load(fh)["mediacompounds"]}
        new = {c["id"]: (c["concentration"], c["minFlux"], c["maxFlux"]) for c in md["mediacompounds"]}
        with open(os.path.join(MEDIA_OUT, f"{name}.tsv")) as fh:
            tsv = {r["compounds"]: (float(r["concentration"]), float(r["minFlux"]), float(r["maxFlux"]))
                   for r in csv.DictReader(fh, delimiter="\t")}
            fh.seek(0)
            for r in csv.DictReader(fh, delimiter="\t"):
                formulas[r["compounds"]] = r["formula"]
        rt = kbase_to_cobra(md)
        rt_ok = all(abs(rt[c][0] - v["ex_lb"]) < 1e-12 and abs(rt[c][1] - v["ex_ub"]) < 1e-12 for c, v in d.items())
        path = os.path.join(OUT, f"{name}.media.json")
        with open(path, "w") as fh:
            json.dump(md, fh, indent=1, sort_keys=True)
        manifest.append({"name": name, "use": use, "aerobic": aerobic, "n_compounds": len(md["mediacompounds"]),
                         "media_json": os.path.relpath(path, PIPE), "md5": md5(path), "bytes": os.path.getsize(path),
                         "staging_tsv": os.path.relpath(os.path.join(MEDIA_OUT, f"{name}.tsv"), PIPE),
                         "staging_tsv_md5": md5(os.path.join(MEDIA_OUT, f"{name}.tsv")),
                         "same_values_as_round2_kbase_media_json": old == new, "same_values_as_staging_tsv": tsv == new,
                         "kbase_to_cobra_bounds_equal_chain_json": rt_ok,
                         "ids_not_in_biochem_489_6_15": sorted(set(new) - known)})
    for name, (base, combo) in sorted(SUPP_MEDIA.items()):
        rows, d = rows_from_json(base)
        for s in combo:
            cpd, cname, formula = SUPPLEMENTS[s]
            assert cpd not in d, (name, cpd)
            rows.append({"cpd": cpd, "name": cname, "conc": PLACEHOLDER_CONC, "minFlux": -100.0, "maxFlux": 1.0})
            formulas[cpd] = formula
        md = media_dict(name, rows, False)
        path = os.path.join(OUT, f"{name}.media.json")
        with open(path, "w") as fh:
            json.dump(md, fh, indent=1, sort_keys=True)
        tsv_path = os.path.join(OUT, f"{name}.tsv")
        with open(tsv_path, "w", newline="") as fh:
            fh.write("compounds\tname\tformula\tconcentration\tminFlux\tmaxFlux\n")
            for c in md["mediacompounds"]:
                fh.write(f"{c['id']}\t{c['name']}\t{formulas.get(c['id'], '')}\t{num(c['concentration'])}\t"
                         f"{num(c['minFlux'])}\t{num(c['maxFlux'])}\n")
        new = {c["id"]: (c["concentration"], c["minFlux"], c["maxFlux"]) for c in md["mediacompounds"]}
        with open(tsv_path) as fh:
            tsv = {r["compounds"]: (float(r["concentration"]), float(r["minFlux"]), float(r["maxFlux"]))
                   for r in csv.DictReader(fh, delimiter="\t")}
        manifest.append({"name": name, "use": ("gapfill" if "gapfill" in base else "simulation") + " (Caecom1 C2 variant)",
                         "aerobic": False, "n_compounds": len(md["mediacompounds"]), "base": base,
                         "supplements": {SUPPLEMENTS[s][0]: {"maxFlux": 1.0, "minFlux": -100.0,
                                                             "concentration": f"{PLACEHOLDER_CONC} PLACEHOLDER"}
                                         for s in combo},
                         "media_json": os.path.relpath(path, PIPE), "md5": md5(path), "bytes": os.path.getsize(path),
                         "staging_tsv": os.path.relpath(tsv_path, PIPE), "staging_tsv_md5": md5(tsv_path),
                         "same_values_as_staging_tsv": tsv == new,
                         "ids_not_in_biochem_489_6_15": sorted(set(new) - known)})
    with open(os.path.join(OUT, "media_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)
    for m in manifest:
        print(m["name"], m["use"], m["n_compounds"], {k: v for k, v in m.items() if k.startswith(("same_", "kbase_to", "ids_not"))})


if __name__ == "__main__":
    main()
