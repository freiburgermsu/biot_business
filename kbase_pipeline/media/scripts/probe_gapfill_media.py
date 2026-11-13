"""OUTCOME probe (diagnostic only; nothing in build_media.py depends on it): growth of the round-1 gapfilled models
on each SIMULATION medium vs its GAPFILL medium.

Models are read (never written) from sibling components if they exist; missing ones are skipped:
  ../../extracellular_gapfill_pc/models/Phch4_2_gapfilled_{A_maltextract,B_malt_minimal}.json  -> aerobic media
  ../../hydrogenosome_cc/results/Caecom1_hydrogenosome_gapfilled_bio1_{nosterol,ergosterol}.json -> anaerobic media
    (bio1_ergosterol gets the same ergosterol cpd01170 uptake of 1 that hydrogenosome_cc/gapfill_cc.py adds)
Each model keeps its stored objective, sinks and internal bounds; media are applied with media_utils.apply_media
(KBase semantics: unlisted EX_ uptake 0, excretion 1000).

Rows written to ../out/checks/gapfill_media_probe.tsv (one LP each, cobra default solver):
  simulation / gapfill                   max objective on the simulation / gapfill medium
  simulation+open:<cpd>                  simulation medium with only that CSV-vitamin compound opened to the
                                         gapfill maxFlux (shows which k x conc cap binds)
  gapfill_no_carbohydrate_no_aa          gapfill medium with every carbohydrate and amino-acid uptake closed: the
                                         opened trace organics are then the only organic carbon. > 0 means a
                                         model can live on them (the carbon side effect of opening them).
  simulation_no_carbohydrate_no_aa       the same closure on the simulation medium (reference).
../out/checks/gapfill_media_probe_fva.tsv: FVA (99.9% of the optimum) of each opened compound's exchange on the
simulation and gapfill medium, as uptake (positive), next to the bio1 cofactor demand at that growth rate
(VITAMIN_COFACTORS in check_media.py; 0 where the compound is not a bio1 cofactor precursor). Uptake far above the
demand means the compound is used as a nutrient, not only as a cofactor precursor.
Usage: ~/Documents/py_venv/bin/python probe_gapfill_media.py [--outdir DIR]
"""
import argparse
import json
import logging
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from media_utils import load_media, apply_media  # noqa: E402
from check_media import VITAMIN_COFACTORS  # noqa: E402

PIPE = os.path.normpath(os.path.join(HERE, "..", ".."))
MODELS = [  # (label, path relative to kbase_pipeline/, simulation medium, extra uptake {cpd: maxFlux})
    ("Phch4_2_gapfilled_A_maltextract", "extracellular_gapfill_pc/models/Phch4_2_gapfilled_A_maltextract.json",
     "MaltExtract_aerobic", {}),
    ("Phch4_2_gapfilled_B_malt_minimal", "extracellular_gapfill_pc/models/Phch4_2_gapfilled_B_malt_minimal.json",
     "MaltExtract_aerobic", {}),
    ("Caecom1_gapfilled_bio1_nosterol", "hydrogenosome_cc/results/Caecom1_hydrogenosome_gapfilled_bio1_nosterol.json",
     "MaltExtract_anaerobic", {}),
    ("Caecom1_gapfilled_bio1_ergosterol",
     "hydrogenosome_cc/results/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.json",
     "MaltExtract_anaerobic", {"cpd01170": 1.0}),
]


def with_overrides(media, overrides):
    """Copy of a media JSON with {cpd: (min, max)} overrides (KBase sign: max = uptake)."""
    out = json.loads(json.dumps(media))
    for cpd, (mn, mx) in overrides.items():
        e = out.setdefault(cpd, {"conc_mM": 0.0, "name": cpd})
        e.update({"min": mn, "max": mx, "ex_lb": -mx + 0.0, "ex_ub": -mn + 0.0})
    return out


def solve(model, media):
    apply_media(model, media)
    v = model.slim_optimize(error_value=float("nan"))
    return 0.0 if v == 0 else v  # no -0.0 in the table


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.join(HERE, "..", "out"))
    args = ap.parse_args()
    logging.disable(logging.WARNING)
    import cobra

    meta = json.load(open(os.path.join(args.outdir, "media_build_meta.json")))
    rows, fva_rows = [], []
    for label, rel, sim_name, extra in MODELS:
        path = os.path.join(PIPE, rel)
        if not os.path.exists(path):
            print(f"skip {label}: {rel} not found")
            continue
        gf_name = sim_name + "_gapfill"
        entries = {e["cpd"]: e for e in meta["media"][sim_name]["entries"]}
        opened = sorted(meta["media"][gf_name]["opened"]["compounds"])
        open_max = meta["media"][gf_name]["opened"]["maxFlux"]
        closed_c = sorted(c for c, e in entries.items() if e.get("subcategory") in ("carbohydrate", "amino_acid"))
        ext = {c: (-100.0, mx) for c, mx in extra.items()}
        sim = with_overrides(load_media(os.path.join(args.outdir, sim_name + ".json")), ext)
        gf = with_overrides(load_media(os.path.join(args.outdir, gf_name + ".json")), ext)
        model = cobra.io.load_json_model(path)
        obj = ",".join(sorted(r.id for r in model.reactions if r.objective_coefficient))
        runs = [("simulation", sim_name, sim), ("gapfill", gf_name, gf)]
        for c in opened:
            runs.append((f"simulation+open:{c}", sim_name, with_overrides(sim, {c: (sim[c]["min"], open_max)})))
        runs.append(("gapfill_no_carbohydrate_no_aa", gf_name,
                     with_overrides(gf, {c: (gf[c]["min"], 0.0) for c in closed_c})))
        runs.append(("simulation_no_carbohydrate_no_aa", sim_name,
                     with_overrides(sim, {c: (sim[c]["min"], 0.0) for c in closed_c})))
        for run, mname, med in runs:
            mu = solve(model, med)
            cpd = run.split(":", 1)[1] if ":" in run else ""
            rows.append(dict(model=label, objective=obj, run=run, medium=mname,
                             extra_uptake=";".join(f"{c}:{v:g}" for c, v in sorted(extra.items())),
                             opened_cpd=cpd, opened_name=entries[cpd]["name"] if cpd else "",
                             max_objective=round(mu, 6)))
            print(f"{label:36s} {run:40s} {mu:.6g}")
            if run not in ("simulation", "gapfill") or not mu > 0:
                continue
            obj_rxn = next(r for r in model.reactions if r.objective_coefficient)
            rx = [f"EX_{c}_e0" for c in opened if f"EX_{c}_e0" in model.reactions]
            fva = cobra.flux_analysis.flux_variability_analysis(model, rx, fraction_of_optimum=0.999)
            for c in opened:
                rid = f"EX_{c}_e0"
                need = 0.0
                for cof in VITAMIN_COFACTORS.get(c, []):
                    met = cof + "_c0"
                    for m_, coef in obj_rxn.metabolites.items():
                        if m_.id == met and coef < 0:
                            need += -coef
                row = dict(model=label, medium=mname, run=run, max_objective=round(mu, 6), cpd=c,
                           name=entries[c]["name"], uptake_cap=med[c]["max"],
                           bio1_cofactor_demand_at_mu=round(need * mu, 6))
                if rid in fva.index:
                    lo, hi = fva.loc[rid, "minimum"], fva.loc[rid, "maximum"]
                    row.update(uptake_min=round(-hi, 6) + 0.0, uptake_max=round(-lo, 6) + 0.0)
                else:
                    row.update(uptake_min="no EX", uptake_max="no EX")
                fva_rows.append(row)
    if not rows:
        print("no sibling models found; nothing written")
        return
    out = os.path.join(args.outdir, "checks", "gapfill_media_probe.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(rows[0]) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in rows[0]) + "\n")
    print("->", out)
    out = os.path.join(args.outdir, "checks", "gapfill_media_probe_fva.tsv")
    with open(out, "w") as fh:
        fh.write("\t".join(fva_rows[0]) + "\n")
        for r in fva_rows:
            fh.write("\t".join(str(r[k]) for k in fva_rows[0]) + "\n")
    print("->", out)


if __name__ == "__main__":
    main()
