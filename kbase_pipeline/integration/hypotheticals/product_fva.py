"""Product ranges at maximum growth (FVA at 100 % of the optimum) for the rows whose product mix matters: the model as
built, the measured non-bifurcating H2 route (block H), and the cellulose rows. One pFBA solution is not a prediction
when the range is wide. usage: product_fva.py <cc-dir> <out.tsv>"""
import csv
import json
import logging
import os
import sys

logging.disable(logging.WARNING)
import cobra  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_hypotheticals as R  # noqa: E402

T = "bio1_tetrahymanol_hemin"
m = cobra.io.load_json_model(os.path.join(sys.argv[1], f"Caecom1_cc_full_final_{T}.json"))
hem = dict(R.medium("MaltExtract_anaerobic"), **{R.HEME: (-1.0, 1000.0)})
cel = {"glucan_unit": (-10.0, 1000.0)}
EX = {k: f"EX_{v}_e0" for k, v in R.PRODUCTS.items() if k != "MTA"}
rows = []
for lab, kos, nadh in (("model as built", (), False), ("measured route (non-bifurcating NADH Hyd, no PFOR)", ("rxn16350_m0", "rxn05938_m0"), True)):
    for mlab, md in (("malt extract", hem), ("malt extract + cellulose", dict(hem, **cel))):
        with m:
            if nadh:
                R.add(m, "HYP_HYD_NADH_m0", {"cpd00004_m0": -1, "cpd00067_m0": -1, "cpd00003_m0": 1, "cpd11640_m0": 1}, (0, 1000))
            R.close(m, kos)
            R.apply(m, md, T)
            g = m.slim_optimize()
            fl = cobra.flux_analysis.pfba(m).fluxes
            fv = cobra.flux_analysis.flux_variability_analysis(m, list(EX.values()), fraction_of_optimum=1.0, processes=1)
            for p, ex in EX.items():
                rows.append({"case": f"{lab} / {mlab}", "growth_h-1": round(g, 6), "product": p,
                             "pFBA": round(float(fl[ex]), 4), "FVA_min": round(float(fv.loc[ex, "minimum"]), 4),
                             "FVA_max": round(float(fv.loc[ex, "maximum"]), 4),
                             "determined": abs(fv.loc[ex, "maximum"] - fv.loc[ex, "minimum"]) < 1e-4})
                print(rows[-1], flush=True)
with open(sys.argv[2], "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
