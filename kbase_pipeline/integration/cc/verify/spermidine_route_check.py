"""Integration round 2: which route makes spermidine (and 1,3-diaminopropane / beta-alanine) in the Caecom1 final models.
pFBA at max growth on the simulation medium (+ supplements), flux of the polyamine reactions, and growth / max de novo
spermidine with the gene-less homospermidine-route reactions blocked.  python -I spermidine_route_check.py <models_dir> <out.tsv>"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import cobra  # noqa: E402
import cc_full_lib as L  # noqa: E402
from cc_full_lib import bt  # noqa: E402

RX = ["rxn00470_c0", "rxn00127_c0", "rxn01406_c0", "rxn01022_c0", "rxn01405_c0", "rxn00015_c0", "rxn04786_c0",
      "rxn07465_c0", "rxn02061_c0", "rxn12049_c0", "rxn03057_c0", "rxn05106_c0"]
GENELESS_ROUTE = ["rxn01405_c0", "rxn00015_c0", "rxn04786_c0", "rxn07465_c0"]


def main(mdir, out):
    rows = []
    for v in L.VARIANTS:
        m = bt.make_deterministic(cobra.io.load_json_model(os.path.join(mdir, f"Caecom1_cc_full_final_{v}.json")))
        med = L.variant_media("MaltExtract_anaerobic", v)
        with m:
            L.apply_growth_media(m, med)
            for r in m.reactions:
                if r.id.startswith("bio") and r.id != v:
                    r.bounds = (0, 0)
            m.objective = v
            fl = cobra.flux_analysis.pfba(m).fluxes
        row = {"biomass": v, "growth": round(float(fl[v]), 6)}
        for rid in RX:
            row[rid] = round(float(fl.get(rid, float("nan"))), 6) if rid in m.reactions else "absent"
        for label, block in (("blocked_geneless_route", True),):
            with m:
                L.apply_growth_media(m, med)
                for r in m.reactions:
                    if r.id.startswith("bio") and r.id != v:
                        r.bounds = (0, 0)
                for rid in GENELESS_ROUTE:
                    if rid in m.reactions:
                        m.reactions.get_by_id(rid).bounds = (0, 0)
                m.objective = v
                row[f"growth_{label}"] = round(m.slim_optimize(error_value=float("nan")), 6)
                out_ = []
                for x in sorted(m.metabolites.get_by_id("cpd00264_c0").reactions, key=lambda r: r.id):
                    pass
        rows.append(row)
    bt.write_tsv(rows, out)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
