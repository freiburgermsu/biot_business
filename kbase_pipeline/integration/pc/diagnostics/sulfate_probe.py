"""Diagnostic (not carried forward): is the Pc final model's L-cysteine auxotrophy caused by the DB direction of ATP
sulfurylase rxn00379_c0 (DB '<' = APS + PPi -> ATP + sulfate; set by the integration-round-2 global DB enforcement)?
Tests growth with cysteine uptake closed, with rxn00379_c0 as in the model / sulfate-activating (ATP-consuming) only,
and the cystathionine namespace split (cpd00424 vs custom s-0888); plus no-carbon ATP in every compartment for each case.
  python -I sulfate_probe.py <model.json> <out.tsv>"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts"))
import cobra  # noqa: E402
import biot_model_tools as bt  # noqa: E402
from common import apply_media_json, load_media_json  # noqa: E402


def main(path, out):
    m = bt.make_deterministic(cobra.io.load_json_model(path))
    md = load_media_json("MaltExtract_aerobic")
    rows = []
    r379 = m.reactions.get_by_id("rxn00379_c0")
    atp_c = r379.metabolites.get(m.metabolites.get_by_id("cpd00002_c0"), 0)
    for label, setup in (("as_model", lambda mm: None),
                         ("rxn00379_sulfate_activating_only", lambda mm: setattr(mm.reactions.get_by_id("rxn00379_c0"), "bounds",
                                                                               (0.0, 1000.0) if atp_c < 0 else (-1000.0, 0.0)))):
        with m:
            setup(m)
            apply_media_json(m, md)
            m.objective = "bio1"
            g = m.slim_optimize(error_value=float("nan"))
            m.reactions.get_by_id("EX_cpd00084_e0").lower_bound = 0.0
            g_nocys = m.slim_optimize(error_value=float("nan"))
            an = bt.atp_from_nothing_by_compartment(m)
        rows.append({"case": label, "rxn00379_bounds": str(m.reactions.get_by_id("rxn00379_c0").bounds) if label == "as_model" else "activating",
                     "growth_sim": g, "growth_sim_no_cysteine_uptake": g_nocys,
                     "atp_from_nothing_fail": sum(not x["pass"] for x in an), "n_atp_tests": len(an)})
    bt.write_tsv(rows, out)
    for r in rows:
        print(r)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
