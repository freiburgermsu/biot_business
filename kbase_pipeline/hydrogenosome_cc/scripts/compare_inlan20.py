"""Reference check: run the same ATP test / product profile on iNlan20_KBase1 (25992/306/1).

iNlan20's hydrogenosome contains a proton-pumping "Complex 1 hydrogenosome" (R-CMPL1h_m0, rhodoquinone)
and the F1Fo ATP synthase rxn08173_m0; this module blocks both for C. churrovis. The comparison shows
what those two reactions contribute. Reads the cached KBase object (fetch_fixtures.py); READ-ONLY.
"""
import os
import sys
import copy
import json
import logging
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
warnings.filterwarnings("ignore")

import cobra  # noqa: E402
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402

CACHE = os.path.join(hy.ROOT, "cache", "25992_306_1.json")
RES = os.path.join(hy.ROOT, "results")


def load_inlan20():
    from cobrakbase.core.kbasefba.fbamodel_builder import FBAModelBuilder
    from cobrakbase.kbase_object_info import KBaseObjectInfo
    d = json.load(open(CACHE))
    data = copy.deepcopy(d["data"])
    m = FBAModelBuilder.from_kbase_json(data, KBaseObjectInfo(d["info"])).build()
    import re
    bad = re.compile(r"[^A-Za-z0-9_.\-]")
    for r in list(m.reactions):
        if bad.search(r.id):
            r.id = bad.sub("_", r.id)
    for x in list(m.metabolites):
        if bad.search(x.id):
            x.id = bad.sub("_", x.id)
    m.repair()
    # [run_all rerun] canonical order + pinned solver settings: the reported pFBA route (exchanges column) was
    # hash-seed dependent at the 4th decimal (tied optima); the ATP values were not affected
    return bt.sort_model(m)


def main():
    m = load_inlan20()
    rows = []
    # (name, knock-outs (0,0), forward-only)
    variants = {
        "iNlan20_as_stored(NGAM_c0 reversible +-2.27)": ([], []),
        "NGAM_closed": (["NGAM_c0"], []),
        "NGAM_closed+PPS_rxn00147_c0_forward_only": (["NGAM_c0"], ["rxn00147_c0"]),
        "NGAM_closed+PPS_fwd+no_F1Fo+no_CMPL1h": (["NGAM_c0", "rxn08173_m0", "CMPL1h_m0"], ["rxn00147_c0"]),
    }
    for name, (kos, fwd) in variants.items():
        kos = [k for k in kos if k in m.reactions]
        with m:
            for rid in fwd:
                if rid in m.reactions:
                    m.reactions.get_by_id(rid).lower_bound = 0
            for cond, carbon, aer in [("glucose_anaerobic", bt.GLUCOSE, False), ("no_carbon_anaerobic", None, False)]:
                r = bt.atp_yield(m, carbon, aer, kos=kos)
                rows.append({"model": name, "condition": cond, "kos": ";".join(kos), "forward_only": ";".join(fwd),
                             "ATP_per_carbon": r.get("yield_"), "status": r.get("status"),
                             "exchanges": ";".join(sorted(x for x in r.get("exchanges", "").split(";") if x))})  # sorted (verifier fix)
    bt.write_tsv(rows, os.path.join(RES, "R_iNlan20_reference_atp.tsv"))
    for row in rows:
        print(row["model"], row["condition"], row["ATP_per_carbon"], row["status"], row["exchanges"][:200])
    print("CMPL1h id present:", [r.id for r in m.reactions if "CMPL" in r.id])


if __name__ == "__main__":
    main()
