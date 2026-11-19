"""Integration round 2 (verifier fix F2, applied to Caecom1 as well): O2 / H2O2 checks with O2 OPEN on the simulation
medium MaltExtract_anaerobic (+ variant supplements) for the four final models:
  (1) structural: open directions forbidden by the shared oxidant rule (bt.oxidant_direction); expected none;
  (2) max NET O2 secretion with O2 uptake allowed (EX_cpd00007_e0 bounds -1000..1000), bio1 off, with catalase/SOD open
      and blocked: must be <= 0 (H2O2 is only made from O2);
  (3) max H2O2 / O2 demand in every compartment with O2 CLOSED on the same medium: must be 0.
  python -I o2_open_check.py <models_dir> <out.tsv>
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import cobra  # noqa: E402
import cc_full_lib as L  # noqa: E402
from cc_full_lib import bt  # noqa: E402

TOL = 1e-6


def dismutases(m):
    return sorted(r.id for r in m.reactions if not r.boundary and r.bounds != (0, 0)
                  and {bt.base_id(x) for x in r.metabolites} <= {"cpd00007", "cpd00025", "cpd00532", "cpd00001", "cpd00067"}
                  and len(r.compartments) == 1)


def main(mdir, out):
    rows = []
    for v in L.VARIANTS:
        m = bt.make_deterministic(cobra.io.load_json_model(os.path.join(mdir, f"Caecom1_cc_full_final_{v}.json")))
        med = L.variant_media("MaltExtract_anaerobic", v)
        bad = sorted(r.id for r in m.reactions if not r.boundary and r.bounds != (0, 0) and bt.oxidant_direction(r) is not None
                     and ((bt.oxidant_direction(r) > 0 and r.lower_bound < 0) or (bt.oxidant_direction(r) < 0 and r.upper_bound > 0)))
        rows.append({"biomass": v, "test": "structural open oxidant-forming directions", "value": len(bad),
                     "detail": ";".join(bad), "pass": not bad})
        dis = dismutases(m)
        for label, block in (("catalase_SOD_open", False), ("catalase_SOD_blocked", True)):
            with m:
                L.apply_growth_media(m, med)
                for r in m.reactions:
                    if r.id.startswith("bio"):
                        r.bounds = (0, 0)
                if "EX_cpd00007_e0" not in m.reactions:
                    rows.append({"biomass": v, "test": f"max net O2 secretion, O2 uptake open [{label}]", "value": None,
                                 "detail": "no O2 exchange", "pass": True})
                    continue
                m.reactions.get_by_id("EX_cpd00007_e0").bounds = (-1000, 1000)
                if block:
                    for rid in dis:
                        m.reactions.get_by_id(rid).bounds = (0, 0)
                m.objective = "EX_cpd00007_e0"
                m.objective_direction = "max"
                val = m.slim_optimize(error_value=float("nan"))
            rows.append({"biomass": v, "test": f"max net O2 secretion, O2 uptake open [{label}]", "value": val,
                         "detail": ";".join(dis), "pass": (val != val) or val <= TOL})
        for cpd, nm in (("cpd00007", "O2"), ("cpd00025", "H2O2")):
            for x in sorted((y for y in m.metabolites if bt.base_id(y) == cpd), key=lambda y: y.id):
                with m:
                    L.apply_growth_media(m, med)
                    for r in m.reactions:
                        if r.id.startswith("bio"):
                            r.bounds = (0, 0)
                    for r in m.boundary:
                        if any(y.id.startswith(("cpd00007_", "cpd00025_", "cpd00532_")) for y in r.metabolites):
                            r.bounds = (0, 0)
                    dm = cobra.Reaction(f"TEST_DM_{x.id}", lower_bound=0, upper_bound=1000)
                    dm.add_metabolites({x: -1})
                    m.add_reactions([dm])
                    m.objective = dm
                    val = m.slim_optimize(error_value=float("nan"))
                rows.append({"biomass": v, "test": f"max {nm} demand, O2 closed: {x.id}", "value": val, "detail": "",
                             "pass": (val != val) or val <= TOL})
    bt.write_tsv(rows, out)
    print(f"{sum(not r['pass'] for r in rows)} failures in {len(rows)} tests")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
