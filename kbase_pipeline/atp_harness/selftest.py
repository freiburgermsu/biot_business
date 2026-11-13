"""Self-tests of the deliverables (run after run_atp_tests.py). Writes results/selftest.tsv.

usage: ~/Documents/py_venv/bin/python selftest.py
Checks: load by name+ws; graft_cfcmm_etc(add_aox=True) path; JSON round-trip of the final model
(bounds + notes); acetate test-only module on the H-fixed model.
"""
import os
import sys
import logging
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
import cobra  # noqa: E402
import biot_model_tools as bt  # noqa: E402

warnings.simplefilter("ignore")
RES = os.path.join(HERE, "results")
rows = []


def rec(test, value, expected, ok, note=""):
    rows.append({"test": test, "value": value, "expected": expected, "pass": ok, "note": note})
    print(f"{'PASS' if ok else 'FAIL'}  {test}: {value} (expected {expected}) {note}")


# 1. load by name + workspace id (distinct cache key path)
m_named = bt.load_kbase_model("Phch4_2", 255060)
rec("load_kbase_model('Phch4_2', 255060) ref", m_named.notes["kbase_ref"], "255060/31/1",
    m_named.notes["kbase_ref"] == "255060/31/1", f"{len(m_named.reactions)} reactions")

# 2. JSON round trip of the final model
fin = cobra.io.load_json_model(os.path.join(RES, "Phch4_2_curated_grafted.json"))
y = bt.atp_yield(fin, bt.GLUCOSE, True, pfba=False)["yield_"]
rec("final JSON glucose aerobic (CI)", y, 30.5, abs(y - 30.5) < 1e-6)
y = bt.atp_yield(fin, None, True, pfba=False)["yield_"]
rec("final JSON no carbon aerobic", y, 0.0, abs(y) < 1e-6)
y = bt.atp_yield(fin, bt.GLUCOSE, False, pfba=False)["yield_"]
rec("final JSON glucose anaerobic", y, 2.0, abs(y - 2.0) < 1e-6)
ok_notes = (fin.reactions.frxn13726_m0.notes.get("gpr_status") == "pending_trackB_gpr"
            and fin.reactions.get_by_id("f__DASH__atpase_m0").notes.get("quarantined_by", "").startswith("graft_cfcmm_etc")
            and fin.reactions.get_by_id("f__DASH__atpase_m0").bounds == (0, 0)
            and fin.reactions.get_by_id("f__DASH__atpase_m0").notes.get("kbase_id") == "R-f-atpase_m0")
rec("final JSON notes survive (gpr_status, quarantined_by, kbase_id, bounds)", ok_notes, True, ok_notes)
hfix = cobra.io.load_json_model(os.path.join(RES, "Phch4_2_curated_grafted_Hfix.json"))
y = bt.atp_yield(hfix, bt.GLUCOSE, True, pfba=False)["yield_"]
rec("Hfix JSON glucose aerobic (CI)", y, 30.0, abs(y - 30.0) < 1e-6)

# 3. graft_cfcmm_etc(add_aox=True) path on a copy of the final model (graft is idempotent for
#    the ETC ids: they are replaced by the CFCMM versions; AOX is added irreversible)
cf = bt.load_kbase_model("251530/2/2")
aox_src = bt.load_kbase_model("251530/107/1")
with fin:
    g = bt.graft_cfcmm_etc(fin, cf, add_aox=True, aox_source=aox_src, quarantine=False, add_support_transport=False)
    aox = fin.reactions.get_by_id(bt.AOX_ID)
    rec("AOX added irreversible", str(aox.bounds), "(0, 1000)", aox.bounds == (0, 1000),
        aox.build_reaction_string())
    rec("AOX gpr_status", aox.notes.get("gpr_status"), "pending_trackB_gpr", aox.notes.get("gpr_status") == "pending_trackB_gpr")
    y = bt.atp_yield(fin, bt.GLUCOSE, True, pfba=False)["yield_"]
    rec("add_aox=True, no KO: glucose aerobic", y, 30.5, abs(y - 30.5) < 1e-6, "irreversible AOX cannot raise yield")
    y = bt.atp_yield(fin, bt.GLUCOSE, True, kos=["frxn35348_m0"], pfba=False)["yield_"]
    rec("add_aox=True, CIII KO: glucose aerobic", y, 12.5, abs(y - 12.5) < 1e-6)
    rec("AOX not quarantined", bt.AOX_ID in {x["reaction"] for x in g["quarantined"]}, False,
        bt.AOX_ID not in {x["reaction"] for x in g["quarantined"]})

# 4. acetate test-only module on the Hfix model
ac_ids = [r.id for r in cf.reactions if any(x.id.startswith("cpd00029_") for x in r.metabolites)
          and r.id not in hfix.reactions and not r.boundary]
pp = [r.id for r in cf.reactions if r.id.startswith("rxn00001_") and r.id not in hfix.reactions]
with hfix:
    for rid in ac_ids + pp:
        src = cf.reactions.get_by_id(rid)
        st = {}
        for met, c in src.metabolites.items():
            if met.id not in hfix.metabolites:
                hfix.add_metabolites([cobra.Metabolite(met.id, compartment=met.compartment, formula=met.formula)])
            st[hfix.metabolites.get_by_id(met.id)] = c
        rr = cobra.Reaction(rid + "_TESTONLY", lower_bound=src.lower_bound, upper_bound=src.upper_bound)
        rr.add_metabolites(st)
        hfix.add_reactions([rr])
    aoxr = aox_src.reactions.get_by_id(bt.AOX_ID).copy()
    aoxr.bounds = (0, 1000)
    for vname, kos, extra, cfv in (("CI", [], None, 8.25), ("noCI", ["frxn13726_m0"], None, 5.25),
                                   ("AOX_CIIIko", ["frxn35348_m0"], [aoxr], 2.25),
                                   ("noCI_AOX_CIIIko", ["frxn13726_m0", "frxn35348_m0"], [aoxr], 0.0)):
        with hfix:
            if extra:
                hfix.add_reactions([r.copy() for r in extra])
            y = bt.atp_yield(hfix, bt.ACETATE, True, kos=kos, pfba=False)["yield_"]
        rec(f"Hfix + test-only acetate module: acetate aerobic {vname}", y, cfv, abs(y - cfv) < 1e-6,
            "CFCMM value; mismatch = open residual")

bt.write_tsv(rows, os.path.join(RES, "selftest.tsv"))
