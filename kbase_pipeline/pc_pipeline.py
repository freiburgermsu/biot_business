"""P. chrysosporium sequential fix chain (round 2, 'pc_chain'). READ-ONLY with respect to KBase.

  cd kbase_pipeline
  ~/Documents/py_venv/bin/python pc_pipeline.py                      # all stages a0 .. h (~15-25 min, Gurobi)
  ~/Documents/py_venv/bin/python pc_pipeline.py --from-stage d       # resume from the saved model of stage c
  ~/Documents/py_venv/bin/python pc_pipeline.py --to-stage c         # stop after stage c
  options: --ds SACA=2.45,GFCA=1.8 (PLACEHOLDERS) --min-growth 0.1 --skip-fva

Stages (see extracellular_gapfill_pc/scripts/pc_steps.py and the READMEs):
  a0 graft + audits (no greedy)  a1 global m0 H+ bookkeeping  a2 round-1 constraints kept only with evidence
  b  quinone: one Q6 pool in m0  c  acetate routes (gene evidence)  d  ATP-safe gapfill ONCE (vitamin-open medium)
  e  acceptance audits           f  mechanism-split extracellular   g  scenarios (simulation medium)  h  direction QC
After every model-changing stage the ATP matrix (4 ETC variants x 6 conditions) is run and a row is written to
extracellular_gapfill_pc/results/stage_table.tsv; models go to extracellular_gapfill_pc/models/pc_<stage>.json
(gitignored; regenerate with this script). Final model: models/Phch4_2_pc_final.json.
"""
import argparse
import json
import logging
import os
import sys
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "extracellular_gapfill_pc", "scripts"))
warnings.filterwarnings("ignore")

import cobra  # noqa: E402

import pc_steps as ps  # noqa: E402
from common import MODELS, RESULTS, bt, write_tsv  # noqa: E402
import extracellular as xc  # noqa: E402

for _n in ("cobra", "modelseedpy", "cobrakbase", "optlang", "gurobipy", "biot_model_tools"):
    logging.getLogger(_n).setLevel(logging.ERROR)

ORDER = ["a0", "a1", "a2", "b", "c", "d", "e", "f", "g", "h"]
TABLE = os.path.join(RESULTS, "stage_table.tsv")
META = os.path.join(ps.PC_RES, "pc_run_meta.json")
INDEPENDENT = {"a0", "a1"}       # no benchmark-informed input
NOTES = {
    "a0": "raw 255060/31/1 -> restore_directions -> audits -> CFCMM ETC graft -> audits; no greedy, no H fix",
    "a1": "+ every single-compartment m0 reaction unbalanced only in H (model formulas) H-rebalanced (not route-selected)",
    "a2": "+ round-1 greedy/Hfix direction constraints kept only with independent evidence (DB direction, Fd route without gene)",
    "a2_diag_fitted": "DIAGNOSTIC: a2 + the dropped round-1 constraints re-applied (= round-1 fitted set); not used downstream",
    "b": "+ quinone strategy: bio1 Q8[c0] -> Q6[m0]; C-unbalanced quinone reactions and c0-quinone SDH duplicates closed",
    "c": "+ PFOR blocked; PPase rxn00001_c0, CAT rxn01726_c0/_m0, ACS GPR, FUN34 acetate transporter (gene evidence)",
    "d": "+ class-pool fix, evidence transporters, ATP-safe MSGapfill once on MaltExtract_aerobic_gapfill",
    "e": "acceptance audits only (no model change)",
    "f": "+ mechanism-split extracellular reactions (CBH/EG/BGL/LPMO+CDH/dextrin/CE; DS PLACEHOLDERS)",
}


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def model_path(stage):
    return os.path.join(MODELS, f"pc_{stage}.json")


def load_stage_model(stage):
    m = cobra.io.load_json_model(model_path(stage))
    return bt.make_deterministic(m)


def label_for(stage, rows):
    met = ps.table_row(stage, rows, "", "", 0)["CFCMM_glucose_targets_met(of 6)"]
    if stage in INDEPENDENT:
        return (f"validated ({met}/6 CFCMM glucose targets reproduced; no benchmark-targeted step)" if met == 6 else
                f"independent, NOT reproduced ({met}/6 CFCMM glucose targets; no benchmark-targeted step)")
    if stage == "a2_diag_fitted":
        return f"fitted (round-1 greedy constraint set; {met}/6)"
    return (f"benchmark-informed, un-fitted ({met}/6 CFCMM glucose targets; constraint candidates in a2 came from the "
            "round-1 benchmark-targeted greedy and were kept only with independent evidence)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-stage", default="a0", choices=ORDER)
    ap.add_argument("--to-stage", default="h", choices=ORDER)
    ap.add_argument("--ds", default=None, help="SACA=2.45,GFCA=1.8 (PLACEHOLDERS by default)")
    ap.add_argument("--min-growth", type=float, default=0.1)
    ap.add_argument("--skip-fva", action="store_true")
    a = ap.parse_args()
    ds = dict(xc.DEFAULT_DS) if not a.ds else {k: float(v) for k, v in (x.split("=") for x in a.ds.split(","))}
    i0, i1 = ORDER.index(a.from_stage), ORDER.index(a.to_stage)
    meta = json.load(open(META)) if (os.path.exists(META) and i0 > 0) else {}
    meta.update({"DS": ds, "DS_status": xc.DS_PLACEHOLDER_NOTE, "cobra": cobra.__version__,
                 "solver": type(cobra.Configuration().solver).__module__ if not isinstance(cobra.Configuration().solver, str) else cobra.Configuration().solver})
    table = []
    if i0 > 0 and os.path.exists(TABLE):
        import csv
        with open(TABLE) as fh:
            prev = list(csv.DictReader(fh, delimiter="\t"))
        keep = set(ORDER[:i0]) | ({"a2_diag_fitted"} if i0 > ORDER.index("a2") else set()) | {"round1_Hfix_reference"}
        table = [r for r in prev if r["stage"] in keep]
    if not any(r.get("stage") == "round1_Hfix_reference" for r in table):
        table.insert(0, {"stage": "round1_Hfix_reference", "glc_aer_CI(30)": 30, "glc_aer_noCI(22)": 22,
                         "glc_aer_AOX_CIIIko(12)": 12, "glc_aer_noCI_AOX_CIIIko(4)": 4, "glc_anaer_CI(2)": 2,
                         "noC_max_any_variant(0)": 0, "ac_aer_CI(8.25)": "8.25 (test-only CFCMM module)",
                         "CFCMM_glucose_targets_met(of 6)": 6,
                         "benchmark_label": "fitted (round-1 greedy_overyield_fix targeted these values; atp_harness/results/summary.md)",
                         "note": "round-1 Phch4_2_curated_grafted_Hfix.json, quoted, not re-run"})
    m = None if i0 == 0 else load_stage_model(ORDER[i0 - 1])
    all_rows = []

    def record(stage, model, info, extra_note=""):
        rows = ps.matrix(model, f"pc_{stage}")
        all_rows.extend(rows)
        write_tsv(rows, ps.out(f"{stage}_atp_matrix.tsv"))
        table[:] = [r for r in table if r["stage"] != stage]
        table.append(ps.table_row(stage, rows, label_for(stage, rows), (NOTES.get(stage, "") + extra_note).strip(),
                                  info.get("n_changes", "") if isinstance(info, dict) else ""))
        write_tsv(table, TABLE)
        return rows

    T0 = time.time()
    for st in ORDER[i0:i1 + 1]:
        t = time.time()
        log(f"stage {st}")
        if m is not None:
            # canonical model + solver state at every stage start, so a resumed run (--from-stage, model read
            # from JSON) and a full run solve identical LPs (pFBA ties, e.g. CBH_e0 vs EG_e0, then break the same)
            m = bt.sort_model(m)
        if st == "a0":
            m, info = ps.stage_a0()
        elif st == "a1":
            info = ps.stage_a1(m)
        elif st == "a2":
            info = ps.stage_a2(m)
            diag = ps.fitted_comparison(m, info.pop("dropped_items"))
            write_tsv(diag, ps.out("a2_diag_fitted_atp_matrix.tsv"))
            table[:] = [r for r in table if r["stage"] != "a2_diag_fitted"]
            table.append(ps.table_row("a2_diag_fitted", diag, label_for("a2_diag_fitted", diag), NOTES["a2_diag_fitted"], ""))
        elif st == "b":
            info = ps.stage_b(m)
        elif st == "c":
            info = ps.stage_c(m)
        elif st == "d":
            info = ps.stage_d(m, min_growth=a.min_growth)
        elif st == "e":
            info = ps.stage_e(m, "e")
        elif st == "f":
            info = ps.stage_f(m, ds)
            info["post_f_audits"] = ps.stage_e(m, "f_audit_")
        elif st == "g":
            info = ps.stage_g(m, fva_vmax=() if a.skip_fva else (1000.0,))
        elif st == "h":
            info = {"direction_reports": ps.stage_h()}
        info = info or {}
        info["seconds"] = round(time.time() - t, 1)
        meta[st] = info
        if st in ("a0", "a1", "a2", "b", "c", "d", "f"):
            rows = record(st, m, info)
            r = table[-1]
            log(f"  {st}: glc aer CI/noCI/AOX/noCI+AOX = {r['glc_aer_CI(30)']}/{r['glc_aer_noCI(22)']}/"
                f"{r['glc_aer_AOX_CIIIko(12)']}/{r['glc_aer_noCI_AOX_CIIIko(4)']}, anaer {r['glc_anaer_CI(2)']}, "
                f"noC {r['noC_max_any_variant(0)']}, acetate {r['ac_aer_CI(8.25)']}/{r['ac_aer_noCI(5.25)']}")
        if st != "h":
            # sort=True (verifier fix): cobra creates Gene objects by iterating a set of GPR gene ids
            # (Reaction.update_genes_from_gpr), so the gene order of genes added in a stage depended on the
            # per-process string-hash seed and pc_d.json/pc_f.json differed byte-wise between runs
            cobra.io.save_json_model(m, model_path(st), sort=True)
        with open(META, "w") as fh:
            json.dump(meta, fh, indent=1, default=str)
        log(f"  {st} done in {info['seconds']} s")
    if m is not None and ORDER.index(a.to_stage) >= ORDER.index("f"):
        cobra.io.save_json_model(m, os.path.join(MODELS, "Phch4_2_pc_final.json"), sort=True)
    meta["runtime_s"] = round(time.time() - T0, 1)
    with open(META, "w") as fh:
        json.dump(meta, fh, indent=1, default=str)
    log(f"done in {meta['runtime_s']} s; stage table: {TABLE}")


if __name__ == "__main__":
    main()
