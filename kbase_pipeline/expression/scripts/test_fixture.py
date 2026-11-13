#!/usr/bin/env python
"""Step 3 test: score reactions, E-Flux and GIMME-lite on fixture model 255060/31/1
(P. chrysosporium draft 'Phch4_2', kb_fungalmodeling default_temp, ungapfilled).

Read-only KBase access (cached JSON in ../cache). Writes ../out/fixture_*.
Usage: ~/Documents/py_venv/bin/python test_fixture.py [--solver glpk|gurobi] [--glc 10]
"""
from __future__ import annotations

import argparse
import ast
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import cobra
from cobra.core.gene import GPR

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gpr_expression import (score_reactions, run_eflux, gimme_lite, load_kbase_fbamodel,  # noqa: E402
                            internal_scored, _eval_node)

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"
CACHE = HERE.parent / "cache"
GROUPS = ["blank", "SACA", "GFCA", "cellulose"]
ATP_RXN = "rxn00062_c0"
GLC = "EX_cpd00027_e0"
O2 = "EX_cpd00007_e0"
# inorganic exchanges opened in both directions (ATP-test medium of the synthesis, step 4)
INORGANIC = ["cpd00001", "cpd00009", "cpd00011", "cpd00067", "cpd00013", "cpd00048", "cpd10515",
             "cpd00971", "cpd00205", "cpd00254", "cpd00063", "cpd00099", "cpd00058"]


def unit_tests() -> dict:
    """Synthetic GPR checks (the fixture has no AND rules, so exercise them here)."""
    vals = {"a": 1.0, "b": 5.0, "c": 3.0, "d": 7.0}
    cases = {
        "a and b": 1.0, "a or b": 5.0, "(a and b) or (c and d)": 3.0,
        "(a or b) and c": 3.0, "a and x": 1.0, "x or y": None, "(a and b) or x": 1.0,
    }
    out = {}
    for rule, exp in cases.items():
        got = _eval_node(GPR.from_string(rule).body, vals, "ignore", "max")
        out[rule] = {"expected": exp, "got": got, "ok": got == exp}
    got0 = _eval_node(GPR.from_string("a and x").body, vals, "zero", "max")
    out["a and x [missing=zero]"] = {"expected": 0.0, "got": got0, "ok": got0 == 0.0}
    return out


def set_medium(model: cobra.Model, glc: float, aerobic: bool = True) -> dict:
    """Close all EX uptake; open inorganics both ways; glucose uptake = glc."""
    for r in model.reactions:
        if r.id.startswith("EX_"):
            r.lower_bound = 0.0
            r.upper_bound = 1000.0
    opened = []
    for c in INORGANIC:
        rid = f"EX_{c}_e0"
        if rid in model.reactions:
            model.reactions.get_by_id(rid).bounds = (-1000.0, 1000.0)
            opened.append(rid)
    if O2 in model.reactions:
        model.reactions.get_by_id(O2).lower_bound = -1000.0 if aerobic else 0.0
    model.reactions.get_by_id(GLC).lower_bound = -glc
    return {"opened": opened, "glc": glc, "aerobic": aerobic}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", default="glpk")
    ap.add_argument("--glc", type=float, default=10.0, help="glucose uptake for E-Flux/GIMME tests")
    ap.add_argument("--expr", default=str(OUT / "Phchr4_2_expression_tpmlike_linear.tsv"),
                    help="linear-scale KBase-format TSV written by reconstruct_expression.py")
    a = ap.parse_args(argv)
    rep = {"unit_tests": unit_tests()}
    if not all(v["ok"] for v in rep["unit_tests"].values()):
        print(json.dumps(rep["unit_tests"], indent=1))
        raise SystemExit("GPR unit tests failed")

    t0 = time.time()
    model, idmap = load_kbase_fbamodel("255060/31/1", CACHE, solver=a.solver)
    rep["model"] = {"ref": "255060/31/1", "n_reactions_cobra": len(model.reactions),
                    "n_kbase_modelreactions": len(model.reactions) - len(model.boundary) - 1,
                    "n_boundary": len(model.boundary), "n_genes": len(model.genes),
                    "n_ids_shortened": len(idmap), "build_s": round(time.time() - t0, 1),
                    "solver": a.solver}
    rxn_gpr = [r for r in model.reactions if r.genes]
    rep["model"]["n_reactions_with_gpr"] = len(rxn_gpr)
    rep["model"]["n_reactions_with_AND"] = sum(
        any(isinstance(n, ast.BoolOp) and isinstance(n.op, ast.And) for n in ast.walk(r.gpr)) for r in rxn_gpr)

    X = pd.read_csv(a.expr, sep="\t", index_col=0)
    X.columns = [c.strip() for c in X.columns]
    mg = {g.id for g in model.genes}
    absent = set(pd.read_csv(OUT / "gff_genes_absent_from_deseq.csv")["GeneID"])
    rep["gene_overlap"] = {"model_genes": len(mg), "in_expression": len(mg & set(X.index)),
                           "model_genes_absent_from_deseq_but_in_gff": sorted(mg & absent),
                           "model_genes_unknown": sorted(mg - set(X.index) - absent)[:20]}

    # ---- scores
    S, dets = {}, {}
    for g in GROUPS:
        S[g], dets[g] = score_reactions(model, X[g].rename(g), return_details=True)
    S = pd.DataFrame(S)
    det = dets["blank"]
    S.join(det[["n_genes", "n_measured", "partially_measured"]]).to_csv(OUT / "fixture_reaction_scores.csv", float_format="%.5f")
    rep["scores"] = {
        "n_scored_per_condition": {g: int(S[g].notna().sum()) for g in GROUPS},
        "n_with_gpr_but_unscored": int(((det.n_genes > 0) & S["blank"].isna()).sum()),
        "n_partially_measured": int(det.partially_measured.sum()),
        "score_quantiles": {g: [round(float(x), 3) for x in S[g].quantile([0, .25, .5, .75, 1])] for g in GROUPS},
        "n_scored_changed_gt1_log2_vs_blank": {g: int(((S[g] - S["blank"]).abs() > 1).sum()) for g in GROUPS[1:]},
        "max_abs_score_change_vs_blank": {g: round(float((S[g] - S["blank"]).abs().max()), 3) for g in GROUPS[1:]},
    }
    # sum-over-OR variant (ModelSEEDpy MSExpression convention) for comparison
    s_sum = score_reactions(model, X["blank"], or_rule="sum")
    rep["scores"]["blank_or_sum_vs_max_n_differ"] = int(((s_sum - S["blank"]).abs() > 1e-9).sum())
    s_zero = score_reactions(model, X["blank"], missing="zero")
    rep["scores"]["blank_missing_zero_vs_ignore"] = {
        "n_scored": int(s_zero.notna().sum()),
        "n_scores_differ": int(((s_zero - S["blank"]).abs() > 1e-9).sum())}

    # ---- baseline objectives
    base = {}
    with model:
        set_medium(model, 1000.0)
        base["bio1_glucose_minimal_open_glc"] = model.slim_optimize(error_value=np.nan)
    with model:
        for r in model.reactions:
            if r.id.startswith("EX_"):
                r.lower_bound = -1000.0
        base["bio1_all_exchanges_open"] = model.slim_optimize(error_value=np.nan)
    if ATP_RXN not in model.reactions:
        raise SystemExit(f"{ATP_RXN} absent; add it before testing")
    atp = model.reactions.get_by_id(ATP_RXN)
    base["rxn00062_c0_bounds_in_model"] = list(atp.bounds)
    base["rxn00062_c0_equation"] = atp.build_reaction_string()
    yields = {}
    for label, glc, aer in [("aerobic_glc1", 1.0, True), ("anaerobic_glc1", 1.0, False), ("aerobic_noC", 0.0, True)]:
        with model:
            set_medium(model, glc, aer)
            atp.bounds = (0.0, 1000.0)
            model.objective = ATP_RXN
            yields[label] = model.slim_optimize(error_value=np.nan)
    with model:  # no exchange or sink flux at all: anything > 0 is an internal cycle
        for r in model.boundary:
            r.bounds = (0.0, 0.0)
        atp.bounds = (0.0, 1000.0)
        model.objective = ATP_RXN
        yields["all_boundary_closed_both_ways"] = model.slim_optimize(error_value=np.nan)
    base["ATP_per_glucose"] = yields
    base["n_internal_reversible"] = int(sum(r.reversibility for r in model.reactions
                                            if r not in model.boundary and r.id != "bio1"))
    rep["baseline"] = base
    print(json.dumps(base, indent=1, default=float))

    # ---- objective for the expression tests
    model.objective = ATP_RXN
    atp.bounds = (0.0, 1000.0)
    set_medium(model, a.glc, True)
    zfba = model.slim_optimize(error_value=np.nan)
    rep["test_setup"] = {"objective": ATP_RXN, "glc_uptake": a.glc, "aerobic": True, "FBA_objective_no_expression": zfba,
                         "note": "bio1 cannot carry flux in the ungapfilled draft; ATP hydrolysis used instead"}

    # ---- E-Flux sweep
    ef_rows, flux_cols = [], {}
    for vmult in [1, 10, 100]:
        vmax = vmult * a.glc
        for linear in (False, True):
            for g in GROUPS:
                r = run_eflux(model, S[g], vmax=vmax, linear=linear)
                row = {"condition": g, "vmax": vmax, "vmax_over_glc": vmult, "scale": "linear" if linear else "log2p1",
                       **{k: v for k, v in r.items() if k not in ("fluxes", "at_cap_reactions")}}
                if r.get("status") == "optimal":
                    f = r["fluxes"]
                    sc = internal_scored(model, S[g])
                    af = f.reindex(sc.index).abs()
                    act = af > 1e-6
                    row["spearman_score_vs_absflux_active"] = float(sc[act].rank().corr(af[act].rank())) if act.sum() > 2 else None
                    row["n_scored_active"] = int(act.sum())
                    row["at_cap_examples"] = ";".join(r["at_cap_reactions"][:8])
                    if vmult == 10 and not linear:
                        flux_cols[f"eflux_{g}"] = f
                ef_rows.append(row)
    ef = pd.DataFrame(ef_rows)
    ef.to_csv(OUT / "fixture_eflux_results.csv", index=False)
    rep["eflux"] = ef.drop(columns=["at_cap_examples"]).to_dict(orient="records")

    # ---- GIMME-lite: one absolute threshold (median of pooled internal scores; matrix is globally scaled)
    pooled = pd.concat([internal_scored(model, S[g]) for g in GROUPS])
    thr = float(np.median(pooled))
    gm_rows = []
    for g in GROUPS:
        r = gimme_lite(model, S[g], threshold=thr, obj_frac=0.9)
        gm_rows.append({"condition": g, **{k: v for k, v in r.items() if k != "fluxes"}})
        if "fluxes" in r:
            flux_cols[f"gimme_{g}"] = r["fluxes"]
    for g in GROUPS:  # per-condition 50th percentile variant
        r = gimme_lite(model, S[g], threshold=None, threshold_percentile=50, obj_frac=0.9)
        gm_rows.append({"condition": g + "_pct50", **{k: v for k, v in r.items() if k != "fluxes"}})
    gm = pd.DataFrame(gm_rows)
    gm.to_csv(OUT / "fixture_gimme_results.csv", index=False)
    rep["gimme"] = gm.to_dict(orient="records")
    pd.DataFrame(flux_cols).to_csv(OUT / "fixture_fluxes.csv", float_format="%.6g")

    with open(OUT / "fixture_test_report.json", "w") as fh:
        json.dump(rep, fh, indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
    print(json.dumps({k: rep[k] for k in ("model", "gene_overlap", "scores", "test_setup")}, indent=1, default=str))
    print(ef.drop(columns=["at_cap_examples"]).to_string())
    print(gm.to_string())


if __name__ == "__main__":
    main()
