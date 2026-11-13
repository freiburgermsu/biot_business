#!/usr/bin/env python
"""Step 3 test (round 2): GPR scoring, shared-normalised E-Flux, two-stage GIMME and
pFBA / FVA expression-flux agreement metrics, on fixture model 255060/31/1
(P. chrysosporium draft 'Phch4_2', kb_fungalmodeling default_temp, ungapfilled).

The fixture FAILS the ATP test (ATP hydrolysis reaches the 1000 bound with every boundary
closed), so every objective / flux number written here is a CODE TEST of the library, not a
biological result.

Read-only KBase access (cached JSON in ../cache). Writes ../out/fixture_*.
Usage: ~/Documents/py_venv/bin/python test_fixture.py [--solver glpk|gurobi] [--glc 10] [--no-fva]
Determinism: run twice and compare ../out/fixture_output_hashes.csv (sha256 of every fixture CSV).
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import cobra
from cobra.core.gene import GPR

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gpr_expression as gx  # noqa: E402
from gpr_expression import (score_reactions, load_kbase_fbamodel, internal_scored, _eval_node,  # noqa: E402
                            score_matrix, shared_normaliser, eflux_bounds, gimme, agreement_metrics, public,
                            apply_eflux_bounds, load_expression_matrix)

warnings.filterwarnings("ignore", category=UserWarning)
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
FMT = "%.6g"


# ----------------------------------------------------------------------------------------
# Unit tests (synthetic GPRs and a 5-reaction toy model)
# ----------------------------------------------------------------------------------------
def gpr_unit_tests() -> dict:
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


def toy_model() -> cobra.Model:
    """A_e -> A -(r1: g1 | r2: g2)-> B -(r3: g3)-> C -> sink (objective)."""
    m = cobra.Model("toy")
    A_e, A, B, C = (cobra.Metabolite(i, compartment=c) for i, c in
                    [("A_e", "e"), ("A_c", "c"), ("B_c", "c"), ("C_c", "c")])
    rx = {}
    for rid, st, gpr, lb in [("EX_A", {A_e: -1}, "", -10.0), ("UPT", {A_e: -1, A: 1}, "", 0.0),
                             ("r1", {A: -1, B: 1}, "g1", 0.0), ("r2", {A: -1, B: 1}, "g2", 0.0),
                             ("r3", {B: -1, C: 1}, "g3", 0.0), ("SK_C", {C: -1}, "", 0.0)]:
        r = cobra.Reaction(rid, lower_bound=lb, upper_bound=1000.0)
        r.add_metabolites(st)
        rx[rid] = r
    m.add_reactions(list(rx.values()))
    for rid, gpr in [("r1", "g1"), ("r2", "g2"), ("r3", "g3")]:
        m.reactions.get_by_id(rid).gene_reaction_rule = gpr
    m.objective = "SK_C"
    return m


def toy_unit_tests() -> dict:
    out = {}
    m = toy_model()
    # linear TPM-like; c2 doubles g3 and g2
    X = pd.DataFrame({"c1": {"g1": 100.0, "g2": 1.0, "g3": 3.0}, "c2": {"g1": 100.0, "g2": 2.0, "g3": 7.0}})
    S = score_matrix(m, X)
    W = np.exp2(S) - 1.0
    out["toy_score_matrix_rows"] = {"expected": ["r1", "r2", "r3"], "got": list(S.index),
                                    "ok": list(S.index) == ["r1", "r2", "r3"]}
    caps = {}
    for c in X.columns:
        with m:
            caps[c] = eflux_bounds(m, X, c, norm="shared", vmax=10.0, scores=S)
    ratio_err = float(((caps["c1"] / caps["c2"]) - (W["c1"] / W["c2"])).abs().max())
    out["shared_cap_ratio_equals_expression_ratio"] = {"expected": "<1e-12", "got": ratio_err, "ok": ratio_err < 1e-12}
    with m:
        c_old = apply_eflux_bounds(m, score_reactions(m, X["c1"]), vmax=10.0, linear=False)
        b_old = [r.bounds for r in m.reactions]
    with m:
        c_new = eflux_bounds(m, X, "c1", norm="condition", vmax=10.0, linear=False, scores=S)
        b_new = [r.bounds for r in m.reactions]
    ok = bool((c_old.sort_index() == c_new.sort_index()).all()) and b_old == b_new
    out["condition_norm_reproduces_apply_eflux_bounds"] = {"expected": True, "got": ok, "ok": ok}
    with m:
        cp = eflux_bounds(m, X, "c1", norm="shared", stat="p50", vmax=10.0, scores=S)
        ok = bool(cp.max() == 10.0 and (cp <= 10.0).all())
    out["p_stat_clips_at_vmax"] = {"expected": True, "got": cp.round(4).to_dict(), "ok": ok}
    # objective capped by r3: c1 w=3, c2 w=7, N=100 -> 0.3 and 0.7 at vmax 10
    res = {}
    for c in X.columns:
        with m:
            cap = eflux_bounds(m, X, c, norm="shared", vmax=10.0, scores=S)
            res[c] = agreement_metrics(m, X, c, method="pfba", caps=cap, scores=S, threshold=2.0,
                                       reference=res.get("c1"))
    got = (round(res["c1"]["objective"], 9), round(res["c2"]["objective"], 9))
    out["eflux_objective_equals_shared_cap"] = {"expected": (0.3, 0.7), "got": got, "ok": got == (0.3, 0.7)}
    # pFBA: r1 and r2 are parallel isozymes; caps r1 = 10, r2 = 0.1/0.2 -> min sum|v| is degenerate between
    # them, so only r3 (unique) is tested for direction: dscore(r3) = log2(8/4) = 1 -> use de_log2 0.5
    with m:
        cap = eflux_bounds(m, X, "c2", norm="shared", vmax=10.0, scores=S)
        r2 = agreement_metrics(m, X, "c2", method="pfba", caps=cap, scores=S, threshold=2.0,
                               reference=res["c1"], de_log2=0.5)
    ok = r2["n_de_reactions"] >= 1 and r2["n_de_direction_agree"] >= 1 and "r3" in r2["at_cap_reactions"]
    out["direction_agreement_r3_up"] = {"expected": "r3 DE up, flux up, at cap",
                                       "got": {k: r2[k] for k in ("n_de_reactions", "n_de_flux_changed",
                                                                  "n_de_direction_agree", "at_cap_reactions")},
                                       "ok": bool(ok)}
    with m:
        cap = eflux_bounds(m, X, "c2", norm="shared", vmax=10.0, scores=S)
        fv = agreement_metrics(m, X, "c2", method="fva", caps=cap, scores=S, threshold=2.0)
    cls = fv["fva"]["class"].to_dict()
    # objective 0.7 = cap r3; r2 cap 0.2 -> r1 in [0.5, 0.7] (required), r2 in [0, 0.2] (variable)
    exp = {"r1": "required", "r2": "variable", "r3": "required"}
    out["fva_classes"] = {"expected": exp, "got": cls, "ok": cls == exp}
    # GIMME (g3 high so only r2 is penalised): threshold between g2 and g1 -> IS 0 and r2 off;
    # with r1 knocked out r2 must carry 0.9 * 10 and is reported as required
    Xg = pd.DataFrame({"c1": {"g1": 100.0, "g2": 1.0, "g3": 100.0}})
    Sg = score_matrix(m, Xg)
    thr = float(np.log2(50 + 1))
    g = gimme(m, Xg, "c1", threshold=thr, obj_frac=0.9, scores=Sg)
    ok1 = (abs(g["inconsistency_score"]) < 1e-9 and abs(g["fluxes"]["r2"]) < 1e-9 and g["n_required_penalised"] == 0
           and g["n_penalised"] == 1)
    with m:
        m.reactions.r1.bounds = (0.0, 0.0)
        g2 = gimme(m, Xg, "c1", threshold=thr, obj_frac=0.9, scores=Sg)
    exp_is = (thr - 1.0) * 0.9 * 10.0  # p(r2) = thr - log2(1+1), flux = 0.9 * 10
    ok2 = abs(g2["inconsistency_score"] - exp_is) < 1e-6 and g2["required_penalised"] == ["r2"]
    out["gimme_avoids_low_route"] = {"expected": "IS=0, v_r2=0", "got": [g["inconsistency_score"], float(g["fluxes"]["r2"])],
                                     "ok": bool(ok1)}
    out["gimme_required_when_forced"] = {"expected": [exp_is, ["r2"]],
                                         "got": [g2["inconsistency_score"], g2["required_penalised"]], "ok": bool(ok2)}
    return out


# ----------------------------------------------------------------------------------------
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


def _jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return str(o)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--solver", default="glpk")
    ap.add_argument("--glc", type=float, default=10.0, help="glucose uptake for E-Flux/GIMME tests")
    ap.add_argument("--expr", default=str(OUT / "Phchr4_2_expression_tpmlike_linear.tsv"),
                    help="linear-scale KBase-format TSV written by reconstruct_expression.py")
    ap.add_argument("--no-fva", action="store_true", help="skip the FVA agreement runs (~25 s each with GLPK)")
    a = ap.parse_args(argv)
    cobra.Configuration().solver = a.solver
    rep = {"unit_tests": {**gpr_unit_tests(), **toy_unit_tests()}}
    bad = {k: v for k, v in rep["unit_tests"].items() if not v["ok"]}
    print(f"unit tests: {len(rep['unit_tests']) - len(bad)}/{len(rep['unit_tests'])} pass")
    if bad:
        print(json.dumps(bad, indent=1, default=_jsonable))
        raise SystemExit("unit tests failed")
    pd.DataFrame([{"test": k, "ok": v["ok"], "expected": json.dumps(v["expected"], default=_jsonable),
                   "got": json.dumps(v["got"], default=_jsonable)} for k, v in rep["unit_tests"].items()]
                 ).to_csv(OUT / "fixture_unit_tests.csv", index=False)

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

    X = load_expression_matrix(a.expr)
    X = X[GROUPS]
    mg = {g.id for g in model.genes}
    absent = set(pd.read_csv(OUT / "gff_genes_absent_from_deseq.csv")["GeneID"])
    qc = pd.read_csv(OUT / "expression_qc.csv", index_col="GeneID")
    cooks = set(qc.index[qc["cooks_outlier_pvalue_NA"].astype(bool)])
    rep["gene_overlap"] = {"model_genes": len(mg), "in_expression": len(mg & set(X.index)),
                           "model_genes_absent_from_deseq_but_in_gff": sorted(mg & absent),
                           "model_genes_unknown": sorted(mg - set(X.index) - absent)[:20],
                           "model_genes_cooks_outlier": sorted(mg & cooks)}

    # ---- scores (all reactions; ATP objective not yet set, so the table keeps every GPR reaction)
    S_all, dets = {}, {}
    for g in GROUPS:
        S_all[g], dets[g] = score_reactions(model, X[g].rename(g), return_details=True)
    S_all = pd.DataFrame(S_all)
    det = dets["blank"]
    tab = S_all.join(det[["n_genes", "n_measured", "partially_measured"]])
    tab["cooks_outlier_genes"] = [";".join(sorted(g.id for g in model.reactions.get_by_id(r).genes if g.id in cooks))
                                  for r in tab.index]
    tab.sort_index().to_csv(OUT / "fixture_reaction_scores.csv", float_format="%.5f")
    rep["scores"] = {
        "n_scored_per_condition": {g: int(S_all[g].notna().sum()) for g in GROUPS},
        "n_with_gpr_but_unscored": int(((det.n_genes > 0) & S_all["blank"].isna()).sum()),
        "n_partially_measured": int(det.partially_measured.sum()),
        "n_reactions_with_cooks_outlier_gene": int((tab.cooks_outlier_genes != "").sum()),
        "score_quantiles": {g: [round(float(x), 3) for x in S_all[g].quantile([0, .25, .5, .75, 1])] for g in GROUPS},
        "n_scored_changed_gt1_log2_vs_blank": {g: int(((S_all[g] - S_all["blank"]).abs() > 1).sum()) for g in GROUPS[1:]},
    }
    s_sum = score_reactions(model, X["blank"], or_rule="sum")
    rep["scores"]["blank_or_sum_vs_max_n_differ"] = int(((s_sum - S_all["blank"]).abs() > 1e-9).sum())

    # ---- baseline objectives (unchanged from round 1)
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
    yields = {}
    for label, glc, aer in [("aerobic_glc1", 1.0, True), ("anaerobic_glc1", 1.0, False), ("aerobic_noC", 0.0, True)]:
        with model:
            set_medium(model, glc, aer)
            atp.bounds = (0.0, 1000.0)
            model.objective = ATP_RXN
            yields[label] = model.slim_optimize(error_value=np.nan)
    with model:
        for r in model.boundary:
            r.bounds = (0.0, 0.0)
        atp.bounds = (0.0, 1000.0)
        model.objective = ATP_RXN
        yields["all_boundary_closed_both_ways"] = model.slim_optimize(error_value=np.nan)
    base["ATP_LP_max"] = yields
    rep["baseline"] = base

    # ---- test setup: ATP objective (bio1 = 0 in this draft); NOT a meaningful objective (fails ATP test)
    model.objective = ATP_RXN
    atp.bounds = (0.0, 1000.0)
    set_medium(model, a.glc, True)
    zfba = model.slim_optimize(error_value=np.nan)
    rep["test_setup"] = {"objective": ATP_RXN, "glc_uptake": a.glc, "aerobic": True, "FBA_objective_no_expression": zfba,
                         "note": "fixture fails the ATP test; objective values are code tests only"}
    S = score_matrix(model, X)  # scored internal reactions x conditions (objective excluded)

    # ---- normalisers
    nz_rows = []
    for stat in ("max", "p99"):
        for linear in (True, False):
            nz = shared_normaliser(stat=stat, linear=linear, scores=S)
            nz_rows.append({"scope": "shared", "condition": "ALL", "stat": stat, "scale": "linear" if linear else "log2p1",
                            "value": nz["value"], "argmax_reaction": nz.get("argmax_reaction", ""),
                            "argmax_condition": nz.get("argmax_condition", ""),
                            "n_pooled": nz["n_pooled"], "n_pooled_above": nz.get("n_pooled_above", "")})
            for g in GROUPS:
                nc = shared_normaliser(stat=stat, linear=linear, scores=S[[g]])
                nz_rows.append({"scope": "condition", "condition": g, "stat": stat,
                                "scale": "linear" if linear else "log2p1", "value": nc["value"],
                                "argmax_reaction": nc.get("argmax_reaction", ""),
                                "argmax_condition": nc.get("argmax_condition", ""), "n_pooled": nc["n_pooled"],
                                "n_pooled_above": nc.get("n_pooled_above", "")})
    pd.DataFrame(nz_rows).to_csv(OUT / "fixture_eflux_normalisers.csv", index=False, float_format=FMT)

    # ---- check: shared caps reproduce the Pc chain's norm='global' formula (vmax * local_max / global_max
    #      fed into the round-1 per-condition normaliser) and cap ratios equal expression ratios
    W = np.exp2(S) - 1.0
    gmax = float(W.max().max())
    chk, caps_shared = {}, {}
    for g in GROUPS:
        with model:
            caps_shared[g] = eflux_bounds(model, X, g, norm="shared", vmax=100.0, scores=S)
        with model:
            c_pc = apply_eflux_bounds(model, S[g], vmax=100.0 * float(W[g].max()) / gmax, linear=True)
        chk[g] = float((caps_shared[g] - c_pc).abs().max())
    ratio = max(float(((caps_shared[g] / caps_shared["blank"]) - (W[g] / W["blank"])).abs().max()) for g in GROUPS)
    rep["shared_norm_checks"] = {"max_abs_diff_vs_pc_global_formula": chk, "max_abs_cap_ratio_error": ratio}

    # ---- E-Flux sweep: objective + pFBA agreement metrics (+ direction agreement vs blank, same config)
    ef_rows, flux_cols = [], {}
    configs = [("none", "max", True, None)]
    for vmult in (1, 10, 100):
        for linear in (True, False):
            for norm in ("shared", "condition"):
                configs.append((norm, "max", linear, vmult))
        configs.append(("shared", "p99", True, vmult))
    for norm, stat, linear, vmult in configs:
        ref = None
        for g in GROUPS:
            with model:
                caps = None
                if norm != "none":
                    caps = eflux_bounds(model, X, g, norm=norm, vmax=vmult * a.glc, stat=stat, linear=linear, scores=S)
                r = agreement_metrics(model, X, g, method="pfba", caps=caps, scores=S, reference=ref)
            if g == "blank":
                ref = r
            row = {"layer": "fba_no_expression" if norm == "none" else "eflux", "norm": norm, "stat": stat,
                   "scale": "linear" if linear else "log2p1", "vmax": None if vmult is None else vmult * a.glc,
                   "vmax_over_glc": vmult, **public(r)}
            row["n_capped"] = None if caps is None else int(len(caps))
            row["normaliser"] = None if caps is None else caps.attrs["normaliser"]["value"]
            row["at_cap_examples"] = ";".join(r.get("at_cap_reactions", [])[:8]) if caps is not None else ""
            row.pop("at_cap_reactions", None)
            ef_rows.append(row)
            if (norm, stat, linear, vmult) in (("shared", "max", True, 10), ("none", "max", True, None)):
                flux_cols[f"pfba_{'eflux_shared_vmax100_linear' if norm != 'none' else 'noexpr'}_{g}"] = r["fluxes"]
    ef = pd.DataFrame(ef_rows)
    ef.to_csv(OUT / "fixture_eflux_results.csv", index=False, float_format=FMT)
    rep["eflux_pfba"] = ef.drop(columns=["at_cap_examples"]).to_dict(orient="records")

    # ---- FVA agreement (vmax = 10 x glucose, linear, max; shared vs condition vs no expression)
    if not a.no_fva:
        fv_rows, fva_tabs = [], {}
        for norm in ("none", "shared", "condition"):
            ref = None
            for g in GROUPS:
                t1 = time.time()
                with model:
                    caps = None if norm == "none" else eflux_bounds(model, X, g, norm=norm, vmax=10 * a.glc, scores=S)
                    r = agreement_metrics(model, X, g, method="fva", caps=caps, scores=S, reference=ref)
                if g == "blank":
                    ref = r
                fva_tabs[f"{norm}_{g}"] = r["fva"][["minimum", "maximum", "class"]]
                row = {"layer": "fba_no_expression" if norm == "none" else "eflux", "norm": norm,
                       "vmax": None if norm == "none" else 10 * a.glc, **public(r)}
                row["median_score_by_class"] = json.dumps(row["median_score_by_class"], sort_keys=True)
                row["seconds"] = round(time.time() - t1, 1)
                fv_rows.append(row)
        fvdf = pd.DataFrame(fv_rows)
        fvdf.drop(columns=["seconds"]).to_csv(OUT / "fixture_agreement_fva.csv", index=False, float_format=FMT)
        fr = pd.concat(fva_tabs, axis=1)
        num = fr.select_dtypes("number")
        fr[num.columns] = num.where(num.abs() > 1e-9, 0.0)  # drop solver noise below 1e-9
        fr.to_csv(OUT / "fixture_fva_ranges.csv", float_format=FMT)
        rep["fva"] = fv_rows

    # ---- GIMME (two-stage): shared threshold (default) and per-condition threshold
    gm_rows = []
    for scope in ("shared", "condition"):
        for g in GROUPS:
            r = gimme(model, X, g, threshold_scope=scope, threshold_percentile=50, obj_frac=0.9, scores=S)
            gm_rows.append({k: v for k, v in public(r).items() if k != "required_penalised"}
                           | {"required_penalised": ";".join(r.get("required_penalised") or [])})
            if "fluxes" in r and scope == "shared":
                flux_cols[f"gimme_shared_{g}"] = r["fluxes"]
    gm = pd.DataFrame(gm_rows)
    gm.to_csv(OUT / "fixture_gimme_results.csv", index=False, float_format=FMT)
    rep["gimme"] = gm.to_dict(orient="records")
    fl = pd.DataFrame(flux_cols).sort_index()
    fl.where(fl.abs() > 1e-9, 0.0).to_csv(OUT / "fixture_fluxes.csv", float_format=FMT)  # drop noise < 1e-9

    # ---- determinism fingerprint (compare between two runs)
    hashes = [{"file": p.name, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
              for p in sorted(OUT.glob("fixture_*.csv")) if p.name != "fixture_output_hashes.csv"]
    pd.DataFrame(hashes).to_csv(OUT / "fixture_output_hashes.csv", index=False)
    with open(OUT / "fixture_test_report.json", "w") as fh:
        json.dump(rep, fh, indent=1, default=_jsonable)
    print(json.dumps({k: rep[k] for k in ("model", "gene_overlap", "scores", "baseline", "test_setup",
                                          "shared_norm_checks")}, indent=1, default=_jsonable))
    cols = ["layer", "norm", "stat", "scale", "vmax", "condition", "objective", "n_at_cap", "n_scored_active",
            "spearman_all", "spearman_active", "onoff_concordance", "n_de_reactions", "n_de_flux_changed",
            "share_direction_agree_of_changed"]
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(ef[cols].to_string())
        if not a.no_fva:
            print(fvdf.drop(columns=["median_score_by_class"]).to_string())
        print(gm.drop(columns=["required_penalised"]).to_string())
    print(pd.DataFrame(hashes).to_string())


if __name__ == "__main__":
    main()
