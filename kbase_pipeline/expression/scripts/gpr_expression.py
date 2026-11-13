"""GPR-based expression scoring, E-Flux bound scaling and a GIMME-lite LP for COBRApy models.

Main entry points (round 2, recommended; all take the whole genes x conditions matrix)
-----------------------------------------------------------------------------------
load_expression_matrix(path=None, ...)           -> genes x conditions DataFrame, LINEAR TPM-like
score_matrix(model, expr_matrix, ...)            -> reactions x conditions log2 scores
                                                    (scored internal reactions only)
shared_normaliser(model, expr_matrix, ...)       -> dict: E-Flux normaliser pooled over ALL conditions
eflux_bounds(model, expr_matrix, condition,
             norm='shared', ...)                 -> pd.Series of caps (modifies bounds in place;
                                                    call inside `with model:` to revert)
gimme(model, expr_matrix, condition, ...)        -> dict; shared threshold; 2-stage (inconsistency,
                                                    then min sum|v|) so the fluxes are canonical
agreement_metrics(model, expr_matrix, condition,
                  method='pfba'|'fva', ...)      -> dict of expression-flux agreement metrics from
                                                    pFBA fluxes or FVA ranges (never a raw FBA vertex)

Round-1 entry points (unchanged behaviour; still used by extracellular_gapfill_pc/simulate.py)
-----------------------------------------------------------------------------------------
score_reactions(cobra_model, expr_series, ...)   -> pd.Series of reaction scores
apply_eflux_bounds(model, scores, vmax, ...)     -> caps; PER-CONDITION max normaliser
run_eflux(model, scores, vmax, ...)              -> dict summary (reverts the model); one FBA vertex
gimme_lite(model, scores, ...)                   -> dict summary (reverts the model); one LP vertex
load_kbase_fbamodel(ref, ...)                    -> (cobra.Model, id_map) via cobrakbase,
                                                    read-only, cached JSON
Scoring rule (FSP237 / synthesis step 7):
    gene value   g = log2(x + 1)  (x = per-condition expression on a linear scale;
                                   for this pipeline the length-normalised, globally scaled
                                   "TPM-like" matrix; see README)
    AND (complex) = min over the subunits that have a value
    OR  (isozyme) = max over alternatives that have a value
Genes without a value are skipped (missing="ignore"; the same behaviour as fba_tools
FBA.pm process_expression_data, which skips subunits with no score) or set to 0
(missing="zero"). A reaction whose GPR has no measured gene gets NaN (= unscored).
"""
from __future__ import annotations

import ast
import hashlib
import json
import logging
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import cobra
from cobra.core.gene import GPR

logger = logging.getLogger(__name__)

TOL = 1e-6


# ----------------------------------------------------------------------------------------
# GPR scoring
# ----------------------------------------------------------------------------------------
def _eval_node(node, values: dict, missing: str, or_rule: str):
    """Return the score of an ast node, or None if no gene below it has a value."""
    if isinstance(node, ast.Name):
        v = values.get(node.id)
        if v is None or (isinstance(v, float) and np.isnan(v)):
            return 0.0 if missing == "zero" else None
        return float(v)
    if isinstance(node, ast.BoolOp):
        sub = [_eval_node(n, values, missing, or_rule) for n in node.values]
        sub = [s for s in sub if s is not None]
        if not sub:
            return None
        if isinstance(node.op, ast.And):
            return min(sub)
        if isinstance(node.op, ast.Or):
            return max(sub) if or_rule == "max" else float(np.sum(sub))
        raise TypeError(f"unsupported op {node.op!r}")
    if isinstance(node, ast.Expression):
        return _eval_node(node.body, values, missing, or_rule)
    raise TypeError(f"unsupported GPR node {node!r}")


def gene_values(expr_series: pd.Series, transform: str = "log2p1") -> dict:
    """Map gene id -> value used in GPR evaluation."""
    s = pd.to_numeric(expr_series, errors="coerce")
    if transform == "log2p1":
        if (s.dropna() < 0).any():
            raise ValueError("negative expression values; pass linear-scale data or transform='none'")
        s = np.log2(s + 1.0)
    elif transform != "none":
        raise ValueError(transform)
    return s.dropna().to_dict()


def score_reactions(cobra_model: cobra.Model, expr_series: pd.Series, transform: str = "log2p1",
                    missing: str = "ignore", or_rule: str = "max", return_details: bool = False):
    """Score every reaction of `cobra_model` from gene-level expression.

    expr_series : pd.Series indexed by gene id (must match model gene ids, e.g. gene_N),
                  LINEAR scale (TPM-like); log2(x+1) is applied here unless transform='none'.
    missing     : 'ignore' (skip unmeasured genes; reaction NaN if none measured) or 'zero'.
    or_rule     : 'max' (default, as specified) or 'sum' (ModelSEEDpy MSExpression behaviour).
    Returns pd.Series(reaction_id -> score, NaN when unscored); with return_details=True
    also a DataFrame with n_genes / n_measured per reaction.
    """
    if missing not in ("ignore", "zero") or or_rule not in ("max", "sum"):
        raise ValueError("bad missing/or_rule")
    vals = gene_values(expr_series, transform)
    scores, rows = {}, []
    for rxn in cobra_model.reactions:
        gids = [g.id for g in rxn.genes]
        if not gids:
            scores[rxn.id] = np.nan
            rows.append((rxn.id, 0, 0))
            continue
        gpr = rxn.gpr if isinstance(rxn.gpr, GPR) else GPR.from_string(rxn.gene_reaction_rule)
        body = gpr.body if gpr.body is not None else None
        sc = _eval_node(body, vals, missing, or_rule) if body is not None else None
        scores[rxn.id] = np.nan if sc is None else sc
        rows.append((rxn.id, len(gids), sum(g in vals for g in gids)))
    out = pd.Series(scores, name=getattr(expr_series, "name", None), dtype=float)
    if not return_details:
        return out
    det = pd.DataFrame(rows, columns=["reaction", "n_genes", "n_measured"]).set_index("reaction")
    det["score"] = out
    det["partially_measured"] = (det.n_measured > 0) & (det.n_measured < det.n_genes)
    return out, det


# ----------------------------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------------------------
def objective_reaction_ids(model: cobra.Model) -> set:
    from cobra.util.solver import linear_reaction_coefficients
    return {r.id for r in linear_reaction_coefficients(model)}


def internal_scored(model: cobra.Model, scores: pd.Series, exclude: Iterable[str] = ()) -> pd.Series:
    """Scores restricted to non-boundary, non-objective reactions with a finite score."""
    skip = {r.id for r in model.boundary} | objective_reaction_ids(model) | set(exclude)
    s = scores.reindex([r.id for r in model.reactions])
    s = s[~s.index.isin(skip)]
    return s.dropna()


# ----------------------------------------------------------------------------------------
# E-Flux
# ----------------------------------------------------------------------------------------
def apply_eflux_bounds(model: cobra.Model, scores: pd.Series, vmax: float = 1000.0,
                       exclude: Iterable[str] = (), linear: bool = False) -> pd.Series:
    """Cap |flux| of every scored internal reaction at vmax * score / max(score).

    Keeps reaction direction (only tightens existing bounds). Unscored reactions keep their
    bounds. linear=True rescales on the linear scale (2^score - 1), i.e. classic E-Flux on
    TPM; default uses the log2(x+1) score as specified. Returns the caps that were applied.
    Modifies the model: call within `with model:`.
    """
    s = internal_scored(model, scores, exclude)
    if s.empty:
        return pd.Series(dtype=float)
    w = (np.exp2(s) - 1.0) if linear else s
    mx = w.max()
    if mx <= 0:
        raise ValueError("max score <= 0")
    caps = vmax * w / mx
    _apply_caps(model, caps)
    return caps


def _apply_caps(model: cobra.Model, caps: pd.Series) -> None:
    """Tighten |v_r| <= cap_r for every reaction in caps; keeps direction (round-1 rule)."""
    for rid, cap in caps.items():
        r = model.reactions.get_by_id(rid)
        lb, ub = r.lower_bound, r.upper_bound
        new_lb = max(lb, -cap) if lb < 0 else lb
        new_ub = min(ub, cap) if ub > 0 else ub
        if new_lb > new_ub:  # e.g. forced flux through a zero-capped reaction
            new_lb = new_ub = min(max(0.0, new_lb), new_ub) if new_ub >= 0 else new_ub
        r.bounds = (new_lb, new_ub)


def run_eflux(model: cobra.Model, scores: pd.Series, vmax: float, exclude: Iterable[str] = (),
              linear: bool = False, tol_rel: float = 1e-6) -> dict:
    with model:
        caps = apply_eflux_bounds(model, scores, vmax, exclude, linear)
        sol = model.optimize()
        res = {"status": sol.status, "objective": float(sol.objective_value) if sol.status == "optimal" else None,
               "n_capped": int(len(caps)), "n_capped_zero": int((caps <= 0).sum()), "vmax": vmax}
        if sol.status == "optimal":
            f = sol.fluxes
            capped = caps[caps > 0]
            at = (f.reindex(capped.index).abs() >= capped * (1 - 1e-6) - tol_rel)
            res["n_at_cap"] = int(at.sum())
            res["at_cap_reactions"] = sorted(capped.index[at.to_numpy()].tolist())
            res["n_active"] = int((f.abs() > TOL).sum())
            res["fluxes"] = f
    return res


# ----------------------------------------------------------------------------------------
# GIMME-lite
# ----------------------------------------------------------------------------------------
def gimme_lite(model: cobra.Model, scores: pd.Series, threshold: float | None = None,
               threshold_percentile: float = 50.0, obj_frac: float = 0.9,
               exclude: Iterable[str] = ()) -> dict:
    """GIMME-like LP: minimise sum_r p_r*(v_r+ + v_r-), p_r = max(0, threshold - score_r),
    subject to the model objective >= obj_frac * its maximum. Unscored reactions: no penalty.
    threshold defaults to the given percentile of the internal reaction scores."""
    s = internal_scored(model, scores, exclude)
    if threshold is None:
        threshold = float(np.percentile(s.to_numpy(), threshold_percentile))
    pen = (threshold - s).clip(lower=0.0)
    pen = pen[pen > 0]
    res = {"threshold": threshold, "n_scored_internal": int(len(s)), "n_penalised": int(len(pen)),
           "obj_frac": obj_frac}
    with model:
        zmax = model.slim_optimize(error_value=np.nan)
        res["objective_max"] = None if np.isnan(zmax) else float(zmax)
        if np.isnan(zmax) or zmax <= TOL:
            res["status"] = "objective_max_not_positive"
            return res
        obj_expr = model.solver.objective.expression
        direction = model.solver.objective.direction
        if direction == "max":
            c = model.problem.Constraint(obj_expr, lb=obj_frac * zmax, name="gimme_obj_floor")
        else:
            c = model.problem.Constraint(obj_expr, ub=zmax / obj_frac, name="gimme_obj_floor")
        model.add_cons_vars(c)
        coefs = {}
        for rid, p in pen.items():
            r = model.reactions.get_by_id(rid)
            coefs[r.forward_variable] = float(p)
            coefs[r.reverse_variable] = float(p)
        from optlang.symbolics import Zero
        model.objective = model.problem.Objective(Zero, direction="min", sloppy=True)
        model.objective.set_linear_coefficients(coefs)
        sol = model.optimize()
        res["status"] = sol.status
        if sol.status == "optimal":
            f = sol.fluxes
            res["inconsistency_score"] = float(sol.objective_value)
            res["n_penalised_active"] = int((f.reindex(pen.index).abs() > TOL).sum())
            res["n_active"] = int((f.abs() > TOL).sum())
            res["objective_flux"] = float(sum(f[rid] * coef for rid, coef in _obj_coefs(obj_expr, model).items()))
            res["fluxes"] = f
    return res


def _obj_coefs(expr, model) -> dict:
    """Recover reaction coefficients from a linear objective expression of fwd/rev variables."""
    out = {}
    coef = expr.as_coefficients_dict()
    for r in model.reactions:
        cf = coef.get(r.forward_variable, 0)
        if cf:
            out[r.id] = float(cf)
    return out


# ========================================================================================
# Round-2 API: whole-matrix functions with a SHARED (cross-condition) normaliser, a shared
# GIMME threshold, and agreement metrics from pFBA fluxes / FVA ranges.
# ========================================================================================
_DEFAULT_EXPR_TSV = Path(__file__).resolve().parent.parent / "out" / "Phchr4_2_expression_tpmlike_linear.tsv"
_ABSENT_GENES_CSV = Path(__file__).resolve().parent.parent / "out" / "gff_genes_absent_from_deseq.csv"


def load_expression_matrix(path: str | Path | None = None, absent_as_zero: bool = False) -> pd.DataFrame:
    """Read the LINEAR, length-normalised, globally scaled TPM-like matrix (genes x conditions).

    Default: ../out/Phchr4_2_expression_tpmlike_linear.tsv (KBase 'Simple' TSV; first header cell
    ignored). absent_as_zero=True appends the 445 GFF genes that are absent from the DESeq2 table
    as measured 0 in every condition (review round 1: min DESeq2 baseMean is 0.0234, so all-zero
    genes were most likely pre-filtered). Default False keeps them unmeasured (round-1 behaviour:
    their reactions stay unconstrained in E-Flux and unpenalised in GIMME). Rows are sorted by id.
    """
    path = Path(path) if path is not None else _DEFAULT_EXPR_TSV
    X = pd.read_csv(path, sep="\t", index_col=0)
    X.columns = [str(c).strip() for c in X.columns]
    X.index = X.index.astype(str)
    X.index.name = "gene_id"
    if absent_as_zero:
        absent = sorted(set(pd.read_csv(_ABSENT_GENES_CSV)["GeneID"].astype(str)) - set(X.index))
        X = pd.concat([X, pd.DataFrame(0.0, index=pd.Index(absent, name="gene_id"), columns=X.columns)])
    return X.sort_index()


def score_matrix(model: cobra.Model, expr_matrix: pd.DataFrame, conditions: Iterable[str] | None = None,
                 exclude: Iterable[str] = (), **score_kwargs) -> pd.DataFrame:
    """Reaction scores (log2(x+1) GPR scores, see score_reactions) for every condition column.

    Rows = scored internal reactions (non-boundary, non-objective, not in `exclude`, finite score in
    at least one condition), sorted by id. The objective is read from the model at call time.
    """
    conds = list(expr_matrix.columns) if conditions is None else list(conditions)
    S = pd.DataFrame({c: internal_scored(model, score_reactions(model, expr_matrix[c], **score_kwargs), exclude)
                      for c in conds})
    S = S.dropna(how="all").sort_index()
    S.index.name = "reaction"
    return S


def _weights(S: pd.DataFrame | pd.Series, linear: bool):
    """E-Flux weights: linear = 2^score - 1 (= GPR value on the TPM-like scale; exact because
    min/max commute with the monotone transform), else the log2(x+1) score itself."""
    return (np.exp2(S) - 1.0) if linear else S


def shared_normaliser(model: cobra.Model | None = None, expr_matrix: pd.DataFrame | None = None,
                      stat: str = "max", linear: bool = True, scores: pd.DataFrame | None = None,
                      exclude: Iterable[str] = ()) -> dict:
    """E-Flux normaliser pooled over ALL conditions (columns) of the globally scaled matrix.

    Pool = the weights of every scored internal reaction in every condition (reaction level, not
    gene level: genes outside the model would otherwise set the scale). stat='max' (classic E-Flux)
    or 'pNN' (e.g. 'p99': NN-th percentile of the pooled weights; caps are then clipped at vmax, so
    the pooled cells above the percentile saturate). The value depends on which columns are in the
    matrix and on the model's scored reaction set; pass `scores` (from score_matrix) to reuse it.
    """
    S = scores if scores is not None else score_matrix(model, expr_matrix, exclude=exclude)
    W = _weights(S, linear)
    pooled = W.stack().dropna()  # row-major over the id-sorted index -> deterministic
    if pooled.empty:
        raise ValueError("no scored internal reaction")
    out = {"stat": stat, "linear": bool(linear), "n_pooled": int(pooled.size),
           "conditions": [str(c) for c in W.columns]}
    if stat == "max":
        val = float(pooled.max())
        rid, cond = pooled.idxmax()
        out.update(value=val, argmax_reaction=rid, argmax_condition=cond)
    elif stat.startswith("p"):
        q = float(stat[1:])
        val = float(np.percentile(pooled.to_numpy(), q))
        out.update(value=val, n_pooled_above=int((pooled > val).sum()),
                   n_above_by_condition={str(c): int((W[c] > val).sum()) for c in W.columns})
    else:
        raise ValueError(f"stat must be 'max' or 'pNN', got {stat!r}")
    if out["value"] <= 0:
        raise ValueError("normaliser <= 0")
    return out


def eflux_bounds(model: cobra.Model, expr_matrix: pd.DataFrame, condition: str, norm: str = "shared",
                 vmax: float = 1000.0, stat: str = "max", linear: bool = True, exclude: Iterable[str] = (),
                 scores: pd.DataFrame | None = None, normaliser: dict | None = None) -> pd.Series:
    """E-Flux: cap |v_r| <= vmax * min(1, w_r(condition) / N) for every scored internal reaction.

    norm='shared' (default): N is pooled over ALL conditions of expr_matrix (shared_normaliser), so
        cap_r(c1) / cap_r(c2) = w_r(c1) / w_r(c2): cross-condition cap ratios equal expression ratios
        on the globally scaled TPM-like matrix.
    norm='condition': N = stat over this condition only (round-1 behaviour; with stat='max' and
        linear=False it reproduces apply_eflux_bounds exactly). Cross-condition comparison of
        objectives is then NOT meaningful (each condition is rescaled by its own top reaction).
    linear=True (default here, unlike apply_eflux_bounds/run_eflux whose default is False): weights
        on the TPM-like scale, i.e. classic E-Flux (Colijn et al. 2009 use linear expression values).
        linear=False uses the log2(x+1) score as weight (caps then span only ~2.5-100% of vmax).
    stat='max' -> caps in [0, vmax]; stat='p99' -> clipped at vmax (top ~1% of pooled cells saturate,
        so 'at cap' then includes reactions sitting at vmax).
    Only tightens bounds and keeps direction; unscored reactions keep their bounds. Modifies the model:
    call inside `with model:`. Returns the caps (attrs['normaliser'] holds N and its provenance).
    """
    S = scores if scores is not None else score_matrix(model, expr_matrix, exclude=exclude)
    if condition not in S.columns:
        raise KeyError(f"condition {condition!r} not in {list(S.columns)}")
    s = internal_scored(model, S[condition], exclude)  # re-check against the model's current state
    if s.empty:
        return pd.Series(dtype=float, name=condition)
    w = _weights(s, linear)
    if norm == "shared":
        nz = normaliser if normaliser is not None else shared_normaliser(stat=stat, linear=linear, scores=S)
        if nz["stat"] != stat or nz["linear"] != bool(linear):
            raise ValueError("normaliser was computed with a different stat/linear setting")
    elif norm == "condition":
        nz = shared_normaliser(stat=stat, linear=linear, scores=s.to_frame(condition))
        nz["scope"] = "condition"
    else:
        raise ValueError("norm must be 'shared' or 'condition'")
    caps = (vmax * w / nz["value"]).clip(upper=vmax).rename(condition)  # same float ops as apply_eflux_bounds
    _apply_caps(model, caps)
    caps.attrs["normaliser"] = {**nz, "norm": norm, "vmax": vmax}
    return caps


def _objective_floor_constraint(model: cobra.Model, obj_frac: float, name: str):
    """Constraint objective >= obj_frac * max (or <= max/obj_frac for a min objective)."""
    zmax = model.slim_optimize(error_value=np.nan)
    if np.isnan(zmax):
        return zmax, None
    expr = model.solver.objective.expression
    if model.solver.objective.direction == "max":
        c = model.problem.Constraint(expr, lb=obj_frac * zmax, name=name)
    else:
        c = model.problem.Constraint(expr, ub=zmax / obj_frac, name=name)
    return zmax, c


def gimme(model: cobra.Model, expr_matrix: pd.DataFrame, condition: str, threshold: float | None = None,
          threshold_scope: str = "shared", threshold_percentile: float = 50.0, obj_frac: float = 0.9,
          exclude: Iterable[str] = (), scores: pd.DataFrame | None = None, required: bool = True,
          zero_tol: float = 1e-7, is_tol: float = 1e-9, tol: float = TOL) -> dict:
    """GIMME (Becker & Palsson 2008 style, LP) with a canonical flux distribution.

    Stage 0: objective >= obj_frac * max (model objective as set by the caller).
    Stage 1: minimise IS = sum_r p_r (v_r+ + v_r-), p_r = max(0, threshold - score_r) over scored
             internal reactions (unscored: no penalty). IS* is unique; the flux vector is not.
    Stage 2: keep the stage-1 optimal face and minimise sum over ALL reactions of (v+ + v-)
             (pFBA-style) -> the reported fluxes / n_active are no longer an arbitrary vertex.
             Face: if IS* <= zero_tol, every penalised reaction is fixed at 0 (exact; a tolerance on
             IS would let the LP route ~tol/p_r flux through penalised reactions); otherwise
             IS <= IS* + is_tol*max(1, IS*). If fixing at 0 is infeasible, the IS constraint is used.
    required=True: penalised reactions that must carry flux at IS* (min |v| > tol over the stage-1
             optimal face; 2 LPs each, skipped when IS* <= zero_tol because then none is required).
    threshold: absolute log2 score; if None, the `threshold_percentile` of the scores pooled over ALL
             conditions (threshold_scope='shared', default; consistent with the globally scaled matrix)
             or of this condition only ('condition', round-1 alternative).
    """
    from optlang.symbolics import Zero
    S = scores if scores is not None else score_matrix(model, expr_matrix, exclude=exclude)
    s = internal_scored(model, S[condition], exclude)
    scope = "given"
    if threshold is None:
        if threshold_scope not in ("shared", "condition"):
            raise ValueError("threshold_scope must be 'shared' or 'condition'")
        pool = S.stack().dropna() if threshold_scope == "shared" else s
        threshold = float(np.percentile(pool.to_numpy(), threshold_percentile))
        scope = f"{threshold_scope}_p{threshold_percentile:g}"
    pen = (threshold - s).clip(lower=0.0)
    pen = pen[pen > 0].sort_index()
    res = {"condition": condition, "threshold": float(threshold),
           "threshold_scope": scope,
           "n_scored_internal": int(len(s)), "n_penalised": int(len(pen)), "obj_frac": obj_frac}
    with model:
        zmax, floor = _objective_floor_constraint(model, obj_frac, "gimme_obj_floor")
        res["objective_max"] = None if np.isnan(zmax) else float(zmax)
        if floor is None or zmax <= TOL:
            res["status"] = "objective_max_not_positive"
            return res
        obj_coefs_orig = {r.id: float(c) for r, c in cobra.util.solver.linear_reaction_coefficients(model).items()}
        model.add_cons_vars(floor)
        pcoef = {}
        for rid, p in pen.items():
            r = model.reactions.get_by_id(rid)
            pcoef[r.forward_variable] = float(p)
            pcoef[r.reverse_variable] = float(p)
        model.objective = model.problem.Objective(Zero, direction="min", sloppy=True)
        model.objective.set_linear_coefficients(pcoef)
        st1 = model.slim_optimize(error_value=np.nan)
        res["status"] = model.solver.status
        if np.isnan(st1):
            return res
        is_star = float(st1)
        res["_inconsistency_score_raw"] = is_star  # solver noise (|IS*| ~1e-13) kept out of tables
        res["inconsistency_score"] = 0.0 if abs(is_star) <= zero_tol else is_star
        face = "IS_constraint"
        if is_star <= zero_tol:
            with model:
                for rid in pen.index:
                    model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
                ok = not np.isnan(model.slim_optimize(error_value=np.nan))
            if ok:
                for rid in pen.index:  # reverted when the outer `with model:` exits
                    model.reactions.get_by_id(rid).bounds = (0.0, 0.0)
                face = "penalised_fixed_0"
        if face == "IS_constraint":
            is_ub = is_star + is_tol * max(1.0, abs(is_star))
            is_con = model.problem.Constraint(Zero, ub=is_ub, name="gimme_is_fix")
            model.add_cons_vars(is_con)
            model.solver.update()
            is_con.set_linear_coefficients(pcoef)
        res["stage2_face"] = face
        # required penalised reactions (vertex-independent): min |v| > tol on the IS-optimal face
        req = []
        if required and pen.size and is_star > zero_tol:
            for rid in pen.index:
                r = model.reactions.get_by_id(rid)
                model.objective = model.problem.Objective(r.flux_expression, direction="min")
                lo = model.slim_optimize(error_value=np.nan)
                model.objective = model.problem.Objective(r.flux_expression, direction="max")
                hi = model.slim_optimize(error_value=np.nan)
                if (lo > tol) or (hi < -tol):
                    req.append(rid)
        res["required_penalised"] = sorted(req) if required else None
        res["n_required_penalised"] = len(req) if required else None
        # stage 2: canonical fluxes (min total flux on the IS-optimal face)
        allc = {}
        for r in model.reactions:
            allc[r.forward_variable] = 1.0
            allc[r.reverse_variable] = 1.0
        model.objective = model.problem.Objective(Zero, direction="min", sloppy=True)
        model.objective.set_linear_coefficients(allc)
        sol = model.optimize()
        res["status_stage2"] = sol.status
        if sol.status == "optimal":
            f = sol.fluxes
            res["sum_abs_flux"] = float(f.abs().sum())
            res["n_penalised_active"] = int((f.reindex(pen.index).abs() > tol).sum())
            res["n_scored_active"] = int((f.reindex(s.index).abs() > tol).sum())
            res["n_active"] = int((f.abs() > tol).sum())
            res["objective_flux"] = float(sum(f[k] * v for k, v in obj_coefs_orig.items()))
            res["fluxes"] = f
    return res


def _spearman(a: pd.Series, b: pd.Series):
    a, b = a.align(b, join="inner")
    if len(a) < 3 or a.nunique() < 2 or b.nunique() < 2:
        return None
    return float(a.rank().corr(b.rank()))


def _fva_abs(fva: pd.DataFrame, tol: float) -> pd.DataFrame:
    lo, hi = fva["minimum"], fva["maximum"]
    abs_max = np.maximum(lo.abs(), hi.abs())
    spans0 = (lo <= tol) & (hi >= -tol)
    abs_min = np.where(spans0, 0.0, np.minimum(lo.abs(), hi.abs()))
    out = pd.DataFrame({"minimum": lo, "maximum": hi, "abs_min": abs_min, "abs_max": abs_max}, index=fva.index)
    out["class"] = np.where(out.abs_max <= tol, "blocked", np.where(out.abs_min > tol, "required", "variable"))
    return out


def agreement_metrics(model: cobra.Model, expr_matrix: pd.DataFrame, condition: str, method: str = "pfba",
                      fraction_of_optimum: float = 1.0, threshold: float | None = None,
                      threshold_percentile: float = 50.0, reference: dict | None = None, de_log2: float = 1.0,
                      caps: pd.Series | None = None, scores: pd.DataFrame | None = None,
                      exclude: Iterable[str] = (), tol: float = TOL, keep_fluxes: bool = True) -> dict:
    """Expression-flux agreement (synthesis step 7) on the model AS PASSED.

    The caller applies any constraint layer first, e.g.
        with model: caps = eflux_bounds(model, X, c); m = agreement_metrics(model, X, c, caps=caps)
    method='pfba': fluxes = pFBA at fraction_of_optimum of the current objective (min sum|v| among
        optimal solutions; cobra.flux_analysis.pfba). Replaces the round-1 single FBA vertex.
        Metrics: Spearman(score, |v|) over ALL scored internal reactions (zeros included) and over
        the active ones only (the latter has selection bias); on/off concordance at the threshold.
    method='fva': FVA ranges at fraction_of_optimum over the scored internal reactions; |v| range ->
        classes blocked / required (range excludes 0) / variable; Spearman(score, max|v|) and
        Spearman(score, min|v|); on/off concordance counts 'required' as on and 'blocked' as off.
    threshold: on/off expression threshold (log2 score); None -> `threshold_percentile` of the
        scores pooled over ALL conditions (shared, as in gimme()).
    reference: the dict returned by agreement_metrics for a reference condition (same method).
        Adds the direction-of-change agreement: among reactions with |score - score_ref| > de_log2,
        the share whose flux changes in the same direction (pFBA: sign of |v| - |v_ref| beyond tol;
        FVA: only strictly separated |v| ranges count as a change).
    caps: the E-Flux caps (from eflux_bounds) -> n_at_cap (pFBA: |v| >= cap(1-1e-6); FVA: min|v| at cap).
    """
    S = scores if scores is not None else score_matrix(model, expr_matrix, exclude=exclude)
    s = internal_scored(model, S[condition], exclude)
    if threshold is None:
        threshold = float(np.percentile(S.stack().dropna().to_numpy(), threshold_percentile))
    high = s >= threshold
    res = {"condition": condition, "method": method, "fraction_of_optimum": fraction_of_optimum,
           "threshold": float(threshold), "n_scored_internal": int(len(s)), "n_high": int(high.sum())}
    z = model.slim_optimize(error_value=np.nan)
    res["status"] = model.solver.status
    res["objective"] = None if np.isnan(z) else float(z)
    if np.isnan(z):
        return res
    if method == "pfba":
        from cobra.flux_analysis import pfba
        f = pfba(model, fraction_of_optimum=fraction_of_optimum).fluxes
        a = f.reindex(s.index).abs()
        act = a > tol
        res.update(sum_abs_flux=float(f.abs().sum()), n_active_all=int((f.abs() > tol).sum()),
                   n_scored_active=int(act.sum()),
                   spearman_all=_spearman(s, a), spearman_active=_spearman(s[act], a[act]),
                   onoff_concordance=float(((high & act) | (~high & ~act)).mean()) if len(s) else None,
                   frac_high_active=float(act[high].mean()) if high.any() else None,
                   frac_low_inactive=float((~act[~high]).mean()) if (~high).any() else None)
        if caps is not None:
            cp = caps[caps > 0].reindex(s.index).dropna()
            at = a.reindex(cp.index) >= cp * (1 - 1e-6) - tol
            res["n_at_cap"] = int(at.sum())
            res["at_cap_reactions"] = sorted(cp.index[at.to_numpy()].tolist())
        state = a
        if keep_fluxes:
            res["fluxes"] = f
    elif method == "fva":
        from cobra.flux_analysis import flux_variability_analysis
        fv = flux_variability_analysis(model, reaction_list=list(s.index), fraction_of_optimum=fraction_of_optimum,
                                       processes=1)
        fv = _fva_abs(fv.reindex(s.index), tol)
        cls = fv["class"]
        on, off = cls == "required", cls == "blocked"
        res.update(n_required=int(on.sum()), n_blocked=int(off.sum()), n_variable=int((cls == "variable").sum()),
                   spearman_absmax=_spearman(s, fv.abs_max), spearman_absmin=_spearman(s, fv.abs_min),
                   frac_high_blocked=float(off[high].mean()) if high.any() else None,
                   frac_low_required=float(on[~high].mean()) if (~high).any() else None,
                   onoff_concordance_determined=float(((high & on) | (~high & off))[on | off].mean())
                   if (on | off).any() else None,
                   median_score_by_class={k: float(s[cls == k].median()) for k in ("required", "variable", "blocked")
                                          if (cls == k).any()})
        if caps is not None:
            cp = caps[caps > 0].reindex(s.index).dropna()
            at = fv.abs_min.reindex(cp.index) >= cp * (1 - 1e-6) - tol
            res["n_must_be_at_cap"] = int(at.sum())
        state = fv
        if keep_fluxes:
            res["fva"] = fv
    else:
        raise ValueError("method must be 'pfba' or 'fva'")
    res["_scores"] = s
    res["_state"] = state
    if reference is not None:
        if reference.get("method") != method or "_state" not in reference:
            raise ValueError("reference must be an agreement_metrics result with the same method")
        res.update(_direction_agreement(s, state, reference["_scores"], reference["_state"], method,
                                        de_log2, tol, reference.get("condition")))
    return res


def _direction_agreement(s, state, s_ref, state_ref, method, de_log2, tol, ref_name) -> dict:
    ds = (s - s_ref).dropna()
    de = ds[ds.abs() > de_log2]
    if method == "pfba":
        dv = (state.reindex(de.index) - state_ref.reindex(de.index))
        changed = dv.abs() > tol
        sign_v = np.sign(dv[changed])
    else:
        a, b = state.reindex(de.index), state_ref.reindex(de.index)
        up = a.abs_min > b.abs_max + tol
        down = a.abs_max < b.abs_min - tol
        changed = up | down
        sign_v = pd.Series(np.where(up, 1.0, -1.0), index=de.index)[changed]
    agree = (np.sign(de[changed]) == sign_v)
    return {"reference": ref_name, "de_log2": de_log2, "n_de_reactions": int(len(de)),
            "n_de_up": int((de > 0).sum()), "n_de_flux_changed": int(changed.sum()),
            "n_de_direction_agree": int(agree.sum()),
            "share_direction_agree_of_changed": float(agree.mean()) if len(agree) else None,
            "share_direction_agree_of_de": float(agree.sum() / len(de)) if len(de) else None}


def public(res: dict) -> dict:
    """Drop the bulky / private entries of an agreement_metrics or gimme result (for tables)."""
    return {k: v for k, v in res.items() if not k.startswith("_") and k not in ("fluxes", "fva")}


# ----------------------------------------------------------------------------------------
# Read-only KBase model loader (cobrakbase); shortens IDs that break LP solvers
# ----------------------------------------------------------------------------------------
def _short_id(old: str) -> str:
    cmp = old.rsplit("_", 1)[-1] if "_" in old else ""
    h = hashlib.sha1(old.encode()).hexdigest()[:10]
    return f"custom_{h}_{cmp}" if cmp else f"custom_{h}"


def load_kbase_fbamodel(ref: str, cache_dir: Path, solver: str = "glpk", max_converted_len: int = 200):
    """Fetch a KBaseFBA.FBAModel (read-only) and build a COBRApy model with cobrakbase.

    cobrakbase rewrites '-' to '__DASH__', which pushes some custom reaction IDs past the
    255/256-char limit of Gurobi/GLPK (longest 508 for 255060/31/1). Reactions whose converted ID is
    longer than max_converted_len (200) are renamed custom_<sha1[:10]>_<cmp>
    in the raw JSON before building; the mapping is returned (and written to cache_dir)."""
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    cf = cache_dir / (ref.replace("/", "_") + ".FBAModel.json")
    if cf.exists():
        data = json.loads(cf.read_text())
    else:
        import cobrakbase  # token is read from ~/.kbase/token inside cobrakbase; never printed
        kb = cobrakbase.KBaseAPI()
        res = kb.get_objects2({"objects": [{"ref": ref}]})
        data = res["data"][0]["data"]
        cf.write_text(json.dumps(data))
    id_map = {}
    for mr in data["modelreactions"]:
        conv = mr["id"][2:] if mr["id"].startswith(("R-", "R_")) else mr["id"]
        conv = conv.replace("-", "__DASH__")
        if len(conv) > max_converted_len:
            new = _short_id(mr["id"])
            id_map[new] = mr["id"]
            mr["id"] = new
    cobra.Configuration().solver = solver
    from cobrakbase.core.kbasefba.fbamodel_builder import FBAModelBuilder
    logging.getLogger("cobrakbase").setLevel(logging.ERROR)
    model = FBAModelBuilder.from_kbase_json(data, None, None).build()
    # [review fix] cobrakbase returns reactions in a run-dependent order (verified: the
    # reaction-order hash differed between two processes on the same cached JSON), which
    # changes the LP column order and hence the degenerate FBA vertex. Rebuild with
    # id-sorted reactions/metabolites/genes so fluxes (and flux-based metrics) are reproducible.
    objective_ids = {r.id: c for r, c in cobra.util.solver.linear_reaction_coefficients(model).items()}
    model = cobra.io.model_from_dict(cobra.io.model_to_dict(model, sort=True))
    model.solver = solver
    if objective_ids and not cobra.util.solver.linear_reaction_coefficients(model):
        model.objective = {model.reactions.get_by_id(k): v for k, v in objective_ids.items()}
    pd.Series(id_map, name="kbase_id").rename_axis("cobra_id").to_csv(cache_dir / (ref.replace("/", "_") + ".id_map.csv"))
    return model, id_map
