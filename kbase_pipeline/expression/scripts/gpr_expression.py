"""GPR-based expression scoring, E-Flux bound scaling and a GIMME-lite LP for COBRApy models.

Main entry points
-----------------
score_reactions(cobra_model, expr_series, ...)   -> pd.Series of reaction scores
apply_eflux_bounds(model, scores, vmax, ...)     -> dict of caps (modifies bounds in place;
                                                    call inside `with model:` to revert)
run_eflux(model, scores, vmax, ...)              -> dict summary (reverts the model)
gimme_lite(model, scores, ...)                   -> dict summary (reverts the model)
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
    for rid, cap in caps.items():
        r = model.reactions.get_by_id(rid)
        lb, ub = r.lower_bound, r.upper_bound
        new_lb = max(lb, -cap) if lb < 0 else lb
        new_ub = min(ub, cap) if ub > 0 else ub
        if new_lb > new_ub:  # e.g. forced flux through a zero-capped reaction
            new_lb = new_ub = min(max(0.0, new_lb), new_ub) if new_ub >= 0 else new_ub
        r.bounds = (new_lb, new_ub)
    return caps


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
