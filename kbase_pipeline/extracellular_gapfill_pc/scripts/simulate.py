"""Static FBA and expression-constrained scenarios for P. chrysosporium on malt extract
(blank) +/- cellulose / GFCA / SACA (task 5).

Substrate supply (PLACEHOLDER): the pseudo-compound uptake is capped at SUBSTRATE_CAP = 10 mmol
anhydroglucose units (= glc-eq) per gDW per h, the same number as the malt-extract carbohydrate
cap; for CA one unit also carries DS acetyl groups (DS PLACEHOLDERS, extracellular.DEFAULT_DS).

Three constraint layers per condition (expression column = same condition name):
  fba        plain FBA (max bio1), then pFBA at the optimum for reported fluxes; FVA (99.9 % of
             optimum) on the extracellular reactions and acetate exchange
  eflux      E-Flux (expression/scripts/gpr_expression.run_eflux, linear=True, i.e. caps on the
             TPM-like scale) over every GPR-scored internal reaction, vmax sweep
  capacity   only the extracellular CAZyme reactions are capped by expression ("enzyme capacity"):
             cap_r(cond) = CAP_REF * E_r(cond) / max_cond' E_r(cond'), E_r = GPR value (max over OR)
             on the linear TPM-like scale; for deacetylation the cap is on ACETYL GROUPS
             (DS * v_CADEAC <= cap), so a higher DS needs more esterase turnover per glucan unit.
"""
import numpy as np
import pandas as pd
from cobra.flux_analysis import flux_variability_analysis, pfba

from common import EXPR_LINEAR_TSV, apply_media_json

import gpr_expression as gx  # expression deliverable (read-only)

SUBSTRATE_CAP = 10.0          # PLACEHOLDER glc-eq/gDW/h
CAP_REF = 10.0                # PLACEHOLDER capacity (glc-eq or acetyl-eq /gDW/h) at max expression
CONDITIONS = {                # condition -> (substrate exchange or None, expression column)
    "blank": (None, "blank"),
    "cellulose": ("EX_glucan_unit_e0", "cellulose"),
    "GFCA": ("EX_ca_unit_GFCA_e0", "GFCA"),
    "SACA": ("EX_ca_unit_SACA_e0", "SACA"),
}
EXTRACELLULAR = ["CELLULASE_e0", "BGLU_e0", "CADEAC_GFCA_e0", "CADEAC_SACA_e0", "DEXEXO_DP2_e0",
                 "DEXEXO_DP3_e0", "DEXEXO_DP4_e0", "DEXEXO_DP5_e0", "DEXEXO_DP6_e0", "DEXENDO_DP4_e0",
                 "DEXENDO_DP5_e0", "DEXENDO_DP6_e0", "LPMO_CDH_e0"]
REPORT_EX = ["EX_glucan_unit_e0", "EX_ca_unit_GFCA_e0", "EX_ca_unit_SACA_e0", "EX_cpd00029_e0",
             "EX_cpd00027_e0", "EX_cpd00179_e0", "EX_cpd00158_e0", "EX_cpd00007_e0", "EX_cpd00011_e0",
             "EX_cpd00067_e0"]


def load_expression():
    return pd.read_csv(EXPR_LINEAR_TSV, sep="\t", index_col=0)


def set_condition(model, media, cond, substrate_cap=SUBSTRATE_CAP, extra=None):
    ex, _col = CONDITIONS[cond]
    apply_media_json(model, media)
    if ex:
        model.reactions.get_by_id(ex).bounds = (-substrate_cap, 1000.0)
    for rid, b in (extra or {}).items():
        model.reactions.get_by_id(rid).bounds = b


def _row(model, sol, cond, layer, extra=None):
    f = sol.fluxes
    row = {"condition": cond, "layer": layer, "status": sol.status,
           "growth_h-1": round(float(sol.objective_value), 6) if sol.status == "optimal" else None}
    if sol.status == "optimal":
        for rid in EXTRACELLULAR + REPORT_EX:
            if rid in model.reactions:
                row[rid] = round(float(f[rid]), 6)
        ac = [rid for rid in f.index if rid.startswith("CADEAC_")]
        row["acetyl_groups_released"] = round(float(sum(f[r] * model.reactions.get_by_id(r).notes.get("DS", 0) for r in ac)), 6)
    row.update(extra or {})
    return row


def run_fba(model, media, cond, fva=True, extra=None, label="fba"):
    out = {}
    with model:
        set_condition(model, media, cond, extra=extra)
        sol = model.optimize()
        row = _row(model, sol, cond, label)
        if sol.status == "optimal" and sol.objective_value > 1e-9:
            ps = pfba(model, fraction_of_optimum=1.0)
            prow = _row(model, ps, cond, label + "+pFBA")
            prow["growth_h-1"] = row["growth_h-1"]
            row = prow
            if fva:
                ids = [r for r in EXTRACELLULAR + ["EX_cpd00029_e0", "EX_cpd00027_e0"] if r in model.reactions]
                fv = flux_variability_analysis(model, ids, fraction_of_optimum=0.999)
                out["fva"] = [{"condition": cond, "layer": label, "reaction": i,
                               "min": round(float(fv.loc[i, "minimum"]), 6), "max": round(float(fv.loc[i, "maximum"]), 6)}
                              for i in ids]
            out["fluxes"] = ps.fluxes
    out["row"] = row
    return out


def reaction_expression(model, expr_col, rxn_ids):
    """GPR value on the linear scale (max over OR, min over AND) for selected reactions."""
    sc = gx.score_reactions(model, expr_col)          # log2(x+1)
    return {r: (float(np.exp2(sc[r]) - 1.0) if r in sc and sc[r] == sc[r] else None) for r in rxn_ids}


def capacity_caps(model, expr):
    rx = [r for r in ("CELLULASE_e0", "BGLU_e0", "CADEAC_GFCA_e0", "CADEAC_SACA_e0") if r in model.reactions]
    e = {c: reaction_expression(model, expr[col], rx) for c, (_ex, col) in CONDITIONS.items()}
    caps = {}
    for r in rx:
        mx = max(e[c][r] or 0 for c in CONDITIONS)
        for c in CONDITIONS:
            caps[(c, r)] = (CAP_REF * (e[c][r] or 0) / mx if mx > 0 else 0.0, e[c][r])
    return caps


def run_capacity(model, media, cond, caps, extra=None):
    """Enzyme-capacity layer. Cellulase cap in glc-eq (2 * v_CELLULASE <= cap); BGLU cap in
    cellobiose; deacetylation cap in acetyl groups (DS * v <= cap)."""
    with model:
        set_condition(model, media, cond, extra=extra)
        info = {}
        for (c, r), (cap, e) in caps.items():
            if c != cond:
                continue
            rx = model.reactions.get_by_id(r)
            if r == "CELLULASE_e0":
                rx.upper_bound = cap / 2.0
            elif r.startswith("CADEAC_"):
                ds = rx.notes.get("DS", 1.0) or 1.0
                rx.upper_bound = cap / ds
            else:
                rx.upper_bound = cap
            info[f"cap_{r}"] = round(cap, 4)
            info[f"expr_{r}"] = None if e is None else round(e, 3)
        sol = model.optimize()
        row = _row(model, sol, cond, "capacity", info)
        if sol.status == "optimal" and sol.objective_value > 1e-9:
            ps = pfba(model, fraction_of_optimum=1.0)
            prow = _row(model, ps, cond, "capacity+pFBA", info)
            prow["growth_h-1"] = row["growth_h-1"]
            row = prow
    return row


_GLOBAL_MAX = {}


def _global_max_linear(model, expr):
    """Max linear GPR value over every scored internal reaction and every condition column."""
    key = (id(model), len(model.reactions))
    if key not in _GLOBAL_MAX:
        mx = 0.0
        for _c, (_ex, col) in CONDITIONS.items():
            s = gx.internal_scored(model, gx.score_reactions(model, expr[col]))
            mx = max(mx, float((np.exp2(s) - 1.0).max()))
        _GLOBAL_MAX[key] = mx
    return _GLOBAL_MAX[key]


def run_eflux_layer(model, media, cond, expr, vmax, extra=None, norm="condition"):
    """E-Flux, linear scale. norm='condition': caps = vmax * w / max_w(this condition) (the
    expression deliverable's run_eflux). norm='global': caps = vmax * w / max_w(all conditions), so
    cap ratios between conditions equal expression ratios (one hugely induced gene in a condition
    no longer shrinks every other cap of that condition)."""
    _ex, col = CONDITIONS[cond]
    with model:
        set_condition(model, media, cond, extra=extra)
        scores = gx.score_reactions(model, expr[col])
        if norm == "global":
            s = gx.internal_scored(model, scores)
            local_max = float((np.exp2(s) - 1.0).max())
            vmax_eff = vmax * local_max / _global_max_linear(model, expr)
            res = gx.run_eflux(model, scores, vmax=vmax_eff, linear=True)
        else:
            res = gx.run_eflux(model, scores, vmax=vmax, linear=True)
    row = {"condition": cond, "layer": f"eflux_{norm}norm_vmax{vmax:g}", "status": res["status"],
           "growth_h-1": None if res.get("objective") is None else round(res["objective"], 6),
           "n_capped": res.get("n_capped"), "n_at_cap": res.get("n_at_cap")}
    f = res.get("fluxes")
    if f is not None:
        for rid in EXTRACELLULAR + REPORT_EX:
            if rid in f.index:
                row[rid] = round(float(f[rid]), 6)
        row["at_cap_extracellular"] = ";".join(r for r in res.get("at_cap_reactions", []) if r in EXTRACELLULAR)
        row["n_at_cap_total"] = len(res.get("at_cap_reactions", []))
        ac = [rid for rid in f.index if rid.startswith("CADEAC_")]
        row["acetyl_groups_released"] = round(float(sum(f[r] * model.reactions.get_by_id(r).notes.get("DS", 0) for r in ac)), 6)
    return row
