"""SUPERSEDED (round 2): use cc_chain.py stage (c) / cc_gapfill.py. This round-1 script gapfills on the
SIMULATION medium, can re-open curated reactions (MSGapfill "reversed") and has no ATP-safe loop; kept
only to reproduce the round-1 G_* files. run_all.sh no longer calls it.

Local ModelSEEDpy gapfill of the C. churrovis hydrogenosome model (READ-ONLY w.r.t. KBase).

usage:
  ~/Documents/py_venv/bin/python gapfill_cc.py                      # both biomass variants
  ~/Documents/py_venv/bin/python gapfill_cc.py --variants bio1_nosterol

Gapfill pool: NewKBaseModelTemplates/Fungi 12998/5/7 (cached JSON) through modelseedpy MSGapfill,
on MaltExtract_anaerobic (pipeline/media/out). Blacklisted (never added, never re-opened):
  * every template reaction that contains O2 (cpd00007)          -> no O2-dependent steps
  * every template reaction with a respiratory quinone / cytochrome c
  * H+-coupled ATP synthases (ATP+ADP+Pi with H+ in two compartments)
  * the bacterial ETC ids of synthesis.md step 3 (rxn10122, rxn10806, rxn10042, rxn10113, rxn13726, rxn06108)
  * every reaction id blocked in S1 and every hydrogenosome-module id (so the gapfill cannot
    re-open or reverse the curated module / blocks)
After integration the CFCMM-convention ATP matrix is re-run (anaerobic glucose must stay <= 4,
no-carbon = 0) and the fermentation-product profile under growth is reported.
"""
import os
import sys
import json
import time
import argparse
import logging
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
warnings.filterwarnings("ignore")

import cobra  # noqa: E402
import pandas as pd  # noqa: E402
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402
import build_cc_model as bm  # noqa: E402

RES = bm.RES
TEMPLATE_JSON = os.path.join(hy.ROOT, "cache", "12998_5_7.json")
O2 = "cpd00007"
CYTC = {"cpd00109", "cpd00110"}
QUIN = set(bt.ETC_QUINONES) | {"cpd15499", "cpd15500", "cpd15352", "cpd15353", "cpd11451", "cpd15560", "cpd15561"}


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def _tpl_base(met_id):
    return met_id.rsplit("_", 1)[0]


def build_blacklist(tpl, model):
    rows, bl = [], set()
    for r in tpl.reactions:
        mets = {(_tpl_base(m.id), m.compartment if hasattr(m, "compartment") else m.id.rsplit("_", 1)[-1]): c
                for m, c in r.metabolites.items()}
        bases = {b for b, _ in mets}
        why = None
        if O2 in bases:
            why = "O2-dependent (contains O2)"
        elif bases & QUIN:
            why = "respiratory quinone"
        elif bases & CYTC:
            why = "cytochrome c"
        elif {"cpd00002", "cpd00008", "cpd00009"} <= bases and len({cmp for b, cmp in mets if b == "cpd00067"}) >= 2:
            why = "H+-coupled ATP synthase/ATPase"
        elif r.reference_id in bt.BACTERIAL_ETC_BASE:
            why = "bacterial ETC id (synthesis.md step 3)"
        if why:
            bl.add(r.reference_id)
            rows.append({"reaction": r.reference_id, "template_id": r.id, "reason": why, "name": r.name[:80]})
    # curated model ids: S1 blocks and the hydrogenosome module (never re-opened or reversed)
    for rx in model.reactions:
        if "hydrogenosome_block" in rx.notes or "hydrogenosome_role" in rx.notes:
            base = rx.id.rsplit("_", 1)[0]
            if base.startswith("rxn") and base not in bl:
                bl.add(base)
                rows.append({"reaction": base, "template_id": "", "reason": "curated in this module (blocked or module reaction)",
                             "name": rx.name[:80]})
    for b in bt.BACTERIAL_ETC_BASE:
        bl.add(b)
    return sorted(bl), rows


def prepare(model, target):
    """Close SK_/DM_ boundaries (except the biomass sink), set objective."""
    for r in model.boundary:
        if not r.id.startswith("EX_") and r.id != "SK_cpd11416_c0":
            r.bounds = (0, 0)
    for r in model.reactions:
        if r.id.startswith("bio") and r.id != target:
            r.bounds = (0, 0)
    model.objective = target


def integrate(model, gf, solution):
    rows = []
    for kind in ("new", "reversed"):
        for rid, d in solution.get(kind, {}).items():
            if rid not in model.reactions:
                src = gf.gfmodel.reactions.get_by_id(rid)
                rxn = src.copy()
                model.add_reactions([rxn])
                rxn = model.reactions.get_by_id(rid)
                rxn.bounds = (0, 0)
            rxn = model.reactions.get_by_id(rid)
            before = rxn.bounds
            if d == ">":
                rxn.upper_bound = 1000
            else:
                rxn.lower_bound = -1000
            rxn.notes["gapfill"] = f"{kind} {d} (MSGapfill, Fungi template 12998/5/7, MaltExtract_anaerobic)"
            rxn.notes.setdefault("gpr_status", "gapfilled_no_gene")
            rows.append({"reaction": rid, "kind": kind, "direction": d, "bounds_before": str(before),
                         "bounds_after": str(rxn.bounds), "name": rxn.name[:80],
                         "equation": rxn.build_reaction_string(use_metabolite_names=True)[:220]})
    return rows


def growth_profile(model, media, target, fractions=(1.0, 0.9)):
    """Max growth, then pFBA product exchanges and FVA of products at each fraction of max growth."""
    with model:
        bm.apply_growth_media(model, media)
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        mu = model.slim_optimize(error_value=float("nan"))
        out = {"biomass": target, "growth": mu}
        rows = []
        if mu == mu and mu > 1e-9:
            pf = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes
            pex = hy.product_exchanges(model)
            glc_eq = 0.0
            for r in model.boundary:
                v = pf[r.id]
                met = list(r.metabolites)[0]
                if v < -1e-9 and met.formula and "C" in met.elements and bt.base_id(met) not in ("cpd00011",):
                    glc_eq += -v * met.elements.get("C", 0) / 6.0
            for frac in fractions:
                fva = cobra.flux_analysis.flux_variability_analysis(model, list(pex.values()), fraction_of_optimum=frac)
                for name, rid in pex.items():
                    rows.append({"biomass": target, "growth": round(mu, 6), "fraction_of_max_growth": frac,
                                 "product": name, "exchange": rid, "pFBA_at_max": round(float(pf[rid]), 5),
                                 "pFBA_per_glc_eq_C_uptake": round(float(pf[rid]) / glc_eq, 4) if glc_eq else None,
                                 "FVA_min": round(float(fva.loc[rid, "minimum"]), 5),
                                 "FVA_max": round(float(fva.loc[rid, "maximum"]), 5)})
            out["organic_C_uptake_glc_eq"] = round(glc_eq, 5)
            out["uptakes"] = ";".join(f"{r.id}:{round(float(pf[r.id]), 4)}" for r in model.boundary if pf[r.id] < -1e-6)
            out["secretions"] = ";".join(f"{r.id}:{round(float(pf[r.id]), 4)}" for r in model.boundary if pf[r.id] > 1e-6)
    return out, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default=os.path.join(RES, "Caecom1_hydrogenosome.json"))
    ap.add_argument("--variants", nargs="+", default=["bio1_nosterol", "bio1_ergosterol"])
    ap.add_argument("--min-obj", type=float, default=0.01)
    a = ap.parse_args()
    from modelseedpy.core.mstemplate import MSTemplateBuilder
    from modelseedpy.core.msgapfill import MSGapfill
    from modelseedpy.core.msmedia import MSMedia

    tpl = MSTemplateBuilder.from_dict(json.load(open(TEMPLATE_JSON))["data"]).build()
    base_model = cobra.io.load_json_model(a.model)
    blacklist, bl_rows = build_blacklist(tpl, base_model)
    bt.write_tsv(bl_rows, os.path.join(RES, "G_gapfill_blacklist.tsv"))
    log(f"blacklist: {len(blacklist)} reaction ids")
    me = bm.load_media_bounds("MaltExtract_anaerobic")
    summary = []
    for target in a.variants:
        media = dict(me)
        mname = "MaltExtract_anaerobic"
        if target == "bio1_ergosterol":
            media["cpd01170"] = (-1.0, 1000)
            mname += "+ergosterol(supplement)"
        model = cobra.io.load_json_model(a.model)
        prepare(model, target)
        bm.apply_growth_media(model, media)
        g0 = model.slim_optimize(error_value=float("nan"))
        log(f"{target}: growth before gapfill {g0}")
        t0 = time.time()
        msmedia = MSMedia.from_dict({k: tuple(v) for k, v in media.items()})
        msmedia.id = msmedia.name = mname
        try:
            gf = MSGapfill(model, default_gapfill_templates=[tpl], blacklist=blacklist, default_target=target,
                           minimum_obj=a.min_obj, default_excretion=100, default_uptake=0)
            sol = gf.run_gapfilling(media=msmedia, target=target, minimum_obj=a.min_obj, binary_check=False, prefilter=False)
        except Exception as e:  # report, do not hide
            log(f"{target}: MSGapfill failed: {type(e).__name__}: {e}")
            summary.append({"biomass": target, "media": mname, "status": f"MSGapfill error: {type(e).__name__}: {str(e)[:200]}"})
            continue
        dt = time.time() - t0
        if not sol:
            log(f"{target}: no gapfill solution ({dt:.0f}s)")
            summary.append({"biomass": target, "media": mname, "status": "no_solution", "seconds": round(dt)})
            continue
        rows = integrate(model, gf, sol)
        for r in rows:
            r["biomass"] = target
        bt.write_tsv(rows, os.path.join(RES, f"G_{target}_gapfilled_reactions.tsv"))
        g1 = model.slim_optimize(error_value=float("nan"))
        log(f"{target}: {len(sol.get('new', {}))} new, {len(sol.get('reversed', {}))} reversed; growth {g1} ({dt:.0f}s)")
        # ATP-safety check on the gapfilled model
        mrows, _ = bm.matrix(model, f"gapfilled_{target}")
        bt.write_tsv(mrows, os.path.join(RES, f"G_{target}_atp_matrix.tsv"))
        prof, prow = growth_profile(model, media, target)
        bt.write_tsv(prow, os.path.join(RES, f"G_{target}_growth_product_profile.tsv"))
        cobra.io.save_json_model(model, os.path.join(RES, f"Caecom1_hydrogenosome_gapfilled_{target}.json"))
        summary.append({"biomass": target, "media": mname, "status": "solved", "seconds": round(dt),
                        "growth_before": g0, "growth_after": g1, "n_new": len(sol.get("new", {})),
                        "n_reversed": len(sol.get("reversed", {})),
                        **{f"ATP_{r['condition']}": r["ATP_per_carbon"] for r in mrows},
                        "organic_C_uptake_glc_eq": prof.get("organic_C_uptake_glc_eq"),
                        "uptakes_at_growth": prof.get("uptakes", ""),
                        "secretions_at_growth": prof.get("secretions", "")})
    bt.write_tsv(summary, os.path.join(RES, "G_gapfill_summary.tsv"))
    print(pd.DataFrame(summary).T.to_string())


if __name__ == "__main__":
    main()
