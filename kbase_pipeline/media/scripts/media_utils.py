"""Apply a media JSON from build_media.py to a cobra model (e.g. a cobrakbase-loaded FBAModel).

JSON format: {cpd_id: {"min", "max", "conc_mM", "ex_lb", "ex_ub", "name"}}
  min/max      KBase minFlux/maxFlux (uptake positive) - same numbers as the KBase TSV
  ex_lb/ex_ub  cobra bounds for EX_<cpd>_e0 (uptake negative): ex_lb = -max, ex_ub = -min

apply_media() mirrors KBase FBA semantics (fba_tools: default_max_uptake 0, defaultMinDrainFlux -1000):
every EX_ reaction not in the medium gets lb = 0 (no uptake) and ub = excretion_ub (excretion allowed),
which is also the FSP237 atp_safe_expand.minimal_media() convention.

Example:
    from media_utils import load_media, apply_media
    rep = apply_media(model, load_media(".../out/ATP_glc_aerobic.json"))
    print(rep["missing_exchange"])   # media compounds with no EX_<cpd>_e0 in this model (silently ignored by KBase)
"""
import json


def load_media(path):
    with open(path) as fh:
        return json.load(fh)


def apply_media(model, media, compartment="e0", ex_prefix="EX_", close_others=True, excretion_ub=1000.0):
    applied, missing = [], []
    if close_others:
        for r in model.reactions:
            if r.id.startswith(ex_prefix):
                r.bounds = (0.0, excretion_ub)
    for cpd, v in media.items():
        rid = f"{ex_prefix}{cpd}_{compartment}"
        if rid in model.reactions:
            model.reactions.get_by_id(rid).bounds = (v["ex_lb"], v["ex_ub"])
            applied.append(cpd)
        else:
            missing.append(cpd)
    return {"applied": applied, "missing_exchange": missing}


def initial_concentrations(media):
    """{cpd_id: conc_mM} for dFBA initial conditions."""
    return {cpd: v["conc_mM"] for cpd, v in media.items()}
