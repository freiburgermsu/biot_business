"""Functional check of what narrative 276551 now holds: fetch each saved object back and reproduce the key numbers with
the saved Media objects. Read-only. usage: verify_saved.py > results/verify_saved.json"""
import json
import logging
import os
import sys

logging.disable(logging.WARNING)
HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(PIPE, "kbase_export"))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
import cobra  # noqa: E402
import validate_export as ve  # noqa: E402
import export_fbamodel as ex  # noqa: E402
import biot_model_tools as bt  # noqa: E402

WS = ws = None
THI = ("cpd00305", "cpd00056", "cpd00793", "cpd02654", "cpd02636", "s-1364", "s-1366", "s-1369")


def obj(ref):
    return ws.get_objects2({"objects": [{"ref": ref}]})["data"][0]


def media(ref):
    d = obj(ref)["data"]
    return {c["id"]: (-c["maxFlux"], -c["minFlux"]) for c in d["mediacompounds"]}


def model(ref, source):
    o = obj(ref)
    return ve.rebuild_cobra(o["data"], ex.load_source(source, "x")["info"])


def grow(m, md, bio="bio1", extra=None, obj_rxn=None):
    with m:
        for r in m.reactions:
            if r.id.startswith("EX_"):
                r.bounds = (0, 1000)
            elif r.id.startswith(("SK_", "DM_")):
                r.bounds = (0, 0)
            elif r.id.startswith("bio") and r.id != bio:
                r.bounds = (0, 0)
        if "SK_cpd11416_c0" in m.reactions:
            m.reactions.SK_cpd11416_c0.bounds = (0, 1000)
        for c, b in list(md.items()) + list((extra or {}).items()):
            if f"EX_{c}_e0" in m.reactions:
                m.reactions.get_by_id(f"EX_{c}_e0").bounds = b
        if obj_rxn:
            m.reactions.get_by_id(bio).bounds = (0, 0)
        m.objective = obj_rxn or bio
        v = m.slim_optimize(error_value=0.0)
    return 0.0 if v != v else round(float(v), 6)


def main():
    global ws
    ws = bt._kbase_api().ws_client
    PC = os.path.join(PIPE, "trackA_v2", "results", "full", "Phchr4_2_full.fbamodel.json")
    CC = os.path.join(PIPE, "trackA_v2", "results", "full", "Caecom1_full.fbamodel.json")
    out = {}
    ma, kd, atp = media("276551/32/2"), media("276551/49/2"), media("276551/29/1")
    an = media("276551/34/1")
    hem = dict(an, cpd00028=(-1.0, 1000.0))
    p = model("276551/42/3", PC)
    closed = {c: (0.0, 1000.0) for c in THI}
    out["Phchr4_2_pc_full_final@276551/42/3"] = {
        "reactions": len(p.reactions), "genes": len(p.genes),
        "growth_MaltExtract_aerobic@32/2": grow(p, ma),
        "growth_KirkDefined_aerobic@49/2": grow(p, kd),
        "growth_MaltExtract_aerobic_no_thiamine": grow(p, ma, extra=closed),
        "growth_KirkDefined_aerobic_no_thiamine": grow(p, kd, extra=closed),
        "ATP_per_glucose@ATP_glc_aerobic 29/1": grow(p, atp, obj_rxn="rxn00062_c0"),
        "r-14-hm_present": any(r.id.startswith("r__DASH__14__DASH__hm") for r in p.reactions),
        "v4_gene_links": {r: p.reactions.get_by_id(r).gene_reaction_rule
                          for r in ("rxn00224_c0", "rxn02063_c0", "rxn04680_c0", "rxn11683_c0")}}
    for ref, v in (("276551/50/1", "bio1_tetrahymanol_hemin"), ("276551/43/2", "bio1_nosterol_noheme"),
                   ("276551/44/2", "bio1_nosterol_hemin"), ("276551/45/2", "bio1_ergosterol_noheme"),
                   ("276551/46/2", "bio1_ergosterol_hemin")):
        c = model(ref, CC)
        md = dict(hem) if "hemin" in v else dict(an)
        if "ergosterol" in v:
            md["cpd01170"] = (-1.0, 1000.0)
        out[f"Caecom1_{v}@{ref}"] = {
            "reactions": len(c.reactions), "genes": len(c.genes), "growth_MaltExtract_anaerobic(+supplements)": grow(c, md),
            "ATP_per_glucose_anaerobic": grow(c, media("276551/30/1"), obj_rxn="rxn00062_c0"),
            "gene_1119_reactions": sorted(r.id for r in c.genes.get_by_id("gene_1119").reactions)}
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
