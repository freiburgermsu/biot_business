"""Smoke test: apply every built medium (cm.MEDIA, incl. the *_gapfill media) to BOTH fixture drafts
(255060/31/1 Phch4_2 and 255060/34/1 Caesom1) and check the EX bounds; check that each *_gapfill medium, applied to a
model, differs from its simulation medium only in the uptake bound of the CSV 'vitamin'-subcategory exchanges;
check the sign convention against the public KBase medium 251530/93/2 converted by cobrakbase itself.
Usage: python test_media_utils.py   (exit code 1 on any failure)"""
import json, logging, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
import check_media as cm
from media_utils import load_media, apply_media
from cobrakbase.core.kbasebiochem.media import Media

meta = json.load(open(os.path.join(cm.OUT, "media_build_meta.json")))
fails = 0
for tag, fn in sorted(cm.MODELS.items()):
    model, _ = cm.load_model(fn)
    ex_bounds = {}
    for m in cm.MEDIA:
        med = load_media(os.path.join(cm.OUT, m + ".json"))
        rep = apply_media(model, med)
        for cpd in rep["applied"]:
            r = model.reactions.get_by_id(f"EX_{cpd}_e0")
            v = med[cpd]
            ok = r.lower_bound == -v["max"] and r.upper_bound == -v["min"]
            fails += not ok
        others = [r for r in model.reactions if r.id.startswith("EX_") and r.id[3:-3] not in med]
        fails += sum(1 for r in others if r.bounds != (0.0, 1000.0))
        ex_bounds[m] = {r.id: r.bounds for r in model.reactions if r.id.startswith("EX_")}
        print(f"{tag} {m}: applied {len(rep['applied'])}, missing EX {rep['missing_exchange']}")
    # gapfill medium vs simulation medium, as applied to this model
    for gf, sim in sorted(cm.GAPFILL_PAIRS.items()):
        opened = set(meta["media"][gf]["opened"]["compounds"])
        diff = sorted(rid for rid in ex_bounds[sim] if ex_bounds[sim][rid] != ex_bounds[gf][rid])
        expected = sorted(f"EX_{c}_e0" for c in opened if f"EX_{c}_e0" in ex_bounds[sim])
        ok = diff == expected and all(ex_bounds[gf][rid][1] == ex_bounds[sim][rid][1] for rid in diff)
        fails += not ok
        print(f"{tag} {gf} vs {sim}: {len(diff)} EX bounds differ (expected {len(expected)} = CSV vitamin rows "
              f"with an EX_ in this model; only the uptake bound) -> {'OK' if ok else 'FAIL'}")
# sign convention cross-check with a real KBase medium
ref = json.load(open(os.path.join(cm.CACHE, cm.CFCMM_MEDIA["GlucoseMMAerobic_251530_93_2"])))["data"]
b = Media(ref).get_media_constraints()
print("251530/93/2 glucose (minFlux -0.1, maxFlux 1) -> cobra EX bounds", b["cpd00027_e0"])
assert b["cpd00027_e0"] == (-1, 0.1)
print("FAILURES:", fails)
sys.exit(1 if fails else 0)
