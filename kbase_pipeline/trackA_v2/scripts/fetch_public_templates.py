"""Fetch (no auth, public ws 25992 'jplfaria:narrative_1510597445008') the objects the release default_temp
branch reads: master_fungal_template_fix (all versions), FungalTemplate.genome 25992/104/6 proteome
(id + protein_translation, Genome feature order = GenomeProteomeComparison extractProteome), and the 13
per-organism source GEMs that build_fungal_model loads by name (latest version) for the source-GEM filter.
Usage: ~/Documents/py_venv/bin/python -I fetch_public_templates.py <out_dir>
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbws import ws_call  # noqa: E402

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
GEMS = ['iJL1454_KBase', 'iNX804_KBase', 'iCT646_KBase', 'iOD907_KBase', 'iJDZ836_KBase', 'iLC915_KBase',
        'iRL766_KBase', 'iAL1006_KBase', 'iSS884_KBase', 'iNL895_KBase', 'iWV1213_KBase', 'iWV1314_KBase',
        'iMM904_KBase']


def get(obj, fn, inc=None):
    p = os.path.join(out, fn)
    if os.path.exists(p):
        return
    o = dict(obj)
    if inc:
        o["included"] = inc
    d = ws_call("get_objects2", {"objects": [o]}, auth=False)["data"][0]
    json.dump(d, open(p, "w"))
    print("fetched", d["info"][6], d["info"][0], d["info"][4], d["info"][1], fn, flush=True)


get({"ref": "25992/245/2"}, "master_fungal_template_fix_25992_245_2.json")
get({"ref": "25992/245/1"}, "master_fungal_template_fix_25992_245_1.json")
get({"ref": "25992/104/6"}, "FungalTemplate_genome_25992_104_6_prot.json",
    ["/id", "/scientific_name", "/features/[*]/id", "/features/[*]/protein_translation"])
for g in GEMS:
    get({"workspace": "jplfaria:narrative_1510597445008", "name": g}, f"gem_{g}.json",
        ["/id", "/genome_ref", "/modelreactions/[*]/id", "/modelreactions/[*]/reaction_ref"])
feats = json.load(open(os.path.join(out, "FungalTemplate_genome_25992_104_6_prot.json")))["data"]["features"]
n = 0
with open(os.path.join(out, "FungalTemplate_25992_104_6.faa"), "w") as fh:
    for f in feats:
        s = (f.get("protein_translation") or "").strip()
        if s:
            fh.write(f">{f['id']}\n{s}\n")
            n += 1
print("template genome features", len(feats), "with protein", n)
