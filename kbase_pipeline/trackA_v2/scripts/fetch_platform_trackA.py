"""Read-only fetch of the KBase platform Track A (kb_fungalmodeling release 8e62fff, default_temp) objects
for Phchr4_2 (and Caecom1 when it exists), with provenance. No writes, no jobs. Token never printed.
Usage: ~/Documents/py_venv/bin/python -I fetch_platform_trackA.py <out_dir>
"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbws import ws_call  # noqa: E402

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
infos = ws_call("list_objects", {"ids": [276551], "showHidden": 1, "showAllVersions": 1})
json.dump(sorted(infos, key=lambda x: (x[0], x[4])), open(os.path.join(out, "ws276551_list.json"), "w"), indent=0)
want = [("276551/12/1", "proteinComp_276551_12_1.json"), ("276551/13/1", "draft_276551_13_1.json"),
        ("276551/15/1", "trackA_276551_15_1.json"), ("276551/16/1", "report_276551_16_1.json"),
        ("276551/17/1", "report_276551_17_1.json"), ("276551/14/1", "report_276551_14_1.json")]
names = {o[1]: f"276551/{o[0]}/{o[4]}" for o in infos}
for nm in ("Caecom1_draft_defaulttemp", "Caecom1_draftModel", "proteinCompCaecom1"):
    for o in infos:
        if o[1] == nm:
            want.append((f"276551/{o[0]}/{o[4]}", f"{nm}_276551_{o[0]}_{o[4]}.json"))
for ref, fn in want:
    p = os.path.join(out, fn)
    if os.path.exists(p):
        continue
    d = ws_call("get_objects2", {"objects": [{"ref": ref}]})["data"][0]
    json.dump(d, open(p, "w"))
    print("fetched", ref, fn, d["info"][2], d["info"][3])
# provenance summary
prov = {}
for ref, fn in want:
    d = json.load(open(os.path.join(out, fn)))
    prov[ref] = {"info": d["info"], "provenance": d.get("provenance"), "created": d.get("created"),
                 "creator": d.get("creator"), "refs": d.get("refs"), "path": d.get("path")}
json.dump(prov, open(os.path.join(out, "provenance_trackA.json"), "w"), indent=1)
