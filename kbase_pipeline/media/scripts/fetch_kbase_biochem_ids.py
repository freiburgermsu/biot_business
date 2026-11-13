"""Read-only: fetch only compound id/name/formula of the KBase default Biochemistry (ws 489, obj 6) so the
media compound IDs can be checked against what fba_tools' searchForCompound resolves (unknown IDs are
silently given compound_ref .../cpd00000 by func_import_media). Writes ../kbase_cache/biochem_489_6_<ver>_ids.json.
Usage: ~/Documents/py_venv/bin/python fetch_kbase_biochem_ids.py"""
import json, os, sys
import cobrakbase
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "kbase_cache")
with open(os.path.expanduser("~/.kbase/token")) as fh:
    kbase = cobrakbase.KBaseAPI(fh.read().strip())
for ref in ["489/6", "489/6/5"]:
    res = kbase.get_objects2({"objects": [{"ref": ref, "included": ["/compounds/[*]/id", "/compounds/[*]/name",
                                                                     "/compounds/[*]/formula"]}]})
    d = res["data"][0]
    info = d["info"]
    out = os.path.join(CACHE, f"biochem_{info[6]}_{info[0]}_{info[4]}_ids.json")
    with open(out, "w") as fh:
        json.dump({"info": info, "compounds": d["data"]["compounds"]}, fh)
    print(ref, "->", f"{info[6]}/{info[0]}/{info[4]}", info[1], info[2], len(d["data"]["compounds"]), "compounds ->", out)
