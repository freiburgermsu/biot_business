"""Read-only fetch of KBase objects used by the media step (no writes to KBase).

Caches raw JSON of: Media 251530/93/2, 251530/94/7 and FBAModels 255060/31/1, 255060/34/1
into ../kbase_cache/. The token is read from ~/.kbase/token and never printed.
Usage: ~/Documents/py_venv/bin/python fetch_kbase_fixtures.py
"""
import json
import os
import sys

import cobrakbase

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "..", "kbase_cache")
REFS = {
    "media_GlucoseMMAerobic_251530_93_2": "251530/93/2",
    "media_Glucose-anaerobic_251530_94_7": "251530/94/7",
    "fbamodel_Phch4_2_255060_31_1": "255060/31/1",
    "fbamodel_Caesom1_255060_34_1": "255060/34/1",
}


def main():
    os.makedirs(CACHE, exist_ok=True)
    with open(os.path.expanduser("~/.kbase/token")) as fh:
        token = fh.read().strip()
    kbase = cobrakbase.KBaseAPI(token)
    del token
    for name, ref in REFS.items():
        out = os.path.join(CACHE, name + ".json")
        if os.path.exists(out) and "--force" not in sys.argv:
            print("cached", out)
            continue
        res = kbase.get_objects2({"objects": [{"ref": ref}]})
        d = res["data"][0]
        with open(out, "w") as fh:
            json.dump({"info": d["info"], "data": d["data"]}, fh)
        print("fetched", ref, d["info"][1], d["info"][2], "->", out)


if __name__ == "__main__":
    main()
