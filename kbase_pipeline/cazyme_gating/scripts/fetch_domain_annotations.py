#!/usr/bin/env python
"""Fetch KBaseGeneFamilies.DomainAnnotation objects (READ-ONLY) and cache them as JSON.

Reads the KBase token from ~/.kbase/token inside cobrakbase.KBaseAPI (never printed).
Usage: ~/Documents/py_venv/bin/python scripts/fetch_domain_annotations.py
Outputs: cache/domain_<org>.json, cache/domain_<org>.info.json
"""
import json
import sys
from pathlib import Path

import cobrakbase

HERE = Path(__file__).resolve().parent.parent
CACHE = HERE / "cache"
REFS = {"Phchr4_2": "255060/27/1", "Caecom1": "255060/29/1"}


def main():
    CACHE.mkdir(exist_ok=True)
    kbase = cobrakbase.KBaseAPI()  # token read from ~/.kbase/token by the library
    for org, ref in REFS.items():
        out = CACHE / f"domain_{org}.json"
        if out.exists() and "--force" not in sys.argv:
            print(f"{org}: cached {out}")
            continue
        res = kbase.ws_client.get_objects2({"objects": [{"ref": ref}]})
        obj = res["data"][0]
        info = obj["info"]
        with open(CACHE / f"domain_{org}.info.json", "w") as fh:
            json.dump({"ref": ref, "info": info, "provenance": obj.get("provenance", [])}, fh, indent=1, default=str)
        with open(out, "w") as fh:
            json.dump(obj["data"], fh)
        print(f"{org}: {ref} type={info[2]} name={info[1]} saved {out}")


if __name__ == "__main__":
    main()
