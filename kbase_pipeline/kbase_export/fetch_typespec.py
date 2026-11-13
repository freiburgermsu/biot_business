"""READ-ONLY: cache the KBaseFBA.FBAModel type information (Workspace.get_type_info) into cache/.

Nothing is saved to KBase. The token is read from ~/.kbase/token inside the API helper and is
never printed. Usage: ~/Documents/py_venv/bin/python fetch_typespec.py [--type KBaseFBA.FBAModel]
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "cache")
sys.path.insert(0, os.path.join(HERE, "..", "atp_harness"))


def fetch_type_info(type_string="KBaseFBA.FBAModel", force=False):
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"typeinfo_{type_string.replace('.', '_')}.json")
    if os.path.exists(path) and not force:
        with open(path) as fh:
            return json.load(fh)
    import biot_model_tools as bt
    api = bt._kbase_api()
    info = api.ws_client.get_type_info(type_string)   # read-only call
    with open(path, "w") as fh:
        json.dump(info, fh, indent=1, sort_keys=True)
    return info


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--type", default="KBaseFBA.FBAModel")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    ti = fetch_type_info(a.type, a.force)
    print(ti["type_def"], "| keys:", sorted(ti.keys()))
