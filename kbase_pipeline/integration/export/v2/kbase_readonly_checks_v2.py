"""v2: copy of ../kbase_readonly_checks.py (git 8d47abc) writing v2/checks/kbase_readonly_checks.json; type info
read from kbase_export/cache (force=False: the shared cache is not rewritten); object info and the ws listing are
refreshed (read-only).
READ-ONLY KBase checks for the export of the integration-round models (no save, no job; token never printed).

  ~/Documents/py_venv/bin/python -I kbase_readonly_checks.py
Writes checks/kbase_readonly_checks.json and caches type info in kbase_export/cache/ (refetched with force=True):
  * Workspace.get_type_info for KBaseFBA.FBAModel and KBaseBiochem.Media (current released versions)
  * get_object_info3 for the genome / template / biochemistry refs used by the exports
  * list_objects on ws 276551 (names + types) for name-collision checks in SAVE_PLAN.md
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(PIPE, "kbase_export"))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
from fetch_typespec import fetch_type_info  # noqa: E402
import biot_model_tools as bt  # noqa: E402

REFS = ["276551/7/1", "276551/10/1", "NewKBaseModelTemplates/Fungi", "12998/5/7", "489/6/15", "489/6/5",
        "kbase/default"]


def main():
    out = {"type_info": {}, "object_info": {}, "ws_276551_objects": []}
    for t in ("KBaseFBA.FBAModel", "KBaseBiochem.Media", "KBaseFeatureValues.ExpressionMatrix"):
        ti = fetch_type_info(t, force=False)
        out["type_info"][t] = {"type_def": ti["type_def"], "description_head": (ti.get("description") or "")[:200],
                               "n_json_schema_chars": len(ti["json_schema"])}
    api = bt._kbase_api()
    ws = api.ws_client
    for ref in REFS:
        try:
            info = ws.get_object_info3({"objects": [{"ref": ref}]})["infos"][0]
            out["object_info"][ref] = {"resolved": f"{info[6]}/{info[0]}/{info[4]}", "name": info[1], "type": info[2],
                                       "size_bytes": info[9], "save_date": info[3]}
        except Exception as e:  # noqa: BLE001
            out["object_info"][ref] = {"error": str(e)[:300]}
    min_id = 1
    while True:
        batch = ws.list_objects({"ids": [276551], "minObjectID": min_id, "limit": 5000})
        out["ws_276551_objects"] += [{"ref": f"{i[6]}/{i[0]}/{i[4]}", "name": i[1], "type": i[2], "size": i[9]}
                                     for i in batch]
        if len(batch) < 5000:
            break
        min_id = max(i[0] for i in batch) + 1
    out["ws_276551_objects"].sort(key=lambda x: x["name"])
    wi = ws.get_workspace_info({"id": 276551})
    out["ws_276551_info"] = {"name": wi[1], "owner": wi[2], "n_objects": wi[4], "user_permission": wi[5],
                             "global_read": wi[6]}
    os.makedirs(os.path.join(HERE, "checks"), exist_ok=True)
    with open(os.path.join(HERE, "checks", "kbase_readonly_checks.json"), "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print(json.dumps({k: v for k, v in out.items() if k != "ws_276551_objects"}, indent=1, sort_keys=True))
    print("ws 276551 objects:", len(out["ws_276551_objects"]))
    for o in out["ws_276551_objects"]:
        print(" ", o["ref"], o["name"], o["type"], o["size"])


if __name__ == "__main__":
    main()
