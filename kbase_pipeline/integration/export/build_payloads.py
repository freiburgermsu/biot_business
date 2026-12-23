"""Workspace.save_objects payload files for narrative 276551 (ws id 276551). NOTHING IS SAVED HERE.

  ~/Documents/py_venv/bin/python -I build_payloads.py [--only NAME[,NAME...]]
  (v2, 2026-11-20: --only rewrites only the named payloads; the other rows of payloads/payload_manifest.json are kept)
Run after build_exports.py, build_media.py, validate_exports.py (both orgs) and kbase_readonly_checks.py.
One payload per object: payloads/<name>.save_objects.json =
  {"id": 276551, "objects": [{"type": <versioned type>, "name": <name>, "data": <dict>, "meta": {...},
                              "provenance": [{...}]}]}
Each payload's data is re-validated here with jsonschema (Draft4) against the cached Workspace.get_type_info
schema; object names are checked against the current ws 276551 listing (checks/kbase_readonly_checks.json).
Writes payloads/payload_manifest.json (name, type, bytes, md5, validation file) used by SAVE_PLAN.md.
"""
import hashlib
import json
import os
import re

import jsonschema

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
CACHE = os.path.join(PIPE, "kbase_export", "cache")
WS_ID = 276551
GIT_HEAD = os.environ.get("BIOT_GIT_HEAD", "2f1247e (+ uncommitted v4 working tree of branch media-profile-id-fixes)")
NAME_RE = re.compile(r"^[A-Za-z0-9_.|\-]+$")


def md5b(b):
    return hashlib.md5(b).hexdigest()


def schema(t):
    with open(os.path.join(CACHE, f"typeinfo_{t.replace('.', '_')}.json")) as fh:
        ti = json.load(fh)
    return ti["type_def"], json.loads(ti["json_schema"])


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="comma-separated object names; default: every object")
    only = {x for x in ap.parse_args().only.split(",") if x}
    os.makedirs(os.path.join(HERE, "payloads"), exist_ok=True)
    with open(os.path.join(HERE, "checks", "kbase_readonly_checks.json")) as fh:
        ro = json.load(fh)
    existing = {o["name"]: o for o in ro["ws_276551_objects"]}
    fm_type, fm_schema = schema("KBaseFBA.FBAModel")
    md_type, md_schema = schema("KBaseBiochem.Media")
    objs = []
    with open(os.path.join(HERE, "out", "build_manifest.json")) as fh:
        for j in json.load(fh):
            with open(os.path.join(PIPE, j["export"])) as fx:
                data = json.load(fx)
            with open(os.path.join(HERE, "results", f"{j['name']}_validation.json")) as fv:
                val = json.load(fv)
            variant = j["name"].replace("Caecom1_cc_full_final_", "") if j["org"] == "Caecom1" else ""
            meta = {"organism": j["org"], "genome_ref": j["genome_ref"], "template_ref": j["template_ref"],
                    "curated_input_md5": j["curated_input_md5"], "source_draft": j["source"],
                    "removed_zero_bound_reactions": str(j["removed_reactions"]),
                    "local_validation": "PASS" if val["PASS"] else "FAIL",
                    "biomass_objective": "bio1" + (f" (= C2 variant {variant})" if variant else "")}
            desc = (f"{j['name']}: integration-round final model ({'pc_full v4 (v3 + thiamine mis-mapping r-14-hm blocked, so thiamine is required; 4 KEGG-reaction gene links; 2026-12-23)' if j['org'] == 'Phchr4_2' else 'cc_full final, C2 variant ' + variant}) "
                    "exported by kbase_pipeline/kbase_export/export_fbamodel.py from the cobra model onto the Track A v2 "
                    "full-gene draft record; curated directions, (0,0) reactions removed (sidecar), template pinned to "
                    "12998/5/7. Validated locally by round trip (cobrakbase) with identical ATP matrix and growth.")
            objs.append({"kind": "FBAModel", "type": fm_type, "name": j["name"], "data": data, "meta": meta,
                         "provenance": [{"description": desc[:1000], "script": "kbase_pipeline/kbase_export/export_fbamodel.py",
                                         "script_ver": GIT_HEAD, "input_ws_objects": [j["genome_ref"], j["template_ref"]],
                                         "script_command_line": "integration/export/build_exports.py"}],
                         "validation": f"integration/export/results/{j['name']}_validation.json"})
    with open(os.path.join(HERE, "media", "media_manifest.json")) as fh:
        for m in json.load(fh):
            with open(os.path.join(PIPE, m["media_json"])) as fx:
                data = json.load(fx)
            meta = {"use": m["use"], "n_compounds": str(m["n_compounds"]),
                    "flux_convention": "maxFlux = max uptake; minFlux = -(max excretion)"}
            if m.get("supplements"):
                meta["supplements"] = json.dumps(m["supplements"], sort_keys=True)
            objs.append({"kind": "Media", "type": md_type, "name": m["name"], "data": data, "meta": meta,
                         "provenance": [{"description": f"{m['name']}: {m['use']} medium (kbase_pipeline/media; "
                                                        "integration/export/build_media.py). Equivalent staging TSV: "
                                                        f"{m['staging_tsv']}",
                                         "script": "kbase_pipeline/integration/export/build_media.py",
                                         "script_ver": GIT_HEAD, "input_ws_objects": ["489/6/15"]}],
                         "validation": "integration/export/media/media_manifest.json"})
    manifest = []
    order = {o["name"]: i for i, o in enumerate(objs)}
    if only:
        objs = [o for o in objs if o["name"] in only]
        missing = only - {o["name"] for o in objs}
        assert not missing, f"unknown object names {sorted(missing)}"
        with open(os.path.join(HERE, "payloads", "payload_manifest.json")) as fh:
            manifest = [r for r in json.load(fh) if r["name"] not in only]
    for o in objs:
        sch = fm_schema if o["kind"] == "FBAModel" else md_schema
        errs = list(jsonschema.Draft4Validator(sch).iter_errors(o["data"]))
        assert o["data"]["id"] == o["name"], o["name"]
        assert NAME_RE.match(o["name"]) and not o["name"].isdigit(), o["name"]
        assert all(isinstance(v, str) for v in o["meta"].values())
        payload = {"id": WS_ID, "objects": [{"type": o["type"], "name": o["name"], "data": o["data"],
                                             "meta": o["meta"], "provenance": o["provenance"]}]}
        b = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()
        path = os.path.join(HERE, "payloads", f"{o['name']}.save_objects.json")
        with open(path, "wb") as fh:
            fh.write(b)
        manifest.append({"name": o["name"], "kind": o["kind"], "type": o["type"],
                         "payload": os.path.relpath(path, PIPE), "payload_bytes": len(b), "payload_md5": md5b(b),
                         "data_bytes": len(json.dumps(o["data"], sort_keys=True, separators=(",", ":")).encode()),
                         "jsonschema_errors": len(errs), "meta_bytes": len(json.dumps(o["meta"])),
                         "name_exists_in_ws_276551": o["name"] in existing,
                         "validation": o["validation"]})
        print(manifest[-1]["name"], manifest[-1]["type"], manifest[-1]["payload_bytes"], "schema_errors",
              len(errs), "exists" if o["name"] in existing else "new")
    manifest.sort(key=lambda r: order.get(r["name"], len(order)))
    with open(os.path.join(HERE, "payloads", "payload_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
