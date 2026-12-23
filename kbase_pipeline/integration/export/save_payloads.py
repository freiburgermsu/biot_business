"""Save prepared payloads into narrative 276551 and verify each by reading it back.

  ~/Documents/py_venv/bin/python -I save_payloads.py NAME=EXPECTED_LIVE_REF [...] [--execute]
EXPECTED_LIVE_REF = the ref the name must resolve to now (e.g. 276551/42/2) or 'new' (the name must not exist). Without
--execute nothing is written. Payloads: payloads/ (Phchr4_2, Media) or v2/payloads/ (Caecom1); md5 checked against the
manifest. Appends to save_results.json. The token is read by the repository's API helper and never printed.
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
import biot_model_tools as bt  # noqa: E402

WS = 276551


def find(name):
    for d in ("v2/payloads", "payloads") if name.startswith("Caecom1") else ("payloads",):
        man = {r["name"]: r for r in json.load(open(os.path.join(HERE, d, "payload_manifest.json")))}
        if name in man:
            b = open(os.path.join(HERE, d, f"{name}.save_objects.json"), "rb").read()
            assert hashlib.md5(b).hexdigest() == man[name]["payload_md5"], f"{name}: md5 differs from the manifest"
            assert man[name]["jsonschema_errors"] == 0, name
            return json.loads(b), man[name]
    raise SystemExit(f"no payload for {name}")


def live(ws, name):
    i = ws.get_object_info3({"objects": [{"ref": f"{WS}/{name}"}], "ignoreErrors": 1})["infos"][0]
    return None if i is None else f"{i[6]}/{i[0]}/{i[4]}"


def main():
    execute = "--execute" in sys.argv
    jobs = [a.split("=") for a in sys.argv[1:] if not a.startswith("--")]
    ws = bt._kbase_api().ws_client
    plan = []
    for name, expect in jobs:                     # check everything before the first write
        p, man = find(name)
        assert p["id"] == WS and len(p["objects"]) == 1 and p["objects"][0]["name"] == name
        now = live(ws, name)
        assert now == (None if expect == "new" else expect), f"{name}: live {now}, expected {expect}"
        plan.append((name, p, man, now))
        print("ready", name, "live:", now, "md5", man["payload_md5"], man["payload_bytes"], "bytes")
    if not execute:
        print("dry run: nothing written")
        return
    log = os.path.join(HERE, "save_results.json")
    for name, p, man, now in plan:
        i = ws.save_objects(p)[0]
        ref = f"{i[6]}/{i[0]}/{i[4]}"
        rec = {"name": name, "ref": ref, "type": i[2], "saved": i[3], "size": i[9], "payload_md5": man["payload_md5"]}
        rows = json.load(open(log)) + [rec]
        with open(log, "w") as fh:
            json.dump(rows, fh, indent=1)
        back = ws.get_objects2({"objects": [{"ref": ref}]})["data"][0]["data"]
        sent = p["objects"][0]["data"]
        same = json.dumps(back, sort_keys=True) == json.dumps(sent, sort_keys=True)
        print("saved", name, ref, "read-back identical:", same, "" if same else sorted(
            k for k in set(back) | set(sent) if json.dumps(back.get(k), sort_keys=True) != json.dumps(sent.get(k), sort_keys=True)))


if __name__ == "__main__":
    main()
