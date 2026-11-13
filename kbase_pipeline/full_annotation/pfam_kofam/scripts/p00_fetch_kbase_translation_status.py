#!/usr/bin/env python
"""Per-gene KBase protein-translation status for the old (255060) and new (276551) genome objects.

READ-ONLY Workspace get_objects2 (same call pattern as kbase_pipeline/qc_genome.py). Nothing is written to KBase.
The DomainAnnotation objects 255060/27/1 and 255060/29/1 were computed on the OLD imports 255060/12/1 (Phchr4_2)
and 255060/3/1 (Caecom1), so the 'old' status defines which genes the KBase annotation could see.

Output: intermediate/kbase_translation_status_<org>.tsv  (gene_id, old_translated, new_translated)
Usage : ~/Documents/py_venv/bin/python -I scripts/p00_fetch_kbase_translation_status.py
"""
from __future__ import annotations

import json
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
WS = "https://kbase.us/services/ws"
REFS = {"Phchr4_2": {"old": "255060/12/1", "new": "276551/7/1"},
        "Caecom1": {"old": "255060/3/1", "new": "276551/10/1"}}


def ws_call(method, params, token):
    req = urllib.request.Request(
        WS, data=json.dumps({"method": f"Workspace.{method}", "version": "1.1", "id": "1", "params": [params]}).encode(),
        headers={"Authorization": token})
    r = json.load(urllib.request.urlopen(req, timeout=900))
    if "error" in r:
        raise RuntimeError(r["error"]["message"][:500])
    return r["result"][0]


def translated_genes(ref, token):
    inc = ["/features/[*]/id", "/features/[*]/protein_translation",
           "/cdss/[*]/parent_gene", "/cdss/[*]/protein_translation"]
    d = ws_call("get_objects2", {"objects": [{"ref": ref, "included": inc}]}, token)["data"][0]
    g = d["data"]
    all_genes = {f["id"] for f in g.get("features", [])}
    tr = {c["parent_gene"] for c in g.get("cdss", []) if (c.get("protein_translation") or "").rstrip("*")}
    tr |= {f["id"] for f in g.get("features", []) if (f.get("protein_translation") or "").rstrip("*")}
    info = d["info"]
    return all_genes, tr, f"{info[6]}/{info[0]}/{info[4]}"


def main():
    token = open(os.path.expanduser("~/.kbase/token")).read().strip()
    out = HERE / "intermediate"
    out.mkdir(exist_ok=True)
    summary = {}
    for org, refs in REFS.items():
        status, s = {}, {}
        for k, ref in refs.items():
            genes, tr, resolved = translated_genes(ref, token)
            status[k] = (genes, tr)
            s[k] = {"ref": resolved, "n_features": len(genes), "n_translated": len(tr & genes),
                    "n_untranslated": len(genes - tr)}
        genes = status["old"][0] | status["new"][0]
        key = lambda x: int(x.split("_")[1]) if x.startswith("gene_") and x.split("_")[1].isdigit() else 10 ** 9  # noqa: E731
        with open(out / f"kbase_translation_status_{org}.tsv", "w") as fh:
            fh.write(f"# {org}: KBase protein_translation present per gene. old={refs['old']} (DomainAnnotation input), new={refs['new']}\n")
            fh.write("gene_id\told_translated\tnew_translated\n")
            for gid in sorted(genes, key=key):
                fh.write(f"{gid}\t{int(gid in status['old'][1])}\t{int(gid in status['new'][1])}\n")
        old_u, new_u = status["old"][0] - status["old"][1], status["new"][0] - status["new"][1]
        s["untranslated_both"] = len(old_u & new_u)
        s["untranslated_old_only"] = len(old_u - new_u)
        s["untranslated_new_only"] = len(new_u - old_u)
        summary[org] = s
        print(org, json.dumps(s))
    json.dump(summary, open(out / "kbase_translation_status_summary.json", "w"), indent=1)


if __name__ == "__main__":
    sys.exit(main())
