#!/usr/bin/env python
"""Read-only fetch of protein translations from the KBase Genome objects (no writes, no jobs).

Old genomes (255060/12/1 Phchr4_2, 255060/3/1 Caecom1) are the targets kb_hmmer HMMER_dbCAN_Search 1.9.1 searched
to produce REPO/CAZY_H100_hits.csv. New genomes (276551/7/1, 276551/10/1) are the genetic-code-1 re-imports.

Output (cache/, gitignored):
  kbase_translations_<ref>.faa          gene_N -> KBase protein_translation (trailing '*' kept as stored)
  kbase_translation_status.tsv          gene_N x {old,new}: has translation, identical to JGI (after stripping '*')
Usage: ~/Documents/py_venv/bin/python scripts/fetch_kbase_translations.py
"""
from __future__ import annotations

import gzip
import json
import os
import sys
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
REPO = Path("/home/freiburger/Documents/biot_business")
CACHE = HERE / "cache"
WS = "https://kbase.us/services/ws"
REFS = {"Phchr4_2": {"old": "255060/12/1", "new": "276551/7/1"},
        "Caecom1": {"old": "255060/3/1", "new": "276551/10/1"}}
GFF = {"Phchr4_2": REPO / "P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz",
       "Caecom1": REPO / "C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3"}
FAA = {"Phchr4_2": REPO / "P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_proteins_20210419.aa.fasta.gz",
       "Caecom1": REPO / "C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_proteins_20171213.aa.fasta.gz"}


def ws_call(method, params):
    token = open(os.path.expanduser("~/.kbase/token")).read().strip()
    req = urllib.request.Request(WS, data=json.dumps({"method": f"Workspace.{method}", "version": "1.1", "id": "1",
                                                      "params": [params]}).encode(), headers={"Authorization": token})
    r = json.load(urllib.request.urlopen(req, timeout=900))
    if "error" in r:
        raise RuntimeError(r["error"]["message"][:500])
    return r["result"][0]


def fetch(ref):
    p = CACHE / f"kbase_translations_{ref.replace('/', '_')}.json"
    if p.exists():
        return json.load(open(p))
    inc = ["/features/[*]/id", "/features/[*]/protein_translation", "/cdss/[*]/parent_gene", "/cdss/[*]/protein_translation"]
    d = ws_call("get_objects2", {"objects": [{"ref": ref, "included": inc}]})["data"][0]
    tr = {}
    for c in d["data"].get("cdss", []):
        if c.get("protein_translation"):
            tr.setdefault(c["parent_gene"], c["protein_translation"])
    feats = [f["id"] for f in d["data"].get("features", [])]
    for f in d["data"].get("features", []):
        if f.get("protein_translation") and f["id"] not in tr:
            tr[f["id"]] = f["protein_translation"]
    out = {"ref": f"{d['info'][6]}/{d['info'][0]}/{d['info'][4]}", "name": d["info"][1], "features": feats, "translations": tr}
    CACHE.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(p, "w"))
    return out


def opn(p):
    return gzip.open(p, "rt") if str(p).endswith(".gz") else open(p)


def jgi_by_gene(org):
    g2p = {}
    for line in opn(GFF[org]):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 9 or f[2] != "gene":
            continue
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        g2p[a["ID"]] = a.get("proteinId")
    seqs, cur = {}, None
    for line in opn(FAA[org]):
        if line.startswith(">"):
            cur = line[1:].split("|")[2]
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    seqs = {k: "".join(v).rstrip("*") for k, v in seqs.items()}
    return {g: seqs[p] for g, p in g2p.items() if p in seqs}


def main():
    rows, summ = [], {}
    for org, refs in REFS.items():
        jgi = jgi_by_gene(org)
        objs = {k: fetch(r) for k, r in refs.items()}
        for k, o in objs.items():
            with open(CACHE / f"kbase_translations_{o['ref'].replace('/', '_')}.faa", "w") as fh:
                for g in sorted(o["translations"], key=lambda x: int(x.split("_")[1])):
                    fh.write(f">{g}\n{o['translations'][g]}\n")
        s = {}
        for g in sorted(jgi, key=lambda x: int(x.split("_")[1])):
            r = {"org": org, "gene_id": g, "jgi_length": len(jgi[g])}
            for k, o in objs.items():
                t = o["translations"].get(g)
                r[f"{k}_ref"] = o["ref"]
                r[f"{k}_has_translation"] = "Y" if t else "N"
                r[f"{k}_identical_to_jgi"] = ("Y" if t.rstrip("*") == jgi[g] else "N") if t else ""
                r[f"{k}_trailing_stop"] = ("Y" if t.endswith("*") else "N") if t else ""
            rows.append(r)
        for k, o in objs.items():
            s[k] = {"ref": o["ref"], "n_features": len(o["features"]), "n_with_translation": len(o["translations"]),
                    "n_jgi_genes_without_translation": sum(1 for g in jgi if g not in o["translations"]),
                    "n_identical_to_jgi": sum(1 for g in jgi if o["translations"].get(g, "").rstrip("*") == jgi[g]),
                    "n_trailing_stop": sum(1 for t in o["translations"].values() if t.endswith("*"))}
        summ[org] = s
    import csv
    with open(CACHE / "kbase_translation_status.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    json.dump(summ, open(HERE / "intermediate" / "kbase_translation_summary.json", "w"), indent=1)
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    sys.exit(main())
