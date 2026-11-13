#!/usr/bin/env python
"""KOfam assignment of the FULL JGI proteomes with KOfam adaptive thresholds (KofamScan rules), via pyhmmer.

Runs on poplar. Profiles: /kb/data/kb_kofam/2025-11-03/profiles/2025-11-03/K*.hmm (all profiles, prokaryote +
eukaryote; NOT restricted to eukaryote.hal), ko_list: /kb/data/kb_kofam/2025-11-03/profiles/2025-11-03.txt.
Rules (KofamScan 1.3 defaults, checked against takaram/kofam_scan lib/kofam_scan/{executor.rb, result/parser.rb,
result/with_evalue_threshold/hit.rb}): each KO profile is searched against the proteome (hmmsearch -T 0, Z = proteome
size = hmmsearch default). For each hit KofamScan uses, by score_type,
  score_type == 'full'   : full-sequence score (tblout col 6) and full-sequence E-value (col 5)
  score_type == 'domain' : best 1-domain score  (tblout col 9) and best 1-domain E-value  (col 8; = pyhmmer
                           best_domain.i_evalue, verified against TopHits.write(format='targets'))
and a hit is ASSIGNED ('*') when that E-value <= 0.01 AND that score >= threshold.
KOs whose threshold is '-' are never assigned (their hits are kept in the hit table with assigned=0).
A hit is written to the table when its full-sequence E <= 0.01 or (domain-type KO) its best-domain E <= 0.01.
Verification fix (2026-11-13): the first version tested only the full-sequence E-value; for domain-type KOs it now
tests the best-domain E-value as KofamScan does. Column assigned_fullE_rule keeps the old flag for comparison.
Output (under --out):
  kofam_hits_<org>.tsv.gz : every reported hit (gene_id, ko, threshold, score_type, full_score, best_dom_score,
                            evalue [full-sequence], used_score, assigned, in_eukaryote_hal, best_dom_evalue,
                            assigned_fullE_rule)
  kofam_run_<org>.json
Usage: python p03_kofam_scan.py --profiles <dir> --ko-list <txt> --faa <faa> --org <org> --out <dir> --cpus 32
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from pathlib import Path

import pyhmmer

EVALUE = 0.01


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_faa(path: Path):
    seqs, name, buf = [], None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if name:
        seqs.append((name, "".join(buf)))
    return seqs


def s(x):
    return x.decode() if isinstance(x, bytes) else x


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--profiles", required=True)
    ap.add_argument("--ko-list", required=True)
    ap.add_argument("--faa", required=True)
    ap.add_argument("--org", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cpus", type=int, default=32)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ko = {}
    with open(a.ko_list) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = dict(zip(hdr, line.rstrip("\n").split("\t")))
            ko[f["knum"]] = f
    prof = Path(a.profiles)
    euk = {x.strip().replace(".hmm", "") for x in open(prof / "eukaryote.hal") if x.strip()}
    files = sorted(prof.glob("K*.hmm"))
    alpha = pyhmmer.easel.Alphabet.amino()
    raw = read_faa(Path(a.faa))
    dig = [pyhmmer.easel.TextSequence(name=n.encode(), sequence=sq.replace("*", "")).digitize(alpha) for n, sq in raw]
    block = pyhmmer.easel.DigitalSequenceBlock(alpha, dig)
    n_models = 0
    missing_in_list = []

    def models():
        nonlocal n_models
        for p in files:
            with pyhmmer.plan7.HMMFile(p) as hf:
                for h in hf:
                    n_models += 1
                    yield h

    rows = []
    for top in pyhmmer.hmmsearch(models(), block, cpus=a.cpus, T=0, Z=len(dig)):  # KofamScan: hmmsearch -T 0
        k = s(top.query.name)
        meta = ko.get(k)
        if meta is None:
            missing_in_list.append(k)
            meta = {"threshold": "-", "score_type": "-"}
        thr, st = meta["threshold"], meta["score_type"]
        for hit in top:
            full, dom = hit.score, hit.best_domain.score
            dom_e = hit.best_domain.i_evalue  # = tblout 'best 1 domain' E-value (Z-scaled)
            used, used_e = (dom, dom_e) if st == "domain" else (full, hit.evalue)
            if hit.evalue > EVALUE and used_e > EVALUE:
                continue
            assigned = int(thr != "-" and used_e <= EVALUE and used >= float(thr))
            assigned_old = int(thr != "-" and hit.evalue <= EVALUE and used >= float(thr))
            rows.append((s(hit.name), k, thr, st, round(full, 1), round(dom, 1), hit.evalue, round(used, 1), assigned,
                         int(k in euk), dom_e, assigned_old))
    rows.sort(key=lambda r: (int(r[0].split("_")[1]) if r[0].split("_")[-1].isdigit() else 0, r[0], -r[8], -r[7], r[1]))
    cols = ["gene_id", "ko", "threshold", "score_type", "full_score", "best_dom_score", "evalue", "used_score",
            "assigned", "in_eukaryote_hal", "best_dom_evalue", "assigned_fullE_rule"]
    with gzip.open(out / f"kofam_hits_{a.org}.tsv.gz", "wt", compresslevel=6) as fh:
        fh.write(f"# {a.org}: pyhmmer {pyhmmer.__version__} hmmsearch, {n_models} KOfam profiles ({a.profiles}), "
                 f"-T 0, Z={len(dig)}; rows: full E<={EVALUE} or (domain-type) best-domain E<={EVALUE}; "
                 f"assigned = KofamScan rule (score_type E-value <= {EVALUE} and score >= threshold)\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{x:.3g}" if i in (6, 10) else str(x) for i, x in enumerate(r)) + "\n")
    assigned = [r for r in rows if r[8]]
    info = {"org": a.org, "pyhmmer": pyhmmer.__version__, "profiles": a.profiles, "ko_list": a.ko_list,
            "ko_list_sha256": sha256(Path(a.ko_list)), "n_profiles_searched": n_models, "n_ko_list": len(ko),
            "n_ko_list_no_threshold": sum(v["threshold"] == "-" for v in ko.values()),
            "profiles_missing_from_ko_list": missing_in_list, "faa": a.faa, "faa_sha256": sha256(Path(a.faa)),
            "n_proteins": len(dig), "evalue_report": EVALUE, "n_hits_reported": len(rows),
            "n_assignments": len(assigned), "n_assignments_fullE_rule": sum(r[11] for r in rows), "n_genes_assigned": len({r[0] for r in assigned}),
            "n_kos_assigned": len({r[1] for r in assigned}), "cpus": a.cpus, "seconds": round(time.time() - t0, 1)}
    json.dump(info, open(out / f"kofam_run_{a.org}.json", "w"), indent=1)
    print(json.dumps({k: v for k, v in info.items() if k != "profiles_missing_from_ko_list"}))


if __name__ == "__main__":
    main()
