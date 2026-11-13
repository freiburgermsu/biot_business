#!/usr/bin/env python
"""Pfam-A GA-cutoff scan of the FULL JGI proteomes (every gene_N, read from the JGI protein FASTA).

Runs on poplar. HMMs: /kb/data/domainannotation/1.0.10.1/db/Pfam-A.hmm (Pfam 35.0, 19,632 models; the same file,
md5 eb895a2152c0e977cb6cf1fee27e3003, is shipped with DomainAnnotation 1.0.10, the release that produced the KBase
DomainAnnotation objects 255060/27/1 and 255060/29/1).
Search: pyhmmer.hmmsearch, bit_cutoffs='gathering' (per-model GA sequence + domain thresholds, = hmmsearch --cut_ga).
Output (per organism, under --out):
  pfam_domains_<org>.tsv.gz : one row per included domain (gene_id, pfam_acc, pfam_version, pfam_name, hmm_len,
                              seq_score, dom_score, i_evalue, env_from, env_to, hmm_from, hmm_to, hmm_cov) -- same
                              columns as cazyme_gating/intermediate/pfam_local_<org>.tsv
  pfam_run_<org>.json       : versions, counts, input sha256
Usage: python p01_pfam_scan.py --hmm <Pfam-A.hmm> --faa <org>.gene_N.faa --org <org> --out <dir> --cpus 32
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import time
from pathlib import Path

import pyhmmer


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
    ap.add_argument("--hmm", required=True)
    ap.add_argument("--faa", required=True)
    ap.add_argument("--org", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--cpus", type=int, default=32)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    alpha = pyhmmer.easel.Alphabet.amino()
    raw = read_faa(Path(a.faa))
    n_internal_stop = sum("*" in sq for _, sq in raw)
    # same convention as cazyme_gating/scripts/s00_pfam_local_scan.py: remove '*' characters
    dig = [pyhmmer.easel.TextSequence(name=n.encode(), sequence=sq.replace("*", "")).digitize(alpha) for n, sq in raw]
    block = pyhmmer.easel.DigitalSequenceBlock(alpha, dig)
    rows, n_models = [], 0
    with pyhmmer.plan7.HMMFile(a.hmm) as hf:
        def models():
            nonlocal n_models
            for h in hf:
                n_models += 1
                yield h
        for top in pyhmmer.hmmsearch(models(), block, cpus=a.cpus, bit_cutoffs="gathering"):
            q = top.query
            acc, name, M = s(q.accession), s(q.name), q.M
            for hit in top:
                if not hit.included:
                    continue
                gid = s(hit.name)
                for d in hit.domains:
                    if not d.included:
                        continue
                    al = d.alignment
                    rows.append((gid, acc.split(".")[0], acc, name, M, round(hit.score, 1), round(d.score, 1),
                                 d.i_evalue, d.env_from, d.env_to, al.hmm_from, al.hmm_to,
                                 round((al.hmm_to - al.hmm_from + 1) / M, 2)))
    rows.sort(key=lambda r: (int(r[0].split("_")[1]) if r[0].split("_")[-1].isdigit() else 0, r[0], r[8], r[1]))
    cols = ["gene_id", "pfam_acc", "pfam_version", "pfam_name", "hmm_len", "seq_score", "dom_score", "i_evalue",
            "env_from", "env_to", "hmm_from", "hmm_to", "hmm_cov"]
    with gzip.open(out / f"pfam_domains_{a.org}.tsv.gz", "wt", compresslevel=6) as fh:
        fh.write(f"# {a.org}: pyhmmer {pyhmmer.__version__} hmmsearch --cut_ga, {n_models} Pfam models ({a.hmm}), "
                 f"{len(dig)} proteins ({a.faa})\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{x:.3g}" if i == 7 else str(x) for i, x in enumerate(r)) + "\n")
    info = {"org": a.org, "pyhmmer": pyhmmer.__version__, "hmm_file": a.hmm, "n_models": n_models,
            "faa": a.faa, "faa_sha256": sha256(Path(a.faa)), "n_proteins": len(dig),
            "n_proteins_with_internal_stop": n_internal_stop, "n_domain_rows": len(rows),
            "n_genes_with_domain": len({r[0] for r in rows}), "n_distinct_pfam": len({r[1] for r in rows}),
            "cpus": a.cpus, "seconds": round(time.time() - t0, 1)}
    json.dump(info, open(out / f"pfam_run_{a.org}.json", "w"), indent=1)
    print(json.dumps(info))


if __name__ == "__main__":
    main()
