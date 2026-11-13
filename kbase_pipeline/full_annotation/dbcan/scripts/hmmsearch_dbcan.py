#!/usr/bin/env python
"""hmmsearch of dbCAN HMMdb V10 against protein FASTA targets with pyhmmer, mimicking kb_hmmer HMMER_dbCAN_Search 1.9.1.

kb_hmmer command (per HMM, from the HMMER_output_TAB/*.hitout.txt headers):
    hmmsearch --domtblout <out> --noali --notextw --domE 1e-15 <one.hmm> <genome.fasta>
pyhmmer equivalent: pyhmmer.hmmsearch(hmms, seqs, domE=1e-15) with default E (10) and default Z / domZ
(Z = number of target sequences, which is what hmmsearch uses; each query HMM is scored independently, so one run
over all 692 HMMs gives exactly the per-HMM results of 692 separate runs).

Usage (poplar):
  python hmmsearch_dbcan.py --hmm dbCAN-HMMdb-V10.txt --cpus 24 --out <dir> LABEL=TAG=FASTA [LABEL=TAG=FASTA ...]
  TAG is written to the KBaseObj column (e.g. [Phchr4_2]) so the output has the schema of REPO/CAZY_H100_hits.csv.
Outputs per LABEL: <LABEL>.domtblout (HMMER tabular domain output, header from pyhmmer) and
                   <LABEL>.hits.csv (first 22 domtblout columns + KBaseObj, CAZY_H100_hits.csv header),
                   run_manifest_<LABEL>.json (versions, Z, sha256 of inputs, row counts).
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import platform
import time
from pathlib import Path

import pyhmmer
from pyhmmer.easel import Alphabet, SequenceFile
from pyhmmer.plan7 import HMMFile

HEADER = ["target", "accession", "tlen", "query", "accession", "qlen", "E-value", "score", "bias", "#", "of",
          "c-Evalue", "i-Evalue", "score", "bias", "from", "to", "from", "to", "from", "to", "acc", "KBaseObj"]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hmm", required=True)
    ap.add_argument("--cpus", type=int, default=16)
    ap.add_argument("--domE", type=float, default=1e-15)
    ap.add_argument("--out", required=True)
    ap.add_argument("targets", nargs="+")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    alpha = Alphabet.amino()
    with HMMFile(a.hmm) as hf:
        hmms = list(hf)
    hmm_names = [h.name.decode() if isinstance(h.name, bytes) else h.name for h in hmms]
    (out / "hmm_names.txt").write_text("\n".join(hmm_names) + "\n")
    for spec in a.targets:
        label, tag, fasta = spec.split("=", 2)
        with SequenceFile(fasta, digital=True, alphabet=alpha) as sf:
            seqs = sf.read_block()
        n_internal_stop = 0
        t0 = time.time()
        buf = io.BytesIO()
        first = True
        for hits in pyhmmer.hmmsearch(hmms, seqs, cpus=a.cpus, domE=a.domE):
            hits.write(buf, format="domains", header=first)
            first = False
        dom = buf.getvalue().decode()
        (out / f"{label}.domtblout").write_text(dom)
        rows = []
        for line in dom.splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split(None, 22)
            rows.append(f[:22] + [tag])
        # deterministic order: target, query, domain index
        rows.sort(key=lambda r: (r[0], r[3], int(r[9])))
        with open(out / f"{label}.hits.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(HEADER)
            w.writerows(rows)
        man = {"label": label, "tag": tag, "fasta": str(Path(fasta).resolve()), "fasta_sha256": sha256(Path(fasta)),
               "n_target_seqs": len(seqs), "Z_used": len(seqs), "hmm_file": str(Path(a.hmm).resolve()),
               "hmm_file_sha256": sha256(Path(a.hmm)), "n_hmms": len(hmms), "domE": a.domE, "E": 10.0,
               "cpus": a.cpus, "pyhmmer": pyhmmer.__version__,
               "hmmer_bundled": getattr(pyhmmer, "HMMER_VERSION", None) or getattr(pyhmmer, "__hmmer_version__", None),
               "python": platform.python_version(), "n_domain_rows": len(rows),
               "n_targets_with_rows": len({r[0] for r in rows}), "seconds": round(time.time() - t0, 1)}
        json.dump(man, open(out / f"run_manifest_{label}.json", "w"), indent=1)
        print(json.dumps(man))


if __name__ == "__main__":
    main()
