#!/usr/bin/env python
"""Supplementary local Pfam scan (pyhmmer, Pfam gathering cutoffs) of the full JGI proteomes.

Why: the KBase DomainAnnotation objects (255060/27/1, 255060/29/1; DomainAnnotation.search_domains,
All-1.0.10) store AT MOST ONE Pfam accession per gene (verified: 0 or 1 distinct PF per gene for all
12,256 / 15,009 genes), so multi-domain rules (e.g. PFL = PF02901+PF01228, hydrogenase = PF02906+PF02256,
GH + dockerin) cannot be evaluated from them. COG/CDD hits in the object are multi-valued and are still used.

HMMs   : individual Pfam HMMs fetched from the InterPro API (https://www.ebi.ac.uk/interpro/api/entry/pfam/<ACC>?annotation=hmm)
         into downloads_untrusted/pfam_hmm/ (data only; parsed by pyhmmer, never executed). Cached.
Search : pyhmmer.hmmsearch, bit_cutoffs='gathering' (Pfam GA thresholds), per-domain rows that pass the
         domain GA ("included" domains).
Output : intermediate/pfam_local_<org>.tsv (gene_id, pfam_acc, pfam_name, hmm_len, dom_score, i_evalue,
         env_from, env_to, hmm_from, hmm_to, hmm_cov), intermediate/pfam_local_hmm_versions.tsv
Usage  : ~/Documents/py_venv/bin/python -I scripts/s00_pfam_local_scan.py
"""
from __future__ import annotations

import gzip
import sys
import time
import urllib.request
from pathlib import Path

import pandas as pd
import pyhmmer

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DOWNLOADS, INTERMEDIATE, ORGS, gene_protein_map, write_tsv

HMM_DIR = DOWNLOADS / "pfam_hmm"
URL = "https://www.ebi.ac.uk/interpro/api/entry/pfam/{acc}?annotation=hmm"

PFAMS = sorted(set("""
PF01786 PF00329 PF00346 PF01512 PF10589 PF01257 PF00384 PF04879 PF10588 PF00146 PF00361 PF00662 PF01058
PF07992 PF00070 PF02852 PF00006 PF02874 PF00306 PF00231 PF00213 PF00137 PF00119
PF02906 PF02256 PF13510 PF12838 PF00037 PF13187 PF13237
PF02901 PF01228 PF01558 PF01855 PF17147 PF00171 PF00465 PF00390 PF03949 PF00549 PF02629 PF08442 PF00285
PF02550 PF13336 PF00890 PF02910 PF13085 PF13183 PF01127 PF01266 PF00871 PF01515
PF02936 PF02284 PF01215 PF02046 PF02297 PF02238 PF05392 PF02628 PF02630 PF04442 PF05051 PF00115 PF00116 PF00510
PF02167 PF02921 PF00355 PF00034 PF00033 PF00032 PF02271 PF02939 PF05365 PF02320
PF02013 PF00734 PF01083
PF00150 PF01341 PF00840 PF01670 PF02015 PF03443 PF00759 PF02011 PF00232 PF00933 PF01915 PF00128 PF00723 PF01055
PF01522 PF00331 PF00457 PF04616
""".split()))


def fetch(acc: str) -> Path:
    HMM_DIR.mkdir(parents=True, exist_ok=True)
    out = HMM_DIR / f"{acc}.hmm.gz"
    if out.exists() and out.stat().st_size > 0:
        return out
    for attempt in range(4):
        try:
            with urllib.request.urlopen(URL.format(acc=acc), timeout=60) as r:
                data = r.read()
            gzip.decompress(data)  # validate it is gzip
            out.write_bytes(data)
            time.sleep(0.5)
            return out
        except Exception as e:  # noqa: BLE001
            print(f"  fetch {acc}: {type(e).__name__} {e}; retry", file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    raise SystemExit(f"could not fetch {acc}")


def load_hmms():
    hmms, vers = [], []
    for acc in PFAMS:
        p = fetch(acc)
        with gzip.open(p, "rb") as fh, pyhmmer.plan7.HMMFile(fh) as hf:
            for h in hf:
                hmms.append(h)
                ga = h.cutoffs.gathering
                vers.append({"pfam_acc": h.accession.decode() if isinstance(h.accession, bytes) else h.accession,
                             "name": h.name.decode() if isinstance(h.name, bytes) else h.name,
                             "length": h.M, "GA_seq": ga[0] if ga else None, "GA_dom": ga[1] if ga else None})
    return hmms, vers


def main():
    INTERMEDIATE.mkdir(exist_ok=True)
    hmms, vers = load_hmms()
    write_tsv(pd.DataFrame(vers), INTERMEDIATE / "pfam_local_hmm_versions.tsv",
              "Pfam HMMs fetched from InterPro (current release at run time) and used with GA cutoffs.")
    alphabet = pyhmmer.easel.Alphabet.amino()
    for org in ORGS:
        _g2p, g2s = gene_protein_map(org)
        seqs = [pyhmmer.easel.TextSequence(name=g.encode(), sequence=s.replace("*", "")).digitize(alphabet)
                for g, s in g2s.items()]
        block = pyhmmer.easel.DigitalSequenceBlock(alphabet, seqs)
        rows = []
        for top in pyhmmer.hmmsearch(hmms, block, bit_cutoffs="gathering"):
            q = top.query
            acc = q.accession.decode() if isinstance(q.accession, bytes) else q.accession
            name = q.name.decode() if isinstance(q.name, bytes) else q.name
            for hit in top:
                if not hit.included:
                    continue
                gid = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
                for d in hit.domains:
                    if not d.included:
                        continue
                    a = d.alignment
                    rows.append({"gene_id": gid, "pfam_acc": acc.split(".")[0], "pfam_version": acc, "pfam_name": name,
                                 "hmm_len": q.M, "seq_score": round(hit.score, 1), "dom_score": round(d.score, 1),
                                 "i_evalue": d.i_evalue, "env_from": d.env_from, "env_to": d.env_to,
                                 "hmm_from": a.hmm_from, "hmm_to": a.hmm_to,
                                 "hmm_cov": round((a.hmm_to - a.hmm_from + 1) / q.M, 2)})
        df = pd.DataFrame(rows)
        write_tsv(df, INTERMEDIATE / f"pfam_local_{org}.tsv",
                  f"{org}: local pyhmmer {pyhmmer.__version__} hmmsearch, Pfam GA cutoffs, {len(hmms)} HMMs, {len(seqs)} proteins.")
        print(org, "proteins", len(seqs), "domain rows", len(df), "genes", df.gene_id.nunique() if len(df) else 0)


if __name__ == "__main__":
    main()
