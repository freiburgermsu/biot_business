#!/usr/bin/env python
"""Sanity check for ABSENT central-carbon domains: hmmsearch selected Pfam-35 models WITHOUT GA cutoffs
(report E <= 1e-3) against a full proteome, so near-misses below the gathering threshold become visible.
Runs on poplar. Usage: python p08_subthreshold_check.py --hmm Pfam-A.hmm --faa <faa> --acc PF00224 PF02887 ... --out <tsv>
"""
import argparse

import pyhmmer

ap = argparse.ArgumentParser()
ap.add_argument("--hmm", required=True)
ap.add_argument("--faa", required=True)
ap.add_argument("--acc", nargs="+", required=True)
ap.add_argument("--out", required=True)
a = ap.parse_args()
want = set(a.acc)
s = lambda x: x.decode() if isinstance(x, bytes) else x  # noqa: E731
with pyhmmer.plan7.HMMFile(a.hmm) as hf:
    hmms = [h for h in hf if s(h.accession).split(".")[0] in want]
alpha = pyhmmer.easel.Alphabet.amino()
with pyhmmer.easel.SequenceFile(a.faa, digital=True, alphabet=alpha) as sf:
    block = sf.read_block()
with open(a.out, "w") as fh:
    fh.write("pfam\tname\tGA_seq\tgene_id\tseq_score\tseq_evalue\tbest_dom_score\tpasses_GA\n")
    for top in pyhmmer.hmmsearch(hmms, block, cpus=8, E=1e-3):
        q = top.query
        ga = q.cutoffs.gathering[0]
        for h in top:
            fh.write(f"{s(q.accession)}\t{s(q.name)}\t{ga}\t{s(h.name)}\t{h.score:.1f}\t{h.evalue:.2e}\t{h.best_domain.score:.1f}\t{int(h.score >= ga)}\n")
