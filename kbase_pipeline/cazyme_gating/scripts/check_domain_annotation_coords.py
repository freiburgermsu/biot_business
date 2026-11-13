#!/usr/bin/env python
"""QC: every feature in the cached KBase DomainAnnotation lies within its GFF gene span on the same contig.
Usage: ~/Documents/py_venv/bin/python scripts/check_domain_annotation_coords.py"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CACHE, ORGS, load_gff_genes

for org in ORGS:
    data = json.load(open(CACHE / f"domain_{org}.json"))["data"]
    gff = load_gff_genes(org)
    n = ok = 0
    for contig, feats in data.items():
        for gid, s, e, _d, _dom in feats:
            n += 1
            g = gff.get(gid)
            if g and g["contig"] == contig and min(s, e) >= g["start"] - 1 and max(s, e) <= g["end"] + 1:
                ok += 1
    print(f"{org}: {ok}/{n} DomainAnnotation features inside their GFF gene span (GFF genes: {len(gff)})")
