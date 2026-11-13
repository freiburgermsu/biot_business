#!/usr/bin/env python
"""Map rpsblast COG hits (gnl|CDD|<PSSM-Id>) to COG accessions via cddid.tbl.gz and write the per-HSP table.

Runs on poplar after p02. Row format mirrors the KBase DomainAnnotation 'places' list
[start, stop, evalue, bitscore, coverage] with coverage = (send - sstart + 1) / PSSM length (rounded to 2 dp).
Output: results/cog_hits_<org>.tsv.gz (gene_id, cog, start, stop, evalue, bitscore, coverage, qlen)
Usage : python p04_cog_table.py --cddid /kb/data/domainannotation/1.0.10.1/db/cddid.tbl.gz --res results --orgs Phchr4_2 Caecom1
"""
from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cddid", required=True)
    ap.add_argument("--res", required=True)
    ap.add_argument("--orgs", nargs="+", required=True)
    a = ap.parse_args()
    cdd = {}
    with gzip.open(a.cddid, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            cdd[f[0]] = (f[1], int(f[4]))
    res = Path(a.res)
    info = {}
    for org in a.orgs:
        rows, unmapped = [], set()
        for line in open(res / f"cog_rpsblast_{org}.raw.tsv"):
            q, sid, qs, qe, ss, se, ev, bits, qlen = line.rstrip("\n").split("\t")
            pid = sid.split("|")[-1]
            if pid not in cdd:
                unmapped.add(sid)
                continue
            acc, L = cdd[pid]
            rows.append((q, acc, int(qs), int(qe), float(ev), float(bits), round((int(se) - int(ss) + 1) / L, 2), int(qlen)))
        rows.sort(key=lambda r: (int(r[0].split("_")[1]), r[1], r[2], r[4]))
        with gzip.open(res / f"cog_hits_{org}.tsv.gz", "wt") as fh:
            fh.write(f"# {org}: rpsblast vs DomainAnnotation 1.0.10.1 db/Cog, -evalue 1e-4; PSSM-Id -> COG via cddid.tbl.gz\n")
            fh.write("gene_id\tcog\tstart\tstop\tevalue\tbitscore\tcoverage\tqlen\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
        info[org] = {"n_hsp": len(rows), "n_genes": len({r[0] for r in rows}), "n_cogs": len({r[1] for r in rows}),
                     "n_unmapped_subjects": len(unmapped), "n_non_COG_hsp": sum(not r[1].startswith("COG") for r in rows)}
        print(org, info[org])
    json.dump(info, open(res / "cog_table_summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
