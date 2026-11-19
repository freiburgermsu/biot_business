"""P4 evidence: is a Phchr4_2 gene the reciprocal best hit (RBH) of S. cerevisiae CRC1 (YOR100C)?  Runs ON POPLAR.

Uses the existing BLAST+ 2.2.29 outfmt-6 tables (query = Phchr4_2 JGI proteome, subject = template proteome), which both
contain the S288c proteome:
  trackA  /scratch/afreiburger/biot_poplar/trackA_v2/work/assembled/Phchr4_2_full.blast229.tsv
          (vs FungalTemplate.genome 25992/104/6; 6,002 S288c systematic names)
  trackB  /scratch/afreiburger/biot_poplar/work/trackB_v2/blast/blast229/Phchr4_2/chunk_*.tsv  (vs CG 169876/257/2)
RBH between the two proteomes Phchr4_2 and S288c: the subject set is restricted to S288c ids (systematic-name pattern),
forward = best S288c subject of the Pc gene, reverse = best Pc query of the S288c protein (same table, same bitscores).
Writes inputs/crc1_rbh_evidence.tsv. Read-only on the BLAST tables.

  /scratch/afreiburger/venvs/biot/bin/python -I crc1_rbh.py --out integration/code/.../inputs/crc1_rbh_evidence.tsv
"""
import argparse
import csv
import glob
import os
import re

SC = re.compile(r"^(Y[A-P][LR]\d{3}[WC](-[A-Z])?|Q\d{4})$")
ROOT = "/scratch/afreiburger/biot_poplar"
TABLES = {
    "trackA_vs_FungalTemplate_25992_104_6": [f"{ROOT}/trackA_v2/work/assembled/Phchr4_2_full.blast229.tsv"],
    "trackB_vs_CG_169876_257_2": sorted(glob.glob(f"{ROOT}/work/trackB_v2/blast/blast229/Phchr4_2/chunk_*.tsv")),
}
QUERIES = {"YOR100C": "CRC1 carnitine/acetylcarnitine carrier", "YPR058W": "YMC1 (control)",
           "YBR104W": "YMC2 (control)"}
GENES = ["gene_5649", "gene_3243"]


def load(paths):
    best_q, best_s, rows = {}, {}, set()
    for p in paths:
        with open(p) as fh:
            for ln in fh:
                f = ln.rstrip("\n").split("\t")
                if len(f) < 12:
                    continue
                q, s, bits = f[0], f[1], float(f[11])
                rows.add((q, s, bits, f[2], f[6], f[7], f[8], f[9], f[10]))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = []
    for tname, paths in TABLES.items():
        rows = load(paths)
        # best bitscore per (q, s) pair (max over HSPs), S288c subjects only
        pair = {}
        for q, s, bits, pid, qs, qe, ss, se, ev in rows:
            if not SC.match(s):
                continue
            k = (q, s)
            if k not in pair or bits > pair[k][0]:
                pair[k] = (bits, pid, f"{qs}-{qe}", f"{ss}-{se}", ev)
        best_sc_of_gene, best_gene_of_sc = {}, {}
        for (q, s), v in pair.items():
            if q not in best_sc_of_gene or v[0] > best_sc_of_gene[q][1]:
                best_sc_of_gene[q] = (s, v[0])
            if s not in best_gene_of_sc or v[0] > best_gene_of_sc[s][1]:
                best_gene_of_sc[s] = (q, v[0])
        for sc, desc in QUERIES.items():
            g, b = best_gene_of_sc.get(sc, ("", 0.0))
            second = sorted({(v[0], q) for (q, s), v in pair.items() if s == sc and q != g}, reverse=True)[:1]
            back = best_sc_of_gene.get(g, ("", 0.0))
            out.append({"blast_table": tname, "query": sc, "query_desc": desc, "best_pc_gene": g, "bits": b,
                        "second_pc_gene": second[0][1] if second else "", "second_bits": second[0][0] if second else "",
                        "best_s288c_hit_of_that_gene": back[0], "back_bits": back[1],
                        "rbh_gene": g if back[0] == sc else "",
                        "hsp": "q%s s%s pid %s e %s" % (pair[(g, sc)][2], pair[(g, sc)][3], pair[(g, sc)][1], pair[(g, sc)][4]) if g else "",
                        "n_files": len(paths)})
        for g in GENES:
            s, b = best_sc_of_gene.get(g, ("", 0.0))
            out.append({"blast_table": tname, "query": g, "query_desc": "Phchr4_2 gene (forward best S288c hit)",
                        "best_pc_gene": g, "bits": b, "second_pc_gene": "", "second_bits": "",
                        "best_s288c_hit_of_that_gene": s, "back_bits": b,
                        "rbh_gene": g if best_gene_of_sc.get(s, ("",))[0] == g else "", "hsp": "", "n_files": len(paths)})
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        fh.write("# P4: reciprocal best hits Phchr4_2 <-> S288c, from existing BLAST+ 2.2.29 tables (subjects restricted to "
                 "S288c systematic names). rbh_gene non-empty = RBH.\n")
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t")
        w.writeheader()
        w.writerows(out)
    for r in out:
        print(r["blast_table"], r["query"], r["best_pc_gene"], r["bits"], "->", r["best_s288c_hit_of_that_gene"],
              r["back_bits"], "RBH" if r["rbh_gene"] else "no")


if __name__ == "__main__":
    main()
