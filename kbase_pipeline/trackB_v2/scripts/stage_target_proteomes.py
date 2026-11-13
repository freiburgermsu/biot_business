#!/usr/bin/env python3
"""Recon step 3a: write our two target proteomes as FASTA with gene_N headers.

JGI GeneCatalog protein headers look like  >jgi|Phchr4_2|4005721|CE5721_2748 ;
field 3 is the JGI proteinId. The GeneCatalog GFF3 'gene' features carry
ID=gene_N;...;proteinId=<id>. Model gene IDs must be gene_N, so every protein is
renamed to its gene_N via that proteinId -> gene_N map.

Rules (deterministic):
  * a terminal '*' (stop) is stripped; internal '*' are kept and counted
  * proteins whose proteinId has no GFF gene are reported and NOT written
  * GFF genes whose proteinId has no protein are reported
  * output order = numeric gene_N order
Outputs (argv[1] = output dir):
  <org>.gene_N.faa, <org>.proteinId_to_gene.tsv, stage_target_proteomes.json
"""
import gzip
import hashlib
import json
import os
import re
import sys

ROOT = "/home/freiburger/Documents/biot_business"
ORGS = {
    "Phchr4_2": {
        "faa": f"{ROOT}/P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_proteins_20210419.aa.fasta.gz",
        "gff": f"{ROOT}/P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz",
    },
    "Caecom1": {
        "faa": f"{ROOT}/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_proteins_20171213.aa.fasta.gz",
        "gff": f"{ROOT}/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3",
    },
}
ATTR = re.compile(r"([^=;]+)=([^;]*)")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def gff_map(path):
    pid2gene, dup = {}, []
    with opener(path) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            a = dict(ATTR.findall(p[8]))
            gid, pid = a.get("ID"), a.get("proteinId")
            if not gid or not pid:
                continue
            if pid in pid2gene and pid2gene[pid] != gid:
                dup.append((pid, pid2gene[pid], gid))
            pid2gene[pid] = gid
    return pid2gene, dup


def read_jgi_faa(path):
    seqs, h, buf = {}, None, []
    with opener(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if h is not None:
                    seqs[h] = "".join(buf)
                h = ln[1:].split()[0].split("|")[2]
                buf = []
            else:
                buf.append(ln.strip())
    if h is not None:
        seqs[h] = "".join(buf)
    return seqs


def gene_num(g):
    return int(g.split("_", 1)[1])


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    report = {}
    for org, src in ORGS.items():
        pid2gene, dup = gff_map(src["gff"])
        seqs = read_jgi_faa(src["faa"])
        rows, missing_gene, internal_stop, term_stop = [], [], 0, 0
        for pid, s in seqs.items():
            g = pid2gene.get(pid)
            if g is None:
                missing_gene.append(pid)
                continue
            if s.endswith("*"):
                s = s[:-1]
                term_stop += 1
            if "*" in s:
                internal_stop += 1
            rows.append((g, pid, s))
        rows.sort(key=lambda r: gene_num(r[0]))
        genes_seen = [r[0] for r in rows]
        assert len(genes_seen) == len(set(genes_seen)), f"{org}: duplicate gene_N after mapping"
        faa = os.path.join(out, f"{org}.gene_N.faa")
        with open(faa, "w") as fh:
            for g, pid, s in rows:
                fh.write(f">{g} jgi_proteinId={pid}\n")
                for i in range(0, len(s), 60):
                    fh.write(s[i:i + 60] + "\n")
        tsv = os.path.join(out, f"{org}.proteinId_to_gene.tsv")
        with open(tsv, "w") as fh:
            fh.write("proteinId\tgene_id\tlength_aa\n")
            for g, pid, s in rows:
                fh.write(f"{pid}\t{g}\t{len(s)}\n")
        no_protein = sorted(set(pid2gene) - set(seqs))
        report[org] = {
            "source_faa": src["faa"], "source_faa_sha256": sha256(src["faa"]),
            "source_gff": src["gff"], "source_gff_sha256": sha256(src["gff"]),
            "n_proteins_in_faa": len(seqs),
            "n_gff_genes_with_proteinId": len(pid2gene),
            "n_written": len(rows),
            "n_proteins_without_gff_gene": len(missing_gene),
            "proteins_without_gff_gene_sample": missing_gene[:10],
            "n_gff_genes_without_protein": len(no_protein),
            "gff_genes_without_protein_sample": no_protein[:10],
            "n_duplicate_proteinId_in_gff": len(dup),
            "n_terminal_stop_stripped": term_stop,
            "n_internal_stop": internal_stop,
            "output_faa": faa, "output_faa_sha256": sha256(faa),
            "output_map": tsv,
        }
        print(org, json.dumps({k: v for k, v in report[org].items() if k.startswith("n_")}))
    with open(os.path.join(out, "stage_target_proteomes.json"), "w") as fh:
        json.dump(report, fh, indent=2)


if __name__ == "__main__":
    main()
