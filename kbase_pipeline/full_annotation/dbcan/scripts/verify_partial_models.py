#!/usr/bin/env python
"""Verifier check (README caveat 6): are the gained Caecom1 CAZy genes partial JGI gene models, and does the genomic
sequence downstream of each model end carry a fungal dockerin (Pfam PF02013)?

For each gene: CDS from the GFF, first/last codon, CDS length mod 3, distance to the scaffold end; then 3,000 nt
downstream of the model end (on the gene's strand) translated in 3 frames (stops masked as X for the search, the first
stop per frame is reported), searched with PF02013 (pyhmmer, E and domE 1e-3; domains with i-E < 1e-3 printed).
Usage: python -I scripts/verify_partial_models.py <PF02013.hmm>   (e.g. a gunzipped copy of
       kbase_pipeline/cazyme_gating/downloads_untrusted/pfam_hmm/PF02013.hmm.gz). Read-only; prints to stdout.
"""
import sys
import pyhmmer
from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence
from pyhmmer.plan7 import HMMFile

R = "/home/freiburger/Documents/biot_business/C_churrovis/C_churrovis_genome/"
GAINED = ("gene_1589 gene_2994 gene_3767 gene_3808 gene_5515 gene_6257 gene_6670 gene_7969 gene_8021 gene_8022 gene_8270 "
          "gene_8276 gene_11257 gene_11371 gene_11723 gene_12338 gene_13236 gene_13823 gene_14734 gene_17857 gene_18295 "
          "gene_19200").split()
FLANK = 3000
COMP = str.maketrans("ACGTN", "TGCAN")
B, AA = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {x + y + z: AA[16 * i + 4 * j + k] for i, x in enumerate(B) for j, y in enumerate(B) for k, z in enumerate(B)}


def tr(s):
    return "".join(CODE.get(s[j:j + 3], "X") for j in range(0, len(s) - 2, 3))


def main():
    sc, k = {}, None
    for line in open(R + "Caecom1_AssemblyScaffolds.fasta"):
        line = line.strip()
        if line.startswith(">"):
            k = line[1:].split()[0]
            sc[k] = []
        else:
            sc[k].append(line)
    sc = {k: "".join(v).upper() for k, v in sc.items()}
    genes, par, cds = {}, {}, {}
    for line in open(R + "Caecom1_GeneCatalog_20171213.gff3"):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or len(f) < 9:
            continue
        a = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
        if f[2] == "gene":
            genes[a["ID"]] = (f[0], int(f[3]), int(f[4]), f[6])
        elif f[2] == "mRNA":
            par[a["ID"]] = a["Parent"]
        elif f[2] == "CDS":
            cds.setdefault(a["Parent"], []).append((int(f[3]), int(f[4])))
    g2cds = {}
    for m, v in cds.items():
        g2cds.setdefault(par.get(m, m), []).extend(v)
    alpha = Alphabet.amino()
    with HMMFile(sys.argv[1]) as hf:
        hmm = hf.read()
    seqs = []
    print("gene\tstrand\tcds_len_mod3\tfirst_codon\tlast_codon\tdist_to_scaffold_end\tfirst_stop_aa_frame0,1,2")
    for g in GAINED:
        c, s, e, st = genes[g]
        S = sc[c]
        nt = "".join(S[a - 1:b] for a, b in sorted(g2cds[g]))
        if st == "-":
            nt = nt.translate(COMP)[::-1]
        d = S[e:e + FLANK] if st == "+" else S[max(0, s - 1 - FLANK):s - 1].translate(COMP)[::-1]
        stops = []
        for fr in range(3):
            p = tr(d[fr:])
            stops.append(p.find("*") + 1 if "*" in p else "none")  # 1-based aa position of the first stop in this frame
            seqs.append(TextSequence(name=f"{g}|frame{fr}".encode(), sequence=p.replace("*", "X")).digitize(alpha))
        print(f"{g}\t{st}\t{len(nt) % 3}\t{nt[:3]}\t{nt[-3:]}\t{min(s - 1, len(S) - e)}\t{stops}")
    print("\nPF02013 hits in the downstream flanks (aa coordinates within the frame translation):")
    for hits in pyhmmer.hmmsearch([hmm], DigitalSequenceBlock(alpha, seqs), E=1e-3, domE=1e-3):
        for h in hits:
            for dm in h.domains:
                if dm.i_evalue < 1e-3:
                    print(f"{h.name}\tscore {dm.score:.1f}\ti-E {dm.i_evalue:.1e}\taa {dm.env_from}-{dm.env_to}")


if __name__ == "__main__":
    main()
