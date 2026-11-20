"""Residues of each class II HMGR (and Caecom1 gene_1025) at the P. mevalonii cofactor-specificity positions
(Friesen et al. 1996 Biochemistry 35:11945, PMID 8810898: D146 contacts the NAD 2'-OH; Q147/L148/L149/T192 -> K/R
plus D146A/G switch the enzyme to NADP), from pairwise global alignments to P13702 (BLOSUM62, gap -11/-1).
usage: python -I hmgr_positions.py Caecom1_445132_gene_1025.fa class2_hmgr_references_uniprot.fa > hmgr_cofactor_positions.tsv"""
import sys
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
q = next(SeqIO.parse(sys.argv[1], "fasta"))
refs = list(SeqIO.parse(sys.argv[2], "fasta"))
pm = str(next(r for r in refs if "P13702" in r.id).seq)
al = PairwiseAligner(); al.mode = "global"; al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -11; al.extend_gap_score = -1; al.end_gap_score = 0
POS = [144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 190, 191, 192, 193, 194]
LIT = {"P13702": "NADH-specific (Friesen 1996)", "B4EKH5": "NADH-only (Burkholderia cenocepacia; class II review)",
       "A9BQX8": "NADH (Delftia acidovorans)", "Q8DNS5": "NADPH-preferring (Miller & Kung 2018)",
       "Q9FD70": "NADPH (E. faecalis MvaE)", "O28538": "dual NADH/NADPH (Kim et al. 2000)", "Q59468": "NADPH (H. volcanii)"}
print("seq\tcofactor(literature)\t" + "\t".join(f"Pm{p}{pm[p-1]}" for p in POS))
for rec, lab in [(q, "Caecom1 gene_1025 (JGI 445132)")] + [(r, r.id.split("|")[1]) for r in refs]:
    s = str(rec.seq).rstrip("*")
    a = al.align(s, pm)[0]
    m = {}
    for (sa, sb), (pa, pb) in zip(*a.aligned):
        for i in range(sb - sa):
            m[pa + i] = sa + i
    acc = rec.id.split("|")[1] if "|" in rec.id else ""
    print(f"{lab}\t{LIT.get(acc, 'query')}\t" + "\t".join(s[m[p-1]] if (p-1) in m else "-" for p in POS))
