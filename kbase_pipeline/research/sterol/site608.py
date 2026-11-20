import sys, os
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
D=sys.argv[1]
def seq(f): return str(next(SeqIO.parse(os.path.join(D,f),"fasta")).seq).rstrip("*")
ref=seq("P33247.fa")
print("AacSHC 596-615:", ref[595:615])
for p in (604,605,607,608):
    print("AacSHC pos",p,ref[p-1])
al=PairwiseAligner(); al.mode="global"; al.substitution_matrix=substitution_matrices.load("BLOSUM62"); al.open_gap_score=-11; al.extend_gap_score=-1
al.end_gap_score=0
for f in ("TtTHC1.fa","Caecom1_456585.fa","P38604.fa","P48449.fa"):
    s=seq(f); a=al.align(ref,s)[0]
    # map ref pos->s pos
    m={}
    for (r0,r1),(s0,s1) in zip(*a.aligned):
        for i in range(r1-r0): m[r0+i]=s0+i
    out=[]
    for p in (600,601,602,603,604,605,606,607,608,609,610):
        j=m.get(p-1); out.append(f"{p}:{ref[p-1]}->{s[j] if j is not None else '-'}{'' if j is None else '('+str(j+1)+')'}")
    print(f, " ".join(out))
