import sys, glob, os
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
D=sys.argv[1]
q=next(SeqIO.parse(os.path.join(D,"Caecom1_456585.fa"),"fasta"))
qs=str(q.seq).rstrip("*")
al=PairwiseAligner(); al.mode="local"; al.substitution_matrix=substitution_matrices.load("BLOSUM62")
al.open_gap_score=-11; al.extend_gap_score=-1
print("query len",len(qs))
for f in sorted(glob.glob(os.path.join(D,"*.fa"))):
    if "Caecom1" in f: continue
    for r in SeqIO.parse(f,"fasta"):
        s=str(r.seq).rstrip("*")
        a=al.align(qs,s)[0]
        ident=0; alen=0
        for (qa,qb),(sa,sb) in zip(*a.aligned):
            for i in range(qb-qa):
                alen+=1
                ident+= qs[qa+i]==s[sa+i]
        cols=a.shape[1] if hasattr(a,'shape') else None
        qcov=sum(qb-qa for qa,qb in a.aligned[0])/len(qs)
        print(f"{r.id[:40]:40s} len={len(s):4d} score={a.score:.0f} ident_over_matched={ident}/{alen}={ident/alen:.3f} ident_over_alncols={ident/cols:.3f} qcov={qcov:.2f}")
