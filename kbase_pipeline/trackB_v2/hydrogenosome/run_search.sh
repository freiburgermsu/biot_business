#!/bin/bash
# Hydrogenosome evidence searches. Run on poplar from /scratch/afreiburger/biot_poplar.
# (1) BLAST+ 2.2.29 all-vs-all Caecom1 <-> Piromyces finnis, both directions (full RBH table).
# (2) DIAMOND 2.2.8 --ultra-sensitive: every role reference gene of the 46 genomes -> Caecom1.
# (3) DIAMOND forward: Caecom1 candidate genes -> the combined 46 proteomes (per-genome best hits).
set -euo pipefail
W=${W:-work/trackB_v2/hydrogenosome}
T=${T:-32}                      # poplar is shared: <= 64 threads
B=/scratch/afreiburger/opt/blast-2.2.29/ncbi-blast-2.2.29+/bin
D=/scratch/afreiburger/bin/diamond
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
mkdir -p $W/db $W/chunks $W/out
cd $W
$B/makeblastdb -dbtype prot -in caecom1.faa -out db/caecom1 > db/caecom1.log
$B/makeblastdb -dbtype prot -in piromyces.faa -out db/piromyces > db/piromyces.log
$PY - <<'PYEOF'
import os
def chunk(src, prefix, n=250):
    recs, cur = [], None
    for line in open(src):
        if line.startswith(">"):
            recs.append([line]); 
        else:
            recs[-1].append(line)
    for i in range(0, len(recs), n):
        with open(f"chunks/{prefix}_{i//n:04d}.faa", "w") as f:
            for r in recs[i:i+n]: f.writelines(r)
chunk("caecom1.faa", "cc"); chunk("piromyces.faa", "pf")
PYEOF
ls chunks/cc_*.faa | sed 's/.faa$//' | xargs -P $T -I{} sh -c "nice $B/blastp -query {}.faa -db db/piromyces -evalue 1e-5 -outfmt '$FMT' -out {}.cc2pf.tsv"
ls chunks/pf_*.faa | sed 's/.faa$//' | xargs -P $T -I{} sh -c "nice $B/blastp -query {}.faa -db db/caecom1 -evalue 1e-5 -outfmt '$FMT' -out {}.pf2cc.tsv"
cat chunks/cc_*.cc2pf.tsv > out/caecom1_vs_piromyces.blast229.tsv
cat chunks/pf_*.pf2cc.tsv > out/piromyces_vs_caecom1.blast229.tsv
$B/blastp -version > out/blast_version.txt
$D makedb --in caecom1.faa -d db/caecom1_dmnd --quiet
$D makedb --in combined46.faa -d db/combined46_dmnd --quiet
$D makedb --in piromyces.faa -d db/piromyces_dmnd --quiet
nice $D blastp -q role_refs.faa -d db/piromyces_dmnd --ultra-sensitive -e 1e-5 -k 200 -p $T --outfmt $FMT -o out/role_refs_vs_piromyces.dmnd.tsv --quiet
nice $D blastp -q role_refs.faa -d db/caecom1_dmnd --ultra-sensitive -e 1e-5 -k 200 -p $T --outfmt $FMT -o out/role_refs_vs_caecom1.dmnd.tsv --quiet
$PY - <<'PYEOF'
ids = set()
for line in open("out/role_refs_vs_caecom1.dmnd.tsv"):
    ids.add(line.split("\t")[1])
extra = set(open("extra_caecom1_ids.txt").read().split()) if __import__("os").path.exists("extra_caecom1_ids.txt") else set()
ids |= extra
keep, w = False, open("caecom1_candidates.faa", "w")
for line in open("caecom1.faa"):
    if line.startswith(">"):
        keep = line[1:].split()[0] in ids
    if keep: w.write(line)
w.close()
print("candidates", len(ids), "extra", len(extra))
PYEOF
nice $D blastp -q caecom1_candidates.faa -d db/combined46_dmnd --ultra-sensitive -e 1e-5 -k 2000 -p $T --outfmt $FMT -o out/caecom1_candidates_vs_combined46.dmnd.tsv --quiet
$D version > out/diamond_version.txt
sha256sum out/*.tsv caecom1.faa piromyces.faa combined46.faa role_refs.faa caecom1_candidates.faa > out/SHA256SUMS
echo done
