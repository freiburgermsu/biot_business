#!/usr/bin/env bash
# COG (NCBI CDD) hits for the FULL JGI proteomes, with the database and binary shipped in the KBase DomainAnnotation
# 1.0.10.1 refdata (the source of the COG hits in the KBase DomainAnnotation objects 255060/27/1, 255060/29/1).
# rpsblast 2.13.0+ against db/Cog, -evalue 1e-4 (max COG E-value in the cached KBase objects is 9.99e-05).
# Runs on poplar. Usage: bash p02_cog_rpsblast.sh <org> <faa> <outdir> <nproc>
set -euo pipefail
ORG=$1; FAA=$2; OUT=$3; NP=${4:-32}
DB=/kb/data/domainannotation/1.0.10.1/db/Cog
RPS=/kb/data/domainannotation/1.0.10.1/bin/rpsblast.linux
W=$OUT/cog_chunks_$ORG
rm -rf "$W"; mkdir -p "$W"
# remove '*' (same convention as the Pfam scan) and split into NP chunks, round-robin by record
awk -v n="$NP" -v d="$W" '/^>/{i++; f=sprintf("%s/c%03d.faa", d, i % n)} {if(!/^>/) gsub(/\*/,""); print > f}' "$FAA"
ls "$W"/c*.faa | xargs -P "$NP" -I{} sh -c \
  "$RPS -query {} -db $DB -evalue 1e-4 -outfmt '6 qseqid sseqid qstart qend sstart send evalue bitscore qlen' -num_threads 1 > {}.tsv 2> {}.err"
cat "$W"/c*.faa.tsv | sort -t$'\t' -k1,1V -k2,2 -k3,3n -k7,7g > "$OUT/cog_rpsblast_$ORG.raw.tsv"
cat "$W"/c*.err > "$OUT/cog_rpsblast_$ORG.stderr.txt" || true
$RPS -version > "$OUT/cog_rpsblast_$ORG.version.txt"
wc -l "$OUT/cog_rpsblast_$ORG.raw.tsv"
rm -rf "$W"
