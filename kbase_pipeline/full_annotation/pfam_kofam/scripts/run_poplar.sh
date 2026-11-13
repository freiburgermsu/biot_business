#!/usr/bin/env bash
# Driver on poplar: Pfam 35 GA scan + COG rpsblast (concurrently, 32 threads each), then KOfam (64 threads).
# Usage (on poplar): nohup bash run_poplar.sh > logs/run_poplar.log 2>&1 &
set -euo pipefail
BASE=/scratch/afreiburger/biot_poplar/annotation/pfam_kofam
PY=/scratch/afreiburger/venvs/biot/bin/python
IN=/scratch/afreiburger/biot_poplar/inputs/targets
PFAM=/kb/data/domainannotation/1.0.10.1/db/Pfam-A.hmm
KOP=/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03
KOL=/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03.txt
cd "$BASE"; mkdir -p results logs
STEP=${1:-all}
if [[ $STEP == all || $STEP == pfam_cog ]]; then
  (for ORG in Phchr4_2 Caecom1; do
     $PY -I scripts/p01_pfam_scan.py --hmm $PFAM --faa $IN/$ORG.gene_N.faa --org $ORG --out results --cpus 32
   done) > logs/pfam.log 2>&1 &
  P1=$!
  (for ORG in Phchr4_2 Caecom1; do
     bash scripts/p02_cog_rpsblast.sh $ORG $IN/$ORG.gene_N.faa results 32
   done) > logs/cog.log 2>&1 &
  P2=$!
  wait $P1; echo "pfam done $(date -u)"; wait $P2; echo "cog done $(date -u)"
fi
if [[ $STEP == all || $STEP == kofam ]]; then
  for ORG in Phchr4_2 Caecom1; do
    $PY -I scripts/p03_kofam_scan.py --profiles $KOP --ko-list $KOL --faa $IN/$ORG.gene_N.faa --org $ORG --out results --cpus 64 \
      >> logs/kofam.log 2>&1
  done
  echo "kofam done $(date -u)"
fi
