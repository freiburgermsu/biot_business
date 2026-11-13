#!/bin/bash
# Track A BLAST runs on poplar (sequential, 32 single-thread workers each). Run from anywhere.
set -euo pipefail
R=/scratch/afreiburger/biot_poplar/trackA_v2
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
export TRACKB_DIR=/scratch/afreiburger/biot_poplar/code
for L in Phchr4_2_kbase Phchr4_2_extra Caecom1_kbextra Caecom1_full; do
  echo "== $L $(date -u +%FT%TZ)"
  $PY $R/code/scripts/blast_trackA.py --root $R --query $R/inputs/$L.faa --label $L --threads ${THREADS:-32} > $R/work/logs/blast_$L.json
  echo "== done $L $(date -u +%FT%TZ)"
done
