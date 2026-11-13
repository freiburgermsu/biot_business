#!/bin/bash
# Adversarial verification of core_models_pc_cc (poplar). Isolated roots; originals are only read.
#  1. V5 platform BBH check (scripts/verify/platform_v5_bbh.py): BLAST 2.2.29 of the KBase 276551/7/1
#     translations vs FungalTemplateGenome 276551/3/1, then bbh_map vs the platform ProteomeComparison.
#  2. core_models rerun: copies of the main BLAST hits, propagate.py build + core_models_pc_cc.py in
#     verify/core_models_rerun, then byte comparison with the original outputs.
# Usage: WAIT_PID=<pid> THREADS=32 nohup code/scripts/verify/run_verify_core.sh > verify/core_verify.log 2>&1 &
set -euo pipefail
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
ROOT=/scratch/afreiburger/biot_poplar
PYB=/scratch/afreiburger/venvs/biot/bin/python
THREADS=${THREADS:-32}
VV=$ROOT/verify/platform_v5
VR=$ROOT/verify/core_models_rerun
if [ -n "${WAIT_PID:-}" ]; then while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 20; done; fi
echo "== $(date -u +%FT%TZ) V5 platform BBH check ($THREADS workers)"
$PYB -I $VV/code/scripts/verify/platform_v5_bbh.py $VV $THREADS
echo "== $(date -u +%FT%TZ) core_models rerun in $VR"
mkdir -p $VR/work/trackB_v2/blast/blast229
for l in inputs vendor_janaka rep_targets; do [ -e $VR/$l ] || ln -s $ROOT/$l $VR/$l; done
for o in Phchr4_2 Caecom1; do
  mkdir -p $VR/work/trackB_v2/blast/blast229/$o
  cp -p $ROOT/work/trackB_v2/blast/blast229/$o/$o.blast229.tsv{,.json} $VR/work/trackB_v2/blast/blast229/$o/
  BIOT_POPLAR=$VR $PYB -I $VR/code/propagate.py build --label $o --engine blast229 --templates 393,281,258 \
     --rules platform,janaka,strict
done
BIOT_POPLAR=$VR $PYB -I $VR/code/scripts/core_models_pc_cc.py
echo "== $(date -u +%FT%TZ) compare"
for o in Phchr4_2 Caecom1; do
  for f in $ROOT/results/trackB_v2/blast229/$o/*; do cmp -s "$f" "$VR/results/trackB_v2/blast229/$o/$(basename $f)" \
     && echo "SAME $o/$(basename $f)" || echo "DIFF $o/$(basename $f)"; done
  for f in $ROOT/work/trackB_v2/models/blast229/$o/*; do cmp -s "$f" "$VR/work/trackB_v2/models/blast229/$o/$(basename $f)" \
     && echo "SAME models/$o/$(basename $f)" || echo "DIFF models/$o/$(basename $f)"; done
done
for f in $ROOT/results/trackB_v2/blast229/core_models/*; do [ -f "$f" ] || continue
  cmp -s "$f" "$VR/results/trackB_v2/blast229/core_models/$(basename $f)" && echo "SAME core_models/$(basename $f)" \
     || echo "DIFF core_models/$(basename $f)"; done
echo "== $(date -u +%FT%TZ) done"
