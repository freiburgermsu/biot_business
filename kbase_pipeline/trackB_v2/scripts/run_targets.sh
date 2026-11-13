#!/bin/bash
# core_models_pc_cc: apply the gate-validated emulator to our two JGI targets (gene_N proteomes).
# 1. main run (ROOT): BLAST+ 2.2.29 vs CG 169876/257/2, then build on templates 393/1 (primary),
#    281/1 and 258/2 with rules platform (gate rule), janaka (rule b) and strict (informational).
# 2. replicate BLAST in an isolated root (different DB path/title, `env -i` process environment),
#    because README "Adversarial verification" showed BLAST 2.2.29 HSP output can depend on both.
#    The BBH maps of the two runs are compared by scripts/core_models_pc_cc.py.
# Usage (poplar, detached): nohup code/scripts/run_targets.sh > work/trackB_v2/logs/run_targets.log 2>&1 &
set -euo pipefail
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
ROOT=/scratch/afreiburger/biot_poplar
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
P=$ROOT/code/propagate.py
ENGINE=blast229
# THREADS: BLAST workers (poplar rule: <= 64 threads for all our jobs together; use 32 when another
# of our jobs is running). WAIT_PID: wait for an already-running step before continuing.
# SKIP_MAIN=1: run only the replicate BLAST.
THREADS=${THREADS:-64}
ORGS=${@:-Phchr4_2 Caecom1}
if [ -n "${WAIT_PID:-}" ]; then while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 20; done; fi
for o in $ORGS; do
  [ -n "${SKIP_MAIN:-}" ] && break   # SKIP_MAIN=1: replicate only
  echo "== $(date -u +%FT%TZ) blast $o"
  $PY $P blast --query $ROOT/inputs/targets/$o.gene_N.faa --label $o --threads $THREADS --engine $ENGINE
  echo "== $(date -u +%FT%TZ) build $o"
  $PY $P build --label $o --engine $ENGINE --templates 393,281,258 --rules platform,janaka,strict
done
REP=$ROOT/rep_targets
mkdir -p $REP
[ -e $REP/inputs ] || ln -s $ROOT/inputs $REP/inputs
[ -e $REP/vendor_janaka ] || ln -s $ROOT/vendor_janaka $REP/vendor_janaka
[ -e $REP/code ] || ln -s $ROOT/code $REP/code
for o in $ORGS; do
  echo "== $(date -u +%FT%TZ) replicate blast $o (env -i, isolated DB path)"
  env -i PATH=/usr/bin:/bin HOME=$REP BIOT_POPLAR=$REP \
    /scratch/afreiburger/venvs/biot/bin/python -I $P blast --query $ROOT/inputs/targets/$o.gene_N.faa \
    --label $o --threads $THREADS --engine $ENGINE
done
echo "== $(date -u +%FT%TZ) done"
