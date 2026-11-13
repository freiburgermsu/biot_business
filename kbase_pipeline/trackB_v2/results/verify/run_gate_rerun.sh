#!/bin/bash
# Run the Track B v2 emulator gate on poplar (detached). Usage: run_gate.sh [org ...]
set -euo pipefail
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
ROOT=/scratch/afreiburger/biot_poplar/verify/rerun_root; export BIOT_POPLAR=/scratch/afreiburger/biot_poplar/verify/rerun_root
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
P=$ROOT/code/propagate.py
ENGINE=${ENGINE:-blast229}
ORGS=${@:-Scerevisiae Klactis Egossypii Kphaffii Ylipolytica}
for o in $ORGS; do
  echo "== $(date -u +%FT%TZ) blast $o"
  $PY $P blast --query $ROOT/inputs/benchmark/$o.faa --label $o --threads 64 --engine $ENGINE
  echo "== $(date -u +%FT%TZ) build $o"
  $PY $P build --label $o --engine $ENGINE
done
[ $# -eq 0 ] && $PY $P gate --engine $ENGINE
echo "== $(date -u +%FT%TZ) done"
