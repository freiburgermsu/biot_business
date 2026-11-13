#!/bin/bash
# Out-of-gate extended cohort: emulate the 393/1 platform-rule build for every extra
# organism in Janaka's 393/1 rebuild reports (poplar, detached).
set -euo pipefail
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
ROOT=/scratch/afreiburger/biot_poplar
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
P=$ROOT/code/propagate.py
$PY $ROOT/code/scripts/stage_extended_cohort.py $ROOT
ENGINE=${ENGINE:-blast229}
ORGS=${@:-Cglabrata Spombe Rtoruloides Umaydis Rirregularis Ctropicalis Sstipitis Aoryzae Aterreus Prubens Ncrassa Chigginsianum Mcircinelloides233 Mcircinelloides77}
for o in $ORGS; do
  echo "== $(date -u +%FT%TZ) blast $o"
  $PY $P blast --query $ROOT/inputs/extended/$o.faa --label $o --threads 64 --engine $ENGINE
  echo "== $(date -u +%FT%TZ) build $o"
  $PY $P build --label $o --templates 393 --rules platform --engine $ENGINE
done
$PY $P cohort --engine $ENGINE
echo "== $(date -u +%FT%TZ) done"
