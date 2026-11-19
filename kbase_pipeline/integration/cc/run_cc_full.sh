#!/usr/bin/env bash
# poplar runner: nohup bash code/kbase_pipeline/integration/cc/run_cc_full.sh [stop_after] > cc/run_cc_full.log 2>&1 &
set -euo pipefail
cd /scratch/afreiburger/biot_poplar/integration
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
export BIOT_MSDB_DIR=$PWD/code/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry
export PYTHONHASHSEED=0 OMP_NUM_THREADS=1
/scratch/afreiburger/venvs/biot/bin/python -I code/kbase_pipeline/integration/cc/cc_full.py --out "$PWD/cc/results" --stop-after "${1:-s10}"
