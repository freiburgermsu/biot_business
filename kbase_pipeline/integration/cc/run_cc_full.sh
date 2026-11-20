#!/usr/bin/env bash
# poplar runner: nohup bash code/kbase_pipeline/integration/cc/run_cc_full.sh [stop_after] > <out>.log 2>&1 &
# v2: CC_ROOT (default /scratch/afreiburger/biot_poplar/integration), CC_OUT (default cc/results, relative to CC_ROOT),
#     PYTHONHASHSEED (default 0), BIOT_PROCESSES (FVA workers, default 4) may be set by the caller.
set -euo pipefail
cd "${CC_ROOT:-/scratch/afreiburger/biot_poplar/integration}"
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
export BIOT_MSDB_DIR=$PWD/code/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry
export PYTHONHASHSEED="${PYTHONHASHSEED:-0}" OMP_NUM_THREADS=1 BIOT_PROCESSES="${BIOT_PROCESSES:-4}"
/scratch/afreiburger/venvs/biot/bin/python -I code/kbase_pipeline/integration/cc/cc_full.py --out "$PWD/${CC_OUT:-cc/results}" --stop-after "${1:-s10}"
