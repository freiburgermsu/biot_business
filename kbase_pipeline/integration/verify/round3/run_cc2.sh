#!/usr/bin/env bash
set -euo pipefail
V=/scratch/afreiburger/biot_poplar/integration/verify5
cd $V
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
export BIOT_MSDB_DIR=$V/code/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry
export PYTHONHASHSEED=4242 OMP_NUM_THREADS=1
exec /scratch/afreiburger/venvs/biot/bin/python -I $V/code/kbase_pipeline/integration/cc/cc_full.py --out "$V/cc2/results" --stop-after "${1:-s10}"
