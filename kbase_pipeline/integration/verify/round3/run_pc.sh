#!/usr/bin/env bash
set -euo pipefail
V=/scratch/afreiburger/biot_poplar/integration/verify5
cd $V/pc
export BIOT_MSDB_DIR="$V/code/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry"
export BIOT_TPM_ANNO="$V/code/P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv"
export BIOT_DOMAIN_SOURCE=full BIOT_PROCESSES=4 GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
export PC_FULL_RESULTS="$V/pc/results" PC_FULL_MODELS="$V/pc/models"
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
printf "Threads 8\n" > gurobi.env
exec /scratch/afreiburger/venvs/biot/bin/python -I $V/code/kbase_pipeline/integration/pc/pc_full.py "$@"
