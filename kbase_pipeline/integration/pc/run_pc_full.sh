#!/usr/bin/env bash
# P. chrysosporium full-gene integration chain. Two halves:
#   bash run_pc_full.sh sync                 # LOCAL: rsync code + read-only inputs to poplar (no credentials, no dotfiles)
#   bash run_pc_full.sh run [pc_full args]   # POPLAR: freeze the code, run pc_full.py under nohup (log in integration/pc/)
#        PC_RUN_DIR=<dir> (v2, optional): run in <dir> instead of $REMOTE/pc (separate dev / determinism runs);
#        PYTHONHASHSEED is passed through from the caller's environment
#   bash run_pc_full.sh pull                 # LOCAL: copy small results back (models stay on poplar)
# Poplar layout: code      /scratch/afreiburger/biot_poplar/integration/code/kbase_pipeline/...   (rsynced mirror)
#                run       /scratch/afreiburger/biot_poplar/integration/pc/{code_frozen,results,models,run.log}
set -euo pipefail
REMOTE=/scratch/afreiburger/biot_poplar/integration
SSH="ssh -o BatchMode=yes"
cmd="${1:-}"; shift || true

if [ "$cmd" = "sync" ]; then
  [ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
  P="$(cd "$(dirname "$0")/../.." && pwd)"          # kbase_pipeline
  R="$REMOTE/code/kbase_pipeline"
  $SSH poplar "mkdir -p $R $REMOTE/code/P_chrysosporium/Pchry_transcriptomics_data $REMOTE/pc"
  cd "$P"
  rsync -a -R -e "$SSH" \
    atp_harness/biot_model_tools.py atp_harness/cache/251530_2_2.json atp_harness/cache/251530_107_1.json \
    atp_harness/cache/12998_5_7.json atp_harness/cache/ModelSEEDDatabase_5389554a \
    media/out/ extracellular_gapfill_pc/scripts/ extracellular_gapfill_pc/results/stage_table.tsv \
    expression/scripts/gpr_expression.py expression/out/Phchr4_2_expression_tpmlike_linear.tsv \
    full_annotation/dbcan/reaction_mechanism_gprs_Phchr4_2.tsv full_annotation/dbcan/reaction_mechanism_genes_Phchr4_2.tsv \
    full_annotation/pfam_kofam/results/gene_ko_Phchr4_2.tsv full_annotation/pfam_kofam/results/gene_pfam_Phchr4_2.tsv \
    full_annotation/pfam_kofam/results/ko_focus_Phchr4_2.tsv full_annotation/pfam_kofam/results/pfam_domains_Phchr4_2.tsv.gz \
    full_annotation/pfam_kofam/results/cog_hits_Phchr4_2.tsv.gz full_annotation/pfam_kofam/intermediate/ko_list_2025-11-03.tsv \
    full_annotation/pfam_kofam/results/kofam_hits_Phchr4_2.tsv.gz \
    trackA_v2/results/full/Phchr4_2_full.fbamodel.json trackB_v2/results/etc_gpr_map_Phchr4_2.tsv \
    trackB_v2/results/verify/platform_v5_vs_v3_complexI_Phchr4_2.tsv \
    integration/pc/pc_full.py integration/pc/evidence.py integration/pc/crc1_rbh.py integration/pc/run_pc_full.sh \
    integration/pc/v2_fixes.py integration/pc/aa_pass.py integration/pc/make_kegg_aa_table.py integration/pc/aa_why.py \
    integration/pc/posthoc.py integration/pc/make_kegg_module_table.py integration/pc/v3_gpr.py integration/pc/v4_links.py \
    integration/pc/inputs/ \
    poplar:"$R/"
  rsync -a -e "$SSH" ../P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv \
    poplar:"$REMOTE/code/P_chrysosporium/Pchry_transcriptomics_data/"
  echo "synced to poplar:$R"
  exit 0
fi

if [ "$cmd" = "run" ]; then
  RUN_DIR="${PC_RUN_DIR:-$REMOTE/pc}"
  mkdir -p "$RUN_DIR" && cd "$RUN_DIR"
  rm -rf code_frozen && cp -a "$REMOTE/code/kbase_pipeline" code_frozen     # other sessions may re-sync code/ mid-run
  export BIOT_MSDB_DIR="$RUN_DIR/code_frozen/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry"
  export BIOT_TPM_ANNO="$REMOTE/code/P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv"
  export BIOT_DOMAIN_SOURCE=full BIOT_PROCESSES=4 GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
  export PC_FULL_RESULTS="$RUN_DIR/results" PC_FULL_MODELS="$RUN_DIR/models"
  export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
  mkdir -p "$RUN_DIR/tmp" && export TMPDIR="$RUN_DIR/tmp"          # v2: optlang/cobra temp LP files stay in the run dir
  printf 'Threads 8\n' > gurobi.env                                           # cap for any solver created with defaults
  ( cd code_frozen/integration/pc && /scratch/afreiburger/venvs/biot/bin/python -I make_kegg_aa_table.py ) > kegg_aa.log 2>&1
  nohup /scratch/afreiburger/venvs/biot/bin/python -I code_frozen/integration/pc/pc_full.py "$@" > run.log 2>&1 &
  echo "pid $!"
  exit 0
fi

if [ "$cmd" = "pull" ]; then
  [ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
  P="$(cd "$(dirname "$0")" && pwd)"
  rsync -a -e "$SSH" --exclude '*.json.gz' poplar:"$REMOTE/pc/results/" "$P/results/"
  rsync -a -e "$SSH" poplar:"$REMOTE/pc/run.log" "$P/results/run.log"
  exit 0
fi
echo "usage: $0 sync|run|pull"; exit 2
