#!/usr/bin/env bash
# Mirror the inputs cc_full.py needs into poplar:/scratch/afreiburger/biot_poplar/integration/code/kbase_pipeline/
# (same relative layout, so the round-2 modules resolve their paths unchanged). No --delete; no credentials.
set -euo pipefail
[ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env
KP="$(cd "$(dirname "$0")/../.." && pwd)"
DST=poplar:/scratch/afreiburger/biot_poplar/integration/code/kbase_pipeline/
ssh -o BatchMode=yes poplar "mkdir -p /scratch/afreiburger/biot_poplar/integration/code/kbase_pipeline /scratch/afreiburger/biot_poplar/integration/cc"
cd "$KP"
rsync -aR -e "ssh -o BatchMode=yes" \
  atp_harness/biot_model_tools.py atp_harness/cache/251530_2_2.json atp_harness/cache/12998_5_7.json \
  atp_harness/cache/ModelSEEDDatabase_5389554a \
  hydrogenosome_cc/scripts/hydrogenosome.py hydrogenosome_cc/scripts/cc_audits.py hydrogenosome_cc/scripts/cc_curation.py \
  hydrogenosome_cc/scripts/cc_gapfill.py hydrogenosome_cc/scripts/cc_chain.py hydrogenosome_cc/scripts/build_cc_model.py \
  hydrogenosome_cc/scripts/cc_cazy.py hydrogenosome_cc/cache/12998_5_7.json \
  extracellular_gapfill_pc/scripts/extracellular.py extracellular_gapfill_pc/scripts/common.py \
  cazyme_gating/cache/domain_Caecom1.json cazyme_gating/cache/dms_2959_59_2.json \
  media/out/MaltExtract_anaerobic.json media/out/MaltExtract_anaerobic_gapfill.json \
  full_annotation/pfam_kofam/results/gene_ko_Caecom1.tsv full_annotation/pfam_kofam/results/kofam_hits_Caecom1.tsv.gz \
  full_annotation/pfam_kofam/results/gene_pfam_Caecom1.tsv full_annotation/pfam_kofam/intermediate/ko_list_2025-11-03.tsv \
  full_annotation/dbcan/reaction_mechanism_gprs_Caecom1.tsv full_annotation/dbcan/reaction_mechanism_genes_Caecom1.tsv \
  full_annotation/dbcan/gained_genes_detail.tsv \
  trackB_v2/results/hydrogenosome_gpr_evidence_Caecom1.tsv \
  trackA_v2/results/full/Caecom1_full.fbamodel.json \
  integration/cc/cc_full.py integration/cc/cc_full_lib.py integration/cc/run_cc_full.sh \
  "$DST"
echo synced
