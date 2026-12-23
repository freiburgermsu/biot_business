#!/usr/bin/env bash
# Mirror the inputs cc_full.py needs into poplar:<root>/code/kbase_pipeline/ (same relative layout, so the round-2
# modules resolve their paths unchanged). No --delete; no credentials.
# v2: root = $CC_ROOT (default /scratch/afreiburger/biot_poplar/integration); the v2 build uses its own root
# (/scratch/afreiburger/biot_poplar/integration_ccv2) so a concurrent Phchr4_2 sync cannot change the code it runs.
# Shared files outside integration/cc and hydrogenosome_cc must equal git HEAD (refuses to sync otherwise).
set -euo pipefail
[ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env
KP="$(cd "$(dirname "$0")/../.." && pwd)"
ROOT="${CC_ROOT:-/scratch/afreiburger/biot_poplar/integration}"
DST="poplar:$ROOT/code/kbase_pipeline/"
cd "$KP"
SHARED="atp_harness/biot_model_tools.py extracellular_gapfill_pc/scripts/extracellular.py extracellular_gapfill_pc/scripts/common.py
  media/out/MaltExtract_anaerobic.json media/out/MaltExtract_anaerobic_gapfill.json"
if ! git diff --quiet HEAD -- $SHARED; then
  echo "shared inputs differ from git HEAD (another session is editing them): $SHARED" >&2; exit 2
fi
ssh -o BatchMode=yes poplar "mkdir -p $ROOT/code/kbase_pipeline $ROOT/cc"
rsync -aR --checksum -e "ssh -o BatchMode=yes" \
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
  integration/pc/v3_gpr.py integration/pc/v4_links.py \
  integration/cc/inputs/kegg_modules_2026-11-13.tsv integration/cc/inputs/kegg_modules_aa_2026-11-20.tsv \
  integration/cc/inputs/kegg_modules_terpenoid_2026-11-20.tsv integration/cc/inputs/kegg_module_reactions_cc_2026-11-20.tsv \
  integration/verify/round3/indep_verify.py integration/verify/round3/geneless_with_gene_scan.py \
  integration/verify/round3/compare_runs.py integration/cc/verify/v2_verify.sh \
  "$DST"
echo synced to "$ROOT"
