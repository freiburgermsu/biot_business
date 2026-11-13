#!/usr/bin/env bash
# Export + validate the current fixture-derived curated models. Read-only on KBase.
# Run from anywhere: paths are relative to this script's directory.
set -euo pipefail
cd "$(dirname "$0")"
PY=~/Documents/py_venv/bin/python
A=../atp_harness/results
H=../hydrogenosome_cc/results
X=../extracellular_gapfill_pc
mkdir -p out results
f() { grep -v -e '^Set parameter' -e '^Academic license' -e '^modelseedpy ' -e '^cobrakbase ' || true; }

$PY fetch_typespec.py | f

# 1. P. chrysosporium: curated + CFCMM-ETC-grafted + H-fixed (atp_harness) on 255060/31/1
$PY export_fbamodel.py $A/Phch4_2_curated_grafted_Hfix.json 255060/31/1 out/Phch4_2_curated_grafted_Hfix.fbamodel.json \
    --model-id Phch4_2_curated_grafted_Hfix --name Phch4_2_curated_grafted_Hfix \
    --provenance-tsv $A/C_Phch4_2_direction_log.tsv --provenance-tsv $A/C_D_Phch4_2_audit_log.tsv \
    --provenance-tsv $A/D_Phch4_2_graft_log.tsv --provenance-tsv $A/E_Phch4_2_greedy_overyield_log.tsv \
    --provenance-tsv $A/E_Phch4_2_Hfix_changes.tsv | f
$PY validate_export.py $A/Phch4_2_curated_grafted_Hfix.json 255060/31/1 out/Phch4_2_curated_grafted_Hfix.fbamodel.json --atp phchr \
    --media-json ../media/out/MaltExtract_aerobic.json | f

# 2. C. churrovis: hydrogenosome ATP-ready model (hydrogenosome_cc) on 255060/34/1
$PY export_fbamodel.py $H/Caecom1_hydrogenosome.json 255060/34/1 out/Caecom1_hydrogenosome.fbamodel.json \
    --model-id Caecom1_hydrogenosome --name Caecom1_hydrogenosome \
    --provenance-tsv $A/C_Caesom1_direction_log.tsv --provenance-tsv $A/C_Caesom1_audit_log.tsv \
    --provenance-tsv $H/S2_hydrogenosome_edit_log.tsv --provenance-tsv $H/S3_audit_log.tsv | f
$PY validate_export.py $H/Caecom1_hydrogenosome.json 255060/34/1 out/Caecom1_hydrogenosome.fbamodel.json --atp caecom \
    --media-json ../media/out/MaltExtract_anaerobic.json | f

# 3. secondary: C. churrovis gapfilled for bio1_ergosterol (biomass at (0,0), media EX bounds, new compounds)
# [run_all round 2] the input is the ROUND-1 gapfill_cc.py model (superseded, no longer regenerated): run only if present
if [ -f $H/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.json ]; then
  $PY export_fbamodel.py $H/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.json 255060/34/1 \
      out/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.fbamodel.json \
      --model-id Caecom1_hydrogenosome_gapfilled_bio1_ergosterol --name Caecom1_hydrogenosome_gapfilled_bio1_ergosterol \
      --provenance-tsv $A/C_Caesom1_direction_log.tsv --provenance-tsv $A/C_Caesom1_audit_log.tsv \
      --provenance-tsv $H/S2_hydrogenosome_edit_log.tsv --provenance-tsv $H/S3_audit_log.tsv \
      --provenance-tsv $H/G_bio1_ergosterol_gapfilled_reactions.tsv | f
  $PY validate_export.py $H/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.json 255060/34/1 \
      out/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.fbamodel.json --atp caecom \
      --media-json ../media/out/MaltExtract_anaerobic.json | f
fi

# 4. secondary: P. chrysosporium extracellular + gapfilled (pseudo-compounds glucan_unit, ca_unit_*)
if [ -f $X/models/Phch4_2_gapfilled_B_malt_minimal.json ]; then
  $PY export_fbamodel.py $X/models/Phch4_2_gapfilled_B_malt_minimal.json 255060/31/1 \
      out/Phch4_2_gapfilled_B_malt_minimal.fbamodel.json \
      --model-id Phch4_2_gapfilled_B_malt_minimal --name Phch4_2_gapfilled_B_malt_minimal \
      --provenance-tsv $A/C_Phch4_2_direction_log.tsv --provenance-tsv $A/C_D_Phch4_2_audit_log.tsv \
      --provenance-tsv $A/D_Phch4_2_graft_log.tsv --provenance-tsv $A/E_Phch4_2_greedy_overyield_log.tsv \
      --provenance-tsv $A/E_Phch4_2_Hfix_changes.tsv --provenance-tsv $X/results/01_extracellular_reactions.tsv \
      --provenance-tsv $X/results/02_transporters_added.tsv --provenance-tsv $X/results/04A_gapfilled_reactions.tsv \
      --provenance-tsv $X/results/04B_gapfilled_reactions.tsv | f
  $PY validate_export.py $X/models/Phch4_2_gapfilled_B_malt_minimal.json 255060/31/1 \
      out/Phch4_2_gapfilled_B_malt_minimal.fbamodel.json --atp phchr \
      --media-json ../media/out/MaltExtract_aerobic.json --media-json $X/results/04B_minimal_medium.json | f
fi

# 5. ROUND 2 final models (added by the top-level run_all.sh round 2): the current deliverables
P=$X/results/pc_chain
if [ -f $X/models/Phch4_2_pc_final.json ]; then
  $PY export_fbamodel.py $X/models/Phch4_2_pc_final.json 255060/31/1 out/Phch4_2_pc_final.fbamodel.json \
      --model-id Phch4_2_pc_final --name Phch4_2_pc_final \
      --provenance-tsv $P/a0_direction_log.tsv --provenance-tsv $P/a0_audit_log.tsv --provenance-tsv $P/a0_graft_log.tsv \
      --provenance-tsv $P/a1_m0_H_rebalance.tsv --provenance-tsv $P/a2_round1_constraint_evidence.tsv \
      --provenance-tsv $P/b_quinone_changes.tsv --provenance-tsv $P/c_acetate_route_changes.tsv \
      --provenance-tsv $P/d0_prep_changes.tsv --provenance-tsv $P/d0_transporters_added_and_candidates.tsv \
      --provenance-tsv $P/d3_gapfilled_reactions.tsv --provenance-tsv $P/f_extracellular_reactions.tsv | f
  $PY validate_export.py $X/models/Phch4_2_pc_final.json 255060/31/1 out/Phch4_2_pc_final.fbamodel.json --atp phchr \
      --media-json ../media/out/MaltExtract_aerobic.json --media-json ../media/out/MaltExtract_aerobic_gapfill.json | f
fi
if [ -f $H/Caecom1_cc_final_bio1_nosterol.json ]; then
  $PY export_fbamodel.py $H/Caecom1_cc_final_bio1_nosterol.json 255060/34/1 out/Caecom1_cc_final_bio1_nosterol.fbamodel.json \
      --model-id Caecom1_cc_final_bio1_nosterol --name Caecom1_cc_final_bio1_nosterol \
      --provenance-tsv $A/C_Caesom1_direction_log.tsv --provenance-tsv $A/C_Caesom1_audit_log.tsv \
      --provenance-tsv $H/S2_hydrogenosome_edit_log.tsv --provenance-tsv $H/S3_audit_log.tsv \
      --provenance-tsv $H/CC_A_audit_fixes.tsv --provenance-tsv $H/CC_B_direction_decisions.tsv \
      --provenance-tsv $H/CC_C_bio1_nosterol_gapfilled_reactions.tsv | f
  $PY validate_export.py $H/Caecom1_cc_final_bio1_nosterol.json 255060/34/1 out/Caecom1_cc_final_bio1_nosterol.fbamodel.json \
      --atp caecom --media-json ../media/out/MaltExtract_anaerobic.json --media-json ../media/out/MaltExtract_anaerobic_gapfill.json | f
fi

$PY selftest.py | f
$PY summarize.py | f
