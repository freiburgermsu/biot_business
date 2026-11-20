#!/usr/bin/env bash
# v2 post-run checks on poplar for one pc_full run directory (read-only on the run's models):
#   posthoc.py, aa_why.py (into the run's results), the round-3 verifier's independent checker (simulation medium: all
#   tests; defined medium: F/G), AOX route probe, amino-acid de novo probe, strict C-unbalanced scan.
# usage (poplar): bash post_v2.sh <run_dir>       (run_dir = PC_RUN_DIR of run_pc_full.sh)
set -euo pipefail
D="$1"; I=/scratch/afreiburger/biot_poplar/integration; C="$D/code_frozen"; PY=/scratch/afreiburger/venvs/biot/bin/python
V="$I/code/kbase_pipeline/integration/verify/round3"; OUT="$D/post"; mkdir -p "$OUT"
mkdir -p "$D/tmp"; export TMPDIR="$D/tmp"
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic BIOT_MSDB_DIR="$C/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry"
F="$D/models/Phchr4_2_pc_full_final.json"; KO="$C/full_annotation/pfam_kofam/results/gene_ko_Phchr4_2.tsv"
cd "$D"
$PY -I "$C/integration/pc/posthoc.py" "$D/results" > "$OUT/posthoc.log" 2>&1
$PY -I "$C/integration/pc/aa_why.py" --ta /scratch/afreiburger/biot_poplar/trackA_v2 \
   --v1 "$I/full_run3/kbase_pipeline/integration/pc/models" --v1-results "$I/full_run3/kbase_pipeline/integration/pc/results_round3" \
   --out "$D/results" > "$OUT/aa_why.log" 2>&1
$PY -I "$V/indep_verify.py" --model "$F" --org Pc --biomass bio1 --medium "$C/media/out/MaltExtract_aerobic.json" --supp '{}' \
   --msdb "$BIOT_MSDB_DIR" --gene-ko "$KO" --out "$OUT/indep" --tag v2Pc --bt "$C/atp_harness" --tests ABCDEFGHI > "$OUT/indep_sim.log" 2>&1
$PY -I "$V/indep_verify.py" --model "$F" --org Pc --biomass bio1 --medium "$C/media/out/KirkDefined_aerobic.json" --supp '{}' \
   --msdb "$BIOT_MSDB_DIR" --gene-ko "$KO" --out "$OUT/indep" --tag v2Pc_KirkDefined --bt "$C/atp_harness" --tests FG > "$OUT/indep_kirk.log" 2>&1
$PY -I "$V/aox_route_probe.py" "$F" > "$OUT/aox_route_probe.txt" 2>&1
$PY -I "$V/aa_stage_probe.py" "$C/media/out/KirkDefined_aerobic.json" "$D/models/pc_full_s3.json" "$D/models/pc_full_s4.json" "$F" > "$OUT/aa_stage_probe_kirk.txt" 2>&1
$PY -I "$V/c_unbalanced_scan.py" "$F" > "$OUT/c_unbalanced_scan.txt" 2>&1
echo DONE > "$OUT/DONE"
