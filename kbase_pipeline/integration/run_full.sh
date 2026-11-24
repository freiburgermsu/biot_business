#!/usr/bin/env bash
# Full-gene pipeline (Phchr4_2 + Caecom1) from the VALIDATED INPUTS through both integration chains and the KBase
# export preparation, in dependency order. Compute runs on poplar; nothing touches KBase (no token on poplar, no
# writes, no jobs) and nothing is committed.
#
#   LOCAL   bash run_full.sh sync                      # mirror code + validated inputs -> poplar:$I/code (no credentials)
#   LOCAL   bash run_full.sh start <tag> [seed]        # ssh poplar: setsid nohup run_full.sh run <tag> <seed>
#   LOCAL   bash run_full.sh poll  <tag>               # tail the run log / DONE marker
#   POPLAR  bash run_full.sh run   <tag> [seed]        # the pipeline itself (foreground; 'start' wraps it in nohup)
#   POPLAR  bash run_full.sh export <tag> [seed]       # re-run only steps 6-7 in an existing run (refreshes the export
#                                                    # code from the mirror; the chain outputs are kept)
#   LOCAL   bash run_full.sh pull  <tag>               # copy the run's outputs back into the repo (replaces them)
#
# Run directory poplar:$I/<tag>/ : kbase_pipeline/ + P_chrysosporium/ is a FROZEN copy of the code mirror with every
# generated output removed first (empty outputs), logs/ holds per-step logs, input md5s and the output md5 manifest.
# Steps (dependency order):
#   1  P4 evidence   integration/pc/crc1_rbh.py      RBH of S. cerevisiae CRC1 from the existing Track A/B BLAST tables
#                                                    (BLAST itself is a validated input; not re-run)
#   2  V1 modules    integration/pc/make_kegg_module_table.py  (offline KEGG snapshot inputs/kegg_raw, 2026-11-13)
#                    + v2 A1: integration/pc/make_kegg_aa_table.py (offline snapshot inputs/kegg_raw_aa, 2026-11-20)
#   3a Phchr4_2      integration/pc/pc_full.py s0-s9 -> integration/pc/{results_v3,models}           } concurrently
#   3b Caecom1       integration/cc/cc_full.py s0-s10 -> integration/cc/results (+ results/models)    }
#   4  Pc post hoc   integration/pc/posthoc.py results_v3 (gapfill KOfam-EC annotation, V1 case table)
# v2 (2026-11-20): the Pc chain writes integration/pc/results_v2 (results_round3 = the v1 deliverable, kept unchanged)
# v3 (2026-11-24): the Pc chain writes integration/pc/results_v3 (results_v2 = the v2 deliverable, kept unchanged); the export
#                  scripts read results_v3. The Caecom1 v2 build is run separately (cc/run_cc_full.sh with CC_ROOT/CC_OUT).
#   5  hand-off      Pc final model -> integration/export/inputs/ ; Cc final variant models -> integration/cc/models/
#   6  export prep   integration/export/build_exports.py, build_media.py, build_expression.py,
#                    validate_exports.py --org Phchr4_2 / --org Caecom1, build_payloads.py
#                    (kbase_readonly_checks.py needs the KBase token, so it is NOT run here: its read-only result
#                     export/checks/kbase_readonly_checks.json is a cached input, like kbase_export/cache/)
# Determinism: PYTHONHASHSEED=<seed> (default 0) for every step; Gurobi Threads 8 for the Pc chain and the export
# validation (gurobi.env in their working directory; as in the verified runs), 1 thread for Cc (cc_audits sets it).
set -Eeuo pipefail                                 # -E: the ERR trap also fires inside do_export
I=/scratch/afreiburger/biot_poplar/integration
PY=/scratch/afreiburger/venvs/biot/bin/python
SSH="ssh -o BatchMode=yes"
cmd="${1:-}"; shift || true
HERE="$(cd "$(dirname "$0")" && pwd)"

if [ "$cmd" = "sync" ]; then                       # ---------------------------------------------------------- LOCAL
  [ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
  bash "$HERE/pc/run_pc_full.sh" sync
  bash "$HERE/cc/sync_poplar.sh"
  P="$(cd "$HERE/.." && pwd)"                      # kbase_pipeline
  cd "$P"
  rsync -a -R -e "$SSH" \
    integration/run_full.sh integration/pc/posthoc.py integration/pc/make_kegg_module_table.py \
    integration/pc/make_kegg_aa_table.py integration/pc/aa_pass.py integration/pc/v2_fixes.py \
    integration/export/build_exports.py integration/export/build_media.py integration/export/build_expression.py \
    integration/export/validate_exports.py integration/export/build_payloads.py \
    integration/export/checks/kbase_readonly_checks.json \
    kbase_export/*.py kbase_export/cache/ \
    media/kbase_cache/biochem_489_6_15_ids.json \
    expression/out/Phchr4_2_expression_log2tpmlike.tsv expression/out/Phchr4_2_expression_tpmlike_linear.tsv \
    poplar:"$I/code/kbase_pipeline/"
  echo "synced (pc + cc + export) to poplar:$I/code"
  exit 0
fi

if [ "$cmd" = "start" ]; then                      # ---------------------------------------------------------- LOCAL
  tag="${1:?tag}"; seed="${2:-0}"
  [ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
  # mkdir/cd must not share the backgrounded '&&' list, or a subshell keeps the ssh channel open
  $SSH poplar "mkdir -p $I/$tag.launch; cd $I; setsid nohup bash $I/code/kbase_pipeline/integration/run_full.sh run $tag $seed > $I/$tag.launch/run_full.log 2>&1 < /dev/null & echo started $tag seed $seed"
  exit 0
fi

if [ "$cmd" = "poll" ]; then                       # ---------------------------------------------------------- LOCAL
  tag="${1:?tag}"
  [ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
  $SSH poplar "tail -n 25 $I/$tag.launch/run_full.log; ls $I/$tag/logs/DONE $I/$tag/logs/FAILED 2>/dev/null || true"
  exit 0
fi

if [ "$cmd" = "pull" ]; then                       # ---------------------------------------------------------- LOCAL
  tag="${1:?tag}"
  [ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
  P="$(cd "$HERE/.." && pwd)"; R="poplar:$I/$tag/kbase_pipeline"
  $SSH poplar "test -f $I/$tag/logs/DONE" || { echo "run $tag not DONE"; exit 1; }
  # --delete keeps the repo copy equal to the run; files that are not chain outputs (pulled logs, verifier tables) are kept
  # results_v3/{post,t1,thiamine,scan_v2} are written by pc/diagnostics/v3 scripts, not by the chain: kept
  rsync -a --delete -e "$SSH" --exclude run.log --exclude post --exclude t1 --exclude thiamine --exclude scan_v2 \
    --exclude 'A1_why_not_captured*' "$R/integration/pc/results_v3/" "$P/integration/pc/results_v3/"
  rsync -a -e "$SSH" "$R/integration/pc/inputs/crc1_rbh_evidence.tsv" "$R/integration/pc/inputs/kegg_modules_2026-11-13.tsv" \
    "$R/integration/pc/inputs/kegg_modules_aa_2026-11-20.tsv" "$R/integration/pc/inputs/kegg_module_reactions_aa_2026-11-20.tsv" \
    "$P/integration/pc/inputs/"
  rsync -a --delete -e "$SSH" --exclude models --exclude 'CCF_verifier2_*' --exclude verifier_round2 \
    "$R/integration/cc/results/" "$P/integration/cc/results/"
  rsync -a --delete -e "$SSH" "$R/integration/cc/models/" "$P/integration/cc/models/"
  for d in inputs out media staging results payloads; do
    rsync -a --delete -e "$SSH" --exclude superseded "$R/integration/export/$d/" "$P/integration/export/$d/"
  done
  rsync -a -e "$SSH" "poplar:$I/$tag/logs/" "$P/integration/verify/full/logs_$tag/"
  echo "pulled $tag"
  exit 0
fi

if [ "$cmd" != "run" ] && [ "$cmd" != "export" ]; then
  echo "usage: $0 sync | start <tag> [seed] | poll <tag> | run <tag> [seed] | export <tag> [seed] | pull <tag>"; exit 2
fi

# ================================================================================================= POPLAR: run
tag="${1:?tag}"; seed="${2:-0}"
RUN="$I/$tag"
L="$RUN/logs"
K="$RUN/kbase_pipeline"
ts() { date '+%F %T'; }
fail() { echo "$(ts) FAILED: $*" | tee -a "$L/steps.log"; touch "$L/FAILED"; exit 1; }
step() { echo "$(ts) $*" | tee -a "$L/steps.log"; }
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic PYTHONHASHSEED="$seed"
export BIOT_MSDB_DIR="$K/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry"
export BIOT_TPM_ANNO="$RUN/P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv"
export BIOT_DOMAIN_SOURCE=full BIOT_PROCESSES=4

do_export() {
  step "6 export preparation (no KBase access)"
  mkdir -p "$RUN/work_export"; printf 'Threads 8\n' > "$RUN/work_export/gurobi.env"
  cd "$RUN/work_export"
  for s in build_exports build_media build_expression; do
    "$PY" -I "$K/integration/export/$s.py" > "$L/6_$s.log" 2>&1
  done
  "$PY" -I "$K/integration/export/validate_exports.py" --org Phchr4_2 > "$L/6_validate_Phchr4_2.log" 2>&1
  "$PY" -I "$K/integration/export/validate_exports.py" --org Caecom1 > "$L/6_validate_Caecom1.log" 2>&1
  "$PY" -I "$K/integration/export/build_payloads.py" > "$L/6_build_payloads.log" 2>&1
  step "7 output manifest"
  (cd "$K/integration" && find pc/inputs/crc1_rbh_evidence.tsv pc/inputs/kegg_modules_2026-11-13.tsv pc/results_v3 \
     pc/inputs/kegg_modules_aa_2026-11-20.tsv pc/inputs/kegg_module_reactions_aa_2026-11-20.tsv \
     pc/models cc/results cc/models export/inputs export/out export/media export/staging export/results export/payloads \
     -type f -print0 | sort -z | xargs -0 md5sum) > "$L/output_md5.txt"
  step "DONE"
  rm -f "$L/FAILED"; touch "$L/DONE"
}

if [ "$cmd" = "export" ]; then                     # resume: steps 6-7 only, on an existing run with finished chains
  [ -f "$K/integration/export/inputs/Phchr4_2_pc_full_final.json" ] || { echo "no chain outputs in $RUN"; exit 1; }
  trap 'fail "line $LINENO"' ERR
  step "export resume (seed $seed): refresh export code from the mirror, clear export outputs"
  for f in integration/export/build_exports.py integration/export/build_media.py integration/export/build_expression.py \
           integration/export/validate_exports.py integration/export/build_payloads.py \
           integration/export/checks/kbase_readonly_checks.json kbase_export/export_fbamodel.py \
           kbase_export/validate_export.py kbase_export/fetch_typespec.py; do
    cp -p "$I/code/kbase_pipeline/$f" "$K/$f"; md5sum "$K/$f" >> "$L/export_resume_code_md5.txt"
  done
  rm -rf "$K/integration/export/out" "$K/integration/export/media" "$K/integration/export/staging" \
         "$K/integration/export/results" "$K/integration/export/payloads"
  do_export
  exit 0
fi

[ -e "$RUN" ] && { echo "$RUN exists: refusing to run into non-empty outputs"; exit 1; }
mkdir -p "$L"
trap 'fail "line $LINENO"' ERR

step "freeze code mirror $I/code -> $RUN (seed $seed)"
cp -a "$I/code/." "$RUN/"
# generated outputs never come from the mirror (empty outputs); inputs stay
rm -rf "$K/integration/pc/results" "$K/integration/pc/results_round3" "$K/integration/pc/results_v2" "$K/integration/pc/results_v3" "$K/integration/pc/models" \
       "$K/integration/pc/inputs/crc1_rbh_evidence.tsv" "$K/integration/pc/inputs/kegg_modules_2026-11-13.tsv" \
       "$K/integration/pc/inputs/kegg_modules_aa_2026-11-20.tsv" "$K/integration/pc/inputs/kegg_module_reactions_aa_2026-11-20.tsv" \
       "$K/integration/cc/results" "$K/integration/cc/models" \
       "$K/integration/export/inputs" "$K/integration/export/out" "$K/integration/export/media" \
       "$K/integration/export/staging" "$K/integration/export/results" "$K/integration/export/payloads"
find "$RUN" -name __pycache__ -type d -prune -exec rm -rf {} +
(cd "$RUN" && find kbase_pipeline P_chrysosporium -type f -print0 | sort -z | xargs -0 md5sum) > "$L/input_md5.txt"

step "1 P4 crc1_rbh (Track A/B BLAST tables -> CRC1 RBH)"
"$PY" -I "$K/integration/pc/crc1_rbh.py" --out "$K/integration/pc/inputs/crc1_rbh_evidence.tsv" > "$L/1_crc1_rbh.log" 2>&1
step "2 V1 KEGG module table (offline snapshot)"
"$PY" -I "$K/integration/pc/make_kegg_module_table.py" > "$L/2_kegg_modules.log" 2>&1
"$PY" -I "$K/integration/pc/make_kegg_aa_table.py" > "$L/2_kegg_aa_modules.log" 2>&1

step "3a Phchr4_2 pc_full s0-s9 | 3b Caecom1 cc_full s0-s10 (concurrent)"
mkdir -p "$RUN/work_pc" "$RUN/work_cc"
printf 'Threads 8\n' > "$RUN/work_pc/gurobi.env"
( cd "$RUN/work_pc"
  PC_FULL_RESULTS="$K/integration/pc/results_v3" PC_FULL_MODELS="$K/integration/pc/models" \
  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 \
  "$PY" -I "$K/integration/pc/pc_full.py" > "$L/3a_pc_full.log" 2>&1 ) &
PID_PC=$!
( cd "$RUN/work_cc"
  OMP_NUM_THREADS=1 "$PY" -I "$K/integration/cc/cc_full.py" --out "$K/integration/cc/results" --stop-after s10 \
  > "$L/3b_cc_full.log" 2>&1 ) &
PID_CC=$!
rc=0; wait $PID_PC || rc=$?; [ $rc -eq 0 ] || fail "pc_full exit $rc (see $L/3a_pc_full.log)"
step "3a done"
rc=0; wait $PID_CC || rc=$?; [ $rc -eq 0 ] || fail "cc_full exit $rc (see $L/3b_cc_full.log)"
step "3b done"

step "4 Pc posthoc"
"$PY" -I "$K/integration/pc/posthoc.py" "$K/integration/pc/results_v3" > "$L/4_posthoc.log" 2>&1

step "5 hand-off of final models to the export"
mkdir -p "$K/integration/export/inputs" "$K/integration/cc/models"
cp -p "$K/integration/pc/models/Phchr4_2_pc_full_final.json" "$K/integration/export/inputs/"
cp -p "$K/integration/cc/results/models/"*.json "$K/integration/cc/models/"    # finals (export) + stage models

do_export
