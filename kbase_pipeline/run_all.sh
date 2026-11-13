#!/usr/bin/env bash
# Run the whole local KBase fungal pipeline in dependency order (READ-ONLY with respect to KBase:
# nothing is saved to KBase and no KBase job is submitted; the fetch scripts only fill missing caches).
#
#   bash run_all.sh                 # every step:  precheck media expression cazyme atp pc cc export
#   bash run_all.sh pc cc export    # only the named steps, in the order given
#
# Dependency order (what each step reads from earlier ones):
#   media      -> media/out/*.json|tsv                      (read by atp_harness tests, pc, cc, kbase_export)
#   expression -> expression/out/Phchr4_2_expression_tpmlike_linear.tsv   (pc stage g E-Flux)
#   cazyme     -> cazyme_gating/reaction_mechanism_gprs_<org>.tsv, reaction_group_genes_<org>.tsv (pc f, cc e)
#   atp        -> atp_harness/results/ incl. the FITTED round-1-style Hfix model (--greedy), which only the
#                 legacy tests/exports read (test_extracellular.py, atp_harness/selftest.py, kbase_export step 1);
#                 the round-2 chains do NOT use it (pc_pipeline starts from the raw fixture; hydrogenosome_cc
#                 starts from its PINNED base hydrogenosome_cc/cache/Caesom1_curated.pinned.json)
#   pc         -> extracellular_gapfill_pc/models/Phch4_2_pc_final.json, results/stage_table.tsv, results/pc_chain/
#   cc         -> hydrogenosome_cc/results/Caecom1_cc_final_bio1_{nosterol,ergosterol}.json, CC_*.tsv
#   export     -> kbase_export/out, kbase_export/results (round-trip validation of the exports)
#
# Inputs that must already exist (checked by the precheck step): the gitignored KBase caches in */cache/,
# media/kbase_cache/, cazyme_gating/downloads_untrusted/ (Pfam HMMs, Phobius responses), the organism data
# under ../P_chrysosporium and ../C_churrovis, and the ModelSEED DB git checkout ~/Documents/ModelSEEDDatabase.
#
# ModelSEED DB pin: the checkout ~/Documents/ModelSEEDDatabase is shared with other projects and its branch can change
# while this pipeline runs (it did on 2026-11-13: ferredoxin-one-electron -> another branch, which halved the PFOR
# ferredoxin coefficient and changed the C. churrovis ATP yield). Every step therefore reads a read-only snapshot of
# the DB TSVs at MSDB_REV, exported through BIOT_MSDB_DIR (honoured by media/scripts/msdb.py, atp_harness/
# biot_model_tools.py, extracellular_gapfill_pc/scripts/common.py, hydrogenosome_cc/scripts/hydrogenosome.py).
# The snapshot is made once with 'git archive' (read-only on that repository) into atp_harness/cache/ (gitignored).
# Override: MSDB_REV=<commit> bash run_all.sh   (5389554a = branch ferredoxin-one-electron, used by all round-2 runs)
# Per-step logs: logs/<step>.log (gitignored by *.log). About 45-55 min with Gurobi.
set -euo pipefail
PY=~/Documents/py_venv/bin/python
ROOT="$(cd "$(dirname "$0")" && pwd)"
REPO="$(dirname "$ROOT")"
LOGS="$ROOT/logs"
mkdir -p "$LOGS"
MSDB_GIT="$HOME/Documents/ModelSEEDDatabase"
MSDB_REV="${MSDB_REV:-5389554a}"
export BIOT_MSDB_DIR="$ROOT/atp_harness/cache/ModelSEEDDatabase_${MSDB_REV}/Biochemistry"
ALL=(precheck media expression cazyme atp pc cc export)
STEPS=("$@"); [ ${#STEPS[@]} -eq 0 ] && STEPS=("${ALL[@]}")

need() { local miss=0; for f in "$@"; do [ -e "$f" ] || { echo "MISSING: $f"; miss=1; }; done; return $miss; }

pin_msdb() {
  # read-only snapshot of the top-level Biochemistry/*.tsv files at MSDB_REV (the only DB files the pipeline reads)
  [ -f "$BIOT_MSDB_DIR/REVISION" ] && return 0
  local tmp="$BIOT_MSDB_DIR.partial"; rm -rf "$tmp"; mkdir -p "$tmp"
  git -C "$MSDB_GIT" ls-tree --name-only "$MSDB_REV" Biochemistry/ | grep -E '^Biochemistry/[^/]+\.tsv$' \
    | xargs git -C "$MSDB_GIT" archive "$MSDB_REV" | tar -x --ignore-zeros -C "$tmp" --strip-components=1
  git -C "$MSDB_GIT" log -1 --format='%h %cd' "$MSDB_REV" > "$tmp/REVISION"
  mv "$tmp" "$BIOT_MSDB_DIR"
}

step_precheck() {
  echo "ModelSEED DB snapshot: $BIOT_MSDB_DIR @ $(cat "$BIOT_MSDB_DIR/REVISION") ($(ls "$BIOT_MSDB_DIR" | wc -l) files)"
  need "$PY" "$HOME/.kbase/token" "$BIOT_MSDB_DIR/REVISION" \
    "$REPO/P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv" \
    "$REPO/P_chrysosporium/Additonal_info/media_concentration_profile.csv" \
    "$REPO/P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz" \
    "$REPO/P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_proteins_20210419.aa.fasta.gz" \
    "$REPO/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3" \
    "$REPO/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_proteins_20171213.aa.fasta.gz" \
    "$ROOT/research_out/CFCMM_from_S11.mstemplate.json" \
    "$ROOT"/atp_harness/cache/{251530_2_2,251530_93_2,251530_94_7,251530_107_1,255060_31_1,255060_34_1,12998_5_7,25992_245_2}.json \
    "$ROOT"/media/kbase_cache/{fbamodel_Phch4_2_255060_31_1,fbamodel_Caesom1_255060_34_1,biochem_489_6_15_ids,biochem_489_6_5_ids}.json \
    "$ROOT"/expression/cache/255060_31_1.FBAModel.json \
    "$ROOT"/cazyme_gating/cache/{domain_Phchr4_2,domain_Caecom1,dms_2959_59_2}.json \
    "$ROOT"/cazyme_gating/downloads_untrusted/{pfam_hmm,phobius} \
    "$ROOT"/hydrogenosome_cc/cache/{12998_5_7.json,25992_306_1.json,251530_2_2.json,255060_34_1.json,Caesom1_curated.pinned.json} \
    "$ROOT"/hydrogenosome_cc/cache/round1_models/{Caecom1_hydrogenosome_gapfilled_bio1_nosterol.json,Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.json,G_bio1_nosterol_gapfilled_reactions.tsv,G_bio1_ergosterol_gapfilled_reactions.tsv}
  echo "precheck OK"
}

step_media() {
  cd "$ROOT/media/scripts"
  $PY fetch_kbase_fixtures.py                       # cached -> no network
  # fetch_kbase_biochem_ids.py has no cache check (always reads KBase): run it only if its outputs are missing
  [ -f ../kbase_cache/biochem_489_6_15_ids.json ] && [ -f ../kbase_cache/biochem_489_6_5_ids.json ] \
    || $PY fetch_kbase_biochem_ids.py
  $PY build_media.py
  mkdir -p ../out/checks
  $PY check_media.py | sed -n '/^{/,$p' > ../out/checks/check_media_stdout.json
  $PY test_media_utils.py
  # probe_gapfill_media.py is NOT run: it probes only the round-1 gapfilled sibling models (outcome probe).
}

step_expression() {
  cd "$ROOT/expression/scripts"
  $PY reconstruct_expression.py
  $PY test_fixture.py --solver glpk --glc 10      # GLPK = the solver of the recorded fixture outputs
}

step_cazyme() {
  mkdir -p "$ROOT/cazyme_gating/intermediate"
  # intermediate/run_all_log.txt (tracked) is the stdout of the last offline run
  bash "$ROOT/cazyme_gating/run_all.sh" --offline | tee "$ROOT/cazyme_gating/intermediate/run_all_log.txt"
}

step_atp() {
  cd "$ROOT/atp_harness"
  $PY fetch_fixtures.py                             # cached -> no network
  # default stage E is un-fitted (*_unfitted.json); --greedy ALSO writes the FITTED round-1-style
  # *_Hfix.json that test_extracellular.py, selftest.py and kbase_export step 1 read (labelled FITTED)
  $PY run_atp_tests.py --greedy
  $PY selftest.py
}

step_pc() {
  cd "$ROOT"
  $PY pc_pipeline.py                                # stages a0..h (h = direction QC; exits 0)
  cd "$ROOT/extracellular_gapfill_pc/scripts"
  $PY test_extracellular.py
}

step_cc() {
  bash "$ROOT/hydrogenosome_cc/run_all.sh"
}

step_export() {
  bash "$ROOT/kbase_export/run_all.sh"
}

pin_msdb   # always, before any step: a step must never fall back to the live, shared DB checkout
[ -n "$(ls "$BIOT_MSDB_DIR"/compound_*.tsv 2>/dev/null)" ] || { echo "ModelSEED DB snapshot is empty: $BIOT_MSDB_DIR"; exit 2; }
T_ALL=$(date +%s)
for s in "${STEPS[@]}"; do
  declare -F "step_$s" >/dev/null || { echo "unknown step '$s' (steps: ${ALL[*]})"; exit 2; }
  t0=$(date +%s)
  echo "=== $(date '+%F %T') step $s -> logs/$s.log"
  # errexit is ignored inside a '( ... ) || ...' list, so the subshell runs with set -e outside such a list
  set +e; ( set -e; "step_$s" ) > "$LOGS/$s.log" 2>&1; rc=$?; set -e
  [ $rc -eq 0 ] || { echo "FAILED: step $s (exit $rc); tail of logs/$s.log:"; tail -30 "$LOGS/$s.log"; exit $rc; }
  echo "    ok ($(( $(date +%s) - t0 )) s)"
  echo -e "$(date '+%F %T')\t$s\t$(( $(date +%s) - t0 ))" >> "$LOGS/run_all_timings.log"
done
echo "=== all requested steps done ($(( $(date +%s) - T_ALL )) s)"
