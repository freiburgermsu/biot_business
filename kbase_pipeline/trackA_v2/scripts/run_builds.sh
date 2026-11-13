#!/bin/bash
# Track A builds on poplar after run_blast_all.sh: gate (KBase translations of 276551/7/1, compared with the
# platform objects), full JGI proteomes, and Caecom1 on its KBase translations (post-hoc check if the
# platform Caecom1 build exists: pass CAECOM1_FINAL=<json> [CAECOM1_DRAFT=<json> CAECOM1_PC=<json>]).
set -euo pipefail
R=/scratch/afreiburger/biot_poplar/trackA_v2
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
export TRACKB_DIR=/scratch/afreiburger/biot_poplar/code
REF=$R/inputs/ref
cd $R
mkdir -p results/replay results/gate results/full results/caecom1_kbase
$PY code/trackA.py replay --ta $REF --out results/replay > results/replay/replay_stdout.json
$PY code/trackA.py build --ta $REF --hits work/blast/blast229/Phchr4_2_kbase/Phchr4_2_kbase.blast229.tsv \
  --label Phchr4_2_kbase --genome $REF/genome_276551_7_1_loc.json --out results/gate \
  --compare-pc $REF/proteinComp_276551_12_1.json --compare-draft $REF/draft_276551_13_1.json \
  --compare-final $REF/trackA_276551_15_1.json > results/gate/build_stdout.json
$PY code/scripts/assemble_full.py $R > results/assemble_stdout.json
$PY code/trackA.py build --ta $REF --hits work/assembled/Phchr4_2_full.blast229.tsv --label Phchr4_2_full \
  --genome $REF/genome_276551_7_1_loc.json --out results/full > results/full/Phchr4_2_build_stdout.json
$PY code/trackA.py build --ta $REF --hits work/blast/blast229/Caecom1_full/Caecom1_full.blast229.tsv --label Caecom1_full \
  --genome $REF/genome_276551_10_1_loc.json --out results/full > results/full/Caecom1_build_stdout.json
CMP=()
[ -n "${CAECOM1_FINAL:-}" ] && CMP+=(--compare-final "$CAECOM1_FINAL")
[ -n "${CAECOM1_DRAFT:-}" ] && CMP+=(--compare-draft "$CAECOM1_DRAFT")
[ -n "${CAECOM1_PC:-}" ] && CMP+=(--compare-pc "$CAECOM1_PC")
$PY code/trackA.py build --ta $REF --hits work/assembled/Caecom1_kbase.blast229.tsv --label Caecom1_kbase \
  --genome $REF/genome_276551_10_1_loc.json --out results/caecom1_kbase "${CMP[@]}" > results/caecom1_kbase/build_stdout.json
echo builds done
