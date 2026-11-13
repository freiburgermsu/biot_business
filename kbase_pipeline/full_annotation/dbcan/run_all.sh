#!/usr/bin/env bash
# Full-proteome dbCAN V10 CAZyme gating (kbase_pipeline/full_annotation/dbcan). See README.md.
#   Stage A (poplar, done once): scripts/hmmsearch_dbcan.py -> hits/{control,full}_<org>.hits.csv (rsynced back)
#   Stage B (local, this script): build the combined hit table, then cazyme_gating steps 1, 2, 3, 4, 6 (copies in scripts/),
#            then the control/diff report. s00 (Pfam scan) and s05 (energy markers) are not re-run: s02 reads the
#            cazyme_gating local Pfam scan (full proteome) read-only, and energy markers are outside this task.
# Network: KBase Workspace read-only (fetch_kbase_translations.py, only if cache/ is empty) and the Phobius SBC API
# (s03, only for proteins not already in downloads_untrusted/phobius/). Pass --offline to forbid new Phobius calls.
set -euo pipefail
PY=~/Documents/py_venv/bin/python
cd "$(dirname "$0")"
mkdir -p intermediate downloads_untrusted/phobius cache
cp hits/hmm_names.txt intermediate/hmm_names_dbCAN_V10_all.txt          # the 692 V10 HMM names (written by hmmsearch_dbcan.py)
cp --update=none ../../cazyme_gating/downloads_untrusted/phobius/* downloads_untrusted/phobius/ 2>/dev/null || true  # seed Phobius cache (gitignored)
[ -f cache/kbase_translation_status.tsv ] || $PY scripts/fetch_kbase_translations.py
cat hits/full_Phchr4_2.hits.csv > intermediate/hits_dbCAN_V10_full.csv
tail -n +2 hits/full_Caecom1.hits.csv >> intermediate/hits_dbCAN_V10_full.csv
# md5 of every file read from kbase_pipeline/cazyme_gating (inputs and the KBase-derived baseline tables), so drift is visible
CG=../../cazyme_gating
( cd "$CG" && md5sum cache/domain_Phchr4_2.json cache/domain_Caecom1.json cache/dms_2959_59_2.json \
    intermediate/pfam_local_Phchr4_2.tsv intermediate/pfam_local_Caecom1.tsv \
    gene_families_{Phchr4_2,Caecom1}.tsv reaction_group_genes_{Phchr4_2,Caecom1}.tsv secretion_{Phchr4_2,Caecom1}.tsv \
    reaction_mechanism_gprs_{Phchr4_2,Caecom1}.tsv reaction_mechanism_genes_{Phchr4_2,Caecom1}.tsv ) > intermediate/cazyme_gating_inputs_md5.txt
export DBCAN_OUT="$PWD" DBCAN_HITS="$PWD/intermediate/hits_dbCAN_V10_full.csv" DBCAN_HMM_LIST="$PWD/intermediate/hmm_names_dbCAN_V10_all.txt"
$PY    scripts/s01_gene_families.py               # 1 : gene_families_<org>.tsv
$PY    scripts/s02_reaction_group_candidates.py   # 2 : group candidates + candidate FASTA
$PY -I scripts/s03_secretion_phobius.py "$@"      # 3 : secretion_<org>.tsv (Phobius; cached predictions reused)
$PY    scripts/s04_merge_groups_secretion.py      # 4 : reaction_group_genes_<org>.tsv
$PY    scripts/s06_mechanism_gprs.py              # 6 : reaction_mechanism_gprs_<org>.tsv + reaction_mechanism_genes_<org>.tsv
$PY    scripts/compare_hits.py                    # control (row level + gene families) and gained/lost vs KBase-derived tables
$PY    scripts/diff_deliverables.py               # diff of every deliverable vs cazyme_gating
