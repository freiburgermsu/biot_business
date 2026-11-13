#!/usr/bin/env bash
# full_annotation/pfam_kofam: end-to-end driver (local machine). See README.md.
#   1. p00 (local, KBase read-only): per-gene translation status of the old/new KBase genomes
#   2. poplar: p01 Pfam 35 GA scan + p02 COG rpsblast, p04 COG id mapping, p03 KOfam, p08 sub-GA check
#   3. local: p05 energy markers (orig regression, full_union, full_source), p06 controls/diffs, p07 KOfam tables
# Usage: bash run_all.sh [--skip-poplar]
set -euo pipefail
cd "$(dirname "$0")"
PY=~/Documents/py_venv/bin/python
R=/scratch/afreiburger/biot_poplar/annotation/pfam_kofam
SSH="ssh -o BatchMode=yes"
[ -f ~/.ssh/agent-env ] && . ~/.ssh/agent-env >/dev/null
mkdir -p intermediate results
$PY -I scripts/p00_fetch_kbase_translation_status.py | tee intermediate/p00_log.txt
if [[ "${1:-}" != "--skip-poplar" ]]; then
  $SSH poplar "mkdir -p $R/logs"
  rsync -a -e "$SSH" scripts poplar:$R/
  $SSH poplar "cd $R && bash scripts/run_poplar.sh all > logs/run_poplar.log 2>&1 && \
    /scratch/afreiburger/venvs/biot/bin/python -I scripts/p04_cog_table.py --cddid /kb/data/domainannotation/1.0.10.1/db/cddid.tbl.gz --res results --orgs Phchr4_2 Caecom1 && \
    for o in Caecom1 Phchr4_2; do /scratch/afreiburger/venvs/biot/bin/python -I scripts/p08_subthreshold_check.py \
      --hmm /kb/data/domainannotation/1.0.10.1/db/Pfam-A.hmm --faa /scratch/afreiburger/biot_poplar/inputs/targets/\$o.gene_N.faa \
      --acc PF00224 PF02887 PF00821 PF17297 PF01293 PF01326 PF00391 PF02896 --out results/subthreshold_cc_\$o.tsv; done"
  rsync -a -e "$SSH" --include='pfam_*' --include='cog_hits_*' --include='cog_table_summary.json' --include='cog_rpsblast_*.version.txt' \
    --include='kofam_*' --include='subthreshold_cc_*' --exclude='*' poplar:$R/results/ results/
  scp -o BatchMode=yes poplar:/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03.txt intermediate/ko_list_2025-11-03.tsv
fi
for v in orig full_union full_source; do
  $PY -I scripts/p05_energy_markers_full.py --variant $v > intermediate/p05_${v}_log.txt
done
$PY -I scripts/p06_compare.py all > intermediate/p06_log.txt
$PY -I scripts/p07_kofam_tables.py > intermediate/p07_log.txt
