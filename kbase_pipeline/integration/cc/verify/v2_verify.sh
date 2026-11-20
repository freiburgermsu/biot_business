#!/usr/bin/env bash
# v2 post-run checks on poplar (run after both seeded runs finished):
#   1 determinism: compare_runs.py results_v2 vs results_v2_rerun (tables + models) + md5 of every model JSON
#   2 round-3 verifier's independent checker (indep_verify.py, unchanged) on the 5 final models, sequentially
#   3 round-3 gene-less-with-gene scan (geneless_with_gene_scan.py, unchanged) on the 5 final models
# usage: CC_ROOT=/scratch/afreiburger/biot_poplar/integration_ccv2 nohup bash code/kbase_pipeline/integration/cc/verify/v2_verify.sh > cc/v2_verify.log 2>&1 &
set -uo pipefail
R="${CC_ROOT:-/scratch/afreiburger/biot_poplar/integration_ccv2}"; C=$R/code/kbase_pipeline; P=/scratch/afreiburger/venvs/biot/bin/python
V=$C/integration/verify/round3; A=$R/cc/results_v2; B=$R/cc/results_v2_rerun; O=$A/verify_v2
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic OMP_NUM_THREADS=2 PYTHONHASHSEED=0
mkdir -p $O
cd $R
$P -I $V/compare_runs.py $A $B $A/models $B/models > $O/determinism_compare_runs.txt 2>&1
(cd $A/models && md5sum *.json) > $O/md5_models_seed0.txt; (cd $B/models && md5sum *.json) > $O/md5_models_seed4242.txt
diff $O/md5_models_seed0.txt $O/md5_models_seed4242.txt > $O/md5_models_diff.txt && echo "model md5: all identical" >> $O/md5_models_diff.txt
MED=$C/media/out/MaltExtract_anaerobic.json; KO=$C/full_annotation/pfam_kofam/results/gene_ko_Caecom1.tsv
DB=$C/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry
for v in bio1_tetrahymanol_hemin bio1_nosterol_noheme bio1_nosterol_hemin bio1_ergosterol_noheme bio1_ergosterol_hemin; do
  SUPP="{}"
  case "$v" in *ergosterol*) SUPP='{"cpd01170": [-1.0, 1000.0]}';; esac
  case "$v" in *hemin*) if [ "$SUPP" = "{}" ]; then SUPP='{"cpd00028": [-1.0, 1000.0]}'; else SUPP='{"cpd01170": [-1.0, 1000.0], "cpd00028": [-1.0, 1000.0]}'; fi;; esac
  M=$A/models/Caecom1_cc_full_final_$v.json; T=v2Cc_${v#bio1_}
  (cd $V && $P -I geneless_with_gene_scan.py $M $KO $DB $v $MED "$SUPP" $O/scan_$T.tsv) > $O/scan_$T.txt 2>&1
  (cd $V && $P -I indep_verify.py --model $M --org Cc --biomass $v --medium $MED --supp "$SUPP" --msdb $DB --gene-ko $KO \
     --out $O --tag $T --bt $C/atp_harness --tests ABCDEFGHI) > $O/$T.log 2>&1
  echo "$v done $(date +%T)"
done
echo DONE > $O/v2_verify_done
