#!/usr/bin/env bash
# usage: vrun.sh <model.json> <org Pc|Cc> <biomass> <tag> [tests]
V=/scratch/afreiburger/biot_poplar/integration/verify5; C=$V/code/kbase_pipeline
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic OMP_NUM_THREADS=2 PYTHONHASHSEED=0
if [ "$2" = Pc ]; then MED=$C/media/out/MaltExtract_aerobic.json; KO=$C/full_annotation/pfam_kofam/results/gene_ko_Phchr4_2.tsv; SUPP="{}";
else MED=$C/media/out/MaltExtract_anaerobic.json; KO=$C/full_annotation/pfam_kofam/results/gene_ko_Caecom1.tsv; SUPP="{}";
  case "$3" in *ergosterol*) SUPP="{\"cpd01170\": [-1.0, 1000.0]}";; esac
  case "$3" in *hemin*) if [ "$SUPP" = "{}" ]; then SUPP="{\"cpd00028\": [-1.0, 1000.0]}"; else SUPP="{\"cpd01170\": [-1.0, 1000.0], \"cpd00028\": [-1.0, 1000.0]}"; fi;; esac
fi
cd $V/vcode
exec /scratch/afreiburger/venvs/biot/bin/python -I indep_verify.py --model "$1" --org $2 --biomass $3 --medium $MED --supp "$SUPP" \
  --msdb $C/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry --gene-ko $KO --out $V/checks --tag $4 --bt $C/atp_harness --tests "${5:-ABCDEFGHI}"
