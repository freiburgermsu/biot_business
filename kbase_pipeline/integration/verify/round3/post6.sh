#!/usr/bin/env bash
I=/scratch/afreiburger/biot_poplar/integration; V=$I/verify5; P=/scratch/afreiburger/venvs/biot/bin/python; C=$V/code/kbase_pipeline
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
F=$I/verify6/pc/models/Phchr4_2_pc_full_final.json
cd $I
$P -I $V/vcode/compare_runs.py verify5/pc/results verify6/pc/results verify5/pc/models verify6/pc/models > $V/checks/v6_vs_v5_compare.txt 2>&1
$P -I $V/vcode/cys_fix_probe.py $F $C/media/out/MaltExtract_aerobic.json > $V/checks/v6Pc_cys_fix_probe.txt 2>&1
$P -I $V/vcode/aa_stage_probe.py $C/media/out/MaltExtract_aerobic.json $I/verify6/pc/models/pc_full_s1.json $F > $V/checks/v6Pc_aa_probe.txt 2>&1
$P -I $V/vcode/polymer_rebalance_probe.py $F $C/media/out/MaltExtract_aerobic.json > $V/checks/v6Pc_polymer_probe.txt 2>&1
$P -I $V/vcode/ldh_whatif.py $F $C/media/out/MaltExtract_aerobic.json > $V/checks/v6Pc_ldh_whatif.txt 2>&1
$P -I $V/vcode/geneless_with_gene_scan.py $F $C/full_annotation/pfam_kofam/results/gene_ko_Phchr4_2.tsv $C/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry bio1 $C/media/out/MaltExtract_aerobic.json "{}" $V/checks/scan_v6Pc.tsv > $V/checks/scan_v6Pc.txt 2>&1
$P -I $V/vcode/c_unbalanced_scan.py $F > $V/checks/v6Pc_c_unbalanced.txt 2>&1
bash $V/vrun.sh $F Pc bio1 v6Pc > $V/checks/v6Pc.log 2>&1
echo DONE > $V/checks/post6_done
