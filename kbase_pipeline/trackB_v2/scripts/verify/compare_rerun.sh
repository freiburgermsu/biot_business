#!/bin/bash
A=/scratch/afreiburger/biot_poplar; R=$A/verify/rerun_root
for o in Scerevisiae Klactis Egossypii Kphaffii Ylipolytica; do
  h1=$(sha256sum $A/work/trackB_v2/blast/blast229/$o/$o.blast229.tsv | cut -c1-16)
  h2=$(sha256sum $R/work/trackB_v2/blast/blast229/$o/$o.blast229.tsv | cut -c1-16)
  b1=$(sha256sum $A/work/trackB_v2/models/blast229/$o/$o.bbh_pairs.tsv | cut -c1-16)
  b2=$(sha256sum $R/work/trackB_v2/models/blast229/$o/$o.bbh_pairs.tsv | cut -c1-16)
  nt=0; nd=0
  for f in $A/results/trackB_v2/blast229/$o/${o}_t*_reactions.tsv; do nt=$((nt+1)); cmp -s $f $R/results/trackB_v2/blast229/$o/$(basename $f) || { nd=$((nd+1)); echo "  DIFF $(basename $f)"; }; done
  c1=$(sha256sum $A/work/trackB_v2/models/blast229/$o/${o}_t281_platform.cobra.json | cut -c1-16); c2=$(sha256sum $R/work/trackB_v2/models/blast229/$o/${o}_t281_platform.cobra.json | cut -c1-16)
  echo "$o hits $h1 $h2 $([ $h1 = $h2 ] && echo SAME || echo DIFF) | bbh $([ $b1 = $b2 ] && echo SAME || echo DIFF) | tables $((nt-nd))/$nt same | t281 cobra json $([ $c1 = $c2 ] && echo SAME || echo DIFF)"
done
diff <(cut -f1-25 $A/results/trackB_v2/blast229/gate_summary.tsv) <(cut -f1-25 $R/results/trackB_v2/blast229/gate_summary.tsv) && echo "gate_summary.tsv IDENTICAL"
/scratch/afreiburger/venvs/biot/bin/python -I - <<PY
import json
a=json.load(open("$A/results/trackB_v2/blast229/gate_report.json")); b=json.load(open("$R/results/trackB_v2/blast229/gate_report.json"))
for x in (a,b): x.pop("generated",None)
def strip(d):
    if isinstance(d,dict): return {k:strip(v) for k,v in d.items() if k not in ("generated","files")}
    if isinstance(d,list): return [strip(v) for v in d]
    return d
print("gate_report.json equal (ignoring timestamps/paths):", strip(a)==strip(b), "passed:", a["passed"], b["passed"], b["gate"])
PY
