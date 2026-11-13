#!/bin/bash
export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
for o in Scerevisiae Klactis Kphaffii Ylipolytica Egossypii; do
  echo "== $(date -u +%FT%TZ) LOO $o"
  /scratch/afreiburger/venvs/biot/bin/python -I /scratch/afreiburger/biot_poplar/verify/loo.py $o > loo_$o.log 2>&1 || echo "FAILED $o"
  grep -E "rxns=" loo_$o.log
done
echo "== $(date -u +%FT%TZ) done"
