#!/usr/bin/env bash
# Full hydrogenosome_cc run (READ-ONLY w.r.t. KBase). ~3 min with Gurobi.
set -euo pipefail
PY=~/Documents/py_venv/bin/python
cd "$(dirname "$0")/scripts"
$PY fetch_fixtures.py            # cache 255060/34/1, 25992/306/1, 12998/5/7, 251530/2/2 (read-only)
$PY build_cc_model.py            # S0-S6 -> ../results/Caecom1_hydrogenosome.json + tables
$PY gapfill_cc.py                # local MSGapfill, both biomass variants -> ../results/G_*
$PY compare_inlan20.py           # reference ATP test on iNlan20_KBase1
$PY selftest.py                  # ../results/selftest.tsv
