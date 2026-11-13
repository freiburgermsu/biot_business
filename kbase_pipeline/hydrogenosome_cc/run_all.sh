#!/usr/bin/env bash
# Full hydrogenosome_cc run (READ-ONLY w.r.t. KBase). ~12 min with Gurobi.
set -euo pipefail
PY=~/Documents/py_venv/bin/python
cd "$(dirname "$0")/scripts"
$PY fetch_fixtures.py            # cache 255060/34/1, 25992/306/1, 12998/5/7, 251530/2/2 (read-only)
$PY build_cc_model.py            # S0-S6 (round-1 module) on the PINNED base ../cache/Caesom1_curated.pinned.json
$PY cc_chain.py --repeat-gapfill # round 2: (a) audit (b) directions (c) ATP-safe gapfill (d) acceptance (e) scenarios
$PY compare_inlan20.py           # reference ATP test on iNlan20_KBase1
$PY selftest.py                  # ../results/selftest.tsv (checks the cc_chain final models)
# gapfill_cc.py (round-1 gapfill on the SIMULATION medium) is superseded by cc_chain.py stage (c);
# its G_* outputs in ../results are kept as the round-1 record and are no longer regenerated.
