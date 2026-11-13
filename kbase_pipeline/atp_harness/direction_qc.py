"""Step-2 QC: stored reaction directions of KBase FBAModel objects (READ-ONLY; cached).

  ~/Documents/py_venv/bin/python direction_qc.py 255060/31/1 255060/34/1 [more refs ...]

Prints one line per model and exits with status 2 if any model is flagged ALL_REVERSIBLE or
MOSTLY_REVERSIBLE (>= 90 % '='/'<=>'). Such a model (every default_temp draft: its source
master_fungal_template_fix 25992/245/2 stores '=' on all reactions) gives unbounded ATP/FBA results
until restore_directions + the audits (run_atp_tests.py / ../pc_pipeline.py) have been applied.
"""
import json
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import biot_model_tools as bt  # noqa: E402


def main(refs):
    bad = 0
    for ref in refs:
        r = bt.direction_report(ref)
        print(json.dumps(r))
        bad += r["flag"] in ("ALL_REVERSIBLE", "MOSTLY_REVERSIBLE")
    return 2 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or ["255060/31/1", "255060/34/1"]))
