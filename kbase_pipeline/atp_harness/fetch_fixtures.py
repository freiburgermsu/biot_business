"""Download (READ-ONLY) the KBase objects used by the ATP harness and cache their raw JSON.

usage: ~/Documents/py_venv/bin/python fetch_fixtures.py [--force]

Writes cache/<ws>_<obj>_<ver>.json  ({"info": [...], "data": {...}, "provenance_refs": [...]})
The KBase token is read from ~/.kbase/token by cobrakbase; it is never printed or stored here.
No KBase object is written and no job is submitted.
"""
import sys
import os
import json
import logging

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from biot_model_tools import fetch_kbase_object  # noqa: E402

logging.basicConfig(level=logging.INFO, format="%(levelname)s %(message)s")

FIXTURES = [
    "251530/2/2",    # CoreFungalModelTemplate_V5 (CFCMM core model)
    "251530/93/2",   # GlucoseMMAerobic
    "251530/94/7",   # Glucose-anaerobic
    "251530/107/1",  # Complex-I_absent_AltOxActive_S. cerevisiae (source of frxn16346_m0)
    "255060/31/1",   # Phch4_2 default_temp draft
    "255060/34/1",   # Caesom1 default_temp draft
    "12998/5/7",     # NewKBaseModelTemplates/Fungi (template directions, layer 4 of restore_directions)
    "25992/245/2",   # master_fungal_template_fix (source of default_temp drafts; checked: 100% '=')
]

if __name__ == "__main__":
    force = "--force" in sys.argv
    for ref in FIXTURES:
        d = fetch_kbase_object(ref, force=force)
        info = d["info"]
        print(f"{ref:14s} {info[1]:45s} {info[2]:35s} saved {info[3]}")
