"""v2 helper: print pinned-ModelSEED DB entries for reaction / compound ids (read-only).
usage: BIOT_MSDB_DIR=<snapshot>/Biochemistry python -I db_lookup.py rxn13297 cpd00155 ..."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", "extracellular_gapfill_pc", "scripts"))
from common import msdb_reactions, msdb_compounds  # noqa: E402
R, C = msdb_reactions(), msdb_compounds()
for k in sys.argv[1:]:
    if k.startswith("rxn") and k in R:
        r = R[k]
        print(k, "|", r.get("name"), "|", r.get("definition") or r.get("equation"), "|", r.get("reversibility"), "|", r.get("status"),
              "| EC", r.get("ec_numbers"), "|", (r.get("aliases") or "")[:160], "|", (r.get("pathways") or "")[:160])
    elif k in C:
        c = C[k]
        print(k, "|", c.get("name"), "|", c.get("formula"), "|", c.get("charge"), "|", c.get("mass"))
    else:
        print(k, "not found")
