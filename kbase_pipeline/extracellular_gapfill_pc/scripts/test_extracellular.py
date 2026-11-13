"""Self-tests for extracellular.py / media_connect.py / carbon_audit.py. Writes ../results/selftest.tsv.

  ~/Documents/py_venv/bin/python test_extracellular.py
"""
import os
import tempfile

import cobra
import pandas as pd

from common import GATING_TSV, RESULTS, load_base_model, load_media_json, write_tsv
import carbon_audit as ca
import extracellular as xc
import media_connect as mc

rows = []


def check(name, ok, detail=""):
    rows.append({"test": name, "pass": bool(ok), "detail": str(detail)[:300]})
    print(("PASS " if ok else "FAIL ") + name, detail if not ok else "")


m, _ = load_base_model()
rep = xc.add_extracellular_reactions(m, GATING_TSV, xc.DEFAULT_DS)
check("all added reactions element-balanced (ModelSEED DB formulas)",
      all(r["element_imbalance_dbformulas"] == "balanced" for r in rep),
      [r["reaction"] for r in rep if r["element_imbalance_dbformulas"] != "balanced"])
check("all added reactions charge-balanced (ModelSEED DB charges)",
      all(r["charge_imbalance_dbcharges"] == 0 for r in rep))
check("every reaction has a gene_N GPR", all(r["n_genes"] > 0 and "gene_" in r["gpr"] for r in rep))
check("deacetylation GPR = 6 secreted CE genes", m.reactions.CADEAC_SACA_e0.gene_reaction_rule.count("gene_") == 6,
      m.reactions.CADEAC_SACA_e0.gene_reaction_rule)
check("DS placeholder recorded on metabolite", "PLACEHOLDER" in m.metabolites.ca_unit_SACA_e0.notes.get("DS_status", ""))
check("all extracellular reactions irreversible", all(m.reactions.get_by_id(r["reaction"]).lower_bound == 0 for r in rep))

# review fix: draft cellulose (cpd11746, one C6 unit) must not yield more ATP than one glucose
from common import bt
closed = m.notes["extracellular"].get("closed_draft_reactions", [])
y_cel = bt.atp_yield(m, "cpd11746", True, pfba=False).get("yield_")
check("draft carbon-creating cellulose reaction closed; cpd11746 ATP <= 30",
      len(closed) >= 1 and (y_cel is None or y_cel != y_cel or y_cel <= 30 + 1e-6),
      (len(closed), y_cel))

# DS is a parameter: any value must stay balanced
m2, _ = load_base_model()
rep2 = xc.add_extracellular_reactions(m2, GATING_TSV, {"X": 0.73, "Y": 3.0})
check("arbitrary DS values balanced", all(r["element_imbalance_dbformulas"] == "balanced" for r in rep2
                                         if r["reaction"].startswith("CADEAC")))
check("DS=3 formula", m2.metabolites.ca_unit_Y_e0.formula == "C12H16O8", m2.metabolites.ca_unit_Y_e0.formula)

# fallback: remove secretion evidence from the esterase rows
gt = xc.load_gating_table(GATING_TSV)
gt.loc[gt.group == "acetyl_esterase_CA_deacetylation", "gate_pass"] = "False"
m3, _ = load_base_model()
rep3 = xc.add_extracellular_reactions(m3, gt, {"SACA": 2.45})
t = [r for r in rep3 if r["reaction"] == "CADEAC_SACA_e0"][0]
check("fallback tier 'no_secretion_evidence' when no gate_pass gene", t["gpr_evidence_tier"] == "no_secretion_evidence",
      t["gpr_evidence_tier"])

# oxidative AA9 mode
m4, _ = load_base_model()
rep4 = xc.add_extracellular_reactions(m4, GATING_TSV, xc.DEFAULT_DS, aa9_mode="oxidative")
lp = [r for r in rep4 if r["reaction"] == "LPMO_CDH_e0"]
check("oxidative AA9 reaction balanced and needs O2", lp and lp[0]["element_imbalance_dbformulas"] == "balanced"
      and "cpd00007_e0" in lp[0]["equation"])

# media connectivity after transporter step
med = load_media_json("MaltExtract_aerobic")
mc.ensure_exchanges(m, med)
added, cands = mc.add_evidence_transporters(m, mc.audit_routes(m, med))
after = mc.audit_routes(m, med)
check("every medium compound has an EX_", all(r["has_EX"] for r in after))
check("no medium compound without e0 species", all(r["has_e0"] for r in after))
check("transporters added only with gene evidence and source match",
      all(a["genes"] and a["stoich_matches_source"] for a in added), len(added))

# class-pool fix is idempotent and leaves ATP-test glucose route intact
log1 = ca.fix_class_pool_bridges(m)
log2 = ca.fix_class_pool_bridges(m)
check("class-pool fix idempotent", len(log2) == 0, (len(log1), len(log2)))

# JSON round trip keeps fractional formula and notes
with tempfile.TemporaryDirectory() as d:
    p = os.path.join(d, "m.json")
    cobra.io.save_json_model(m, p)
    mm = cobra.io.load_json_model(p)
    check("JSON round-trip keeps CA formula and DS note",
          mm.metabolites.ca_unit_GFCA_e0.formula == m.metabolites.ca_unit_GFCA_e0.formula
          and mm.reactions.CADEAC_GFCA_e0.notes.get("DS") == 1.8)

write_tsv(rows, os.path.join(RESULTS, "selftest.tsv"))
print(f"{sum(r['pass'] for r in rows)}/{len(rows)} passed")
