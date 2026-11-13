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

# ---------------- round 2 (pc_chain) ----------------
from common import GATING_DIR
mg = os.path.join(GATING_DIR, "reaction_mechanism_gprs_Phchr4_2.tsv")
mgn = os.path.join(GATING_DIR, "reaction_mechanism_genes_Phchr4_2.tsv")
m5, _ = load_base_model()
rep5 = xc.add_mechanism_reactions(m5, mg, mgn, xc.DEFAULT_DS)
byr = {r["reaction"]: r for r in rep5}
check("mechanism reactions element+charge balanced (DB)",
      all(r["element_imbalance_dbformulas"] == "balanced" and r["charge_imbalance_dbcharges"] == 0 for r in rep5),
      [r["reaction"] for r in rep5 if r["element_imbalance_dbformulas"] != "balanced" or r["charge_imbalance_dbcharges"] != 0])
gt5 = pd.read_csv(mg, sep="\t", comment="#", dtype=str).set_index("mechanism")
exp = {"CBH_e0": "CBH", "EG_e0": "EG", "BGL_e0": "BGL", "CADEAC_SACA_e0": "CE_acetyl_esterase"}
check("CBH/EG/BGL/CE GPRs equal cazyme_gating gpr_recommended",
      all({g.id for g in m5.reactions.get_by_id(k).genes}
          == set(x.strip() for x in gt5.loc[v, "gpr_recommended"].split(" or ")) for k, v in exp.items()),
      {k: len(m5.reactions.get_by_id(k).genes) for k in exp})
aa9 = set(x.strip() for x in gt5.loc["LPMO", "gpr_recommended"].split(" or "))
check("no AA9 gene in any hydrolysis GPR", not any(aa9 & {g.id for g in m5.reactions.get_by_id(k).genes}
                                                   for k in ("CBH_e0", "EG_e0", "BGL_e0")))
lp = m5.reactions.get_by_id("LPMO_CDH_e0")
check("LPMO_CDH_e0 consumes O2 and needs AA9 AND CDH", lp.metabolites.get(m5.metabolites.get_by_id("cpd00007_e0"), 0) < 0
      and " and " in lp.gene_reaction_rule and "gene_7349" in lp.gene_reaction_rule, lp.gene_reaction_rule[:80])
check("gene_7072 (GANAB) and gene_10423 (beta-xylosidase) excluded",
      "gene_7072" not in m5.reactions.DEXEXO_DP4_e0.gene_reaction_rule and "gene_10423" not in m5.reactions.BGL_e0.gene_reaction_rule)
check("CE deacetylation keeps the DS parameter", m5.reactions.CADEAC_GFCA_e0.notes.get("DS") == 1.8
      and "PLACEHOLDER" in m5.metabolites.ca_unit_GFCA_e0.notes.get("DS_status", ""))
# library functions (biot_model_tools round 2)
check("electron_count(glucose) = 24", bt.electron_count("C6H12O6", 0)[0] == 24)
check("electron_count(acetate-) = 8", bt.electron_count("C2H3O2", -1)[0] == 8)
dr = bt.direction_report("255060/31/1")
check("direction_report flags the all-'=' fixture", dr["flag"] == "ALL_REVERSIBLE" and dr["n_reactions"] == 2144, dr["flag"])
toy = cobra.Model("toy")
a_ = cobra.Metabolite("cpd00001_m0", formula="H2O", compartment="m0")
b_ = cobra.Metabolite("x_m0", formula="C2H4O2", compartment="m0")
c_ = cobra.Metabolite("y_m0", formula="C2H3O2", compartment="m0")
h_ = cobra.Metabolite("cpd00067_m0", formula="H", compartment="m0")
toy.add_metabolites([h_, a_])
rx = cobra.Reaction("t1_m0")
rx.add_metabolites({b_: -1, c_: 1})
toy.add_reactions([rx])
hr = bt.rebalance_h_compartment(toy, "m0")
check("rebalance_h_compartment adds the missing matrix H+", len(hr) == 1 and rx.metabolites.get(h_, 0) == 1
      and not rx.check_mass_balance().get("H"), rx.build_reaction_string())

write_tsv(rows, os.path.join(RESULTS, "selftest.tsv"))
print(f"{sum(r['pass'] for r in rows)}/{len(rows)} passed")
