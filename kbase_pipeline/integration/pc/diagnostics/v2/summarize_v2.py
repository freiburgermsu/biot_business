"""v2: print the key numbers of a pc_full results dir (stage table, D1/D2/D3 tables, s7/s8 checks) for the report.
usage: python -I summarize_v2.py RESULTS_DIR"""
import csv, json, os, sys
R = sys.argv[1]
def rd(n):
    p = os.path.join(R, n)
    if not os.path.exists(p):
        return []
    with open(p) as fh:
        return list(csv.DictReader([l for l in fh if not l.startswith("#")], delimiter="\t"))
cols = ["stage", "glc_aer_CI(30)", "glc_aer_noCI(22)", "glc_aer_AOX_CIIIko(12)", "glc_aer_noCI_AOX_CIIIko(4)", "glc_anaer_CI(2)",
        "noC_max_any_variant(0)", "ac_aer_CI(8.25)", "ac_aer_noCI(5.25)", "n_reactions_internal", "n_genes", "n_open_geneless",
        "atp_from_nothing_fail(of)", "redox_creation_fail(of)", "O2_H2O2_creation_fail(of)",
        "db_direction_violations(open, non-whitelisted)", "oxidant_forming_open_directions"]
print("## stage table")
print("|" + "|".join(c.split("(")[0] for c in cols) + "|")
for r in rd("stage_table.tsv"):
    print("|" + "|".join(str(r.get(c, "")) for c in cols) + "|")
meta = json.load(open(os.path.join(R, "pc_full_meta.json")))
for st in ("s6", "s7"):
    i = meta.get(st, {})
    print(f"\n## {st}: n_added {i.get('n_added')} classes {i.get('evidence_classes')} growth_sim {i.get('growth_simulation_medium')} "
          f"growth_gf {i.get('growth_gapfill_medium')} C_res_sim {i.get('C_residual_simulation_medium')}")
    print("   gapfilled:", [f"{r['reaction']}({r.get('evidence_class','')[:3]})" for r in rd(f"{st}_gapfilled_reactions.tsv")])
print("\n## s7 defined medium:", {k: v for k, v in meta.get("s7", {}).items() if "Kirk" in k or "A1_" in k})
s8 = json.load(open(os.path.join(R, "s8_0_audit_summary.json")))
for k in sorted(s8):
    if k.startswith(("D1", "D2", "growth_Kirk", "A1", "o2", "db_direction", "po_", "atp_from", "redox", "C_res", "growth")):
        print("s8", k, json.dumps(s8[k], default=str)[:600])
print("\n## s8 strict carbon")
for r in rd("s8_D2_carbon_balance_strict.tsv"):
    print({k: r[k] for k in r if k not in ("formula_less_items_with_flux",)})
print("\n## s8 polymer reactions with open C-creating direction")
for r in rd("s8_D2_polymer_reactions.tsv"):
    if r["C_creating_direction_open"]:
        print({k: r[k] for k in r if k in ("reaction", "C_products_minus_substrates", "C_creating_direction_open", "bounds") or k.startswith("FVA")})
print("\n## A1 cases (s8, defined medium)")
for r in rd("s8_A1_aa_cases_defined_medium.tsv"):
    print(r["target_group"], r["max_denovo_all_aa_closed"], "|", r["case"], "| A1 essential:", r["essential_A1_additions"], "| gf:", r["essential_gapfilled"], r["essential_geneless_posthoc_kofam_ec"])
print("\n## nutrient requirements: simulation medium (s7)")
print([r["name"] for r in rd("s7_nutrient_requirements_simulation_medium.tsv") if r["essential"] == "True"])
print("## nutrient requirements: defined medium (s8)")
print([(r["name"], r["growth_without"]) for r in rd("s8_nutrient_requirements_defined_medium.tsv")])
print("## growth-limiting (s7 sim / gapfill)", [(r["model"], r["name"], r["reduced_cost"]) for r in rd("s7_growth_limiting_exchanges.tsv")][:8])
print("## growth-limiting (s8 defined)", [(r["name"], r["uptake"], r["reduced_cost"]) for r in rd("s8_growth_limiting_exchanges_defined_medium.tsv")][:8])
print("\n## vitamin cases (s7)")
for r in rd("s7_V1_vitamin_cases.tsv"):
    print(r["vitamin"], r["max_denovo_final"], "|", r["case"][:120])
print("\n## s9 scenarios (blank bio1)")
for r in rd("s9_pfba_scenarios.tsv")[:0]:
    pass
