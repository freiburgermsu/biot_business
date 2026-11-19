"""Markdown tables for RESULTS_FULL.md, read from the run_full.sh outputs pulled into the repo.
  ~/Documents/py_venv/bin/python -I summarize_full.py > results_tables.md.part
Every number printed here is read from a result file; nothing is typed in."""
import collections
import csv
import json
import os

csv.field_size_limit(10 ** 9)
HERE = os.path.dirname(os.path.abspath(__file__))
INT = os.path.dirname(os.path.dirname(HERE))
PC = os.path.join(INT, "pc", "results_round3")
CC = os.path.join(INT, "cc", "results")
EX = os.path.join(INT, "export")


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def f(x, nd=4):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return str(x)
    if v == int(v) and abs(v) < 1e9:
        return str(int(v))
    return f"{v:.{nd}g}" if abs(v) < 1e-3 else f"{round(v, nd)}"


def table(rows, cols, hdr=None):
    out = ["| " + " | ".join(hdr or cols) + " |", "|" + "---|" * len(cols)]
    for r in rows:
        out.append("| " + " | ".join(str(r.get(c, "")).replace("|", "/") for c in cols) + " |")
    return "\n".join(out)


def sec(t):
    print(f"\n#### {t}\n")


# ------------------------------------------------------------------------------------------------ Phchr4_2
st = rd(os.path.join(PC, "stage_table.tsv"))
c = list(st[0].keys())
pick = {"stage": "stage", c[1]: "glc CI", c[2]: "glc noCI", c[3]: "glc AOX+CIII-KO", c[4]: "glc noCI+AOX+CIII-KO",
        c[5]: "glc anaer", c[7]: "no C", c[8]: "ac CI", c[9]: "ac noCI", c[10]: "ac AOX", c[11]: "ac noCI+AOX",
        c[12]: "ac anaer", "n_model_changes": "changes", "n_reactions_internal": "rxns", "n_genes": "genes",
        "n_open_geneless": "open gene-less", "atp_from_nothing_fail(of)": "ATP from nothing fail",
        "redox_creation_fail(of)": "e- creation fail", "O2_H2O2_creation_fail(of)": "O2/H2O2 fail",
        "db_direction_violations(open, non-whitelisted)": "DB-dir viol.",
        "oxidant_forming_open_directions": "oxidant-forming open"}
rows = [{pick[k]: (f(r[k]) if k != "stage" and "fail" not in k else r[k]) for k in pick} for r in st]
sec("Phchr4_2 stage table (un-fitted; column headers of the file carry the CFCMM values only as labels)")
print(table(rows, list(pick.values())))

for s in ("s6", "s7"):
    g = rd(os.path.join(PC, f"{s}_gapfilled_reactions_kofam.tsv"))
    sec(f"Phchr4_2 {s} gapfill ({len(g)} reactions; medium "
        f"{'MaltExtract_aerobic_gapfill, vitamin-open' if s == 's6' else 'MaltExtract_aerobic, simulation'})")
    cnt = collections.Counter(r["evidence_class"].split("(")[0] for r in g)
    print("Evidence classes: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())) + "\n")
    print(table([{"reaction": r["reaction"], "dir": r["direction"], "evidence": r["evidence_class"],
                  "GPR": r["gpr"] or "-", "post-hoc KOfam-EC genes (not in GPR)": r.get("kofam_ec_genes") or "-",
                  "equation": r["equation_names"][:90]} for r in g],
                ["reaction", "dir", "evidence", "GPR", "post-hoc KOfam-EC genes (not in GPR)", "equation"]))

v = rd(os.path.join(PC, "s7_V1_vitamin_cases_annotated.tsv"))
sec("Phchr4_2 V1 vitamin cases (final model, simulation medium)")
print(table([{"vitamin": r["vitamin"], "in bio1": r["in_bio1"], "max de novo": f(r["max_denovo_final"]),
              "s4 gene-supported essential": r["n_essential_s4_gene_supported"],
              "gapfilled essential s6/s7": f"{r['n_essential_gapfilled_s6']}/{r['n_essential_gapfilled_s7']}",
              "gapfilled reactions": r["essential_gapfilled_reactions"] or "-",
              "case": r["case_refined"]} for r in v],
            ["vitamin", "in bio1", "max de novo", "s4 gene-supported essential", "gapfilled essential s6/s7",
             "gapfilled reactions", "case"]))
s4 = rd(os.path.join(PC, "s4_V1_vitamin_reactions_added.tsv"))
print(f"\ns4 added {len(s4)} gene-supported V1 reactions "
      f"({collections.Counter(r.get('route_group', r.get('vitamin', '')) for r in s4).most_common()}).")

kos = collections.defaultdict(set)
for r in s4:
    kos[r["vitamin"]].update(k for k in r["kos"].replace(",", ";").split(";") if k)
print("\nKOs giving gene support to the s4 additions (s4_V1_vitamin_reactions_added.tsv `kos`):\n")
for k in sorted(kos):
    print(f"- {k} ({len(kos[k])}): {', '.join(sorted(kos[k]))}")
nr = rd(os.path.join(PC, "s7_nutrient_requirements_simulation_medium.tsv"))
print("\nEssential medium components of the final model on the simulation medium "
      "(s7_nutrient_requirements_simulation_medium.tsv): " +
      ", ".join(r["name"] for r in nr if r["essential"] == "True" and r["model"].startswith("s7_simulation")))
gl = rd(os.path.join(PC, "s7_growth_limiting_exchanges.tsv"))
print("\nGrowth-limiting uptakes (s7_growth_limiting_exchanges.tsv, reduced cost): " +
      "; ".join(f"{r['model']} {r['name']} {f(r['reduced_cost'])}" for r in gl))
x = rd(os.path.join(PC, "s5_extracellular_reactions.tsv"))
sec("Phchr4_2 X1 extracellular reactions (s5_extracellular_reactions.tsv)")
print(table([{"reaction": r["reaction"], "mechanism": r["mechanism"], "n genes": r["n_genes"],
              "families": r["families"][:60], "equation": r["equation_names"][:80]} for r in x],
            ["reaction", "mechanism", "n genes", "families", "equation"]))

p2 = rd(os.path.join(PC, "s2_P2_etc_gpr_provenance.tsv"))
sec("Phchr4_2 ETC GPR evidence (P1/P2/P3/P4)")
print(table([{"reaction": r["reaction"], "role": r["role"], "rule": r["source_rule"][:70],
              "propagated n genes": r["propagated_gpr_n_genes"], "KO-supported n genes": r["ko_supported_n_genes"],
              "GPR used": r["gpr_used"][:150]} for r in p2],
            ["reaction", "role", "rule", "propagated n genes", "KO-supported n genes", "GPR used"]))
p1 = rd(os.path.join(PC, "s2_P1_complexI_genes.tsv"))
cnt = collections.Counter(r["evidence_class"] for r in p1 if r.get("ci_ko"))
print(f"\nP1 Complex I genes (s2_P1_complexI_genes.tsv, {len(p1)} rows): evidence classes " +
      ", ".join(f"{k} {n}" for k, n in sorted(cnt.items())))
print(table([{"gene": r["gene"], "KO": r["ci_ko"], "subunit": r["ci_ko_definition"][:60], "evidence": r["evidence_class"],
              "core7": r["core7"], "flag": r["flag"]} for r in p1], ["gene", "KO", "subunit", "evidence", "core7", "flag"]))

sc = rd(os.path.join(PC, "s9_pfba_scenarios.tsv"))
sec("Phchr4_2 s9 scenarios (MaltExtract_aerobic; DS and substrate supply 10 are PLACEHOLDERS)")
print(table([{"medium": r["medium"].split("(")[0], "objective": r["objective"], "acetate uptake": r["acetate_uptake"],
              "condition": r["condition"], "value": f(r["objective_value"], 6), "EX_acetate": f(r["EX_cpd00029_e0"]),
              "EX_O2": f(r["EX_cpd00007_e0"]), "CADEAC GFCA/SACA": f"{f(r['CADEAC_GFCA_e0'])}/{f(r['CADEAC_SACA_e0'])}"}
             for r in sc], ["medium", "objective", "acetate uptake", "condition", "value", "EX_acetate", "EX_O2",
                            "CADEAC GFCA/SACA"]))

ef = rd(os.path.join(PC, "s9_eflux_shared_pfba_agreement.tsv"))
sec("Phchr4_2 E1: shared-normaliser E-Flux, pFBA agreement")
print(table([{"medium": r["medium"].split("(")[0], "vmax": f(r["vmax"]), "condition": r["condition"],
              "growth": f(r["objective"], 5), "spearman all": f(r["spearman_all"], 3),
              "spearman active": f(r["spearman_active"], 3), "on/off concordance": f(r["onoff_concordance"], 3),
              "frac high active": f(r["frac_high_active"], 3), "frac low inactive": f(r["frac_low_inactive"], 3),
              "DE direction agree (of changed)": f(r.get("share_direction_agree_of_changed", ""), 3)} for r in ef],
            ["medium", "vmax", "condition", "growth", "spearman all", "spearman active", "on/off concordance",
             "frac high active", "frac low inactive", "DE direction agree (of changed)"]))
fa = rd(os.path.join(PC, "s9_eflux_shared_fva_agreement.tsv"))
sec("Phchr4_2 E1: E-Flux FVA agreement (s9_eflux_shared_fva_agreement.tsv)")
print(table([{"medium": r["medium"].split("(")[0], "vmax": f(r["vmax"]), "condition": r["condition"],
              "growth": f(r["objective"], 5), "required / variable / blocked": f"{r['n_required']} / {r['n_variable']} / {r['n_blocked']}",
              "spearman score vs max abs flux": f(r["spearman_absmax"], 3), "spearman vs min abs flux": f(r["spearman_absmin"], 3),
              "frac high-score blocked": f(r["frac_high_blocked"], 3), "frac low-score required": f(r["frac_low_required"], 3),
              "on/off concordance": f(r["onoff_concordance_determined"], 3)} for r in fa],
            ["medium", "vmax", "condition", "growth", "required / variable / blocked", "spearman score vs max abs flux",
             "spearman vs min abs flux", "frac high-score blocked", "frac low-score required", "on/off concordance"]))
gm = rd(os.path.join(PC, "s9_gimme.tsv"))
sec("Phchr4_2 E1: GIMME (shared p50 threshold, 90 % of max growth)")
print(table([{"condition": r["condition"], "inconsistency score": f(r["inconsistency_score"], 5),
              "n penalised": r["n_penalised"], "n penalised active": r["n_penalised_active"], "n active": r["n_active"],
              "growth": f(r["objective_flux"], 5)} for r in gm],
            ["condition", "inconsistency score", "n penalised", "n penalised active", "n active", "growth"]))

au = json.load(open(os.path.join(PC, "s8_0_audit_summary.json")))
sec("Phchr4_2 s8 acceptance audits (s8_0_audit_summary.json)")
for k in sorted(au):
    if k == "diagnostics_final_model":
        continue
    val = json.dumps(au[k], sort_keys=True)
    print(f"- `{k}`: {val[:400]}")

# ------------------------------------------------------------------------------------------------ Caecom1
st = rd(os.path.join(CC, "CCF_stage_table.tsv"))
cols = ["stage", "n_reactions", "ATP_glucose_anaerobic", "ATP_glucose_O2_offered", "ATP_no_carbon_anaerobic",
        "ATP_no_carbon_aerobic", "ATP_acetate_anaerobic", "max_ATP_from_nothing_any_compartment",
        "max_GTP_from_nothing_any_compartment", "max_PPi_from_nothing_any_compartment", "redox_failures",
        "max_O2_production_O2_closed", "max_H2O2_production_O2_closed", "n_db_direction_violations(excl. whitelist)",
        "ATP_glucose_anaerobic_PFOR_PFL_off(cytosolic guard)", "n_genes"]
hdr = ["stage", "rxns", "glc anaer ATP", "glc O2 offered", "no C anaer", "no C aer", "acetate anaer",
       "ATP from nothing", "GTP from nothing", "PPi from nothing", "redox fail", "O2 (O2 closed)",
       "H2O2 (O2 closed)", "DB viol.", "glc ATP PFOR+PFL off", "genes"]
sec("Caecom1 stage table (un-fitted)")
print(table([{h: (r[k] if len(r[k]) < 40 else f"{r[k].count(';') + 1} failures") for k, h in zip(cols, hdr)}
             for r in st], hdr))
gcols = [k for k in st[0] if k.startswith("growth_")]
sec("Caecom1 C2 biomass variants: growth (h-1) per stage row")
print(table([{"stage": r["stage"], **{k.replace("growth_", "").replace("_MaltExtract_anaerobic", " @sim").replace(
    " @sim_gapfill", " @gapfill"): r[k] for k in gcols}} for r in st if any(r[k] for k in gcols)],
    ["stage"] + [k.replace("growth_", "").replace("_MaltExtract_anaerobic", " @sim").replace(" @sim_gapfill", " @gapfill")
                 for k in gcols]))

g = rd(os.path.join(CC, "CCF_s7_s8_gapfilled_reactions.tsv"))
sec(f"Caecom1 s7/s8 gapfill ({len(g)} rows over 4 variants)")
cnt = collections.Counter((r["biomass"], r["stage"], r["evidence_class"].split(" (")[0]) for r in g)
bv = sorted({(r["biomass"], r["stage"]) for r in g})
ev = sorted({r["evidence_class"].split(" (")[0] for r in g})
print(table([{"variant": b, "stage": s, **{e: cnt.get((b, s, e), 0) for e in ev},
              "total": sum(cnt.get((b, s, e), 0) for e in ev)} for b, s in bv], ["variant", "stage"] + ev + ["total"]))
by = collections.defaultdict(set)
info = {}
for r in g:
    by[(r["reaction"], r["stage"])].add(r["biomass"])
    info[(r["reaction"], r["stage"])] = r
print("\nReactions added (one row per reaction and stage; 'variants' = in how many of the 4):\n")
print(table([{"stage": k[1], "reaction": k[0], "dir": info[k]["direction"], "evidence": info[k]["evidence_class"][:60],
              "EC": info[k]["ec"] or "-", "variants": len(by[k]) if len(by[k]) == 4 else ",".join(
        sorted(x.replace("bio1_", "") for x in by[k])), "name": info[k]["name"][:50]}
             for k in sorted(by, key=lambda x: (x[1], x[0]))], ["stage", "reaction", "dir", "evidence", "EC",
                                                                "variants", "name"]))

v = rd(os.path.join(CC, "CCF_s9_vitamin_cases.tsv"))
sec("Caecom1 V1 vitamin cases per variant")
vit = sorted({r["vitamin"] for r in v}, key=[r["vitamin"] for r in v].index)
var = sorted({r["biomass"] for r in v}, key=[r["biomass"] for r in v].index)
case = {(r["vitamin"], r["biomass"]): r["case"] for r in v}
print(table([{"vitamin": x, **{b.replace("bio1_", ""): case.get((x, b), "") for b in var}} for x in vit],
            ["vitamin"] + [b.replace("bio1_", "") for b in var]))
s4 = rd(os.path.join(CC, "CCF_s4_vitamin_gene_additions.tsv"))
print(f"\nCCF_s4_vitamin_gene_additions.tsv: {len(s4)} rows; status " +
      str(collections.Counter(r["status"] for r in s4).most_common()))

kos = collections.defaultdict(set)
for r in s4:
    if r["status"].startswith("ADDED"):
        kos[r["vitamin"]].update(k for k in r["kos"].split(";") if k)
print("\nKOs of the ADDED_gene_supported rows, per vitamin:\n")
for k in sorted(kos):
    print(f"- {k} ({len(kos[k])}): {', '.join(sorted(kos[k]))}")
x = rd(os.path.join(CC, "CCF_s5_cazyme_layer.tsv"))
sec("Caecom1 X1 extracellular reactions (CCF_s5_cazyme_layer.tsv)")
print(table([{"reaction": r["reaction"], "mechanism": r["mechanism"], "n genes": r.get("n_genes", ""),
              "families": r.get("families", "")[:60], "notes": r.get("notes", "")[:80]} for r in x],
            ["reaction", "mechanism", "n genes", "families", "notes"]))

m = rd(os.path.join(CC, "CCF_s3_module_gprs.tsv"))
sec("Caecom1 C3 hydrogenosome module GPRs (CCF_s3_module_gprs.tsv)")
print(table([{"reaction": r["reaction"], "action": r["action"], "GPR after": r["gpr_after"][:140] or "-",
              "bounds": r["bounds"], "n genes": r["n_genes"]} for r in m],
            ["reaction", "action", "GPR after", "bounds", "n genes"]))
e = rd(os.path.join(CC, "CCF_s2_etc_kofam_evidence.tsv"))
sec("Caecom1 C3 respiration copies propagated from templates (CCF_s2_etc_kofam_evidence.tsv)")
print(table([{"reaction": r["reaction"][:45], "tags": r["tags"], "blocked": r["blocked_in_s2"],
              "GPR genes": r["n_gpr_genes"], "with ETC KO": r["gpr_genes_with_ETC_KO"], "GPR": r["gpr"][:60]} for r in e],
            ["reaction", "tags", "blocked", "GPR genes", "with ETC KO", "GPR"]))

sc = rd(os.path.join(CC, "CCF_s10_scenarios.tsv"))
sec("Caecom1 s10 scenarios (MaltExtract_anaerobic)")
keys = ["scenario", "biomass", "growth_h-1", "C_uptake", "C_secreted", "C_residual(in-out-biomass)", "pFBA_H2",
        "pFBA_formate", "pFBA_acetate", "pFBA_ethanol", "pFBA_D-lactate", "pFBA_L-lactate", "pFBA_succinate",
        "pFBA_CO2"]
print(table([{k: (r[k][:45] if k == "scenario" else r[k]) for k in keys if k in r} for r in sc], [k for k in keys if k in sc[0]]))
fv = rd(os.path.join(CC, "CCF_s10_scenario_product_fva.tsv"))
sec("Caecom1 s10 product FVA (bio1_nosterol_noheme; CCF_s10_scenario_product_fva.tsv)")
print(table([{"scenario": r["scenario"][:40], "fraction of max growth": r["fraction_of_max_growth"], "product": r["product"],
              "pFBA": r["pFBA_at_max"], "FVA min": r["FVA_min"], "FVA max": r["FVA_max"]}
             for r in fv if r["biomass"] == "bio1_nosterol_noheme"],
            ["scenario", "fraction of max growth", "product", "pFBA", "FVA min", "FVA max"]))
y = rd(os.path.join(CC, "CCF_s10_glucose_atp_yield.tsv"))
sec("Caecom1 anaerobic glucose ATP yield sensitivities")
print(table([{"variant": r["biomass"].replace("bio1_", ""), "case": r["case"], "ATP/glc": r["ATP_per_glucose_anaerobic"],
              "C balance": r["C_balance"]} for r in y if r["biomass"] == "bio1_nosterol_noheme"],
            ["variant", "case", "ATP/glc", "C balance"]))
print(f"\n(all 4 variants: " + "; ".join(sorted({f"{r['case']}={r['ATP_per_glucose_anaerobic']}" for r in y})) + ")")
ps = rd(os.path.join(CC, "CCF_s10_maxATP_product_spectrum.tsv"))
sec("Caecom1 max-ATP product spectrum (glucose, anaerobic, bio1_nosterol_noheme)")
print(table([{"fraction of max ATP": r["fraction_of_max_ATP"], "kos": r["kos"] or "-", "product": r["product"],
              "pFBA": r["pFBA_at_max"], "FVA min": r["FVA_min"], "FVA max": r["FVA_max"]}
             for r in ps if r["biomass"] == "bio1_nosterol_noheme"],
            ["fraction of max ATP", "kos", "product", "pFBA", "FVA min", "FVA max"]))
ac = rd(os.path.join(CC, "CCF_s9_acceptance.tsv"))
sec("Caecom1 s9 acceptance (CCF_s9_acceptance.tsv)")
tests = list(dict.fromkeys(r["test"] for r in ac))
val = {(r["test"], r["biomass"]): r["value"] for r in ac}
exp = {r["test"]: r["expected"] for r in ac}
print(table([{"test": t, "expected": exp[t], **{b.replace("bio1_", ""): val.get((t, b), "") for b in var}} for t in tests],
            ["test", "expected"] + [b.replace("bio1_", "") for b in var]))

# ------------------------------------------------------------------------------------------------ export
sec("Export validation (integration/export/results/validation_summary_*.json)")
for o in ("Phchr4_2", "Caecom1"):
    for r in json.load(open(os.path.join(EX, "results", f"validation_summary_{o}.json"))):
        print(f"- {r['name']}: " + json.dumps({k: r[k] for k in sorted(r) if k != 'name'}, sort_keys=True))
pm = json.load(open(os.path.join(EX, "payloads", "payload_manifest.json")))
sec(f"Save payloads (integration/export/payloads/payload_manifest.json, {len(pm)} objects)")
print(table([{"name": r["name"], "type": r["type"], "payload bytes": r["payload_bytes"], "payload md5": r["payload_md5"],
              "jsonschema errors": r["jsonschema_errors"], "exists in ws": r["name_exists_in_ws_276551"]} for r in pm],
            ["name", "type", "payload bytes", "payload md5", "jsonschema errors", "exists in ws"]))
