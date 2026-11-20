"""v2 report tables from results_v2 (markdown on stdout). usage: python -I summarize_v2.py <results_v2 dir>"""
import json
import os
import sys

import pandas as pd

R = sys.argv[1]
pd.set_option("display.width", 250)


def t(name):
    return pd.read_csv(os.path.join(R, name), sep="\t", dtype=str, comment=None).fillna("")


def md(df):
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]).replace("|", "/") for c in cols) + " |")
    return "\n".join(out)


short = lambda v: v.replace("bio1_", "")
st = t("CCF_stage_table.tsv")
print("## stage table\n")
cols = ["stage", "n_reactions", "n_genes", "ATP_glucose_anaerobic", "ATP_glucose_O2_offered",
        "ATP_glucose_anaerobic_PFOR_PFL_off(cytosolic guard)", "max_ATP_from_nothing_any_compartment",
        "max_GTP_from_nothing_any_compartment", "max_PPi_from_nothing_any_compartment",
        "max_reductant_drain_or_H2/formate_no_carbon(every compartment, incl. Fd)", "max_O2_production_O2_closed",
        "max_H2O2_production_O2_closed", "max_superoxide_production_O2_closed", "n_db_direction_violations(excl. whitelist)"]
x = st[[c for c in cols if c in st.columns]].copy()
x.columns = ["stage", "rxns", "genes", "glc ATP", "glc O2", "guard", "ATP0", "GTP0", "PPi0", "red", "O2", "H2O2", "O2-", "DBviol"][:len(x.columns)]
x["stage"] = x["stage"].str[:60]
print(md(x))
g = []
for _, r in st.iterrows():
    for c in st.columns:
        if c.startswith("growth_") and r[c] != "":
            v, med = c[len("growth_"):].split("_MaltExtract_")
            g.append({"stage": r["stage"][:40], "variant": short(v), "medium": "sim" if med == "anaerobic" else "gapfill", "growth": r[c]})
gd = pd.DataFrame(g)
fin = gd[gd.stage.str.startswith("s8")].pivot_table(index="variant", columns="medium", values="growth", aggfunc="first")
print("\n## final growth (s8 rows)\n")
print(md(fin.reset_index()))
s7 = gd[gd.stage.str.startswith("s7")].pivot_table(index="variant", columns="medium", values="growth", aggfunc="first")
print("\n## s7 growth\n")
print(md(s7.reset_index()))
a = t("CCF_s9_acceptance.tsv")
p = a.pivot_table(index="test", columns="biomass", values="value", aggfunc="first")
p.columns = [short(c) for c in p.columns]
p.index = [i[:95] for i in p.index]
print("\n## s9 acceptance\n")
print(md(p.reset_index()))
print("\n## strict carbon\n")
print(md(t("CCF_s9_strict_carbon_balance.tsv")[["biomass", "growth", "C_in", "C_out", "C_biomass", "residual", "C_unbalanced_reactions_with_flux"]]))
print("\n## O2 open\n")
print(md(t("CCF_s9_o2_open.tsv")))
print("\n## tetrahymanol route checks\n")
print(md(t("CCF_s9_tetrahymanol_route_checks.tsv")[["test", "value", "expected", "pass", "detail"]]))
v = t("CCF_s9_vitamin_cases.tsv")
q = v.pivot_table(index="vitamin", columns="biomass", values="case", aggfunc="first"); q.columns = [short(c) for c in q.columns]
print("\n## vitamin cases\n")
print(md(q.reset_index()))
cnt = ["n_route_s4_added", "n_route_s7_kofam_gpr", "n_route_s8_kofam_gpr", "n_route_s7_geneless", "n_route_s8_geneless"]
print("\n## vitamin route counts (all open pFBA route; s4 / s7 KOfam / s8 KOfam / s7 gene-less / s8 gene-less)\n")
v["counts"] = v[cnt].agg(" / ".join, axis=1)
q2 = v.pivot_table(index="vitamin", columns="biomass", values="counts", aggfunc="first"); q2.columns = [short(c) for c in q2.columns]
print(md(q2.reset_index()))
tv = v[v.biomass == "bio1_tetrahymanol_hemin"][["vitamin", "route_s4_added", "route_gapfill_kofam_gpr", "route_gapfill_geneless"]]
print("\n## vitamin routes, tetrahymanol variant\n")
print(md(tv))
gs = t("CCF_s7_s8_gapfill_summary.tsv")
print("\n## gapfill summary\n")
print(md(gs[["biomass", "stage", "status", "n_added", "n_kofam_gpr_attached(C-4b)", "growth_after_simulation_medium", "growth_after_gapfill_medium"]]))
k = t("CCF_s7_s8_kofam_gpr_attachments.tsv")
k = k[k.action == "GPR_attached"]
kk = k.groupby(["stage", "reaction", "db_ec", "gpr_after", "evidence", "multi_ec_flag"]).biomass.apply(lambda s: ",".join(sorted(short(x) for x in s))).reset_index()
kk["variants"] = kk.biomass.map(lambda s: "all 5" if s.count(",") == 4 else s)
print("\n## C-4b attachments\n")
print(md(kk[["stage", "reaction", "db_ec", "gpr_after", "evidence", "multi_ec_flag", "variants"]]))
km = t("CCF_s4_kegg_module_pass.tsv")
print("\n## module pass decisions\n")
print(km.decision.str.split("(").str[0].value_counts().to_string())
ad = km[km.decision.str.startswith(("ADD", "GPR"))][["group", "reaction", "decision", "model_ids", "genes", "kegg_modules", "direction_rule", "bounds_after_s4_rules", "name"]]
ad["direction_rule"] = ad.direction_rule.str[:60]
print(md(ad))
print("\n## module pass NOT_added / excluded\n")
print(md(km[km.decision.str.startswith(("NOT", "excl"))][["group", "reaction", "decision", "genes", "name"]]))
print("\n## tetrahymanol route (s4)\n")
print(md(t("CCF_s4_tetrahymanol_route.tsv")[["reaction", "action", "gpr", "bounds_after_s4_rules"]]))
print("\n## s10 tetrahymanol sensitivity\n")
print(md(t("CCF_s10_tetrahymanol_sensitivity.tsv")))
y = t("CCF_s10_glucose_atp_yield.tsv")
yy = y.pivot_table(index="case", columns="biomass", values="ATP_per_glucose_anaerobic", aggfunc="first"); yy.columns = [short(c) for c in yy.columns]
print("\n## s10 glucose ATP\n")
print(md(yy.reset_index()))
sc = t("CCF_s10_scenarios.tsv")
print("\n## s10 scenarios\n")
print(md(sc[["scenario", "biomass", "growth_h-1", "C_uptake", "C_secreted", "C_residual(in-out-biomass)", "pFBA_H2", "pFBA_formate", "pFBA_acetate", "pFBA_ethanol", "pFBA_D-lactate", "pFBA_succinate", "pFBA_CO2"]].assign(scenario=lambda d: d.scenario.str[:40], biomass=lambda d: d.biomass.map(short))))
sp = t("CCF_s10_maxATP_product_spectrum.tsv")
print("\n## max-ATP product spectrum (tetrahymanol variant)\n")
print(md(sp[sp.biomass == "bio1_tetrahymanol_hemin"][["fraction_of_max_ATP", "product", "pFBA_at_max", "FVA_min", "FVA_max"]]))
fv = t("CCF_s10_scenario_product_fva.tsv")
print("\n## product FVA (tetrahymanol variant)\n")
print(md(fv[fv.biomass == "bio1_tetrahymanol_hemin"][["scenario", "fraction_of_max_growth", "product", "pFBA_at_max", "FVA_min", "FVA_max"]].assign(scenario=lambda d: d.scenario.str[:30])))
