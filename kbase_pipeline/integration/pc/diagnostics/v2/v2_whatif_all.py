"""v2 diagnostic: apply D1 + D2 + D3 (namespace, A1 candidates, c0 aconitase) to a v1 final model in memory and report
ATP matrix, growth (simulation / defined medium), de novo amino acids and the strict carbon balance / creation LP.
usage: BIOT_MSDB_DIR=... python -I v2_whatif_all.py v1_final.json [save.json]"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); PC = os.path.dirname(os.path.dirname(HERE)); PIPE = os.path.dirname(os.path.dirname(PC))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts")); sys.path.insert(0, PC)
import cobra  # noqa
from common import bt, msdb_reactions, msdb_compounds, apply_media_json, load_media_json, write_tsv  # noqa
import pc_steps as ps  # noqa
import atp_safe_gapfill as asg  # noqa
import aa_pass as aa  # noqa
import v2_fixes as v2  # noqa
m = bt.make_deterministic(cobra.io.load_json_model(sys.argv[1]))
sim, kd = load_media_json("MaltExtract_aerobic"), load_media_json("KirkDefined_aerobic")
def report(tag):
    rows = ps.matrix(m, tag); r = ps.table_row(tag, rows, "", "", 0)
    out = {k: r[k] for k in ("glc_aer_CI(30)", "glc_aer_noCI(22)", "glc_aer_AOX_CIIIko(12)", "glc_aer_noCI_AOX_CIIIko(4)", "glc_anaer_CI(2)", "noC_max_any_variant(0)", "ac_aer_CI(8.25)", "ac_aer_noCI(5.25)")}
    for nm, md in (("sim", sim), ("kirk", kd)):
        with m:
            apply_media_json(m, md); m.objective = "bio1"
            g = m.slim_optimize(error_value=float("nan"))
            fl = cobra.flux_analysis.pfba(m).fluxes if g == g and g > 1e-9 else {}
        out[f"growth_{nm}"] = g
        if len(fl):
            sb = v2.strict_carbon_balance(m, fl); out[f"Cbal_{nm}"] = {k: sb[k] for k in ("C_in", "C_out", "C_biomass", "C_residual_strict", "C_created_pct_of_uptake", "unbalanced_reactions_with_flux")}
        out[f"Ccreation_LP_{nm}"] = v2.strict_carbon_creation(m, md, apply_media_json)
    print(tag, json.dumps(out, default=str))
report("v1")
v2.ldh_gene_fix(m); report("D1")
rows, summ = v2.glycogen_unit_fix(m)
for rid, (cpd, why) in v2.GLYCOGEN_HYDROLASES.items():
    for r in m.reactions:
        if r.id.rsplit("_", 1)[0] == rid:
            c = sum(co for x, co in r.metabolites.items() if x.id.rsplit("_", 1)[0] == cpd)
            r.bounds = (0.0, 1000.0) if c > 0 else (-1000.0, 0.0)
report("D1+D2")
v2.namespace_fixes(m, v2.AA_NAMESPACE, "aa_namespace", "v2 A1")
tpl, td = asg.load_fungi_template(); tpl_ids = [r["id"] for r in td["reactions"]]
tpl_dirs = bt.load_template_directions(); db = bt.load_modelseed_reactions()
c = aa.candidates(m, msdb_reactions(), msdb_compounds(), tpl_ids)
def tb(r):
    tid = r.id[:-1]
    if tid in tpl_dirs and tpl_dirs[tid][0] in (">", "<"):
        o = bt._orientation_vs_template(r, tpl_dirs[tid][1])
        if o:
            d = tpl_dirs[tid][0] if o == 1 else bt._flip(tpl_dirs[tid][0]); return (0.0, 1000.0) if d == ">" else (-1000.0, 0.0)
    b = r.id.rsplit("_", 1)[0]
    if b in db and db[b]["rev"] in (">", "<"):
        o = bt._orientation_vs_db(r, db[b]["stoich"])
        if o:
            d = db[b]["rev"] if o == 1 else bt._flip(db[b]["rev"]); return (0.0, 1000.0) if d == ">" else (-1000.0, 0.0)
    return (-1000.0, 1000.0)
added = []
for row in c:
    if not row["decision"].startswith("ADD"):
        continue
    for t in row["template_c_picked"].split(";"):
        if t and t + "0" not in m.reactions:
            r = tpl.reactions.get_by_id(t).to_reaction(m, "0"); m.add_reactions([r]); r = m.reactions.get_by_id(t + "0")
            r.gene_reaction_rule = row["genes"]; r.bounds = tb(r); added.append(r.id)
r = tpl.reactions.get_by_id("rxn00973_c").to_reaction(m, "0"); m.add_reactions([r]); m.reactions.rxn00973_c0.gene_reaction_rule = "gene_6059"; added.append("rxn00973_c0")
print("added", added)
report("D1+D2+D3")
pol = v2.polymer_scan(m)
with m:
    apply_media_json(m, sim); fv = cobra.flux_analysis.flux_variability_analysis(m, [x["reaction"] for x in pol if x["C_creating_direction_open"]], fraction_of_optimum=0.0)
print(fv)
if len(sys.argv) > 2:
    cobra.io.save_json_model(m, sys.argv[2])
