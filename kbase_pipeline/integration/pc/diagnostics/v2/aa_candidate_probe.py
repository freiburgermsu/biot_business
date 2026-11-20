"""v2 diagnostic: aa_pass.candidates() on a model, then a what-if with the ADD rows applied (template copies in c0, GPR =
module-KO genes, direction template -> DB -> reversible as pc_full._template_bounds) plus optional namespace bridges;
de novo capacity of every amino-acid target (all 20 amino acids + niacin closed) before / after.
usage: BIOT_MSDB_DIR=... python -I aa_candidate_probe.py OUTDIR model.json [bridge]"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PC = os.path.dirname(os.path.dirname(HERE)); PIPE = os.path.dirname(os.path.dirname(PC))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts")); sys.path.insert(0, PC)
import cobra  # noqa
from common import bt, msdb_reactions, msdb_compounds, apply_media_json, load_media_json, write_tsv  # noqa
import atp_safe_gapfill as asg  # noqa
import aa_pass as aa  # noqa
out, mp = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
tpl, td = asg.load_fungi_template(); tpl_ids = [r["id"] for r in td["reactions"]]
tpl_dirs = bt.load_template_directions(); db = bt.load_modelseed_reactions()
md = load_media_json("MaltExtract_aerobic")
m = bt.make_deterministic(cobra.io.load_json_model(mp))
BR = [("r__DASH__0650_c0", "s-0861_c0", "cpd00705_c0"), ("r__DASH__0651_c0", "s-0861_c0", "cpd00705_c0")]
if "bridge" in sys.argv[3:]:
    for rid, o, n in BR:
        r = m.reactions.get_by_id(rid); O = m.metabolites.get_by_id(o)
        N = m.metabolites.get_by_id(n) if n in m.metabolites else cobra.Metabolite(n, compartment="c0")
        c = r.metabolites[O]; r.add_metabolites({O: -c, N: c})
def tb(r):
    tid = r.id[:-1]
    if tid in tpl_dirs and tpl_dirs[tid][0] in (">", "<"):
        o = bt._orientation_vs_template(r, tpl_dirs[tid][1])
        if o:
            d = tpl_dirs[tid][0] if o == 1 else bt._flip(tpl_dirs[tid][0]); return ((0.0, 1000.0) if d == ">" else (-1000.0, 0.0)), "tpl" + tpl_dirs[tid][0]
    b = r.id.rsplit("_", 1)[0]
    if b in db and db[b]["rev"] in (">", "<"):
        o = bt._orientation_vs_db(r, db[b]["stoich"])
        if o:
            d = db[b]["rev"] if o == 1 else bt._flip(db[b]["rev"]); return ((0.0, 1000.0) if d == ">" else (-1000.0, 0.0)), "db" + db[b]["rev"]
    return (-1000.0, 1000.0), "rev"
before = aa.denovo(m, md, apply_media_json)
c = aa.candidates(m, msdb_reactions(), msdb_compounds(), tpl_ids)
write_tsv(c, os.path.join(out, "aa_candidates_probe.tsv"))
added = []
for row in c:
    if not row["decision"].startswith("ADD"):
        continue
    for t in row["template_c_picked"].split(";"):
        rid = t + "0"
        if not t or rid in m.reactions:
            continue
        r = tpl.reactions.get_by_id(t).to_reaction(m, "0"); m.add_reactions([r]); r = m.reactions.get_by_id(rid)
        r.gene_reaction_rule = row["genes"]; r.bounds, rule = tb(r)
        added.append({"group": row["group"], "reaction": rid, "decision": row["decision"], "genes": row["genes"], "bounds": str(r.bounds), "rule": rule, "eq": r.build_reaction_string(True)[:160]})
write_tsv(added, os.path.join(out, "aa_added_probe.tsv"))
after = aa.denovo(m, md, apply_media_json)
for a, b in zip(before, after):
    print(a["group"], a["max_denovo"], "->", b["max_denovo"])
for x in added: print(x)
apply_media_json(m, md); m.objective = "bio1"; print("growth sim", m.slim_optimize())
cobra.io.save_json_model(m, os.path.join(out, "probe_model.json"))
