"""v2 diagnostic what-if: add template reactions (c0 copies, given GPR, given bounds) and/or set bounds, then report de
novo capacity of all 20 amino acids + aa_pass targets (all amino acids + niacin closed) and growth on a medium.
usage: python -I whatif.py model.json medium 'add:rxn00973_c:gene_6059:-1000:1000' 'bounds:rxn02224_c0:0:1000' ..."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); PC = os.path.dirname(os.path.dirname(HERE)); PIPE = os.path.dirname(os.path.dirname(PC))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts")); sys.path.insert(0, PC)
import cobra  # noqa
from common import apply_media_json, load_media_json  # noqa
import atp_safe_gapfill as asg  # noqa
import aa_pass as aa  # noqa
m = cobra.io.load_json_model(sys.argv[1]); md = load_media_json(sys.argv[2])
tpl, _ = asg.load_fungi_template()
for a in sys.argv[3:]:
    k, *p = a.split(":")
    if k == "add":
        r = tpl.reactions.get_by_id(p[0]).to_reaction(m, "0"); m.add_reactions([r]); r = m.reactions.get_by_id(p[0] + "0")
        r.gene_reaction_rule = p[1]; r.bounds = (float(p[2]), float(p[3])); print("added", r.id, r.bounds, r.build_reaction_string(True)[:120])
    elif k == "bounds":
        m.reactions.get_by_id(p[0]).bounds = (float(p[1]), float(p[2]))
    elif k == "swap":
        r = m.reactions.get_by_id(p[0]); o = m.metabolites.get_by_id(p[1]); n = m.metabolites.get_by_id(p[2]); c = r.metabolites[o]; r.add_metabolites({o: -c, n: c})
res = {}
for c in aa.AA20 + [v[0] for v in aa.TARGETS.values()]:
    mid = f"{c}_c0"
    with m:
        apply_media_json(m, md)
        for x in aa.AA20 + aa.AA_RELATED:
            if f"EX_{x}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{x}_e0").lower_bound = 0
        for r in m.reactions:
            if r.id.startswith("bio"): r.bounds = (0, 0)
        d = cobra.Reaction("DMX"); m.add_reactions([d]); d.add_metabolites({m.metabolites.get_by_id(mid): -1}); d.bounds = (0, 1000); m.objective = d
        v = m.slim_optimize(error_value=float("nan"))
    res[m.metabolites.get_by_id(mid).name] = round(v, 3)
print(res)
print("zero:", [k for k, v in res.items() if not v > 1e-6])
with m:
    apply_media_json(m, md); m.objective = "bio1"; print("growth (medium as given):", round(m.slim_optimize(error_value=float('nan')), 6))
with m:
    apply_media_json(m, md)
    for x in aa.AA20 + aa.AA_RELATED:
        if f"EX_{x}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{x}_e0").lower_bound = 0
    m.objective = "bio1"; print("growth (amino acids + niacin closed):", round(m.slim_optimize(error_value=float('nan')), 6))
if os.environ.get("WHATIF_SAVE"):
    cobra.io.save_json_model(m, os.environ["WHATIF_SAVE"])
