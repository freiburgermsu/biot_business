"""v2 diagnostic: max production of each listed c0/m0 metabolite (demand; all 20 amino acids + niacin closed, bio1 off,
simulation medium) on a model, to locate the first unproducible intermediate of a route.
usage: python -I route_probe.py model.json met1 met2 ..."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); PC = os.path.dirname(os.path.dirname(HERE)); PIPE = os.path.dirname(os.path.dirname(PC))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts")); sys.path.insert(0, PC)
import cobra  # noqa
from common import apply_media_json, load_media_json  # noqa
import aa_pass as aa  # noqa
m = cobra.io.load_json_model(sys.argv[1]); md = load_media_json("MaltExtract_aerobic")
for mid in sys.argv[2:]:
    if mid not in m.metabolites:
        print(mid, "absent"); continue
    with m:
        apply_media_json(m, md)
        for c in aa.AA20 + aa.AA_RELATED:
            if f"EX_{c}_e0" in m.reactions: m.reactions.get_by_id(f"EX_{c}_e0").lower_bound = 0
        for r in m.reactions:
            if r.id.startswith("bio"): r.bounds = (0, 0)
        d = cobra.Reaction("DMX"); m.add_reactions([d]); d.add_metabolites({m.metabolites.get_by_id(mid): -1}); d.bounds = (0, 1000); m.objective = d
        v = m.slim_optimize(error_value=float("nan"))
    x = m.metabolites.get_by_id(mid)
    print(f"{mid}\t{x.name}\t{v:.4g}\t" + ";".join(f"{r.id}{list(r.bounds)}" for r in sorted(x.reactions, key=lambda z: z.id))[:400])
