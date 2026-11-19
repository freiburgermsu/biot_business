"""Phchr4_2 round-tripped export: growth with KBase drain semantics (fba_tools ignores drain_list, so the curated
SK_cpd02701_c0 / SK_cpd03091_c0 sinks do not exist on KBase; the biomass drain SK_cpd11416_c0 stays open).
Media from media/<name>.media.json (EX lb=-maxFlux, ub=-minFlux, unlisted: (0,1000)). Writes checks/pc_kbase_sinks_check.tsv."""
import json
import os
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import validate_exports as vx  # noqa: E402

name = "Phchr4_2_pc_full_final"
cur, rt, out, source, _ = vx.common_checks(name, os.path.join(vx.PIPE, "trackA_v2/results/full/Phchr4_2_full.fbamodel.json"),
                                           "trackA_v2_full/Phchr4_2_full/1")
rows = []
for mname in ("MaltExtract_aerobic", "MaltExtract_aerobic_gapfill"):
    b = vx.kbase_media_bounds(mname)
    for mode in ("chain (SK_ at model bounds)", "KBase (only SK_cpd11416_c0 open)"):
        vals = {}
        for tag, m in (("curated", cur), ("roundtrip", rt)):
            with m:
                for r in m.boundary:
                    if r.id.startswith("EX_"):
                        r.bounds = (0.0, 1000.0)
                    elif mode.startswith("KBase") and r.id.startswith(("SK_", "DM_")) and r.id != "SK_cpd11416_c0":
                        r.bounds = (0.0, 0.0)
                for cpd, (lb, ub) in b.items():
                    rid = f"EX_{cpd}_e0"
                    if rid in m.reactions:
                        m.reactions.get_by_id(rid).bounds = (lb, ub)
                m.objective = "bio1"
                vals[tag] = round(m.slim_optimize(error_value=float("nan")), 6)
        rows.append({"media_object": mname, "sinks": mode, **vals})
with open(os.path.join(HERE, "checks", "pc_kbase_sinks_check.tsv"), "w") as fh:
    fh.write("media_object\tsinks\tcurated\troundtrip\n")
    for r in rows:
        fh.write(f"{r['media_object']}\t{r['sinks']}\t{r['curated']}\t{r['roundtrip']}\n")
print(json.dumps(rows, indent=1))
