#!/usr/bin/env python
"""Collect results/*_validation.json into results/validation_summary.tsv (and print it)."""
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from export_fbamodel import write_tsv  # noqa: E402

rows = []
for p in sorted(glob.glob(os.path.join(HERE, "results", "*_validation.json"))):
    with open(p) as fh:
        s = json.load(fh)
    rt, atp, ts = s["roundtrip"], s["atp_matrix"], s["typespec"]
    stem = os.path.join(HERE, s["exported"])[:-5]
    with open(stem + ".export_summary.json") as fh:
        ex = json.load(fh)
    rows.append({
        "label": s["label"], "source_ref": s["source_ref"], "PASS": s["PASS"],
        "exported_reactions": ex["exported_reactions"], "removed_zero_bounds": ex["removed_zero_bounds"],
        "added_reactions": ex["change_counts"].get("reaction_added", 0),
        "direction_changed": ex["change_counts"].get("direction_changed", 0),
        "stoichiometry_changed": ex["change_counts"].get("stoichiometry_changed", 0),
        "gpr_changed": ex["change_counts"].get("gpr_changed", 0),
        "compounds_added": ex["change_counts"].get("compound_added", 0),
        "biomasses": ";".join(ex["biomasses"]),
        "rt_missing+extra": len(rt["missing_in_roundtrip"]) + len(rt["extra_in_roundtrip"]),
        "rt_bounds_mismatch": rt["bounds_mismatch"], "rt_stoich_mismatch": rt["stoichiometry_mismatch"],
        "rt_gpr_logic_mismatch": rt["gpr_logic_mismatch"], "rt_biomass_mismatch": rt["biomass_mismatch"],
        "rt_formula+charge_mismatch": rt["formula_mismatch"] + rt["charge_mismatch"],
        "rt_bounds_normalised_gt1000": rt["bounds_intentionally_normalised(>1000 -> 1000)"],
        "atp_conditions": atp.get("conditions", "skipped"), "atp_non_identical": atp.get("non_identical", ""),
        "growth_checks_identical": f"{sum(b['identical'] for b in s['biomass_max'])}/{len(s['biomass_max'])}",
        "growth_values": ";".join(f"{b['biomass']}@{os.path.basename(b['bounds'])[:30]}={b['curated_max']:.6g}"
                                  for b in s["biomass_max"]),
        "jsonschema_errors": ts["jsonschema_errors"],
        "dangling_internal_refs": sum(ts["dangling_internal_refs"].values()),
        "features_not_in_genome": len(ts["feature_refs_not_in_genome"]),
        "inherited_reaction_refs_not_in_template": ts["template_reaction_refs_dangling_inherited_from_source"],
        "genome_ref": f"{ts.get('genome_ref')} ({ts.get('genome_ref_type')})",
        "template_ref": f"{ts['template_ref']} -> {ts['template_ref_resolved']}",
    })
cols = list(rows[0]) if rows else []
write_tsv(rows, os.path.join(HERE, "results", "validation_summary.tsv"), cols)
for r in rows:
    print(json.dumps(r))
