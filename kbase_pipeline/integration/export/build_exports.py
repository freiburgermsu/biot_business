"""Build the KBaseFBA.FBAModel data dicts for narrative 276551 from the integration-round final models.
NO KBase write, NO job. Reads only cached / read-only KBase objects (template 12998/5/7, genome feature ids).

  ~/Documents/py_venv/bin/python -I build_exports.py [--org Phchr4_2|Caecom1]
  (v2, 2026-11-20: --org rebuilds only that organism's objects and keeps the other rows of out/build_manifest.json)
Inputs (md5 recorded in out/build_manifest.json):
  inputs/Phchr4_2_pc_full_final.json   poplar verify6/pc/models (round-3 final; = verify6b up to the source_file note)
  ../cc/models/Caecom1_cc_full_final_<variant>.json   (cc_full final; = poplar cc/results/models, md5-identical)
Source FBAModel (metadata, KBase ids, compounds, complexes): the Track A v2 full-gene drafts
  ../../trackA_v2/results/full/<org>_full.fbamodel.json  (genome_ref 276551/7/1 or 276551/10/1)
Rules on top of kbase_export/export_fbamodel.py (see SAVE_PLAN.md):
  * (0,0) reactions removed (sidecar *.removed_reactions.tsv); a (0,0) biomass is removed too (it would be open on KBase)
  * template_ref / template_refs pinned to 12998/5/7 (= NewKBaseModelTemplates/Fungi, get_object_info3 2026-11-19)
  * Caecom1: one object per C2 variant; only that variant's biomass is kept and renamed bio1 (fba_tools'
    default target_reaction); the other biomasses are listed in *.biomass_selection.tsv
  * data.id = data.name = the workspace object name
"""
import glob
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(PIPE, "kbase_export"))
import export_fbamodel as ex  # noqa: E402

OUT = os.path.join(HERE, "out")
TEMPLATE_REF = "12998/5/7"
PC_RES = os.environ.get("PC_EXPORT_RESULTS") or os.path.join(PIPE, "integration", "pc", "results_v4")   # v4 (2026-12-23); v3 = results_v3, v2 = results_v2, v1 = results_round3
CC_RES = os.path.join(PIPE, "integration", "cc", "results")
VARIANTS = ["bio1_nosterol_noheme", "bio1_nosterol_hemin", "bio1_ergosterol_noheme", "bio1_ergosterol_hemin"]

PC_LOGS = ["s1_direction_layers", "s1_audit_log", "s1_sulfur_route_fixes", "s1_spontaneous_diffusion",
           "s1_class_pool_bridges", "s1_unbalanced_db_direction", "s1_gpr_dedupe", "s2_graft_log",
           "s2_grafted_reaction_gprs", "s2_m0_H_rebalance", "s2a_post_graft_audit_log", "s2b_post_H_audit_log",
           "s3_acetate_route_changes", "s3_quinone_changes", "s3_audit_log", "s4_V1_vitamin_reactions_added",
           "s4_direction_layers", "s4_audit_log", "s5_extracellular_reactions", "s5_audit_log",
           "s6_gapfilled_reactions", "s6_direction_layers_gapfilled", "s6_audit_log", "s7_gapfilled_reactions",
           "s7_direction_layers_gapfilled", "s7_audit_log", "d0_prep_changes", "d0_transporters_added_and_candidates",
           # v2 decisions D1-D3
           "s1_D1_ldh_gene_fix", "s1_D2_glycogen_unit", "s1_A1_aa_namespace_fixes", "s4_A1_aa_reactions_added",
           "s4_A1_direction_layers",
           # v3 (T3): KOfam EC-exact GPRs on gene-less reactions
           "s7_v3_kofam_gpr_attachments",
           # v4: thiamine mis-mapping block, approved KEGG-reaction gene links
           "s1_v4_thiamine_block", "s7_v4_kegg_rn_gpr_links"]
CC_LOGS = ["CCF_s1_restore_directions", "CCF_s1_direction_corrections", "CCF_s1_db_direction_enforcement",
           "CCF_s1_oxidant_rule", "CCF_s1_namespace_polymer_fixes", "CCF_s1_audit_log", "CCF_s2_blocked_respiration",
           "CCF_s3_hydrogenosome_edit_log", "CCF_s3_direction_decisions", "CCF_s3_db_oxidant_enforcement",
           "CCF_s3_audit_log", "CCF_s4_vitamin_gene_additions", "CCF_s4_db_oxidant_enforcement",
           "CCF_s5_cazyme_layer", "CCF_s7_s8_gapfilled_reactions"]

JOBS = [{"name": "Phchr4_2_pc_full_final", "org": "Phchr4_2",
         "cobra": os.path.join(HERE, "inputs", "Phchr4_2_pc_full_final.json"),
         "source": os.path.join(PIPE, "trackA_v2", "results", "full", "Phchr4_2_full.fbamodel.json"),
         "source_label": "trackA_v2_full/Phchr4_2_full/1",
         "logs": [os.path.join(PC_RES, f + ".tsv") for f in PC_LOGS], "keep": None}]
# Caecom1 is built by export/v2/build_exports_v2.py since v2 (2026-11-20); the v1 jobs here are superseded and are
# skipped, so that a plain run cannot rebuild v1 payloads over the current Caecom1 objects. Set BIOT_EXPORT_CC_V1=1 to
# rebuild the v1 Caecom1 exports for comparison.
for v in (VARIANTS if os.environ.get("BIOT_EXPORT_CC_V1") == "1" else []):
    JOBS.append({"name": f"Caecom1_cc_full_final_{v}", "org": "Caecom1",
                 "cobra": os.path.join(PIPE, "integration", "cc", "models", f"Caecom1_cc_full_final_{v}.json"),
                 "source": os.path.join(PIPE, "trackA_v2", "results", "full", "Caecom1_full.fbamodel.json"),
                 "source_label": "trackA_v2_full/Caecom1_full/1",
                 "logs": [os.path.join(CC_RES, f + ".tsv") for f in CC_LOGS], "keep": v})


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--org", choices=["Phchr4_2", "Caecom1"], default=None)
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    manifest = []
    if a.org and os.path.exists(os.path.join(OUT, "build_manifest.json")):
        with open(os.path.join(OUT, "build_manifest.json")) as fh:
            manifest = [r for r in json.load(fh) if r["org"] != a.org]      # other organism's rows kept unchanged
    for j in JOBS:
        if a.org and j["org"] != a.org:
            continue
        logs = [p for p in j["logs"] if os.path.exists(p)]
        missing = sorted(set(j["logs"]) - set(logs))
        out_json = os.path.join(OUT, j["name"] + ".fbamodel.json")
        out, rep, stem = ex.export_file(j["cobra"], j["source"], out_json, model_id=j["name"], name=j["name"],
                                        quarantine="remove", genome_check=True, provenance_tsvs=logs,
                                        zero_biomass="remove", source_label=j["source_label"],
                                        template_ref=TEMPLATE_REF, keep_biomass=j["keep"],
                                        rename_biomass="bio1" if j["keep"] else None, gpr_layout="as_curated")
        s = rep["summary"]
        gene_missing = [c for c in rep["changes"] if c["kind"] == "gene_not_in_genome"]
        row = {"name": j["name"], "org": j["org"], "curated_input": os.path.relpath(j["cobra"], PIPE),
               "curated_input_md5": md5(j["cobra"]), "source": os.path.relpath(j["source"], PIPE),
               "source_md5": md5(j["source"]), "genome_ref": out["genome_ref"], "template_ref": out["template_ref"],
               "export": os.path.relpath(out_json, PIPE), "export_md5": md5(out_json),
               "export_bytes": os.path.getsize(out_json), "exported_reactions": s["exported_reactions"],
               "removed_reactions": s["removed_reactions"], "exported_compounds": s["exported_compounds"],
               "biomasses": s["biomasses"], "biomass_selection": s.get("biomass_selection", []),
               "drain_list": s["drain_list"], "change_counts": s["change_counts"],
               "genes_not_in_genome": len(gene_missing), "provenance_logs_used": len(logs),
               "provenance_logs_missing": [os.path.relpath(p, PIPE) for p in missing],
               "n_features": len({f for r in out["modelreactions"] for p in r["modelReactionProteins"]
                                  for su in p["modelReactionProteinSubunits"] for f in su["feature_refs"]}),
               "warnings": s["warnings"]}
        manifest.append(row)
        print(json.dumps({k: row[k] for k in ("name", "exported_reactions", "removed_reactions", "exported_compounds",
                                              "biomasses", "n_features", "genes_not_in_genome", "export_bytes")}))
    order = {j["name"]: i for i, j in enumerate(JOBS)}
    manifest.sort(key=lambda r: order.get(r["name"], 99))
    with open(os.path.join(OUT, "build_manifest.json"), "w") as fh:
        json.dump(manifest, fh, indent=1, sort_keys=True)


if __name__ == "__main__":
    main()
