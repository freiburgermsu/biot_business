#!/usr/bin/env python3
"""Recon step 4 (runs on poplar): per-organism ground truth for the 5 platform rebuilds.

Sources (read-only, janakae core-model-project/complexI_fix):
  reports/platform_rebuild_results.json      281/1 rebuilds: refs, CI, bio1 aer/anaer/no-C
  reports/guarantee_v3_results.json          393/1 rebuilds (S.cer, K.lac, E.gos, Y.lip)
  reports/remaining_v3_results.json          393/1 rebuild  (K.phaffii)
  manuscript/rebuilt_cohort.json             281/1 rebuild counts (rxn/met/genes)
  manuscript/sbml/<Label>.xml                SBML export of the 281/1 rebuilt objects
                                             (memote_rebuilt.py: kb get -> to_cobra -> write_sbml)
  manuscript/sbml/<Label>_1bio.xml           SBML export of the 393/1 rebuilt objects after
                                             remove_extra_biomass.py (bio1_m0, bio2_m0 rxns and
                                             bio2 biomass removed; refs 169876/487-500/1)
The SBMLs are copied to inputs/ground_truth/ and parsed with cobra to give the
per-organism set of model reactions (KBase modelreactions, i.e. excluding EX_* and
biomass pseudo-reactions) and per-reaction GPR genes.

Writes (argv[1] = output dir):
  ground_truth_5org.json                     summary per organism x template
  ground_truth_reactions.tsv                 organism, template, reaction, n_genes, genes
"""
import json
import os
import shutil
import sys

import cobra

B = "/scratch/fliu/hub_home/janakae/claude_projects/core-model-project/complexI_fix"
GT_DIR = "/scratch/afreiburger/biot_poplar/inputs/ground_truth"
ORGS = ["Klactis", "Egossypii", "Kphaffii", "Ylipolytica", "Scerevisiae"]
PLATFORM_KEY = {"Klactis": "K. lactis", "Egossypii": "E. gossypii", "Kphaffii": "K. phaffii",
                "Ylipolytica": "Y. lipolytica", "Scerevisiae": "S. cerevisiae"}
CI = "frxn13726_m0"


def jl(p):
    with open(p) as fh:
        return json.load(fh)


def model_reactions(m):
    rx = {}
    for r in m.reactions:
        if r.id.startswith("EX_") or r.id in ("bio1", "bio2"):
            continue
        rx[r.id] = sorted(g.id for g in r.genes)
    return rx


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    os.makedirs(GT_DIR, exist_ok=True)
    plat = jl(f"{B}/reports/platform_rebuild_results.json")["organisms"]
    v3 = dict(jl(f"{B}/reports/guarantee_v3_results.json")["results"])
    v3.update(jl(f"{B}/reports/remaining_v3_results.json")["results"])
    coh281 = jl(f"{B}/manuscript/rebuilt_cohort.json")
    bc = jl(f"{B}/reports/biomass_cleanup_results.json")["results"]

    summary, rows = {}, []
    for org in ORGS:
        p = plat[PLATFORM_KEY[org]]
        a = p["after"]
        s = {"platform_rebuild_genome": p["genome"]}
        # ---- template 281/1 ----
        src = f"{B}/manuscript/sbml/{org}.xml"
        dst = f"{GT_DIR}/{org}_281rebuild.xml"
        shutil.copyfile(src, dst)
        m = cobra.io.read_sbml_model(dst)
        rx = model_reactions(m)
        s["t281"] = {
            "rebuilt_ref": a["ref"], "job_id": p["job_id"],
            "n_reactions_reported": coh281.get(org, {}).get("n_reactions"),
            "n_genes_reported": coh281.get(org, {}).get("n_genes"),
            "complexI_reported": a["complexI"], "ci_flux_reported": a.get("ci_flux"),
            "aerobic_bio1": a["aerobic_bio1"], "anaerobic_bio1": a["anaerobic_bio1"],
            "nocarbon_bio1": a["nocarbon_bio1"],
            "before_ref": p.get("before", {}).get("ref"),
            "before_aerobic_bio1": p.get("before", {}).get("aerobic_bio1"),
            "sbml_source": src, "sbml_copy": dst,
            "sbml_n_model_reactions": len(rx),
            "sbml_n_genes": len(m.genes),
            "sbml_n_reactions_with_genes": sum(1 for g in rx.values() if g),
            "sbml_ci_present": CI in rx,
            "sbml_ci_genes": rx.get(CI, []),
        }
        for rid, g in sorted(rx.items()):
            rows.append((org, "281/1", rid, len(g), ",".join(g)))
        # ---- template 393/1 ----
        r3 = v3[org]
        src = f"{B}/manuscript/sbml/{org}_1bio.xml"
        dst = f"{GT_DIR}/{org}_393rebuild_1bio.xml"
        shutil.copyfile(src, dst)
        m = cobra.io.read_sbml_model(dst)
        rx = model_reactions(m)
        s["t393"] = {
            "rebuilt_ref": r3["ref"], "job_id": r3["job_id"],
            "n_reactions_reported": r3["n_reactions"],
            "complexI_reported": r3["ci_present"], "ci_flux_reported": r3["ci_flux"],
            "aerobic_bio1": r3["aerobic_bio1"], "anaerobic_bio1": r3["anaerobic_bio1"],
            "nocarbon_bio1": r3["nocarbon_bio1"],
            "one_biomass_ref": bc.get(org, {}).get("new_ref"),
            "sbml_source": src, "sbml_copy": dst,
            "sbml_note": "bio1_m0 and bio2_m0 reactions removed by remove_extra_biomass.py; "
                         "full rebuilt set = these + {bio1_m0, bio2_m0}",
            "sbml_n_model_reactions": len(rx),
            "sbml_n_genes": len(m.genes),
            "sbml_n_reactions_with_genes": sum(1 for g in rx.values() if g),
            "sbml_ci_present": CI in rx,
            "sbml_ci_genes": rx.get(CI, []),
        }
        for rid, g in sorted(rx.items()):
            rows.append((org, "393/1", rid, len(g), ",".join(g)))
        # reaction-set difference between the two rebuilds
        r281 = {r[2] for r in rows if r[0] == org and r[1] == "281/1"}
        r393 = {r[2] for r in rows if r[0] == org and r[1] == "393/1"}
        s["rxn_only_in_281_rebuild"] = sorted(r281 - r393)
        s["rxn_only_in_393_rebuild"] = sorted(r393 - r281)
        summary[org] = s
        print(org, s["t281"]["sbml_n_model_reactions"], s["t281"]["n_reactions_reported"],
              s["t393"]["sbml_n_model_reactions"], s["t393"]["n_reactions_reported"],
              s["t281"]["sbml_ci_present"], s["t393"]["sbml_ci_present"],
              len(s["t281"]["sbml_ci_genes"]), len(s["t393"]["sbml_ci_genes"]), flush=True)

    with open(os.path.join(out, "ground_truth_5org.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    with open(os.path.join(out, "ground_truth_reactions.tsv"), "w") as fh:
        fh.write("organism\ttemplate\treaction\tn_genes\tgenes\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
