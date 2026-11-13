#!/usr/bin/env python
"""Step 4: join reaction-group candidates with Phobius secretion calls -> reaction_group_genes_<org>.tsv.

Gate columns (all reported; downstream chooses):
  gate_pass                   = include_by_family_rule AND evidence_tier in {strict, jgi} AND secreted=='Y'
                                (secreted = SP and no TM outside SP)  <- PRIMARY gate for GPRs
  gate_pass_incl_cell_surface = as gate_pass but also admits SP + exactly one C-terminal TM (last 40 aa),
                                i.e. probable GPI-anchored / cell-surface enzymes (Phobius cannot call GPI)
  gate_pass_any_evidence      = include_by_family_rule AND secreted=='Y' with any evidence tier
                                (adds relaxed dbCAN rows that fail bitscore>=100, and Pfam-only genes)
Outputs: reaction_group_genes_<org>.tsv, intermediate/group_summary.tsv, intermediate/gpr_gene_lists_<org>.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import INTERMEDIATE, ORGS, OUT, write_tsv


def main():
    summ = []
    for org in ORGS:
        g = pd.read_csv(INTERMEDIATE / f"group_candidates_{org}.tsv", sep="\t", comment="#", dtype={"subfamily": str}).fillna("")
        s = pd.read_csv(OUT / f"secretion_{org}.tsv", sep="\t", comment="#").fillna("")
        cols = ["gene_id", "signal_peptide", "sp_cleavage_after", "tm_count_phobius", "tm_count_outside_sp",
                "tm_segments", "c_term_TM_anchor", "c_term_ER_retention_KDEL_HDEL", "n_term_Met", "secreted", "topology"]
        m = g.merge(s[cols], on="gene_id", how="left")
        m["secreted"] = m["secreted"].fillna("NA")
        strong = m.evidence_tier.isin(["strict", "jgi"])
        inc = m.include_by_family_rule.astype(str) == "True"
        surface = (m.signal_peptide == "Y") & (m.tm_count_outside_sp == 1) & (m.c_term_TM_anchor == "Y")
        m["probable_cell_surface_anchor"] = surface.map({True: "Y", False: "N"})
        m["gate_pass"] = inc & strong & (m.secreted == "Y")
        m["gate_pass_incl_cell_surface"] = inc & strong & ((m.secreted == "Y") | surface)
        m["gate_pass_any_evidence"] = inc & (m.secreted == "Y")
        notes = []
        for r in m.itertuples(index=False):
            n = []
            if r.family == "AA9" and org == "Caecom1":
                n.append("AA9 needs O2: not applicable to anaerobic C. churrovis")
            if r.family == "GH31" and r.secreted == "Y":
                n.append("GH31+SP could be ER glucosidase II (ER-resident)")
            if r.c_term_ER_retention_KDEL_HDEL == "Y":
                n.append("C-terminal [KH]DEL ER-retention motif")
            if r.probable_cell_surface_anchor == "Y":
                n.append("SP + single C-terminal TM: probable GPI/cell-surface anchor")
            if r.group == "acetyl_esterase_CA_deacetylation":
                n.append("cellulose-acetate activity is an inference")
            if "CBM10" in r.modules:
                n.append("carries fungal dockerin (PF02013): cellulosome component")
            notes.append("; ".join(n))
        m["gate_notes"] = notes
        m = m.sort_values(["group", "family", "gate_pass", "gene_id"], ascending=[True, True, False, True])
        write_tsv(m, OUT / f"reaction_group_genes_{org}.tsv",
                  f"{org}: genes per extracellular reaction group with family evidence and Phobius secretion.\n"
                  "PRIMARY gate = gate_pass (rule-included family AND strict dbCAN or JGI evidence AND SP AND no TM outside SP).\n"
                  "Long format: a gene appears once per (group, family) it matches.")
        gl = []
        for grp, sub in m.groupby("group"):
            row = {"organism": org, "group": grp,
                   "n_genes_family_match": sub.gene_id.nunique(),
                   "n_genes_rule_included": sub[sub.include_by_family_rule.astype(str) == "True"].gene_id.nunique(),
                   "n_rule_included_strict_or_jgi": sub[(sub.include_by_family_rule.astype(str) == "True") & sub.evidence_tier.isin(["strict", "jgi"])].gene_id.nunique(),
                   "n_SP": sub[sub.signal_peptide == "Y"].gene_id.nunique(),
                   "n_gate_pass": sub[sub.gate_pass].gene_id.nunique(),
                   "n_gate_pass_incl_cell_surface": sub[sub.gate_pass_incl_cell_surface].gene_id.nunique(),
                   "n_gate_pass_any_evidence": sub[sub.gate_pass_any_evidence].gene_id.nunique(),
                   "n_gate_pass_with_dockerin": sub[sub.gate_pass & sub.modules.str.contains("CBM10")].gene_id.nunique()}
            fams = sub[sub.gate_pass].groupby("family").gene_id.nunique()
            row["gate_pass_by_family"] = ";".join(f"{k}:{v}" for k, v in fams.items())
            summ.append(row)
            gl.append({"group": grp, "n": row["n_gate_pass"],
                       "gpr_or_list_gate_pass": " or ".join(sorted(sub[sub.gate_pass].gene_id.unique(), key=lambda x: int(x.split('_')[1]))),
                       "gpr_or_list_incl_cell_surface": " or ".join(sorted(sub[sub.gate_pass_incl_cell_surface].gene_id.unique(), key=lambda x: int(x.split('_')[1])))})
        write_tsv(pd.DataFrame(gl), INTERMEDIATE / f"gpr_gene_lists_{org}.tsv",
                  f"{org}: OR-lists of gated genes per reaction group (for GPR strings).\n"
                  "DEPRECATED for model GPRs (kept for backward compatibility): cellulose_endo_exo mixes AA9 LPMOs and the GH9/GH48\n"
                  "extension families with the hydrolases. Use reaction_mechanism_gprs_<org>.tsv (step 6, one OR-list per mechanism).")
    sm = pd.DataFrame(summ)
    write_tsv(sm, INTERMEDIATE / "group_summary.tsv", "Per organism x reaction group gene counts at each gating level.")
    print(sm.to_string(index=False))


if __name__ == "__main__":
    main()
