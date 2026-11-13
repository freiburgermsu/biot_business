#!/usr/bin/env python
"""Diff every regenerated deliverable (this folder) against the KBase-derived cazyme_gating tables.

Writes
  diff_vs_kbase_deliverables.tsv   one row per organism x table x key that changed (gene / group / mechanism-variant)
  gained_genes_detail.tsv          one row per gene that gained any CAZy family (full proteome vs KBase), with its
                                   evidence, Phobius call, gate_pass groups, mechanisms, and KBase translation status
                                   in the old (kb_hmmer) and new (276551) genome objects
  intermediate/diff_deliverables_summary.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import KB_TRANSLATION_STATUS, ORGS, REPO, write_tsv

HERE = Path(__file__).resolve().parent.parent
OLD = REPO / "kbase_pipeline/cazyme_gating"


def rd(p):
    return pd.read_csv(p, sep="\t", comment="#", dtype=str).fillna("")


def gnum(g):
    return int(g.split("_")[-1])


def srt(x):
    return " ".join(sorted(set(x), key=gnum))


def main():
    rows, summ = [], {}
    st = pd.read_csv(KB_TRANSLATION_STATUS, sep="\t", dtype=str).set_index(["org", "gene_id"])
    gained_rows = []
    for org in ORGS:
        s = {}
        # gene families
        n, o = rd(HERE / f"gene_families_{org}.tsv").set_index("gene_id"), rd(OLD / f"gene_families_{org}.tsv").set_index("gene_id")
        cols = ["families_strict", "subfamilies_strict", "families_relaxed", "subfamilies_relaxed", "families_merged"]
        add, rem = sorted(set(n.index) - set(o.index), key=gnum), sorted(set(o.index) - set(n.index), key=gnum)
        chg = [g for g in sorted(set(n.index) & set(o.index), key=gnum) if any(n.loc[g, c] != o.loc[g, c] for c in cols)]
        for g in add:
            rows.append({"organism": org, "table": "gene_families", "key": g, "change": "row_added",
                         "kbase_derived": "", "full_proteome": f"strict={n.loc[g, 'families_strict']}; relaxed={n.loc[g, 'families_relaxed']}"})
        for g in rem:
            rows.append({"organism": org, "table": "gene_families", "key": g, "change": "row_removed",
                         "kbase_derived": f"strict={o.loc[g, 'families_strict']}", "full_proteome": ""})
        for g in chg:
            rows.append({"organism": org, "table": "gene_families", "key": g, "change": "families_changed",
                         "kbase_derived": "; ".join(f"{c}={o.loc[g, c]}" for c in cols if n.loc[g, c] != o.loc[g, c]),
                         "full_proteome": "; ".join(f"{c}={n.loc[g, c]}" for c in cols if n.loc[g, c] != o.loc[g, c])})
        other = [g for g in sorted(set(n.index) & set(o.index), key=gnum) if g not in chg and not n.loc[g].equals(o.loc[g])]
        s["gene_families"] = {"rows_kbase": len(o), "rows_full": len(n), "added": len(add), "removed": len(rem),
                              "family_sets_changed": len(chg),
                              "other_column_changes_only (coords/scores, E-value Z-scaling)": other}
        # secretion
        n2, o2 = rd(HERE / f"secretion_{org}.tsv").set_index("gene_id"), rd(OLD / f"secretion_{org}.tsv").set_index("gene_id")
        common_g = sorted(set(n2.index) & set(o2.index), key=gnum)
        same = sum(1 for g in common_g if n2.loc[g].drop("raw_file").equals(o2.loc[g].drop("raw_file")))
        sadd = sorted(set(n2.index) - set(o2.index), key=gnum)
        for g in sadd:
            rows.append({"organism": org, "table": "secretion", "key": g, "change": "row_added (new Phobius prediction)",
                         "kbase_derived": "", "full_proteome": f"SP={n2.loc[g, 'signal_peptide']} TM_outside_SP={n2.loc[g, 'tm_count_outside_sp']} secreted={n2.loc[g, 'secreted']}"})
        s["secretion"] = {"rows_kbase": len(o2), "rows_full": len(n2), "reused_identical": same, "reused_total": len(common_g),
                          "new_predictions": sadd, "new_secreted": [g for g in sadd if n2.loc[g, "secreted"] == "Y"]}
        # reaction groups: gate_pass gene sets per group
        n3, o3 = rd(HERE / f"reaction_group_genes_{org}.tsv"), rd(OLD / f"reaction_group_genes_{org}.tsv")
        s["reaction_group_genes"] = {"rows_kbase": len(o3), "rows_full": len(n3), "groups": {}}
        for gate in ("gate_pass", "gate_pass_incl_cell_surface", "gate_pass_any_evidence"):
            for grp in sorted(set(n3.group) | set(o3.group)):
                a = set(n3[(n3.group == grp) & (n3[gate] == "True")].gene_id)
                b = set(o3[(o3.group == grp) & (o3[gate] == "True")].gene_id)
                if a != b:
                    rows.append({"organism": org, "table": "reaction_group_genes", "key": f"{grp}:{gate}", "change": f"{len(b)} -> {len(a)}",
                                 "kbase_derived": f"removed: {srt(b - a)}" if b - a else "", "full_proteome": f"added: {srt(a - b)}" if a - b else ""})
                if gate == "gate_pass":
                    s["reaction_group_genes"]["groups"][grp] = f"{len(b)} -> {len(a)}"
        un = lambda df: len(set(df[df.gate_pass == "True"].gene_id))
        s["reaction_group_genes"]["unique_gate_pass_genes"] = f"{un(o3)} -> {un(n3)}"
        # mechanism GPRs
        n4, o4 = rd(HERE / f"reaction_mechanism_gprs_{org}.tsv").set_index("mechanism"), rd(OLD / f"reaction_mechanism_gprs_{org}.tsv").set_index("mechanism")
        var = [c[4:] for c in n4.columns if c.startswith("gpr_")]
        s["reaction_mechanism_gprs"] = {}
        for m in n4.index:
            for v in var:
                a = set(filter(None, n4.loc[m, f"gpr_{v}"].split(" or ")))
                b = set(filter(None, o4.loc[m, f"gpr_{v}"].split(" or ")))
                if a != b:
                    rows.append({"organism": org, "table": "reaction_mechanism_gprs", "key": f"{m}:gpr_{v}", "change": f"{len(b)} -> {len(a)}",
                                 "kbase_derived": f"removed: {srt(b - a)}" if b - a else "", "full_proteome": f"added: {srt(a - b)}" if a - b else ""})
                    s["reaction_mechanism_gprs"][f"{m}:{v}"] = f"{len(b)} -> {len(a)} (+{srt(a - b)}{' -' + srt(b - a) if b - a else ''})"
        # mechanism genes long table
        n5, o5 = rd(HERE / f"reaction_mechanism_genes_{org}.tsv"), rd(OLD / f"reaction_mechanism_genes_{org}.tsv")
        k = ["mechanism", "family", "gene_id"]
        mm = n5.merge(o5, on=k, how="outer", indicator=True, suffixes=("", "_old"))
        s["reaction_mechanism_genes"] = {"rows_kbase": len(o5), "rows_full": len(n5),
                                         "rows_added": int((mm._merge == "left_only").sum()), "rows_removed": int((mm._merge == "right_only").sum()),
                                         "rows_gaining_NO_KBASE_DOMAINANNOTATION_flag": int(n5.caution_flags.str.contains("NO_KBASE_DOMAINANNOTATION").sum())}
        for r in mm[mm._merge == "left_only"].itertuples(index=False):
            rows.append({"organism": org, "table": "reaction_mechanism_genes", "key": f"{r.mechanism}:{r.family}:{r.gene_id}", "change": "row_added",
                         "kbase_derived": "", "full_proteome": f"tier={r.evidence_tier} secreted={r.secreted} recommended={r.in_gpr_recommended}"})
        # gained-gene detail
        diff = rd(HERE / "diff_vs_kbase_gene_families.tsv")
        dg = diff[(diff.organism == org) & (diff.change == "gained")]
        for g in sorted(set(dg.gene_id), key=gnum):
            grp = n3[n3.gene_id == g]
            mech = n5[n5.gene_id == g]
            gained_rows.append({
                "organism": org, "gene_id": g, "protein_id": n.loc[g, "protein_id"] if g in n.index else "",
                "protein_length": n.loc[g, "protein_length"] if g in n.index else "",
                "jgi_product_name": n.loc[g, "jgi_product_name"] if g in n.index else "",
                "gained_strict": ";".join(sorted(dg[(dg.gene_id == g) & (dg.tier == "strict")].family)),
                "gained_relaxed": ";".join(sorted(dg[(dg.gene_id == g) & (dg.tier == "relaxed")].family)),
                "subfamilies_strict": n.loc[g, "subfamilies_strict"] if g in n.index else "",
                "strict_regions": n.loc[g, "strict_regions"] if g in n.index else "",
                "old_kbase_translation": st.loc[(org, g), "old_has_translation"],
                "new_kbase_translation_276551": st.loc[(org, g), "new_has_translation"],
                "was_candidate_before": "Y" if g in set(o3.gene_id) else "N",
                "evidence_tier_before": ";".join(sorted(set(o3[o3.gene_id == g].evidence_tier))),
                "phobius_secreted": n2.loc[g, "secreted"] if g in n2.index else "",
                "phobius_SP": n2.loc[g, "signal_peptide"] if g in n2.index else "",
                "phobius_source": ("reused (cazyme_gating)" if g in o2.index else "new prediction") if g in n2.index else "not a candidate",
                "groups_gate_pass": ";".join(sorted(set(grp[grp.gate_pass == "True"].group))),
                "groups_candidate": ";".join(sorted(set(grp.group))),
                "mechanisms_secreted": ";".join(sorted(set(mech[mech.in_gpr_secreted == "True"].mechanism))),
                "mechanisms_recommended": ";".join(sorted(set(mech[mech.in_gpr_recommended == "True"].mechanism))),
                "modules": ";".join(sorted(set(filter(None, ";".join(grp.modules).split(";"))))),
            })
        # CAZy genes that have NO translation in the NEW KBase genome (would be missed by a re-run of kb_hmmer on 276551)
        anyfam = [g for g in n.index if n.loc[g, "families_relaxed"] or n.loc[g, "families_strict"] or n.loc[g, "jgi_families"]]
        s["cazy_genes_without_translation_in_new_genome_276551"] = {
            "relaxed_strict_or_jgi": srt(g for g in anyfam if st.loc[(org, g), "new_has_translation"] == "N"),
            "gate_pass": srt(g for g in set(n3[n3.gate_pass == "True"].gene_id) if st.loc[(org, g), "new_has_translation"] == "N")}
        summ[org] = s
    write_tsv(pd.DataFrame(rows), HERE / "diff_vs_kbase_deliverables.tsv",
              "Changes in the regenerated deliverables (this folder, dbCAN V10 on the full JGI proteomes) vs kbase_pipeline/cazyme_gating\n"
              "(KBase kb_hmmer hits on the old KBase translations). Rows that differ only by E-value Z-scaling are not listed here.")
    write_tsv(pd.DataFrame(gained_rows), HERE / "gained_genes_detail.tsv",
              "Genes that gained a CAZy family call in the full-proteome run (all are genes with no protein translation in the old KBase genome).")
    json.dump(summ, open(HERE / "intermediate" / "diff_deliverables_summary.json", "w"), indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))


if __name__ == "__main__":
    main()
