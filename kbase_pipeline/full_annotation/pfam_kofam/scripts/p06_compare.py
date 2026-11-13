#!/usr/bin/env python
"""Controls and diffs (local; reads only).

1. Pfam control: Pfam 35.0 full GA scan (p01) vs KBase DomainAnnotation 255060/27/1 / 255060/29/1 (same Pfam 35.0
   release, PFxxxxx.vv versions identical), on genes that HAD a KBase translation in the annotated genome.
2. COG control: rpsblast COG hits (p02/p04) vs the KBase object's COG hits on the same genes (gene x COG pairs and
   exact HSP rows [start, stop, evalue, bitscore]).
3. Energy-marker diff: cazyme_gating/energy_markers_<org>.tsv (original) vs results/energy_markers_<org>.<variant>.tsv.
Output: results/pfam_control_summary.tsv, results/pfam_control_kbase_disagreements_<org>.tsv,
        results/cog_control_summary.tsv, results/energy_marker_diff_<org>.<variant>.tsv,
        results/energy_marker_diff_summary.<variant>.tsv, results/gene_pfam_<org>.tsv (gene x domain, all genes)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

GATING = Path("/home/freiburger/Documents/biot_business/kbase_pipeline/cazyme_gating")
sys.path.insert(0, str(GATING / "scripts"))
from common import ORGS, load_domain_annotation, write_tsv  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
RES, INTER = HERE / "results", HERE / "intermediate"


def gnum(g):
    return int(g.split("_")[1])


def status(org):
    t = pd.read_csv(INTER / f"kbase_translation_status_{org}.tsv", sep="\t", comment="#")
    return t.set_index("gene_id")


def raw_kbase(org):
    """gene -> {full_domain_id_with_version: places} (versions kept)."""
    data = json.load(open(GATING / "cache" / f"domain_{org}.json"))["data"]
    out = {}
    for _c, feats in data.items():
        for gid, _s, _e, _d, doms in feats:
            out.setdefault(gid, {}).update(doms)
    return out


def gene_pfam_table(org, p35, st):
    g = p35.groupby("gene_id")
    rows = []
    for gid, sub in g:
        sub = sub.sort_values("env_from")
        rows.append({"gene_id": gid, "n_domains": len(sub), "pfam_architecture": " ".join(sub.pfam_acc),
                     "pfam_set": ";".join(sorted(set(sub.pfam_acc))),
                     "pfam_names": ";".join(dict.fromkeys(sub.pfam_name)),
                     "best_pfam": sub.sort_values(["dom_score"], ascending=False).pfam_acc.iloc[0]})
    df = pd.DataFrame(rows)
    allg = pd.DataFrame({"gene_id": st.index})
    df = allg.merge(df, how="left", on="gene_id").fillna({"n_domains": 0, "pfam_architecture": "", "pfam_set": "",
                                                          "pfam_names": "", "best_pfam": ""})
    df["n_domains"] = df.n_domains.astype(int)
    df["kbase_translated_old"] = df.gene_id.map(st.old_translated)
    df["kbase_translated_new"] = df.gene_id.map(st.new_translated)
    df = df.sort_values("gene_id", key=lambda s: s.map(gnum))
    write_tsv(df, RES / f"gene_pfam_{org}.tsv",
              f"{org}: gene x Pfam (Pfam 35.0, GA cutoffs, full JGI proteome). architecture = domains in N->C order. "
              f"Long per-domain table: pfam_domains_{org}.tsv.gz")
    return df


def pfam_control():
    summ, cog_summ = [], []
    for org in ORGS:
        st = status(org)
        tr = set(st.index[st.old_translated == 1])
        untr = set(st.index[st.old_translated == 0])
        p35 = pd.read_csv(RES / f"pfam_domains_{org}.tsv.gz", sep="\t", comment="#")
        gp = gene_pfam_table(org, p35, st)
        kb = raw_kbase(org)
        ours = {g: set(s.pfam_version) for g, s in p35.groupby("gene_id")}
        ours_acc = {g: set(s.pfam_acc) for g, s in p35.groupby("gene_id")}
        best = {g: s.sort_values("seq_score", ascending=False).pfam_version.iloc[0] for g, s in p35.groupby("gene_id")}
        kpf = {g: {d for d in v if d.startswith("PF")} for g, v in kb.items()}
        n_kb = n_in = n_best = n_acc_only = 0
        dis = []
        for g in sorted(tr, key=gnum):
            k = kpf.get(g, set())
            if not k:
                continue
            for d in sorted(k):  # 0 or 1 Pfam per gene in these objects; loop keeps it general (counts gene x Pfam pairs)
                n_kb += 1
                if d in ours.get(g, set()):
                    n_in += 1
                    n_best += best.get(g) == d
                else:
                    acc_hit = d.split(".")[0] in ours_acc.get(g, set())
                    n_acc_only += acc_hit
                    kp = kb[g][d][0]
                    dis.append({"gene_id": g, "kbase_pfam": d, "kbase_start": kp[0], "kbase_stop": kp[1],
                                "kbase_evalue": kp[2], "kbase_bits": kp[3],
                                "pfam35_ga_set": ";".join(sorted(ours.get(g, set()))),
                                "same_accession_other_version": int(acc_hit)})
        write_tsv(pd.DataFrame(dis), RES / f"pfam_control_kbase_disagreements_{org}.tsv",
                  f"{org}: genes whose single KBase DomainAnnotation Pfam is NOT among the Pfam-35 GA hits of the full scan.")
        tr_with_ours = sum(1 for g in tr if ours.get(g))
        tr_ours_no_kb = sum(1 for g in tr if ours.get(g) and not kpf.get(g))
        kb_multi = sum(1 for g in tr if len(kpf.get(g, ())) > 1)
        summ.append({
            "organism": org, "genes": len(st), "genes_translated_in_annotated_kbase_genome": len(tr),
            "genes_untranslated_in_annotated_kbase_genome": len(untr),
            "pfam35_full_domain_rows": len(p35), "pfam35_full_genes_with_pfam": len(ours),
            "pfam35_full_distinct_pfam": p35.pfam_acc.nunique(),
            "translated_genes_with_pfam35_hit": tr_with_ours,
            "untranslated_genes_with_pfam35_hit": sum(1 for g in untr if ours.get(g)),
            "untranslated_gene_pfam_pairs": int(p35[p35.gene_id.isin(untr)].drop_duplicates(["gene_id", "pfam_acc"]).shape[0]),
            "kbase_translated_genes_with_a_pfam": n_kb, "kbase_genes_with_more_than_one_pfam": kb_multi,
            "kbase_pfam_found_in_pfam35_GA_set": n_in, "kbase_pfam_equals_top_scoring_pfam35_hit": n_best,
            "kbase_pfam_not_in_GA_set": n_kb - n_in, "of_which_same_accession_other_version": n_acc_only,
            "pct_kbase_pfam_recovered": round(100 * n_in / n_kb, 2) if n_kb else None,
            "translated_genes_pfam35_hit_but_no_kbase_pfam": tr_ours_no_kb,
            "kbase_pfam_on_untranslated_genes": sum(1 for g in untr if kpf.get(g)),
        })
        # COG control
        cf = pd.read_csv(RES / f"cog_hits_{org}.tsv.gz", sep="\t", comment="#")
        kc = {(g, d) for g, v in kb.items() for d in v if d.startswith("COG")}
        kc_rows = {(g, d, p[0], p[1], round(p[3], 1)) for g, v in kb.items() for d, pl in v.items() if d.startswith("COG")
                   for p in pl}
        cf_tr = cf[cf.gene_id.isin(tr)]
        oc = set(zip(cf_tr.gene_id, cf_tr.cog))
        oc_rows = set(zip(cf_tr.gene_id, cf_tr.cog, cf_tr.start, cf_tr.stop, cf_tr.bitscore.round(1)))
        cf_un = cf[cf.gene_id.isin(untr)]
        cog_summ.append({
            "organism": org, "kbase_gene_cog_pairs": len(kc), "rpsblast_gene_cog_pairs_translated_genes": len(oc),
            "shared_pairs": len(kc & oc), "kbase_only_pairs": len(kc - oc), "rpsblast_only_pairs": len(oc - kc),
            "kbase_hsp_rows": len(kc_rows), "rpsblast_hsp_rows_translated": len(oc_rows),
            "identical_hsp_rows(start,stop,bits)": len(kc_rows & oc_rows),
            "untranslated_genes_with_cog": cf_un.gene_id.nunique(),
            "untranslated_gene_cog_pairs": len(set(zip(cf_un.gene_id, cf_un.cog))),
            "kbase_cog_on_untranslated_genes": sum(1 for g in untr for d in kb.get(g, {}) if d.startswith("COG")),
        })
    s = pd.DataFrame(summ)
    write_tsv(s, RES / "pfam_control_summary.tsv", "Pfam 35.0 full GA scan vs KBase DomainAnnotation (old genome objects).")
    c = pd.DataFrame(cog_summ)
    write_tsv(c, RES / "cog_control_summary.tsv", "rpsblast COG (DomainAnnotation 1.0.10.1 Cog db) vs KBase DomainAnnotation COG hits.")
    print(s.T.to_string())
    print(c.T.to_string())


def marker_diff(variant):
    out = []
    for org in ORGS:
        st = status(org)
        a = pd.read_csv(GATING / f"energy_markers_{org}.tsv", sep="\t", comment="#", keep_default_na=False)
        b = pd.read_csv(RES / f"energy_markers_{org}.{variant}.tsv", sep="\t", comment="#", keep_default_na=False)
        key = ["marker", "gene_id"]
        m = a[key + ["category", "classification", "is_positive"]].merge(
            b[key + ["category", "classification", "is_positive", "evidence_source", "cog_source", "jgi_product_name",
                     "protein_length"]],
            on=key, how="outer", suffixes=("_orig", "_full"), indicator=True)
        m["change"] = m._merge.astype(str).map({"left_only": "lost", "right_only": "gained", "both": "same"})
        both = m._merge == "both"
        m.loc[both & (m.classification_orig != m.classification_full), "change"] = "reclassified"
        m["is_positive_orig"] = m.is_positive_orig.astype(str).replace({"nan": ""})
        m["is_positive_full"] = m.is_positive_full.astype(str).replace({"nan": ""})
        m["positive_flip"] = ""
        m.loc[(m.is_positive_orig != "True") & (m.is_positive_full == "True"), "positive_flip"] = "became_positive"
        m.loc[(m.is_positive_orig == "True") & (m.is_positive_full != "True"), "positive_flip"] = "lost_positive"
        m["kbase_untranslated_old"] = m.gene_id.map(st.old_translated).map({0: 1, 1: 0})
        m["kbase_untranslated_new"] = m.gene_id.map(st.new_translated).map({0: 1, 1: 0})
        m.insert(0, "organism", org)
        d = m[m.change != "same"].drop(columns="_merge")
        d = d.sort_values(["marker", "gene_id"], key=lambda s: s.map(gnum) if s.name == "gene_id" else s)
        write_tsv(d, RES / f"energy_marker_diff_{org}.{variant}.tsv",
                  f"{org}: rows that differ between cazyme_gating/energy_markers_{org}.tsv and energy_markers_{org}.{variant}.tsv")
        for mk, sub in m.groupby("marker"):
            out.append({"organism": org, "marker": mk,
                        "n_orig": int((sub._merge != "right_only").sum()), "n_full": int((sub._merge != "left_only").sum()),
                        "n_pos_orig": int((sub.is_positive_orig == "True").sum()),
                        "n_pos_full": int((sub.is_positive_full == "True").sum()),
                        "gained": ";".join(sub.loc[sub.change == "gained", "gene_id"]),
                        "lost": ";".join(sub.loc[sub.change == "lost", "gene_id"]),
                        "reclassified": ";".join(sub.loc[sub.change == "reclassified", "gene_id"]),
                        "became_positive": ";".join(sub.loc[sub.positive_flip == "became_positive", "gene_id"]),
                        "lost_positive": ";".join(sub.loc[sub.positive_flip == "lost_positive", "gene_id"]),
                        "changed_genes_untranslated_in_kbase": ";".join(sub.loc[(sub.change != "same") & (sub.kbase_untranslated_old == 1), "gene_id"])})
    s = pd.DataFrame(out)
    write_tsv(s, RES / f"energy_marker_diff_summary.{variant}.tsv",
              f"Per marker: original cazyme_gating table vs {variant}. Only markers with >=1 row in either table are listed.")
    ch = s[(s.gained != "") | (s.lost != "") | (s.reclassified != "") | (s.became_positive != "") | (s.lost_positive != "")]
    pd.set_option("display.width", 250)
    print(ch.to_string(index=False, max_colwidth=60))


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "control"):
        pfam_control()
    if which in ("all", "diff"):
        for v in sys.argv[2:] or ["full_union", "full_source"]:
            print(f"=== marker diff: {v}")
            marker_diff(v)
