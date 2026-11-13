#!/usr/bin/env python
"""KOfam gene->KO tables, the focused hydrogenosome / ETC / central-carbon KO table, and the supplementary
central-carbon Pfam marker table (pyruvate kinase, PEPCK GTP vs ATP type, PPDK/PPS). Local; reads only.

Inputs : results/kofam_hits_<org>.tsv.gz (p03), results/pfam_domains_<org>.tsv.gz (p01),
         intermediate/kbase_translation_status_<org>.tsv (p00), KBase DomainAnnotation cache (best Pfam per gene),
         ko_list copy intermediate/ko_list_2025-11-03.tsv (definitions).
Output : results/gene_ko_<org>.tsv            assigned KOs (KofamScan '*' rule), one row per gene x KO
         results/ko_focus_<org>.tsv           every reported hit (full E<=0.01, or best-domain E<=0.01 for domain-type KOs) to a focus KO, assigned or not
         results/ko_focus_summary.tsv         per focus KO: assigned gene counts / gene lists per organism
         results/central_carbon_pfam_<org>.tsv  supplementary Pfam markers NOT in s05 (PK, PEPCK, PPDK/PPS)
         results/kofam_summary.tsv
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

GATING = Path("/home/freiburger/Documents/biot_business/kbase_pipeline/cazyme_gating")
sys.path.insert(0, str(GATING / "scripts"))
from common import ORGS, gene_protein_map, load_domain_annotation, load_gff_genes, write_tsv  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
RES, INTER = HERE / "results", HERE / "intermediate"

FOCUS = [  # (group, KO list)
    ("PFOR", ["K00169", "K00170", "K00171", "K00172", "K03737"]),
    ("PFL", ["K00656"]), ("PFL-AE", ["K04069"]), ("ADHE", ["K04072"]),
    ("FeFe_hydrogenase", ["K00532", "K00533", "K18330", "K18331", "K18332"]),
    ("SCS", ["K01899", "K01900"]),
    ("acetate_ASCT_ACH1", ["K18118", "K01067"]), ("acetate_AckA_Pta", ["K00925", "K00625", "K13788"]),
    ("acetate_ACS_ADP", ["K01895", "K01905", "K22224"]),
    ("malic_enzyme", ["K00027", "K00028", "K00029"]), ("malate_DH", ["K00024", "K00025", "K00026"]),
    ("PEPCK_GTP", ["K01596"]), ("PEPCK_ATP", ["K01610"]), ("PPDK", ["K01006"]), ("PPS", ["K01007"]),
    ("pyruvate_kinase", ["K00873"]), ("PEPC", ["K01595"]), ("pyruvate_carboxylase", ["K01958"]),
    ("PDH", ["K00161", "K00162", "K00627", "K00382"]), ("LDH", ["K00016"]),
    ("AOX", ["K17893"]), ("NDH2", ["K03885", "K17872"]),
    ("complexI_nuclear", [f"K{n:05d}" for n in range(3934, 3967)] + ["K11352", "K11353"]),
    ("complexII_SDH", ["K00234", "K00235", "K00236", "K00237"]), ("fumarate_reductase", ["K18561", "K00244"]),
    ("complexIII", ["K00411", "K00413", "K00412"]),
    ("complexIV", ["K02256", "K02261", "K02262", "K02263", "K02264", "K02265", "K02266", "K02267"]),
    ("complexIV_assembly", ["K02258", "K02259", "K02260"]),
    ("F1F0_ATP_synthase", ["K02132", "K02133", "K02136", "K02137", "K02126", "K02128"]),
]
MITO_KO = {"K02256", "K02261", "K02262", "K00412", "K02126", "K03878", "K03879", "K03880", "K03881", "K03882",
           "K03883", "K03884"}

CC_PFAM = {  # supplementary central-carbon Pfam markers (not part of s05)
    "pyruvate_kinase": (["PF00224"], ["PF02887"]),
    "PEPCK_GTP_type": (["PF00821"], ["PF17297"]),
    "PEPCK_ATP_type": (["PF01293"], []),
    "PPDK_or_PPS_or_PTS_EI": (["PF00391"], ["PF01326", "PF02896"]),
}


def gnum(g):
    return int(g.split("_")[1])


def main():
    kol = pd.read_csv(INTER / "ko_list_2025-11-03.tsv", sep="\t", dtype=str).set_index("knum")
    focus_map = {k: grp for grp, ks in FOCUS for k in ks}
    missing = [k for k in focus_map if k not in kol.index]
    summ, fsum = [], {}
    for org in ORGS:
        st = pd.read_csv(INTER / f"kbase_translation_status_{org}.tsv", sep="\t", comment="#").set_index("gene_id")
        untr = set(st.index[st.old_translated == 0])
        gff = load_gff_genes(org)
        h = pd.read_csv(RES / f"kofam_hits_{org}.tsv.gz", sep="\t", comment="#", dtype={"threshold": str})
        h["definition"] = h.ko.map(kol.definition)
        h["kbase_untranslated_old"] = h.gene_id.isin(untr).astype(int)
        h["jgi_product_name"] = h.gene_id.map(lambda g: gff.get(g, {}).get("product_name", ""))
        h["score_over_threshold"] = [round(u / float(t), 3) if t != "-" else None for u, t in zip(h.used_score, h.threshold)]
        a = h[h.assigned == 1].copy()
        a["rank_in_gene"] = a.groupby("gene_id").score_over_threshold.rank(ascending=False, method="first").astype(int)
        a = a.sort_values(["gene_id", "rank_in_gene"], key=lambda s: s.map(gnum) if s.name == "gene_id" else s)
        cols = ["gene_id", "ko", "definition", "rank_in_gene", "used_score", "threshold", "score_type",
                "score_over_threshold", "full_score", "best_dom_score", "evalue", "in_eukaryote_hal",
                "kbase_untranslated_old", "jgi_product_name"]
        write_tsv(a[cols], RES / f"gene_ko_{org}.tsv",
                  f"{org}: KOfam 2025-11-03 assignments (KofamScan adaptive threshold rule, E<=0.01, all profiles). "
                  f"rank_in_gene 1 = highest score/threshold ratio.")
        f = h[h.ko.isin(focus_map)].copy()
        f.insert(0, "group", f.ko.map(focus_map))
        f["mito_encoded_in_fungi"] = f.ko.isin(MITO_KO).astype(int)
        best = a[a.rank_in_gene == 1].set_index("gene_id").ko
        f["gene_best_assigned_ko"] = f.gene_id.map(best).fillna("")
        f = f.sort_values(["group", "ko", "assigned", "used_score"], ascending=[True, True, False, False])
        write_tsv(f[["group"] + cols[:3] + ["assigned"] + cols[4:] + ["gene_best_assigned_ko", "mito_encoded_in_fungi"]],
                  RES / f"ko_focus_{org}.tsv",
                  f"{org}: every reported hit (full E<=0.01, or best-domain E<=0.01 for domain-type KOs) to a focus KO; assigned=1 passes the KOfam adaptive threshold.")
        for k in focus_map:
            sub = f[(f.ko == k) & (f.assigned == 1)]
            r = fsum.setdefault(k, {"group": focus_map[k], "ko": k, "definition": kol.definition.get(k, "MISSING"),
                                    "threshold": kol.threshold.get(k, ""), "score_type": kol.score_type.get(k, "")})
            r[f"n_assigned_{org}"] = len(sub)
            r[f"genes_{org}"] = ";".join(sorted(sub.gene_id, key=gnum))
            r[f"untranslated_in_kbase_{org}"] = ";".join(sorted(sub.gene_id[sub.kbase_untranslated_old == 1], key=gnum))
            sub2 = f[(f.ko == k) & (f.assigned == 0)]
            r[f"best_subthreshold_{org}"] = (f"{sub2.gene_id.iloc[0]}:{sub2.used_score.iloc[0]}/{sub2.threshold.iloc[0]}"
                                             if len(sub2) else "")
        summ.append({"organism": org, "proteins": len(st), "reported_hits": len(h), "assignments": len(a),
                     "genes_with_KO": a.gene_id.nunique(), "distinct_KOs": a.ko.nunique(),
                     "untranslated_genes_with_KO": a[a.kbase_untranslated_old == 1].gene_id.nunique(),
                     "untranslated_genes": len(untr)})
        # supplementary central-carbon Pfam markers
        p = pd.read_csv(RES / f"pfam_domains_{org}.tsv.gz", sep="\t", comment="#")
        pset = p.groupby("gene_id").pfam_acc.agg(lambda s: set(s)).to_dict()
        da = load_domain_annotation(org)
        _g2p, g2s = gene_protein_map(org)
        rows = []
        for mk, (req, opt) in CC_PFAM.items():
            for g, s in pset.items():
                if not all(d in s for d in req):
                    continue
                kb = sorted(d for d in da.get(g, {}) if d.startswith("PF"))
                ko_a = a[a.gene_id == g]
                rows.append({"organism": org, "marker": mk, "gene_id": g,
                             "pfam35_domains_present": ";".join(d for d in req + opt if d in s),
                             "pfam35_all": ";".join(sorted(s)),
                             "kbase_best_pfam": ";".join(kb),
                             "seen_by_kbase_DomainAnnotation": int(any(d in kb for d in req + opt)),
                             "assigned_kos": ";".join(f"{k}({d[:40]})" for k, d in zip(ko_a.ko, ko_a.definition)),
                             "kbase_untranslated_old": int(g in untr),
                             "protein_length": len(g2s.get(g, "") or ""),
                             "jgi_product_name": gff.get(g, {}).get("product_name", "")})
        cc = pd.DataFrame(rows)
        if len(cc):
            cc = cc.sort_values(["marker", "gene_id"], key=lambda s: s.map(gnum) if s.name == "gene_id" else s)
        write_tsv(cc, RES / f"central_carbon_pfam_{org}.tsv",
                  f"{org}: SUPPLEMENTARY central-carbon Pfam markers (Pfam 35.0 GA, full proteome); not part of the s05 rule set. "
                  f"PF00391 alone is shared by PPDK, PPS and PTS enzyme I: use assigned_kos to split.")
    s = pd.DataFrame(summ)
    write_tsv(s, RES / "kofam_summary.tsv", "KOfam 2025-11-03 assignment counts (full JGI proteomes).")
    fs = pd.DataFrame(list(fsum.values()))
    write_tsv(fs, RES / "ko_focus_summary.tsv",
              "Focus KOs: assigned genes per organism (KOfam adaptive thresholds). best_subthreshold = top unassigned hit "
              "(gene:score/threshold). " + (f"KOs missing from ko_list: {missing}" if missing else "All focus KOs present in ko_list."))
    pd.set_option("display.width", 250)
    print(s.to_string(index=False))
    print(fs[["group", "ko", "n_assigned_Phchr4_2", "genes_Phchr4_2", "n_assigned_Caecom1", "genes_Caecom1",
              "untranslated_in_kbase_Caecom1", "best_subthreshold_Caecom1"]].to_string(index=False, max_colwidth=50))


MARKER_KO = [("PFL_glycyl_radical", ["K00656"]), ("PFL_activating_enzyme", ["K04069"]), ("ADHE_bifunctional", ["K04072"]),
             ("PFOR_pyruvate_ferredoxin_oxidoreductase", ["K03737", "K00169"]), ("FeFe_hydrogenase_or_NAR1", ["K00532", "K00533", "K18332"]),
             ("SCS_alpha", ["K01899"]), ("SCS_beta", ["K01900"]), ("malic_enzyme", ["K00027", "K00028", "K00029"]),
             ("ASCT_Ach1_family", ["K18118", "K01067"]), ("acetate_kinase", ["K00925"]), ("phosphotransacetylase", ["K00625", "K13788"]),
             ("AOX_alternative_oxidase", ["K17893"]), ("CI_49kDa_NDUFS2", ["K03935"]), ("CI_30kDa_NDUFS3", ["K03936"]),
             ("CI_51kDa_NDUFV1", ["K03942"]), ("CI_24kDa_NDUFV2", ["K03943"]), ("CI_75kDa_NDUFS1", ["K03934"]),
             ("CI_PSST_NDUFS7", ["K03940"]), ("CI_TYKY_NDUFS8", ["K03941"]), ("NDH2_type_II_NADH_DH", ["K03885", "K17872"]),
             ("ATP_synt_ab_alpha_beta_family", ["K02132", "K02133"]), ("F1_gamma_ATP3", ["K02136"]), ("F1_OSCP_ATP5", ["K02137"]),
             ("SDH_FRD_flavoprotein", ["K00234", "K18561", "K00244"]), ("SDH_FRD_FeS", ["K00235"])]


def marker_vs_kofam():
    """Cross-check: s05-rule positives (full_union) vs KOfam assignments of the corresponding KOs."""
    rows = []
    for org in ORGS:
        m = pd.read_csv(RES / f"energy_markers_{org}.full_union.tsv", sep="\t", comment="#")
        h = pd.read_csv(RES / f"kofam_hits_{org}.tsv.gz", sep="\t", comment="#", dtype={"threshold": str})
        for mk, kos in MARKER_KO:
            pos = set(m[(m.marker == mk) & m.is_positive].gene_id)
            sub = h[h.ko.isin(kos)]
            ass = set(sub[sub.assigned == 1].gene_id)
            ratio = {}
            for r in sub.itertuples(index=False):
                if r.threshold != "-":
                    ratio[r.gene_id] = max(ratio.get(r.gene_id, 0), r.used_score / float(r.threshold))
            rows.append({"organism": org, "marker": mk, "kos": ";".join(kos), "n_marker_positive": len(pos),
                         "n_ko_assigned": len(ass), "both": len(pos & ass),
                         "marker_only": ";".join(f"{g}({ratio.get(g, 0):.2f})" for g in sorted(pos - ass, key=gnum)),
                         "ko_only": ";".join(sorted(ass - pos, key=gnum))})
    df = pd.DataFrame(rows)
    write_tsv(df, RES / "marker_vs_kofam.tsv",
              "s05-rule positive genes (energy_markers_<org>.full_union.tsv) vs KOfam-assigned genes for matching KOs. "
              "marker_only shows the best score/threshold ratio of that gene for the listed KOs (0 = no reported hit).")
    pd.set_option("display.width", 250)
    print(df.to_string(index=False, max_colwidth=70))


if __name__ == "__main__":
    main()
    marker_vs_kofam()
