#!/usr/bin/env python
"""Step 1: gene_N -> CAZy families per organism from HMMER dbCAN domtblout hits (+ JGI CAZ_anno for Phchr4_2).

Input : REPO/CAZY_H100_hits.csv (concatenated raw hmmsearch --domtblout rows, --domE 1e-15,
        NOT yet bitscore/coverage-filtered), REPO/.../TPM_filtered_DESeq_cazyme_anno_08272025.csv
Output: gene_families_<org>.tsv, intermediate/hits_<org>.tsv (per-domain evidence with filter flags),
        intermediate/jgi_vs_hmmer_family_agreement_Phchr4_2.tsv, intermediate/s01_summary.json

Tiers
  strict  = kb_hmmer HMMER_dbCAN_Search rule: domain bitscore >= 100 AND hmm coverage >= 35%
  relaxed = hmm coverage >= 35% only (hits already have c-Evalue <= 1e-15 from hmmsearch --domE);
            ~dbCAN-standard, catches short CBM/AA modules the bitscore cutoff drops.
Overlap resolution (per gene, per tier): domain rows sorted by domain bitscore; a row whose envelope
overlaps (>50% of the shorter) a region already claimed by a DIFFERENT parent family is suppressed
(recorded); same-parent overlapping rows join the region (subfamily competitors). Per region the best
subfamily HMM (max bitscore) is reported with the runner-up and margin.
"""
from __future__ import annotations

import json
import re
import sys

import pandas as pd

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from common import (CAZY_HITS, INTERMEDIATE, KB_BITSCORE, KB_MODEL_COV, KBASEOBJ_TAG, ORGS, OUT, TPM_CAZ,
                    gene_protein_map, load_gff_genes, parse_family, searched_hmms, write_tsv)


def load_hits() -> pd.DataFrame:
    h = pd.read_csv(CAZY_HITS)
    n_raw = len(h)
    h = h.drop_duplicates().reset_index(drop=True)
    h = h.rename(columns={"E-value": "seq_evalue", "score": "seq_score", "score.1": "dom_score",
                          "i-Evalue": "dom_i_evalue", "c-Evalue": "dom_c_evalue", "from": "hmm_from",
                          "to": "hmm_to", "from.1": "ali_from", "to.1": "ali_to", "from.2": "env_from",
                          "to.2": "env_to", "#": "dom_n", "of": "dom_of"})
    h["hmm"] = h["query"].str.replace(".hmm", "", regex=False)
    fam = h["hmm"].map(parse_family)
    h["family"] = fam.map(lambda x: x[0])
    h["subfamily"] = fam.map(lambda x: x[1])
    h["hmm_cov"] = (h["hmm_to"] - h["hmm_from"] + 1) / h["qlen"]
    h["pass_strict"] = (h["dom_score"] >= KB_BITSCORE) & (h["hmm_cov"] >= KB_MODEL_COV)
    h["pass_relaxed"] = h["hmm_cov"] >= KB_MODEL_COV
    h.attrs["n_raw"] = n_raw
    return h


def _overlap_frac(a0, a1, b0, b1):
    inter = min(a1, b1) - max(a0, b0) + 1
    if inter <= 0:
        return 0.0
    return inter / min(a1 - a0 + 1, b1 - b0 + 1)


def resolve_gene(rows: pd.DataFrame) -> dict:
    """rows = passing domain rows for one gene. Returns region-level assignments."""
    rows = rows.sort_values("dom_score", ascending=False)
    regions, suppressed = [], []
    for r in rows.itertuples(index=False):
        diff = [g for g in regions if g["family"] != r.family and _overlap_frac(r.env_from, r.env_to, g["start"], g["end"]) > 0.5]
        if diff:
            suppressed.append(f"{r.hmm}({r.dom_score:.0f})<{diff[0]['family']}")
            continue
        same = [g for g in regions if g["family"] == r.family and _overlap_frac(r.env_from, r.env_to, g["start"], g["end"]) > 0.5]
        if same:
            same[0]["rows"].append(r)
        else:
            regions.append({"family": r.family, "start": r.env_from, "end": r.env_to, "rows": [r]})
    out = []
    for g in regions:
        best = g["rows"][0]
        subs = {}
        for r in g["rows"]:
            if r.subfamily and (r.subfamily not in subs or r.dom_score > subs[r.subfamily].dom_score):
                subs[r.subfamily] = r
        ranked = sorted(subs.values(), key=lambda r: -r.dom_score)
        out.append({
            "family": g["family"], "start": int(g["start"]), "end": int(g["end"]),
            "best_hmm": best.hmm, "best_score": float(best.dom_score), "best_cov": float(best.hmm_cov),
            "best_i_evalue": float(best.dom_i_evalue),
            "subfamily": ranked[0].subfamily if ranked else "",
            "subfamily_score": float(ranked[0].dom_score) if ranked else float("nan"),
            "runner_up_subfamily": ranked[1].subfamily if len(ranked) > 1 else "",
            "subfamily_margin": float(ranked[0].dom_score - ranked[1].dom_score) if len(ranked) > 1 else float("nan"),
        })
    return {"regions": sorted(out, key=lambda x: x["start"]), "suppressed": suppressed}


def build_tier(h: pd.DataFrame, flag: str) -> dict:
    res = {}
    for gid, rows in h[h[flag]].groupby("target"):
        res[gid] = resolve_gene(rows)
    return res


def parse_jgi(anno) -> list[str]:
    if not isinstance(anno, str) or not anno.strip():
        return []
    return [x.strip() for x in re.split(r"[;,]", anno) if x.strip()]


def main():
    INTERMEDIATE.mkdir(exist_ok=True)
    h = load_hits()
    searched = searched_hmms()
    searched_fams = {parse_family(x)[0] for x in searched}
    summary = {"n_rows_csv": h.attrs["n_raw"], "n_rows_after_exact_dedup": len(h),
               "n_hmms_searched": len(searched), "n_parent_families_searched": len(searched_fams),
               "filter": f"strict: domain bitscore >= {KB_BITSCORE} and hmm coverage >= {KB_MODEL_COV}; relaxed: coverage only",
               "orgs": {}}
    jgi = pd.read_csv(TPM_CAZ, usecols=["ProteinID", "GeneID", "CAZ_anno"])

    for org in ORGS:
        ho = h[h["KBaseObj"] == KBASEOBJ_TAG[org]].copy()
        write_tsv(ho.drop(columns=["accession", "accession.1", "query", "KBaseObj"]).sort_values(["target", "env_from"]),
                  INTERMEDIATE / f"hits_{org}.tsv",
                  f"Per-domain dbCAN hmmsearch rows for {org} with kb_hmmer-style filter flags (pass_strict / pass_relaxed).")
        strict = build_tier(ho, "pass_strict")
        relaxed = build_tier(ho, "pass_relaxed")
        g2p, g2s = gene_protein_map(org)
        gff = load_gff_genes(org)

        jgi_map = {}
        if org == "Phchr4_2":
            for r in jgi.itertuples(index=False):
                jgi_map[r.GeneID] = parse_jgi(r.CAZ_anno)
            # ID cross-check: TPM ProteinID vs GFF proteinId for the same gene_N
            mism = [(r.GeneID, r.ProteinID, g2p.get(r.GeneID)) for r in jgi.itertuples(index=False)
                    if str(g2p.get(r.GeneID)) != str(r.ProteinID)]
            summary["tpm_id_check"] = {"n_tpm_rows": len(jgi), "n_geneid_not_in_gff": sum(1 for r in jgi.GeneID if r not in g2p),
                                       "n_proteinid_mismatch": len(mism), "examples": [list(map(str, m)) for m in mism[:5]]}

        all_genes = sorted(set(relaxed) | set(strict) | {g for g, v in jgi_map.items() if v},
                           key=lambda x: int(x.split("_")[1]))
        rows = []
        for gid in all_genes:
            s = strict.get(gid, {"regions": [], "suppressed": []})
            rl = relaxed.get(gid, {"regions": [], "suppressed": []})
            s_fams = sorted({r["family"] for r in s["regions"]})
            s_subs = sorted({r["subfamily"] for r in s["regions"] if r["subfamily"]})
            r_fams = sorted({r["family"] for r in rl["regions"]})
            r_subs = sorted({r["subfamily"] for r in rl["regions"] if r["subfamily"]})
            j_terms = jgi_map.get(gid, [])
            j_fams = sorted({parse_family(t)[0] for t in j_terms})
            j_subs = sorted({t for t in j_terms if parse_family(t)[1]})
            merged_f = sorted(set(s_fams) | set(j_fams))
            merged_s = sorted(set(s_subs) | set(j_subs))
            src = []
            for f in sorted(set(s_fams) | set(j_fams) | set(r_fams)):
                tags = []
                if f in s_fams: tags.append("hmmer_strict")
                elif f in r_fams: tags.append("hmmer_relaxed_only")
                if f in j_fams: tags.append("jgi")
                src.append(f"{f}:{'+'.join(tags)}")
            if org == "Phchr4_2":
                in_tpm = gid in jgi_map
                if not in_tpm:
                    agree = "gene_not_in_TPM_file"
                elif not j_fams and not s_fams:
                    agree = "neither_strict(relaxed_only)"
                elif not j_fams and s_fams:
                    agree = "hmmer_only"
                elif j_fams and not s_fams:
                    agree = "jgi_only"
                elif set(j_fams) == set(s_fams):
                    agree = "identical_families"
                elif set(j_fams) & set(s_fams):
                    agree = "partial_overlap"
                elif j_fams and s_fams:
                    agree = "disjoint"
                else:
                    agree = "neither_strict(relaxed_only)"
            else:
                agree = "NA(no JGI CAZ_anno for this organism)"
            reg_txt = ";".join(f"{r['family']}[{r['subfamily'] or '-'}]@{r['start']}-{r['end']}:{r['best_score']:.1f}/cov{r['best_cov']:.2f}"
                               + (f"(2nd {r['runner_up_subfamily']} -{r['subfamily_margin']:.1f})" if r['runner_up_subfamily'] else "")
                               for r in s["regions"])
            rows.append({
                "gene_id": gid, "protein_id": g2p.get(gid, ""), "protein_length": len(g2s.get(gid, "") or ""),
                "jgi_product_name": gff.get(gid, {}).get("product_name", ""),
                "families_strict": ";".join(s_fams), "subfamilies_strict": ";".join(s_subs),
                "families_relaxed": ";".join(r_fams), "subfamilies_relaxed": ";".join(r_subs),
                "jgi_caz_anno": ";".join(j_terms), "jgi_families": ";".join(j_fams),
                "families_merged": ";".join(merged_f), "subfamilies_merged": ";".join(merged_s),
                "family_evidence": ";".join(src), "jgi_hmmer_agreement": agree,
                "strict_regions": reg_txt,
                "suppressed_cross_family_hits": ";".join(s["suppressed"]),
                "max_domain_bitscore": max([r["best_score"] for r in rl["regions"]], default=float("nan")),
            })
        df = pd.DataFrame(rows)
        write_tsv(df, OUT / f"gene_families_{org}.tsv",
                  f"{org}: gene_N -> CAZy families. strict = kb_hmmer dbCAN rule (domain bitscore>={KB_BITSCORE}, hmm cov>={KB_MODEL_COV});\n"
                  "relaxed = coverage only (c-Evalue<=1e-15 from hmmsearch --domE). merged = strict U JGI CAZ_anno (Phchr4_2 only).\n"
                  "Family sets list parent family; subfamily columns list best-scoring subfamily HMM per resolved region.")
        o = {"n_hit_rows": int(len(ho)), "n_rows_pass_strict": int(ho.pass_strict.sum()),
             "n_rows_pass_relaxed": int(ho.pass_relaxed.sum()),
             "n_genes_any_row": int(ho.target.nunique()),
             "n_genes_strict": int(sum(1 for r in rows if r["families_strict"])),
             "n_genes_relaxed": int(sum(1 for r in rows if r["families_relaxed"])),
             "n_genes_with_cross_family_suppression_strict": int(sum(1 for r in rows if r["suppressed_cross_family_hits"])),
             "n_hits_genes_missing_protein": int(sum(1 for g in ho.target.unique() if g not in g2s))}
        if org == "Phchr4_2":
            o["n_genes_jgi_caz"] = int(sum(1 for v in jgi_map.values() if v))
            o["n_genes_merged"] = int(sum(1 for r in rows if r["families_merged"]))
            o["agreement_counts"] = df["jgi_hmmer_agreement"].value_counts().to_dict()
            # agreement restricted to TPM gene universe
            uni = set(jgi_map)
            sd = {r["gene_id"]: set(filter(None, r["families_strict"].split(";"))) for r in rows if r["gene_id"] in uni}
            jd = {g: {parse_family(t)[0] for t in v} for g, v in jgi_map.items() if v}
            hs = {g for g, v in sd.items() if v}
            js = set(jd)
            o["tpm_universe"] = {"n_genes": len(uni), "jgi_annotated": len(js), "hmmer_strict_annotated": len(hs),
                                 "both": len(js & hs), "jgi_only": len(js - hs), "hmmer_only": len(hs - js),
                                 "gene_level_jaccard": round(len(js & hs) / max(1, len(js | hs)), 3),
                                 "both_with_identical_family_sets": sum(1 for g in js & hs if sd[g] == jd[g]),
                                 "both_with_any_shared_family": sum(1 for g in js & hs if sd[g] & jd[g])}
            # JGI-only explained by family not searched?
            notsearched = sum(1 for g in js - hs if not (jd[g] & searched_fams))
            o["tpm_universe"]["jgi_only_genes_whose_families_were_not_searched"] = notsearched
            # per-family agreement table
            fams = sorted({f for v in jd.values() for f in v} | {f for v in sd.values() for f in v})
            ft = []
            for f in fams:
                J = {g for g, v in jd.items() if f in v}
                H = {g for g, v in sd.items() if f in v}
                ft.append({"family": f, "searched_in_hmmer": f in searched_fams, "n_jgi": len(J), "n_hmmer_strict": len(H),
                           "n_both": len(J & H), "n_jgi_only": len(J - H), "n_hmmer_only": len(H - J)})
            write_tsv(pd.DataFrame(ft), INTERMEDIATE / "jgi_vs_hmmer_family_agreement_Phchr4_2.tsv",
                      "Per-family gene counts restricted to the 10,870 genes in TPM_filtered_DESeq_cazyme_anno (JGI CAZ_anno universe).")
        summary["orgs"][org] = o
    json.dump(summary, open(INTERMEDIATE / "s01_summary.json", "w"), indent=1, default=str)
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
