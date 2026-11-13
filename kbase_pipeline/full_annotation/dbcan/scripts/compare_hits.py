#!/usr/bin/env python
"""Control + diff of the pyhmmer dbCAN V10 hits against the KBase kb_hmmer run (REPO/CAZY_H100_hits.csv).

(A) Row-level control: hits/control_<org>.hits.csv (V10, all 692 HMMs, target = old KBase translations, the same
    sequences kb_hmmer searched) vs CAZY_H100_hits.csv. Key = (target, hmm, domain #). Scores compared with tolerance.
(B) Gene -> family control: gene families from the full-proteome run, restricted to genes WITH an old KBase translation,
    vs cazyme_gating/gene_families_<org>.tsv (strict and relaxed parent-family sets). Read from the s01 outputs of the
    full run (DBCAN_OUT) so the same overlap resolution is applied to both.
(C) Gained / lost per organism x family (strict and relaxed tiers) with a reason per gene.

Writes intermediate/control_row_level_<org>.tsv, intermediate/control_summary.json,
       diff_vs_kbase_gene_families_<org>.tsv (gene x family x tier rows that differ), diff_vs_kbase_summary.tsv
Usage: python scripts/compare_hits.py   (after run_all.sh produced gene_families_<org>.tsv in this folder)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import KB_BITSCORE, KB_MODEL_COV, ORGS, REPO, genes_without_old_kbase_translation, parse_family, write_tsv

HERE = Path(__file__).resolve().parent.parent
OLD_FAM = REPO / "kbase_pipeline/cazyme_gating"
COLS = {"E-value": "seq_evalue", "score": "seq_score", "score.1": "dom_score", "i-Evalue": "dom_i_evalue",
        "c-Evalue": "dom_c_evalue", "from": "hmm_from", "to": "hmm_to", "from.1": "ali_from", "to.1": "ali_to",
        "from.2": "env_from", "to.2": "env_to", "#": "dom_n", "of": "dom_of"}


def load(path, tag=None):
    h = pd.read_csv(path).rename(columns=COLS)
    if tag:
        h = h[h.KBaseObj == tag]
    h["hmm"] = h["query"].str.replace(".hmm", "", regex=False)
    h["family"] = h.hmm.map(lambda x: parse_family(x)[0])
    h["hmm_cov"] = (h.hmm_to - h.hmm_from + 1) / h.qlen
    h["pass_strict"] = (h.dom_score >= KB_BITSCORE) & (h.hmm_cov >= KB_MODEL_COV)
    h["pass_relaxed"] = h.hmm_cov >= KB_MODEL_COV
    return h


def fams(x):
    return set(t for t in str(x).split(";") if t and t != "nan")


def main():
    old_all = pd.read_csv(REPO / "CAZY_H100_hits.csv").drop_duplicates()
    summ = {}
    diff_rows, sum_rows = [], []
    for org in ORGS:
        tag = f"[{org}]"
        o = load(REPO / "CAZY_H100_hits.csv", tag).drop_duplicates()
        c = load(HERE / "hits" / f"control_{org}.hits.csv")
        f = load(HERE / "hits" / f"full_{org}.hits.csv")
        key = ["target", "hmm", "dom_n"]
        m = o.merge(c, on=key, how="outer", suffixes=("_kb", "_py"), indicator=True)
        both = m[m._merge == "both"].copy()
        for k in ("dom_score", "seq_score"):
            both[f"d_{k}"] = (both[f"{k}_py"] - both[f"{k}_kb"]).abs()
        for k in ("dom_c_evalue", "dom_i_evalue", "seq_evalue"):
            both[f"r_{k}"] = both[f"{k}_py"] / both[f"{k}_kb"]
        coords = ["hmm_from", "hmm_to", "ali_from", "ali_to", "env_from", "env_to", "tlen", "qlen", "dom_of"]
        both["coords_identical"] = (
            pd.concat([(both[f"{k}_kb"] == both[f"{k}_py"]) for k in coords], axis=1).all(axis=1))
        both["flags_identical"] = (both.pass_strict_kb == both.pass_strict_py) & (both.pass_relaxed_kb == both.pass_relaxed_py)
        write_tsv(m[key + ["_merge"]].assign(_merge=m._merge.astype(str)).merge(
                      both[key + ["d_dom_score", "d_seq_score", "r_dom_c_evalue", "r_dom_i_evalue", "r_seq_evalue",
                                  "coords_identical", "flags_identical"]], on=key, how="left"),
                  HERE / "intermediate" / f"control_row_level_{org}.tsv",
                  f"{org}: CAZY_H100_hits.csv (kb_hmmer, HMMER 3.3.2) vs pyhmmer 0.12.1 on the same old KBase translations "
                  "(control_<org>.hits.csv). d_ = |difference|, r_ = pyhmmer/kb_hmmer ratio.")
        # E-value differences between HMMER builds: report the max factor
        # E-values: exact equality of the printed value, and the max fold difference where both are > 0
        ev = {}
        for k in ("dom_c_evalue", "dom_i_evalue", "seq_evalue"):
            pos = both[(both[f"{k}_py"] > 0) & (both[f"{k}_kb"] > 0)]
            ev[k] = {"identical": int((both[f"{k}_py"] == both[f"{k}_kb"]).sum()),
                     "zero_in_one_only": int(((both[f"{k}_py"] == 0) != (both[f"{k}_kb"] == 0)).sum()),
                     "max_fold_where_both_positive": float(pos[f"r_{k}"].map(lambda x: max(x, 1 / x)).max()) if len(pos) else None}
        rmax = ev
        # full run vs control on the genes that HAVE an old KBase translation (only Z differs: 12,256 / 15,009 sequences)
        trg = set(c.target)
        km = f[f.target.isin(trg)].merge(c, on=key, how="outer", suffixes=("_full", "_ctl"), indicator=True)
        lost_rows = km[km._merge == "right_only"]
        full_vs_control = {"Z_control": None, "Z_full": None,
                           "rows_on_translated_genes_full": int((km._merge != "right_only").sum()),
                           "rows_on_translated_genes_control": int((km._merge != "left_only").sum()),
                           "rows_only_in_control (c-Evalue crossed 1e-15 because Z grew)": [
                               f"{r.target}:{r.hmm}#{int(r.dom_n)} c-E {r.dom_c_evalue_ctl:.2g} dom {r.dom_score_ctl} cov {r.hmm_cov_ctl:.2f} strict={bool(r.pass_strict_ctl)} relaxed={bool(r.pass_relaxed_ctl)}"
                               for r in lost_rows.itertuples(index=False)],
                           "rows_only_in_full": int((km._merge == "left_only").sum()),
                           "rows_with_changed_dom_score": int((km[km._merge == "both"].dom_score_full != km[km._merge == "both"].dom_score_ctl).sum()),
                           "rows_new_on_untranslated_genes": int((~f.target.isin(trg)).sum()),
                           "untranslated_genes_with_rows": int(f[~f.target.isin(trg)].target.nunique())}
        for lab, which in (("Z_control", "control"), ("Z_full", "full")):
            full_vs_control[lab] = json.load(open(HERE / "hits" / f"run_manifest_{which}_{org}.json"))["Z_used"]
        s = {"rows_kb_hmmer": int(len(o)), "rows_pyhmmer_control": int(len(c)),
             "rows_in_both": int(len(both)), "rows_kb_only": int((m._merge == "left_only").sum()),
             "rows_pyhmmer_only": int((m._merge == "right_only").sum()),
             "rows_coords_identical": int(both.coords_identical.sum()),
             "rows_strict_relaxed_flags_identical": int(both.flags_identical.sum()),
             "max_abs_diff_dom_score": float(both.d_dom_score.max()), "max_abs_diff_seq_score": float(both.d_seq_score.max()),
             "max_fold_diff_evalues": rmax,
             "hmms_with_rows_kb": int(o.hmm.nunique()), "hmms_with_rows_pyhmmer_control": int(c.hmm.nunique()),
             "hmms_with_rows_full": int(f.hmm.nunique()), "full_vs_control_same_genes": full_vs_control}

        # (B) gene -> family sets: full run (this folder) vs KBase-derived cazyme_gating
        new = pd.read_csv(HERE / f"gene_families_{org}.tsv", sep="\t", comment="#", dtype=str).fillna("").set_index("gene_id")
        old = pd.read_csv(OLD_FAM / f"gene_families_{org}.tsv", sep="\t", comment="#", dtype=str).fillna("").set_index("gene_id")
        no_tr = genes_without_old_kbase_translation(org)
        gb = {}
        for tier in ("strict", "relaxed"):
            col = f"families_{tier}"
            nd = {g: fams(v) for g, v in new[col].items() if fams(v)}
            od = {g: fams(v) for g, v in old[col].items() if fams(v)}
            tr_genes = (set(nd) | set(od)) - no_tr
            ident = sum(1 for g in tr_genes if nd.get(g, set()) == od.get(g, set()))
            gb[tier] = {"genes_with_family_kbase": len(od), "genes_with_family_full": len(nd),
                        "translated_subset": {"genes_compared": len(tr_genes), "identical_family_sets": ident,
                                              "differing": sorted((g for g in tr_genes if nd.get(g, set()) != od.get(g, set())),
                                                                  key=lambda x: int(x.split("_")[1]))},
                        "untranslated_genes_with_family_full": sorted((g for g in nd if g in no_tr), key=lambda x: int(x.split("_")[1]))}
            # (C) gained / lost gene x family
            for g in sorted(set(nd) | set(od), key=lambda x: int(x.split("_")[1])):
                a, b = od.get(g, set()), nd.get(g, set())
                for fam in sorted(b - a):
                    hrows = f[(f.target == g) & (f.family == fam) & f[f"pass_{tier}"]]
                    if g in no_tr:
                        why = "no_kbase_translation (gene absent from the KBase protein set kb_hmmer searched)"
                    elif fam not in set(o.family):
                        why = "family_had_no_kb_hmmer_rows"
                    else:
                        why = "other"
                    diff_rows.append({"organism": org, "tier": tier, "gene_id": g, "family": fam, "change": "gained", "reason": why,
                                      "best_hmm": hrows.sort_values("dom_score").hmm.iloc[-1] if len(hrows) else "",
                                      "best_dom_score": float(hrows.dom_score.max()) if len(hrows) else float("nan"),
                                      "best_hmm_cov": round(float(hrows.sort_values("dom_score").hmm_cov.iloc[-1]), 3) if len(hrows) else float("nan"),
                                      "jgi_product_name": new.loc[g, "jgi_product_name"] if g in new.index else ""})
                for fam in sorted(a - b):
                    diff_rows.append({"organism": org, "tier": tier, "gene_id": g, "family": fam, "change": "lost",
                                      "reason": "other", "best_hmm": "", "best_dom_score": float("nan"), "best_hmm_cov": float("nan"),
                                      "jgi_product_name": old.loc[g, "jgi_product_name"] if g in old.index else ""})
        s["gene_family_control"] = gb
        summ[org] = s
    d = pd.DataFrame(diff_rows)
    write_tsv(d, HERE / "diff_vs_kbase_gene_families.tsv",
              "Gene x parent-family calls that differ between the full-proteome dbCAN V10 run (this folder) and the KBase-derived\n"
              "cazyme_gating/gene_families_<org>.tsv, per tier (strict = kb_hmmer filter; relaxed = coverage only).")
    if len(d):
        sm = d.groupby(["organism", "tier", "change", "family"]).gene_id.agg(lambda x: f"{len(x)}: " + " ".join(x)).reset_index()
        sm.columns = ["organism", "tier", "change", "family", "genes"]
    else:
        sm = pd.DataFrame(columns=["organism", "tier", "change", "family", "genes"])
    write_tsv(sm, HERE / "diff_vs_kbase_summary.tsv", "Per organism x tier x family: gained / lost genes vs the KBase-derived tables.")
    json.dump(summ, open(HERE / "intermediate" / "control_summary.json", "w"), indent=1, default=str)
    print(json.dumps(summ, indent=1, default=str))
    print(sm.to_string())


if __name__ == "__main__":
    main()
