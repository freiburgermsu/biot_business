#!/usr/bin/env python
"""Reconstruct per-condition expression for P. chrysosporium from a DESeq2 results table.

Step 1 of the expression module (see ../README.md).

Input : Pc_DESeq_jgi_08272025.csv (one DESeq2 fit; 4 groups; 6 pairwise contrasts)
        Phchr4_2_GeneCatalog_20210419.gff3.gz (exon / CDS coordinates for gene lengths)
        TPM_filtered_DESeq_cazyme_anno_08272025.csv (only used as an external check)
Output: ../out/  (see README for the file list)

Model of the data
-----------------
For gene i and group g in {blank, SACA, GFCA, cellulose}, let q_g be the DESeq2 fitted
group mean on the size-factor-normalised count scale. Then
    X_v_Y_log2FoldChange = log2(q_X / q_Y)
    baseMean            = sum_g n_g * q_g / N        (N = sum_g n_g)
so with l_g = g_v_blank_log2FoldChange (l_blank = 0):
    q_blank = N * baseMean / sum_g n_g * 2^l_g ,  q_g = q_blank * 2^l_g
With equal n_g this is the formula in the task brief: 4*baseMean/(1+2^lS+2^lG+2^lC).

Two deviations from the brief, both driven by the data (details in README):
  * replicate weights: the lfcSE structure implies n_SACA/n_other = 0.80 (e.g. 4 vs 5);
    default weights are blank=5, SACA=4, GFCA=5, cellulose=5 (only ratios matter);
    --equal-reps reproduces the brief exactly. Both variants are always written.
  * zero-LFC sentinel (LFC==0 & stat==0 & pvalue==1): consistent with DESeq2's handling of
    a contrast whose two groups have only zero counts (code path not checked from source);
    it breaks additivity. Those groups are set to 0 and baseMean is distributed over
    the remaining groups using their direct pairwise LFCs.
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

GROUPS = ["blank", "SACA", "GFCA", "cellulose"]
CONTRASTS = [("SACA", "blank"), ("GFCA", "blank"), ("cellulose", "blank"),
             ("cellulose", "SACA"), ("GFCA", "SACA"), ("GFCA", "cellulose")]
REPO = Path("/home/freiburger/Documents/biot_business")
DESEQ = REPO / "P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv"
TPMFILT = REPO / "P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv"
GFF = REPO / "P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz"
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "out"

REPS_ESTIMATED = {"blank": 5, "SACA": 4, "GFCA": 5, "cellulose": 5}
REPS_EQUAL = {g: 1 for g in GROUPS}


# ----------------------------------------------------------------------------------------
# DESeq2 table handling
# ----------------------------------------------------------------------------------------
def load_deseq(path: Path = DESEQ) -> pd.DataFrame:
    d = pd.read_csv(path)
    if not d["GeneID"].is_unique:
        raise ValueError("GeneID not unique")
    d = d.set_index("GeneID")
    bm_cols = [f"{x}_v_{y}_baseMean" for x, y in CONTRASTS]
    bm = d[bm_cols]
    if not np.all(bm.values == bm.values[:, [0]]):
        raise ValueError("baseMean differs between contrasts: not a single DESeq2 fit")
    return d


def lfc(d: pd.DataFrame, x: str, y: str) -> pd.Series:
    """log2(q_x/q_y) from whichever orientation exists in the table."""
    if (x, y) in CONTRASTS:
        return d[f"{x}_v_{y}_log2FoldChange"]
    if (y, x) in CONTRASTS:
        return -d[f"{y}_v_{x}_log2FoldChange"]
    raise KeyError((x, y))


def sentinel_flags(d: pd.DataFrame) -> pd.DataFrame:
    """True where DESeq2 reported LFC==0 & stat==0 & pvalue==1 (both groups all-zero counts)."""
    out = {}
    for x, y in CONTRASTS:
        p = f"{x}_v_{y}"
        out[p] = (d[p + "_log2FoldChange"] == 0) & (d[p + "_stat"] == 0) & (d[p + "_pvalue"] == 1)
    return pd.DataFrame(out, index=d.index)


def estimate_replicate_ratio(d: pd.DataFrame, min_basemean: float = 1000.0) -> dict:
    """Per-gene group variances from the 6 lfcSE values (one-factor design => independent
    group estimates, Var(X_v_Y) = v_X + v_Y). At high counts v_g -> alpha*log2(e)^2/n_g,
    so v_g/v_blank -> n_blank/n_g."""
    A = np.zeros((6, 4))
    for i, (x, y) in enumerate(CONTRASTS):
        A[i, GROUPS.index(x)] = 1
        A[i, GROUPS.index(y)] = 1
    S2 = np.stack([d[f"{x}_v_{y}_lfcSE"].to_numpy() ** 2 for x, y in CONTRASTS], axis=1)
    V = np.linalg.lstsq(A, S2.T, rcond=None)[0].T
    fit_relerr = np.abs((A @ V.T).T - S2).max(axis=1) / S2.max(axis=1)
    bm = d["SACA_v_blank_baseMean"].to_numpy()
    m = bm > min_basemean
    ratio = np.median(V[m] / V[m][:, [0]], axis=0)
    return {
        "n_genes_used": int(m.sum()),
        "min_baseMean": min_basemean,
        "median_var_ratio_vs_blank": dict(zip(GROUPS, map(float, ratio))),
        "implied_n_ratio_vs_blank": dict(zip(GROUPS, map(float, 1 / ratio))),
        "SACA_var_ratio_IQR": [float(x) for x in np.percentile(V[m][:, 1] / V[m][:, 0], [25, 75])],
        "max_rel_err_of_4var_model_all_genes": float(fit_relerr.max()),
    }


def reconstruct(d: pd.DataFrame, reps: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (Q, qc). Q: genes x GROUPS reconstructed fitted group means (normalised-count
    scale). qc: per-gene flags."""
    n = np.array([reps[g] for g in GROUPS], float)
    N = n.sum()
    bm = d["SACA_v_blank_baseMean"].to_numpy(float)
    L = np.stack([np.zeros(len(d))] + [lfc(d, g, "blank").to_numpy(float) for g in GROUPS[1:]], axis=1)
    if np.isnan(L).any():
        raise ValueError("NA log2FoldChange present; not expected for this table (handled nowhere)")
    S = sentinel_flags(d)
    zero = np.zeros((len(d), 4), bool)
    for x, y in CONTRASTS:
        s = S[f"{x}_v_{y}"].to_numpy()
        zero[:, GROUPS.index(x)] |= s
        zero[:, GROUPS.index(y)] |= s

    Q = np.empty((len(d), 4))
    # regular rows: closed form
    reg = ~zero.any(axis=1)
    W = (n[None, :] * np.exp2(L))
    Q[reg] = (N * bm[reg] / W[reg].sum(axis=1))[:, None] * np.exp2(L[reg])

    # sentinel rows: zero groups -> 0; mass on the non-zero groups via direct pairwise LFCs
    method = np.where(reg, "closed_form", "")
    method = method.astype(object)
    nz_consistency = np.full(len(d), np.nan)
    for i in np.where(~reg)[0]:
        nzg = [g for j, g in enumerate(GROUPS) if not zero[i, j]]
        row = d.iloc[i]
        q = np.zeros(4)
        if len(nzg) == 0:
            method[i] = "all_groups_zero"  # would contradict baseMean>0
        else:
            ref = nzg[0]
            rel = {ref: 0.0}
            for g in nzg[1:]:
                rel[g] = float(lfc(d.iloc[[i]], g, ref).iloc[0])
            denom = sum(reps[g] * 2.0 ** rel[g] for g in nzg)
            qref = N * row["SACA_v_blank_baseMean"] / denom
            for g in nzg:
                q[GROUPS.index(g)] = qref * 2.0 ** rel[g]
            method[i] = f"sentinel_zero:{','.join(g for j, g in enumerate(GROUPS) if zero[i, j])}"
            # internal consistency of the non-zero-group contrasts (only checkable with >=3)
            if len(nzg) >= 3:
                errs = []
                for a in range(len(nzg)):
                    for b in range(a + 1, len(nzg)):
                        ga, gb = nzg[a], nzg[b]
                        errs.append(abs(float(lfc(d.iloc[[i]], ga, gb).iloc[0]) - (rel[ga] - rel[gb])))
                nz_consistency[i] = max(errs)
        Q[i] = q
    Qdf = pd.DataFrame(Q, index=d.index, columns=GROUPS)
    qc = pd.DataFrame({
        "baseMean": bm,
        "method": method,
        "n_zero_groups": zero.sum(axis=1),
        "cooks_outlier_pvalue_NA": d["SACA_v_blank_pvalue"].isna().to_numpy(),
        "nonzero_group_lfc_consistency_err": nz_consistency,
    }, index=d.index)
    return Qdf, qc


def validate(d: pd.DataFrame, Q: pd.DataFrame, reps: dict) -> dict:
    """Check reconstructed ratios against every contrast; baseMean identity."""
    n = np.array([reps[g] for g in GROUPS], float)
    res = {}
    S = sentinel_flags(d)
    any_sent = S.any(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        for x, y in CONTRASTS:
            p = f"{x}_v_{y}"
            rec = np.log2(Q[x] / Q[y])
            obs = d[p + "_log2FoldChange"]
            both_pos = (Q[x] > 0) & (Q[y] > 0)
            err = (rec - obs).abs()
            res[p] = {
                "max_abs_err_regular_rows": float(err[~any_sent].max()),
                "max_abs_err_sentinel_rows_both_groups_nonzero": float(err[any_sent & both_pos].max()) if (any_sent & both_pos).any() else None,
                "n_sentinel_rows_both_groups_nonzero": int((any_sent & both_pos).sum()),
                "sentinel_flagged_rows": int(S[p].sum()),
                "sentinel_flagged_rows_reconstructed_both_zero": int(((Q[x] == 0) & (Q[y] == 0) & S[p]).sum()),
                "rows_with_one_group_zero_(LFC_vs_zero_group_not_reproducible)": int(((Q[x] == 0) ^ (Q[y] == 0)).sum()),
            }
    bm_rec = (Q.to_numpy() * n).sum(axis=1) / n.sum()
    bm = d["SACA_v_blank_baseMean"].to_numpy()
    res["baseMean_identity_max_rel_err"] = float(np.max(np.abs(bm_rec - bm) / bm))
    return res


def additivity_report(d: pd.DataFrame) -> dict:
    S = sentinel_flags(d)
    anys = S.any(axis=1)
    out = {}
    for (x, y) in [("cellulose", "SACA"), ("GFCA", "SACA"), ("GFCA", "cellulose")]:
        e = (d[f"{x}_v_{y}_log2FoldChange"] - (lfc(d, x, "blank") - lfc(d, y, "blank"))).abs()
        out[f"{x}_v_{y}"] = {"max_err_all_rows": float(e.max()),
                             "max_err_non_sentinel_rows": float(e[~anys].max()),
                             "n_rows_err_gt_1e-9": int((e > 1e-9).sum()),
                             "n_rows_err_gt_1e-9_non_sentinel": int((e[~anys] > 1e-9).sum())}
    return out


# ----------------------------------------------------------------------------------------
# Gene lengths from the JGI GFF3
# ----------------------------------------------------------------------------------------
def parse_attrs(s: str) -> dict:
    return dict(kv.split("=", 1) for kv in s.strip().split(";") if "=" in kv)


def gene_lengths(gff: Path = GFF) -> pd.DataFrame:
    mrna2gene, gene_info = {}, {}
    exon_len, cds_len, n_exon, n_mrna = {}, {}, {}, {}
    with gzip.open(gff, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            ftype, start, end, attrs = f[2], int(f[3]), int(f[4]), parse_attrs(f[8])
            if ftype == "gene":
                gene_info[attrs["ID"]] = {"proteinId": attrs.get("proteinId"), "transcriptId": attrs.get("transcriptId"),
                                          "scaffold": f[0], "gene_span": end - start + 1}
            elif ftype == "mRNA":
                mrna2gene[attrs["ID"]] = attrs["Parent"]
                n_mrna[attrs["Parent"]] = n_mrna.get(attrs["Parent"], 0) + 1
            elif ftype in ("exon", "CDS"):
                par = attrs["Parent"]
                if ftype == "exon":
                    exon_len[par] = exon_len.get(par, 0) + (end - start + 1)
                    n_exon[par] = n_exon.get(par, 0) + 1
                else:
                    cds_len[par] = cds_len.get(par, 0) + (end - start + 1)
    rows = []
    for m, g in mrna2gene.items():
        rows.append({"GeneID": g, "mRNA": m, "transcript_len_exon_sum": exon_len.get(m, np.nan),
                     "cds_len": cds_len.get(m, np.nan), "n_exons": n_exon.get(m, 0), **gene_info.get(g, {})})
    df = pd.DataFrame(rows).set_index("GeneID")
    if df.index.duplicated().any():
        raise ValueError("more than one mRNA per gene; choose an isoform rule before using lengths")
    df["n_mRNA"] = [n_mrna[g] for g in df.index]
    return df


# ----------------------------------------------------------------------------------------
# Length normalisation
# ----------------------------------------------------------------------------------------
def length_normalise(Q: pd.DataFrame, length_bp: pd.Series) -> dict[str, pd.DataFrame]:
    """rpk = q / (L/1000).
    global : rpk * K, K = 1e6 / mean_c(sum_g rpk_gc)   (keeps DESeq2 cross-condition ratios)
    tpm    : rpk / sum_g rpk_gc * 1e6                   (classic per-sample TPM)"""
    L = length_bp.reindex(Q.index)
    if L.isna().any():
        raise ValueError(f"{int(L.isna().sum())} genes have no length")
    rpk = Q.div(L / 1000.0, axis=0)
    K = 1e6 / rpk.sum(axis=0).mean()
    return {"global": rpk * K, "tpm": rpk / rpk.sum(axis=0) * 1e6, "K": K, "rpk_colsums": rpk.sum(axis=0)}


def best_threshold_split(score: pd.Series, kept: pd.Series) -> dict:
    """Best single threshold t on score (kept <=> score >= t): minimal misclassifications."""
    s = score.to_numpy()
    k = kept.reindex(score.index).fillna(False).to_numpy(bool)
    order = np.argsort(s)
    s_sorted, k_sorted = s[order], k[order]
    # threshold placed just above position i: genes [0..i] dropped, (i..] kept
    cum_kept_below = np.concatenate([[0], np.cumsum(k_sorted)])
    cum_drop_above = np.concatenate([[0], np.cumsum((~k_sorted)[::-1])])[::-1]
    errors = cum_kept_below + cum_drop_above  # index j: first j genes predicted dropped
    j = int(np.argmin(errors))
    thr = s_sorted[j] if j < len(s_sorted) else np.inf
    return {"threshold": float(thr), "misclassified": int(errors[j]), "n": int(len(s)),
            "n_kept_true": int(k.sum())}


# ----------------------------------------------------------------------------------------
# KBase TSV writer + a Python port of the KBaseFeatureValues "Simple" parser for self-check
# ----------------------------------------------------------------------------------------
def write_kbase_tsv(df: pd.DataFrame, path: Path, header0: str = "gene-id", fmt: str = "%.6f") -> None:
    if list(df.columns) != GROUPS:
        raise ValueError("column order must be " + ",".join(GROUPS))
    if df.isna().any().any():
        raise ValueError("NaN present; KBase importer would store null (fill_missing_values=0)")
    with open(path, "w", newline="\n") as fh:
        fh.write("\t".join([header0] + GROUPS) + "\n")
        for gid, row in df.iterrows():
            fh.write(gid + "\t" + "\t".join(fmt % v for v in row.to_numpy()) + "\n")


def parse_simple_format_like_kbase(path: Path) -> tuple[list, list, list]:
    """Port of us.kbase.kbasefeaturevalues.transform.ExpressionUploader.parseSimpleFormat
    (FeatureValues 0.0.22, git 6cdc509). Raises on the same conditions."""
    def unquote(v):
        return v[1:-1] if len(v) >= 2 and v[0] == '"' and v[-1] == '"' else v

    def is_missing(v):
        v = unquote(v)
        return v == "" or v.upper() in ("NA", "NULL") or v == "-"

    with open(path) as fh:
        lines = fh.read().splitlines()
    hdr = lines[0].split("\t")
    while hdr and hdr[-1] == "":       # Java String.split drops trailing empties
        hdr.pop()
    cols = [unquote(c) for c in hdr[1:]]
    rows, vals = [], []
    for pos, line in enumerate(lines[1:]):
        parts = line.split("\t")
        pc = len(parts)
        if pc > len(cols) + 1 and parts[-1] == "":
            pc -= 1
        if pc != len(cols) + 1:
            raise ValueError(f"line {pos + 1}: {len(parts)} != {len(cols) + 1} cells")
        rows.append(unquote(parts[0]))
        vals.append([None if is_missing(p) else float(p) for p in parts[1:1 + len(cols)]])
    return cols, rows, vals


# ----------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--equal-reps", action="store_true",
                    help="use equal replicate weights for the PRIMARY outputs (brief's formula)")
    ap.add_argument("--length", choices=["transcript", "cds"], default="transcript",
                    help="gene length used for the primary length-normalised matrix")
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    report = {}

    d = load_deseq()
    report["n_genes_deseq"] = int(len(d))
    report["lfc_additivity"] = additivity_report(d)
    S = sentinel_flags(d)
    report["sentinel_rows"] = int(S.any(axis=1).sum())
    report["sentinel_per_contrast"] = {k: int(v) for k, v in S.sum().items()}
    report["sentinel_rows_baseMean_quantiles"] = {str(q): float(v) for q, v in
                                                  d.loc[S.any(axis=1), "SACA_v_blank_baseMean"].quantile([0, .5, .9, 1]).items()}
    report["cooks_outlier_rows_pvalue_NA"] = int(d["SACA_v_blank_pvalue"].isna().sum())
    report["padj_NA_rows"] = int(d["SACA_v_blank_padj"].isna().sum())
    report["replicate_ratio_from_lfcSE"] = estimate_replicate_ratio(d)

    variants = {"reps5455": REPS_ESTIMATED, "equalreps": REPS_EQUAL}
    primary = "equalreps" if a.equal_reps else "reps5455"
    report["primary_variant"] = primary
    report["replicate_weights"] = {k: v for k, v in variants.items()}
    Qs, qcs = {}, {}
    for name, reps in variants.items():
        Q, qc = reconstruct(d, reps)
        Qs[name], qcs[name] = Q, qc
        report[f"validation_{name}"] = validate(d, Q, reps)
        Q.to_csv(out / f"normcounts_{name}.csv", float_format="%.6g")
    report["methods_count"] = qcs[primary]["method"].value_counts().to_dict()
    nzc = qcs[primary]["nonzero_group_lfc_consistency_err"].dropna()
    report["sentinel_rows_nonzero_group_lfc_consistency_maxerr"] = float(nzc.max()) if len(nzc) else None
    # weighting sensitivity
    A, B = Qs["reps5455"], Qs["equalreps"]
    rel = (A - B).abs() / B.where(B > 0)
    report["weighting_sensitivity"] = {
        "max_rel_diff": float(np.nanmax(rel.to_numpy())),
        "median_rel_diff": float(np.nanmedian(rel.to_numpy())),
        "max_abs_log2_diff_baseMean_gt_10": float(np.nanmax(np.abs(np.log2(A[d['SACA_v_blank_baseMean'] > 10] / B[d['SACA_v_blank_baseMean'] > 10])).to_numpy())),
    }

    # lengths
    lens = gene_lengths()
    lens.to_csv(out / "gene_lengths_Phchr4_2.csv")
    report["gff_genes"] = int(len(lens))
    report["gff_genes_not_in_deseq"] = int((~lens.index.isin(d.index)).sum())
    report["deseq_genes_not_in_gff"] = int((~d.index.isin(lens.index)).sum())
    report["one_mRNA_per_gene"] = bool((lens["n_mRNA"] == 1).all())
    report["genes_without_CDS"] = int(lens["cds_len"].isna().sum())
    report["length_quantiles_transcript"] = {str(q): float(v) for q, v in lens["transcript_len_exon_sum"].quantile([0, .5, 1]).items()}
    report["length_quantiles_cds"] = {str(q): float(v) for q, v in lens["cds_len"].quantile([0, .5, 1]).items()}
    pd.Series(sorted(set(lens.index) - set(d.index)), name="GeneID").to_csv(out / "gff_genes_absent_from_deseq.csv", index=False)

    Lcol = {"transcript": "transcript_len_exon_sum", "cds": "cds_len"}
    LN = {}
    for vname, Q in Qs.items():
        for lname, col in Lcol.items():
            r = length_normalise(Q, lens[col])
            LN[(vname, lname)] = r
            r["global"].to_csv(out / f"lengthnorm_global_{vname}_{lname}.csv", float_format="%.6g")
            r["tpm"].to_csv(out / f"tpm_percolumn_{vname}_{lname}.csv", float_format="%.6g")
    prim = LN[(primary, a.length)]
    report["global_scale_factor_K"] = float(prim["K"])
    report["rpk_colsums_primary"] = {k: float(v) for k, v in prim["rpk_colsums"].items()}
    report["global_colsums_primary"] = {k: float(v) for k, v in prim["global"].sum().items()}
    report["percolumn_tpm_vs_global_factor"] = {k: float(1e6 / v) for k, v in prim["global"].sum().items()}

    # external check: does a single max-over-conditions threshold reproduce the TPM-filtered gene set?
    tf = pd.read_csv(TPMFILT, usecols=["GeneID"])
    kept = pd.Series(True, index=pd.Index(tf["GeneID"].unique()))
    report["tpm_filtered_file"] = {"rows": int(len(tf)), "unique_genes": int(tf["GeneID"].nunique()),
                                   "subset_of_deseq": bool(kept.index.isin(d.index).all())}
    splits = {}
    for (vname, lname), r in LN.items():
        for kind in ("global", "tpm"):
            splits[f"{kind}_{vname}_{lname}_max"] = best_threshold_split(r[kind].max(axis=1), kept)
            splits[f"{kind}_{vname}_{lname}_mean"] = best_threshold_split(r[kind].mean(axis=1), kept)
    for vname, Q in Qs.items():
        splits[f"normcounts_{vname}_max"] = best_threshold_split(Q.max(axis=1), kept)
    splits["baseMean"] = best_threshold_split(d["SACA_v_blank_baseMean"], kept)
    report["tpm_filter_threshold_check"] = dict(sorted(splits.items(), key=lambda kv: kv[1]["misclassified"]))

    # KBase TSVs (primary variant)
    G = prim["global"][GROUPS]
    write_kbase_tsv(np.log2(G + 1.0), out / "Phchr4_2_expression_log2tpmlike.tsv", fmt="%.6f")
    write_kbase_tsv(G, out / "Phchr4_2_expression_tpmlike_linear.tsv", fmt="%.6g")
    write_kbase_tsv(Qs[primary][GROUPS], out / "Phchr4_2_expression_normcounts_linear.tsv", fmt="%.6g")
    for fn in ["Phchr4_2_expression_log2tpmlike.tsv", "Phchr4_2_expression_tpmlike_linear.tsv",
               "Phchr4_2_expression_normcounts_linear.tsv"]:
        cols, rows, vals = parse_simple_format_like_kbase(out / fn)
        v = np.array(vals, float)
        report.setdefault("kbase_tsv_selfcheck", {})[fn] = {
            "cols": cols, "n_rows": len(rows), "n_missing": int(np.isnan(v).sum()),
            "rows_all_equal_across_conditions": int((v.max(axis=1) == v.min(axis=1)).sum()),
            "min": float(np.nanmin(v)), "max": float(np.nanmax(v))}

    # QC table (not for KBase)
    qc = qcs[primary].join(lens[["transcript_len_exon_sum", "cds_len", "proteinId"]], how="left")
    for g in GROUPS:
        qc[f"normcount_{g}"] = Qs[primary][g]
        qc[f"log2tpmlike_{g}"] = np.log2(G[g] + 1.0)
    qc.to_csv(out / "expression_qc.csv", float_format="%.6g")

    with open(out / "reconstruction_report.json", "w") as fh:
        json.dump(report, fh, indent=1, default=str)
    print(json.dumps(report, indent=1, default=str))


if __name__ == "__main__":
    sys.exit(main())
