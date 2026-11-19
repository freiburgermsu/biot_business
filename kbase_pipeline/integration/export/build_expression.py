"""Expression-matrix staging file for kb_uploadmethods import_tsv_as_expression_matrix_from_staging. NO KBase write.

  ~/Documents/py_venv/bin/python -I build_expression.py
Copies ../../expression/out/Phchr4_2_expression_log2tpmlike.tsv (the primary KBase record named in expression/README
section 2) to staging/ and checks it with the KBaseFeatureValues 'Simple' format rules (first header cell ignored, every
row 1 + n_columns cells, numeric, no missing values), against the feature ids of genome 276551/7/1 (rows that do not
match a Genome feature id are silently dropped by the importer), against the linear TPM-like matrix the chain used
(log2(x+1) identity) and against the genes of the exported Phchr4_2 FBAModel. Writes staging/expression_manifest.json.
"""
import csv
import hashlib
import json
import math
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(PIPE, "expression", "out", "Phchr4_2_expression_log2tpmlike.tsv")
LIN = os.path.join(PIPE, "expression", "out", "Phchr4_2_expression_tpmlike_linear.tsv")
GENOME_IDS = os.path.join(PIPE, "kbase_export", "cache", "genome_ids_276551_7_1.json")
FBAMODEL = os.path.join(HERE, "out", "Phchr4_2_pc_full_final.fbamodel.json")
CURATED = os.path.join(HERE, "inputs", "Phchr4_2_pc_full_final.json")
OUT = os.path.join(HERE, "staging")


def md5(path):
    with open(path, "rb") as fh:
        return hashlib.md5(fh.read()).hexdigest()


def parse_simple(path):
    with open(path) as fh:
        lines = fh.read().split("\n")
    if lines and lines[-1] == "":
        lines = lines[:-1]
    header = lines[0].split("\t")
    cols = [c.strip('"') for c in header[1:]]
    rows, bad = {}, []
    for i, ln in enumerate(lines[1:], 2):
        cells = ln.split("\t")
        if len(cells) == len(cols) + 2 and cells[-1] == "":
            cells = cells[:-1]
        if len(cells) != len(cols) + 1:
            bad.append(i)
            continue
        vals = []
        for c in cells[1:]:
            c = c.strip('"')
            vals.append(None if c in ("", "NA", "NULL", "-") else float(c))
        rows[cells[0].strip('"')] = vals
    return header[0], cols, rows, bad


def main():
    os.makedirs(OUT, exist_ok=True)
    dst = os.path.join(OUT, os.path.basename(SRC))
    shutil.copyfile(SRC, dst)
    first, cols, rows, bad = parse_simple(dst)
    _, lcols, lin, _ = parse_simple(LIN)
    with open(GENOME_IDS) as fh:
        feats = {x["id"] for x in json.load(fh)["data"]["features"]}
    with open(FBAMODEL) as fh:
        fm = json.load(fh)
    export_genes = {f.split("/")[-1] for r in fm["modelreactions"] for p in r["modelReactionProteins"]
                    for s in p["modelReactionProteinSubunits"] for f in s["feature_refs"]}
    with open(CURATED) as fh:
        curated_genes = {g["id"] for g in json.load(fh)["genes"]}
    n_missing = sum(v is None for vals in rows.values() for v in vals)
    maxdiff = max(abs(rows[g][j] - math.log2(lin[g][j] + 1)) for g in rows for j in range(len(cols)))
    allv = [v for vals in rows.values() for v in vals]
    man = {"staging_file": os.path.relpath(dst, PIPE), "md5": md5(dst), "source_md5": md5(SRC),
           "bytes": os.path.getsize(dst), "first_header_cell(ignored)": first, "columns": cols,
           "n_rows": len(rows), "n_bad_rows": len(bad), "n_missing_values": n_missing,
           "min": min(allv), "max": max(allv),
           "rows_not_genome_feature_ids_276551_7_1": sorted(set(rows) - feats)[:20],
           "n_rows_not_genome_feature_ids": len(set(rows) - feats),
           "genome_features_not_in_matrix": len(feats - set(rows)),
           "max_abs_diff_vs_log2(linear_tpmlike+1)": maxdiff,
           "linear_matrix_columns_equal": lcols == cols, "linear_matrix_rows_equal": set(lin) == set(rows),
           "exported_fbamodel_genes": len(export_genes),
           "exported_fbamodel_genes_unmeasured": sorted(export_genes - set(rows)),
           "curated_model_genes": len(curated_genes),
           "curated_model_genes_unmeasured": sorted(curated_genes - set(rows)),
           "import_params": {"staging_file_subdir_path": os.path.basename(dst), "genome_ref": "276551/7/1",
                             "data_type": "log2_level", "data_scale": "1.0", "fill_missing_values": 0,
                             "matrix_name": "Phchr4_2_expression_log2tpmlike"},
           "value_definition": "log2(TPM-like + 1); TPM-like = DESeq2 GLM-fitted group means (replicate weights "
                               "5:4:5:5) / transcript length, one global scaling over all 4 conditions "
                               "(expression/README section 1); conditions blank, SACA, GFCA, cellulose"}
    with open(os.path.join(OUT, "expression_manifest.json"), "w") as fh:
        json.dump(man, fh, indent=1, sort_keys=True)
    print(json.dumps({k: (v if not isinstance(v, list) or len(v) < 30 else f"{len(v)} items") for k, v in man.items()},
                     indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
