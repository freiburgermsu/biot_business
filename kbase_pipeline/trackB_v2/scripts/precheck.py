#!/usr/bin/env python3
"""Pre-BLAST checks for the Track B v2 emulator (run on poplar, read-only on inputs).

1. Every gene id in the ground-truth rebuilds is present in the staged benchmark proteome
   (tests proteome identity for E. gossypii / Y. lipolytica and SBML id sanitisation).
2. Template structure for 258/2, 281/1 and 393/1: reaction count, gene-less reactions,
   reactions containing the 3 dangling GPR loci, reactions whose ONLY features are dangling.
3. 281/1 vs 258/2: reactions whose GPR differs, and whether 281/1's frxn13726 alternatives
   equal 258/2's minus the 7 removed artifact complexes (cfcmm_fix_before_after.json).

Usage: precheck.py <biot_poplar root> <out.json>
"""
import csv
import json
import os
import sys

ROOT = sys.argv[1]
OUT = sys.argv[2]
ORGS = ["Klactis", "Egossypii", "Kphaffii", "Ylipolytica", "Scerevisiae"]


def faa_ids(path):
    ids = []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def load_template(path):
    d = json.load(open(path))
    d = d.get("data", d) if "modelreactions" not in d else d
    return {k: v for k, v in d.items() if not k.startswith("_")}


def rxn_alts(r):
    """list of (complex id, [[feature ids per subunit]])"""
    out = []
    for p in r.get("modelReactionProteins", []):
        cx = (p.get("complex_ref") or "").split("/")[-1]
        sus = [[fr.split("/")[-1] for fr in (s.get("feature_refs") or [])]
               for s in p.get("modelReactionProteinSubunits", [])]
        out.append((cx, sus))
    return out


def main():
    rep = {}
    # ---- 1. ground-truth gene ids vs benchmark proteomes
    gt = os.path.join(ROOT, "results", "ground_truth_reactions.tsv")
    genes = {o: set() for o in ORGS}
    with open(gt) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["genes"]:
                genes[row["organism"]].update(row["genes"].split(","))
    chk1 = {}
    for o in ORGS:
        ids = set(faa_ids(os.path.join(ROOT, "inputs", "benchmark", o + ".faa")))
        miss = sorted(genes[o] - ids)
        chk1[o] = {"n_gt_genes": len(genes[o]), "n_proteome": len(ids), "n_missing": len(miss),
                   "missing_examples": miss[:20]}
    rep["gt_genes_in_proteome"] = chk1

    # ---- 2. template structure
    cg_ids = set(faa_ids(os.path.join(ROOT, "inputs", "cg", "CG_169876_257_2.faa")))
    tmpl = {
        "258/2": os.path.join(ROOT, "inputs", "cfcmm", "CFCMM_169876_258_2.json"),
        "281/1": os.path.join(ROOT, "inputs", "cfcmm", "CFCMM_169876_281_1.json"),
        "393/1": os.path.join(ROOT, "inputs", "cfcmm", "CFCMM_169876_393_1_payload.json"),
    }
    T = {k: load_template(v) for k, v in tmpl.items()}
    chk2 = {}
    for k, d in T.items():
        rx = d["modelreactions"]
        geneless, dangl_any, dangl_only, nfeat = [], {}, [], set()
        for r in rx:
            feats = {f for _, sus in rxn_alts(r) for su in sus for f in su}
            nfeat |= feats
            if not feats:
                geneless.append(r["id"])
                continue
            bad = sorted(f for f in feats if f not in cg_ids)
            if bad:
                dangl_any[r["id"]] = bad
                if len(bad) == len(feats):
                    dangl_only.append(r["id"])
        chk2[k] = {"genome_ref": d.get("genome_ref"), "n_reactions": len(rx),
                   "n_geneless": len(geneless), "n_gpr": len(rx) - len(geneless),
                   "n_distinct_template_features": len(nfeat),
                   "n_template_features_not_in_cg_proteome": len(nfeat - cg_ids),
                   "reactions_with_unresolved_features": dangl_any,
                   "reactions_with_only_unresolved_features": dangl_only,
                   "biomasses": [b["id"] for b in d.get("biomasses", [])],
                   "n_compounds": len(d["modelcompounds"])}
    rep["templates"] = chk2

    # ---- 3. 281/1 vs 258/2 and 393/1 vs 281/1
    removed = json.load(open(os.path.join(ROOT, "vendor_janaka", "cfcmm_fix_before_after.json")))["removed_complexes"]
    rep["removed_complexes"] = removed

    def gpr_map(d):
        return {r["id"]: rxn_alts(r) for r in d["modelreactions"]}

    g = {k: gpr_map(d) for k, d in T.items()}
    for a, b in (("258/2", "281/1"), ("281/1", "393/1")):
        diff = sorted(r for r in g[a] if g[a][r] != g[b].get(r))
        rep[f"gpr_diff_{a}_vs_{b}"] = diff
    ci = "frxn13726_m0"
    a258 = [(cx, sus) for cx, sus in g["258/2"][ci] if cx not in set(removed)]
    a281 = g["281/1"][ci]
    rep["ci_281_equals_258_minus_removed"] = (a258 == a281)
    # finer comparison by complex id
    m258 = dict(a258)
    m281 = dict(a281)
    rep["ci_281_vs_258minus"] = {
        "complexes_258_minus_removed": len(m258), "complexes_281": len(m281),
        "same_complex_ids": sorted(m258) == sorted(m281),
        "complexes_with_different_subunits": sorted(c for c in m281 if m258.get(c) != m281[c]),
        "genes_258_minus_removed": len({f for sus in m258.values() for su in sus for f in su}),
        "genes_281": len({f for sus in m281.values() for su in sus for f in su}),
        "genes_258_all": len({f for _, sus in g["258/2"][ci] for su in sus for f in su}),
    }
    json.dump(rep, open(OUT, "w"), indent=1)
    print(json.dumps({k: v for k, v in rep.items()}, indent=1)[:6000])


if __name__ == "__main__":
    main()
