#!/usr/bin/env python3
"""Recon step 1: verify which on-disk JSONs are CG 169876/257/2 and CFCMM 169876/393/1.

Runs on poplar with read-only access to Janaka Edirisinghe's core-model-project
files (opened read-only; nothing under his tree is written). Writes a JSON report
to the path given as argv[1].

Checks
  * candidate CG JSONs: feature count (expected 54,693 for 257/2 per
    deliverables/save_result.json), protein-bearing features, CFX features,
    file size / sha256
  * guard proteome (complexI_fix/data/guard/cg_proteome.faa): sequence count and
    identity (ids + sequence md5) vs the chosen CG JSON
  * candidate CFCMM JSONs: name, genome_ref, reaction/compound/biomass counts,
    frxn13726_m0 GPR gene count (expected 130 for 393/1), gene-less reactions,
    compartments, fraction of feature_refs that resolve to CG features
"""
import hashlib
import json
import os
import sys
from collections import Counter

CMP = "/scratch/fliu/hub_home/janakae/claude_projects/core-model-project"
CG_CANDIDATES = {
    "data/kbase/new_CG.json": f"{CMP}/data/kbase/new_CG.json",
    "baseline_1e3_snapshot/kbase/new_CG.json": f"{CMP}/baseline_1e3_snapshot/kbase/new_CG.json",
    "build/CG_expanded.json": f"{CMP}/build/CG_expanded.json",
}
CFCMM_CANDIDATES = {
    "complexI_fix/data/CFCMM_CIcorrected_v3.json": f"{CMP}/complexI_fix/data/CFCMM_CIcorrected_v3.json",
    "complexI_fix/data/CFCMM_169876_281_1.json": f"{CMP}/complexI_fix/data/CFCMM_169876_281_1.json",
    "complexI_fix/data/CFCMM_corrected.json": f"{CMP}/complexI_fix/data/CFCMM_corrected.json",
    "complexI_fix/data/CFCMM_258_2.json": f"{CMP}/complexI_fix/data/CFCMM_258_2.json",
    "data/kbase/new_CFCMM.json": f"{CMP}/data/kbase/new_CFCMM.json",
}
GUARD_FAA = f"{CMP}/complexI_fix/data/guard/cg_proteome.faa"
CI = "frxn13726_m0"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def load(path):
    with open(path) as fh:
        d = json.load(fh)
    # accept either a bare object or a ws wrapper {"data": ..., "info": ...}
    if isinstance(d, dict) and "data" in d and isinstance(d["data"], dict):
        return d["data"], {k: v for k, v in d.items() if k != "data"}
    return d, {}


def read_fasta(path):
    seqs, h, buf = {}, None, []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if h is not None:
                    seqs[h] = "".join(buf)
                h = ln[1:].split()[0]
                buf = []
            else:
                buf.append(ln.strip())
    if h is not None:
        seqs[h] = "".join(buf)
    return seqs


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def cg_summary(path):
    d, wrapper = load(path)
    feats = d.get("features", [])
    prot = {f["id"]: f.get("protein_translation") for f in feats if f.get("protein_translation")}
    out = {
        "path": path,
        "size_bytes": os.path.getsize(path),
        "sha256": sha256(path),
        "wrapper_keys": sorted(wrapper.keys()),
        "id": d.get("id"),
        "scientific_name": d.get("scientific_name"),
        "n_features": len(feats),
        "n_features_with_protein": len(prot),
        "n_cfx_features": sum(1 for f in feats if f["id"].startswith("CFX")),
        "n_cdss": len(d.get("cdss", []) or []),
        "n_mrnas": len(d.get("mrnas", []) or []),
        "n_non_coding": len(d.get("non_coding_features", []) or []),
        "assembly_ref": d.get("assembly_ref"),
        "taxon_ref": d.get("taxon_ref"),
        "source": d.get("source"),
        "notes": (d.get("notes") or "")[:300],
        "top_level_keys": sorted(d.keys()),
    }
    return out, d, prot


def gpr_genes(rxn):
    g = set()
    for p in rxn.get("modelReactionProteins", []) or []:
        for s in p.get("modelReactionProteinSubunits", []) or []:
            for fr in s.get("feature_refs", []) or []:
                g.add(fr.rsplit("/", 1)[-1])
    return g


def cfcmm_summary(path, cg_ids):
    d, wrapper = load(path)
    rx = d.get("modelreactions", [])
    ci = [r for r in rx if r["id"] == CI]
    n_feat_refs = 0
    all_genes = set()
    geneless = []
    comp_counter = Counter()
    for r in rx:
        comp_counter[r["id"].rsplit("_", 1)[-1]] += 1
        g = gpr_genes(r)
        all_genes |= g
        for p in r.get("modelReactionProteins", []) or []:
            for s in p.get("modelReactionProteinSubunits", []) or []:
                n_feat_refs += len(s.get("feature_refs", []) or [])
        if not g:
            geneless.append(r["id"])
    out = {
        "path": path,
        "size_bytes": os.path.getsize(path),
        "sha256": sha256(path),
        "wrapper_keys": sorted(wrapper.keys()),
        "wrapper_info": wrapper.get("info"),
        "id": d.get("id"),
        "name": d.get("name"),
        "genome_ref": d.get("genome_ref"),
        "template_ref": d.get("template_ref"),
        "source": d.get("source"),
        "n_modelreactions": len(rx),
        "n_modelcompounds": len(d.get("modelcompounds", [])),
        "n_biomasses": len(d.get("biomasses", [])),
        "biomass_ids": [b["id"] for b in d.get("biomasses", [])],
        "n_compartments": len(d.get("modelcompartments", [])),
        "compartments": sorted(c["id"] for c in d.get("modelcompartments", [])),
        "reaction_id_suffix_counts": dict(sorted(comp_counter.items())),
        "n_feature_ref_entries": n_feat_refs,
        "n_distinct_gpr_genes": len(all_genes),
        "n_gpr_genes_in_cg": len(all_genes & cg_ids),
        "gpr_genes_not_in_cg": sorted(all_genes - cg_ids)[:20],
        "n_geneless_reactions": len(geneless),
        "geneless_reactions": sorted(geneless),
        "ci_present": bool(ci),
    }
    if ci:
        r = ci[0]
        out["ci_gpr_gene_count"] = len(gpr_genes(r))
        out["ci_n_protein_alternatives"] = len(r.get("modelReactionProteins", []))
        out["ci_n_subunits"] = sum(len(p.get("modelReactionProteinSubunits", []))
                                   for p in r.get("modelReactionProteins", []))
    return out, d


def main():
    out_path = sys.argv[1]
    report = {"cg_candidates": {}, "cfcmm_candidates": {}}

    cg_main = None
    for label, path in CG_CANDIDATES.items():
        s, d, prot = cg_summary(path)
        report["cg_candidates"][label] = s
        print(label, s["n_features"], s["n_features_with_protein"], s["n_cfx_features"], flush=True)
        if label == "data/kbase/new_CG.json":
            cg_main = (d, prot)
        del d

    # guard proteome identity vs data/kbase/new_CG.json
    d, prot = cg_main
    guard = read_fasta(GUARD_FAA)
    common = set(guard) & set(prot)
    same_seq = sum(1 for k in common if md5(guard[k]) == md5(prot[k]))
    report["guard_proteome_vs_new_CG"] = {
        "guard_path": GUARD_FAA,
        "guard_n_seqs": len(guard),
        "new_CG_n_protein_features": len(prot),
        "ids_in_both": len(common),
        "ids_only_guard": len(set(guard) - set(prot)),
        "ids_only_new_CG": len(set(prot) - set(guard)),
        "identical_sequences_among_common": same_seq,
    }
    print(report["guard_proteome_vs_new_CG"], flush=True)
    cg_ids = {f["id"] for f in d["features"]}

    for label, path in CFCMM_CANDIDATES.items():
        s, md = cfcmm_summary(path, cg_ids)
        report["cfcmm_candidates"][label] = s
        print(label, s["name"], s["genome_ref"], s["n_modelreactions"], s.get("ci_gpr_gene_count"), flush=True)

    # GPR-level diff between 281/1 and v3 (393/1)
    v3, _ = load(CFCMM_CANDIDATES["complexI_fix/data/CFCMM_CIcorrected_v3.json"])
    r281, _ = load(CFCMM_CANDIDATES["complexI_fix/data/CFCMM_169876_281_1.json"])
    g3 = {r["id"]: gpr_genes(r) for r in v3["modelreactions"]}
    g281 = {r["id"]: gpr_genes(r) for r in r281["modelreactions"]}
    diff = {k: {"n_281": len(g281.get(k, ())), "n_v3": len(g3.get(k, ()))}
            for k in sorted(set(g3) | set(g281)) if g3.get(k) != g281.get(k)}
    report["gpr_diff_281_vs_v3"] = diff

    with open(out_path, "w") as fh:
        json.dump(report, fh, indent=2, default=str)
    print("wrote", out_path)


if __name__ == "__main__":
    main()
