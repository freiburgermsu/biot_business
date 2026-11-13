"""Complex I of Phchr4_2: KBase platform build with CFCMM V5 (276551/18/1) vs the poplar v3 emulation
(CFCMM 393/1 + CG 257/2, t393_platform), gene by gene. Local, read-only inputs.

Inputs
  --v5  dir from fetch_platform_v5.py (platform model 18/1, template 2/1, FungalTemplateGenome 3/1 features,
        platform_translate_v5.json)
  --pl  dir with copies of the poplar inputs: CFCMM_169876_{393_1_payload,281_1,258_2}.json, Phchr4_2.blast229.tsv,
        Phchr4_2.bbh_pairs.tsv, CG_257_2_feature_sources.tsv, ci_family_purge_v3.json, cfcmm_fix_before_after.json,
        Phchr4_2_t{393,281,258}_platform_reactions.tsv
  KOfam / Pfam: kbase_pipeline/full_annotation/pfam_kofam/results/gene_{ko,pfam}_Phchr4_2.tsv
Output: results/verify/platform_v5_vs_v3_complexI_Phchr4_2.tsv (rows = the 25 platform CI genes, plus every
other Phchr4_2 gene with a CI KO, flagged in_v5_platform=0).
Percent-of-best is recomputed here (Math.round(bits*100/max(best_target, best_CG) + 1e-6)).
"""
import argparse
import collections
import csv
import json
import math
import os

CI = "frxn13726_m0"
FA = "/home/freiburger/Documents/biot_business/kbase_pipeline/full_annotation/pfam_kofam/results"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "verify",
                   "platform_v5_vs_v3_complexI_Phchr4_2.tsv")
# Pfam families that define a Complex I subunit (core or accessory) when no CI KO is assigned
CI_PFAM = {"GRIM-19": "NDUFA13", "NDUFA12": "NDUFA12", "ESSS": "NDUFB11 (ESSS)", "NADH-u_ox-rdase": "NUO-21 fungal accessory",
           "MWFE": "NDUFA1", "zf-CHCC": "NDUFS6", "Complex1_51K": "NDUFV1", "2Fe-2S_thioredx": "NDUFV2"}


def tmpl(path):
    d = json.load(open(path))
    d = d.get("data", d)
    return {r["id"]: r for r in d["modelreactions"]}


def feat_alts(r):
    out = collections.defaultdict(set)
    for p in r.get("modelReactionProteins", []):
        cx = (p.get("complex_ref") or "").split("/")[-1]
        for s in p.get("modelReactionProteinSubunits", []):
            for f in s.get("feature_refs") or []:
                out[f.split("/")[-1]].add(cx)
    return out


def read_tab(path):
    rows = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            rows.setdefault(p[0], []).append(p)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--v5", required=True)
    ap.add_argument("--pl", required=True)
    ap.add_argument("--out", default=OUT)
    a = ap.parse_args()
    v5m, v5t = tmpl(os.path.join(a.v5, "v5_276551_18_1.json")), tmpl(os.path.join(a.v5, "template_276551_2_1.json"))
    T = {k: tmpl(os.path.join(a.pl, f)) for k, f in (("393", "CFCMM_169876_393_1_payload.json"),
                                                     ("281", "CFCMM_169876_281_1.json"), ("258", "CFCMM_169876_258_2.json"))}
    A = {k: feat_alts(T[k][CI]) for k in T}
    V5A = feat_alts(v5t[CI])
    v5genes = set(feat_alts(v5m[CI]))
    ptr = json.load(open(os.path.join(a.v5, "platform_translate_v5.json")))
    tg = {f["id"]: f for f in json.load(open(os.path.join(a.v5, "tgenome_276551_3_1_ids.json")))["data"]["features"]}
    art = set(json.load(open(os.path.join(a.pl, "cfcmm_fix_before_after.json")))["removed_complexes"])
    purge = json.load(open(os.path.join(a.pl, "ci_family_purge_v3.json")))
    pdec = {d["gene"]: d for d in purge["keep"] + purge["drop"]}
    ci_ko = set(purge["canonical_ci_ko"]) - {"K03885"}
    src = {r["cg_id"]: r for r in csv.DictReader(open(os.path.join(a.pl, "CG_257_2_feature_sources.tsv")), delimiter="\t")}
    bbh = collections.defaultdict(set)
    for line in list(open(os.path.join(a.pl, "Phchr4_2.bbh_pairs.tsv")))[1:]:
        c, t = line.split()
        bbh[t].add(c)
    bt, bc, best = collections.defaultdict(float), collections.defaultdict(float), collections.defaultdict(dict)
    for line in open(os.path.join(a.pl, "Phchr4_2.blast229.tsv")):
        p = line.rstrip("\n").split("\t")
        b = float(p[11])
        bt[p[0]], bc[p[1]] = max(bt[p[0]], b), max(bc[p[1]], b)
        if b > best[p[0]].get(p[1], 0):
            best[p[0]][p[1]] = b
    builds = {}
    for k in ("393", "281", "258"):
        for r in csv.DictReader(open(os.path.join(a.pl, f"Phchr4_2_t{k}_platform_reactions.tsv")), delimiter="\t"):
            if r["reaction"] == CI:
                builds[k] = set(r["genes"].split(","))
    ko = read_tab(os.path.join(FA, "gene_ko_Phchr4_2.tsv"))
    pf = {g: v[0] for g, v in read_tab(os.path.join(FA, "gene_pfam_Phchr4_2.tsv")).items()}
    ci_ko_genes = {g for g, v in ko.items() if g.startswith("gene_") and {x[1] for x in v} & ci_ko}

    def pct(g, c):
        return math.floor(best[g][c] * 100.0 / max(bt[g], bc[c]) + 1e-6 + 0.5)

    def sg(c):
        return src.get(c, {}).get("source_genome", "?").split("_GCF")[0]

    rows = []
    for g in sorted(v5genes | ci_ko_genes, key=lambda x: int(x.split("_")[1])):
        kos = [x for x in ko.get(g, []) if x[0] == g]
        kos.sort(key=lambda x: int(x[3]))
        gko = [x[1] for x in kos]
        pfn = pf.get(g, ["", "", "", "", ""])
        pfam_names = pfn[4] if len(pfn) > 4 else ""
        pf_ci = sorted({CI_PFAM[n] for n in pfam_names.split(";") if n in CI_PFAM})
        v5p = sorted(c for c in V5A if g in ptr.get(c, []))
        v5_alts = sorted({x for c in v5p for x in V5A[c]})
        v3p = sorted(bbh.get(g, ()))
        in393 = [c for c in v3p if c in A["393"]]
        # best HSP percent against any 393/1 CI feature (why a gene is not a BBH of a 393/1 CI protein)
        b393 = max(((pct(g, c), c) for c in best[g] if c in A["393"]), default=None)
        top = max(best[g].items(), key=lambda x: x[1]) if best[g] else None
        genuine = bool(set(gko) & ci_ko) or bool(pf_ci) or "K11352" in gko or "K11353" in gko
        # classification
        if g in builds["393"]:
            cls = "in_both" if g in v5genes else "v3_only"
        elif not genuine and (set(gko) & {"K17424"} or "L51_S25_CI-B8" in pfam_names and not set(gko) & ci_ko):
            cls = "v5_only:non_CI_protein (mito ribosomal MRPL51/L43 bridge)"
        elif not genuine:
            cls = "v5_only:CI_subunit_by_partner_annotation_only (no KO/Pfam support)"
        else:
            cls = "genuine_CI_subunit_lost_in_v3" if g in v5genes else "genuine_CI_subunit_absent_in_both"
        # reason the gene is not in the v3 CI GPR
        reason = ""
        if g not in builds["393"]:
            parts = []
            for c in v3p:
                d = pdec.get(c)
                where = ("393" if c in A["393"] else "281" if c in A["281"] else
                         ("258-artifact-only" if c in A["258"] and A["258"][c] <= art else "258") if c in A["258"] else "none")
                if c.startswith("CFX") and where == "none":
                    parts.append(f"BBH partner {c} ({sg(c)}) is a CFX HOG feature in no CI GPR (CFX captures the BBH)")
                elif where == "258-artifact-only":
                    parts.append(f"BBH partner {c} ({sg(c)}) is only in 258/2 artifact complexes {sorted(A['258'][c])} "
                                 f"(removed in 281/1; not in v3 purge input)")
                elif d and d["decision"] == "DROP":
                    parts.append(f"BBH partner {c} purged in v3: {d['reason'][:80]}")
                elif where == "none":
                    parts.append(f"BBH partner {c} ({sg(c)}) in no CI GPR")
                else:
                    parts.append(f"BBH partner {c} in {where}")
            if not v3p:
                parts.append("no BBH partner in CG 257/2")
            if b393:
                parts.append(f"best HSP to a 393/1 CI feature: {b393[1]} at {b393[0]}% of best (BBH needs 100)")
            else:
                parts.append("no HSP to any 393/1 CI feature")
            reason = "; ".join(parts)
        v5_mech = ""
        if v5p:
            only_art = all(V5A[c] <= art for c in v5p)
            v5_mech = "artifact-alternatives-only" if only_art else "non-artifact alternative"
        rows.append({
            "gene": g, "in_v5_platform": int(g in v5genes), "in_v3_t393_emulated": int(g in builds["393"]),
            "in_t281_emulated": int(g in builds["281"]), "in_t258_platform_emulated": int(g in builds["258"]),
            "kofam_ko": ";".join(gko[:3]), "kofam_def": kos[0][2][:70] if kos else "",
            "has_CI_KO": int(bool(set(gko) & ci_ko)), "pfam": pfam_names, "pfam_CI_subunit": ";".join(pf_ci),
            "v5_partner": ";".join(f"{c}[{((tg.get(c, {}).get('functions') or [''])[0] or '')[:45]}]" for c in v5p),
            "v5_partner_in_393_CI": ";".join(c for c in v5p if c in A["393"]),
            "v5_partner_v3_purge": ";".join(f"{c}:{pdec[c]['decision']}" for c in v5p if c in pdec),
            "v5_partner_alternatives": f"{len(v5_alts)} ({v5_mech})" if v5p else "",
            "v3_bbh_partner_cg257": ";".join(f"{c}[{sg(c)}]" for c in v3p),
            "v3_partner_in_393_CI": ";".join(in393),
            "top_hit_cg257": f"{top[0]} {top[1]} bits" if top else "",
            "classification": cls, "why_not_in_v3": reason})
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    cols = list(rows[0])
    n = collections.Counter(r["classification"] for r in rows if r["in_v5_platform"])
    with open(a.out, "w") as fh:
        fh.write("# Phchr4_2 Complex I (frxn13726_m0): KBase platform Phchr4_2_CFCMMv5_core 276551/18/1 (25 genes) vs poplar "
                 "v3 emulation t393_platform (9 genes). The two builds differ in THREE inputs: template (V5 = 276551/2/1, "
                 "copy of 251530/2/2, 33 CI alternatives / 37,317 subunits / 204 genes, the pre-fix Cartesian structure; v3 = "
                 "393/1, 17 / 225 / 130), comparison genome (V5 = FungalTemplateGenome 276551/3/1, 44,697 proteins, no CFX "
                 "features; v3 = CG 257/2, 54,602 proteins incl. 9,905 CFX) and target proteome (KBase 276551/7/1 "
                 "translations, 11,939; v3 = JGI GeneCatalog, 12,256).\n")
        fh.write("# V5 classes: " + "; ".join(f"{k} = {v}" for k, v in sorted(n.items())) +
                 ". Rows with in_v5_platform=0 are the other Phchr4_2 genes with a CI KO (canonical CI KO minus K03885).\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(a.out, dict(n))


if __name__ == "__main__":
    main()
