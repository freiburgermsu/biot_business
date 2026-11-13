#!/usr/bin/env python
"""Energy / hydrogenosome marker table recomputed on the FULL proteomes (parameterised copy of
kbase_pipeline/cazyme_gating/scripts/s05_energy_markers.py; original md5 a1a0cdc037af6f629e21f5de2933a661, NOT edited).

MARKERS, FES_EXTRA, ATP_COGS, NDH_COGS, FLAV_COGS, best_cog, top_cog and classify() are copied verbatim; the review fix
(standalone 51/24 kDa NuoF/E relabel when no CI core subunit is positive) and the is_positive rule are copied verbatim.
Only the evidence inputs are parameterised (--variant):

  orig        : KBase DomainAnnotation best Pfam + KBase COG, + InterPro-current 98-HMM local scan
                (= the original s05 inputs; regression check, must reproduce cazyme_gating/energy_markers_<org>.tsv)
  full_union  : PRIMARY. Pfam = KBase best Pfam  U  InterPro 98-HMM scan  U  Pfam 35.0 full GA scan (p01, all genes);
                COG  = KBase COG for genes that HAD a KBase translation in the annotated genome (255060/12/1, 255060/3/1),
                       rpsblast COG (p02/p04, same CDD Cog db + rpsblast 2.13 as DomainAnnotation 1.0.10.1) for genes that
                       had none (305 Phchr4_2, 836 Caecom1).
  full_source : no KBase object at all. Pfam = Pfam 35.0 full GA scan U InterPro 98-HMM scan (both on the JGI FASTA);
                COG = rpsblast COG for every gene.
'Local' rows (domain counts, coordinates in the evidence string) are the union of the Pfam-35 scan (tag 'pfam35') and
the InterPro scan (tag 'local'); per-accession domain counts take the max of the two scans (no double counting).
Output: results/energy_markers_<org>.<variant>.tsv, results/energy_marker_summary.<variant>.tsv
Usage : ~/Documents/py_venv/bin/python -I scripts/p05_energy_markers_full.py --variant full_union
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

GATING = Path("/home/freiburger/Documents/biot_business/kbase_pipeline/cazyme_gating")
sys.path.insert(0, str(GATING / "scripts"))
from common import CACHE, INTERMEDIATE, ORGS, gene_protein_map, load_domain_annotation, load_gff_genes, write_tsv  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "results"
INTER = HERE / "intermediate"
LOCAL_COLS = ["gene_id", "pfam_acc", "dom_score", "i_evalue", "env_from", "env_to"]

FES_EXTRA = ["PF13510", "PF12838", "PF00037", "PF13187", "PF13237", "PF01512", "PF01257", "PF10589", "PF10588"]
ATP_COGS = {"COG0055": "F1_beta", "COG0056": "F1_alpha", "COG1155": "V1_A", "COG1156": "V1_B", "COG1157": "FliI-like"}
NDH_COGS = ["COG1252", "COG1249", "COG0492", "COG0446", "COG1251", "COG3634", "COG2072", "COG0493", "COG1148"]
FLAV_COGS = ["COG1053", "COG0029", "COG3573", "COG2081"]

MITO_NOTE = "mitochondrially encoded in fungi - expected absent from the nuclear gene catalog"

# marker, category, all_of, any_of, none_of, note
MARKERS = [
    ("AOX_alternative_oxidase", "respiration_alternative", ["PF01786"], [], [], "AOX; CIII/CIV bypass (CFCMM frxn16346_m0)"),
    ("CI_49kDa_NDUFS2", "complexI_nuclear", ["PF00346"], [], [], "49 kDa (NuoD); nuclear in fungi; diagnostic core subunit"),
    ("CI_30kDa_NDUFS3", "complexI_nuclear", ["PF00329"], [], [], "30 kDa (NuoC); nuclear in fungi; diagnostic core subunit"),
    ("CI_51kDa_NDUFV1", "complexI_nuclear", ["PF01512"], [], [], "51 kDa NADH-binding (NuoF); NuoF homologs also serve hydrogenosomal hydrogenase/NADH oxidation -> not diagnostic alone"),
    ("CI_24kDa_NDUFV2", "complexI_nuclear", ["PF01257"], [], [], "24 kDa (NuoE); hydrogenosomal NuoE homologs exist -> not diagnostic alone"),
    ("CI_75kDa_NDUFS1", "complexI_nuclear", [], ["PF10588", "PF00384", "PF04879"], [], "75 kDa (NuoG)"),
    ("CI_PSST_NDUFS7", "complexI_nuclear", ["PF01058"], [], [], "20 kDa PSST (NuoB); PF01058 also NiFe-hydrogenase small subunit"),
    ("CI_TYKY_NDUFS8", "complexI_nuclear", ["COG1143"], [], [], "23 kDa TYKY (NuoI) via COG1143 (Pfam 4Fe-4S domains too generic)"),
    ("CI_ND1_mito_encoded", "complexI_mito_encoded", ["PF00146"], [], [], MITO_NOTE),
    ("CI_ND2_ND4_ND5_mito_encoded", "complexI_mito_encoded", [], ["PF00361", "PF00662"], [], MITO_NOTE),
    ("NDH2_type_II_NADH_DH", "NDH2", [], ["COG1252", "PF07992"], [], "NDE/NDI candidates; see classification"),
    ("CIII_cytochrome_c1", "complexIII_nuclear", ["PF02167"], [], [], "cytochrome c1 (CYT1)"),
    ("CIII_Rieske_ISP", "complexIII_nuclear", ["PF00355"], ["PF02921", "COG0723"], [], "Rieske Fe-S protein (RIP1)"),
    ("CIII_QCR7_14kDa", "complexIII_nuclear", ["PF02271"], [], [], ""),
    ("CIII_QCR8_UcrQ", "complexIII_nuclear", ["PF02939"], [], [], ""),
    ("CIII_QCR9", "complexIII_nuclear", ["PF05365"], [], [], ""),
    ("CIII_QCR6_hinge", "complexIII_nuclear", ["PF02320"], [], [], ""),
    ("CIII_cytochrome_b_mito_encoded", "complexIII_mito_encoded", [], ["PF00033", "PF00032", "COG1290"], [], MITO_NOTE),
    ("cytochrome_c", "complexIII_IV_carrier", ["PF00034"], [], ["PF02167"], "cytochrome c family"),
    ("CIV_COX4", "complexIV_nuclear", ["PF02936"], [], [], ""),
    ("CIV_COX5A", "complexIV_nuclear", ["PF02284"], [], [], ""),
    ("CIV_COX5B", "complexIV_nuclear", ["PF01215"], [], [], ""),
    ("CIV_COX6A", "complexIV_nuclear", ["PF02046"], [], [], ""),
    ("CIV_COX6B", "complexIV_nuclear", ["PF02297"], [], [], "PF02297 family also contains non-COX CHCH proteins"),
    ("CIV_COX7", "complexIV_nuclear", ["PF02238"], [], [], ""),
    ("CIV_COX7B", "complexIV_nuclear", ["PF05392"], [], [], ""),
    ("CIV_assembly_COX11", "complexIV_assembly", ["PF04442"], [], [], ""),
    ("CIV_assembly_COX15", "complexIV_assembly", ["PF02628"], [], [], ""),
    ("CIV_assembly_SCO1", "complexIV_assembly", ["PF02630"], [], [], ""),
    ("CIV_assembly_COX17", "complexIV_assembly", ["PF05051"], [], [], ""),
    ("CIV_COX1_2_3_mito_encoded", "complexIV_mito_encoded", [], ["PF00115", "PF00116", "PF00510", "COG0843", "COG1622", "COG1845"], [], MITO_NOTE),
    ("ATP_synt_ab_alpha_beta_family", "ATP_synthase_F1", ["PF00006"], [], [], "F1 alpha/beta vs V1 A/B split by best-scoring COG"),
    ("F1_gamma_ATP3", "ATP_synthase_F1", ["PF00231"], [], [], ""),
    ("F1_OSCP_ATP5", "ATP_synthase_F1", ["PF00213"], [], [], "OSCP/delta"),
    ("F0_c_ATP9_or_V0_proteolipid", "ATP_synthase_F0", ["PF00137"], [], [], "1 domain = F0 c (ATP9-like); 2 domains = V-ATPase proteolipid"),
    ("F0_a_ATP6_mito_encoded", "ATP_synthase_mito_encoded", ["PF00119"], [], [], MITO_NOTE),
    ("SDH_FRD_flavoprotein", "SDH_FRD", ["PF00890"], ["PF02910", "COG1053"], [], "SDH1 or fumarate reductase flavoprotein; see classification"),
    ("SDH_FRD_FeS", "SDH_FRD", ["PF13085"], ["PF13183", "COG0479"], [], "SDH2 iron-sulfur subunit"),
    ("SDH_membrane_anchor", "SDH_FRD", ["PF01127"], [], [], "SDH3/SDH4 cytochrome b anchor"),
    ("RQ_uncertain_FAD_oxidoreductase_PF01266", "rhodoquinone_uncertain", ["PF01266"], [], [],
     "PF01266 = generic FAD-dependent oxidoreductase (DAO); NOT diagnostic of rhodoquinone (RquA / COQ2-splice not resolvable by Pfam)"),
    ("FeFe_hydrogenase_or_NAR1", "hydrogenosome", ["PF02906"], [], [], "PF02906(+PF02256) also = NAR1/NARF cytosolic Fe-S assembly protein in all eukaryotes"),
    ("PFL_glycyl_radical", "hydrogenosome", [], ["PF02901", "PF01228"], [], "PF02901+PF01228 = glycyl-radical enzyme; PFL if COG1882 best"),
    ("PFL_activating_enzyme", "hydrogenosome", ["COG1180"], [], [], "radical-SAM PFL-AE (COG1180)"),
    ("PFOR_pyruvate_ferredoxin_oxidoreductase", "hydrogenosome", [], ["PF01558", "PF01855", "PF17147", "COG0674"], [], ""),
    ("ADHE_bifunctional", "hydrogenosome", ["PF00171", "PF00465"], [], [], "bifunctional acetaldehyde/alcohol dehydrogenase"),
    ("malic_enzyme", "hydrogenosome", [], ["PF00390", "PF03949", "COG0281"], [], "malic enzyme (compartment not resolvable here)"),
    ("SCS_alpha", "hydrogenosome", ["PF02629"], [], ["PF00285"], "succinyl-CoA synthetase alpha"),
    ("SCS_beta", "hydrogenosome", ["PF08442"], [], ["PF00285"], "succinyl-CoA synthetase beta; ACL subunit has same Pfam pair"),
    ("ASCT_Ach1_family", "hydrogenosome", [], ["PF02550", "PF13336"], [], "acetyl-CoA hydrolase/transferase (Ach1) family; ASCT activity inferred only"),
    ("acetate_kinase", "hydrogenosome", ["PF00871"], [], [], ""),
    ("phosphotransacetylase", "hydrogenosome", ["PF01515"], [], [], ""),
]


def best_cog(cogs: dict, candidates) -> tuple[str, float]:
    sc = [(c, cogs[c]) for c in candidates if c in cogs]
    return max(sc, key=lambda x: x[1]) if sc else ("", 0.0)


def top_cog(cogs: dict) -> tuple[str, float]:
    return max(cogs.items(), key=lambda x: x[1]) if cogs else ("", 0.0)


def classify(marker, P, local_counts, cogs, length):
    """Return (classification, confidence) or None to drop."""
    has = lambda d: d in P or d in cogs  # noqa: E731
    if marker == "NDH2_type_II_NADH_DH":
        if "PF02852" in P:
            return None  # dimerisation domain -> DLD/GR/TrxR family
        b, s = best_cog(cogs, NDH_COGS)
        if b == "COG1252":
            return ((f"NDH2_candidate (best COG1252 {s:.0f} bits, no PF02852)", "medium") if s >= 200 else
                    (f"NDH2_weak (best COG1252 only {s:.0f} bits)", "low"))
        if "PF07992" in P and "PF00070" in P:
            return (f"ambiguous_PF07992+PF00070 (best COG {b or 'none'})", "low")
        return None
    if marker == "ATP_synt_ab_alpha_beta_family":
        b, s = best_cog(cogs, ATP_COGS)
        return (f"{ATP_COGS.get(b, 'unresolved')} (best {b} {s:.0f} bits)", "high" if b else "low")
    if marker == "FeFe_hydrogenase_or_NAR1":
        extra = [d for d in FES_EXTRA if d in P]
        if "PF02256" in P and extra:
            return (f"FeFe_hydrogenase_candidate (PF02906+PF02256+{'/'.join(extra)}, {length} aa)", "medium")
        if "PF02256" in P:
            return (f"NAR1_like (PF02906+PF02256, no extra Fe-S/NuoEF modules, {length} aa)", "medium")
        return (f"NAR1_like_or_partial (PF02906 only, {length} aa)", "low")
    if marker == "PFL_glycyl_radical":
        b, s = best_cog(cogs, ["COG1882", "COG1328"])
        both = "PF02901" in P and "PF01228" in P
        if both and b == "COG1882":
            return ("PFL (PF02901+PF01228, COG1882)", "high")
        if both:
            return ("glycyl_radical_enzyme_PFL-like (no COG1882)", "medium")
        return ("PFL_partial_or_other_glycyl_radical (one domain)", "low")
    if marker == "PFOR_pyruvate_ferredoxin_oxidoreductase":
        n = sum(d in P for d in ["PF01558", "PF01855", "PF17147"])
        if n >= 2:
            return (f"PFOR_candidate ({n} PFOR Pfam domains{', unusually long gene model' if length > 1500 else ''})", "high")
        t, _ = top_cog(cogs)
        return (f"not_PFOR_likely (1 PFOR-type domain, top COG {t or 'none'})", "low")
    if marker == "CI_75kDa_NDUFS1":
        if "PF02906" in P:
            return ("NuoG-like Fe-S module of an Fe-hydrogenase (NOT Complex I)", "high")
        return ("specific (PF10588 NuoG region)", "high") if "PF10588" in P else ("ambiguous (molybdopterin-oxidoreductase only)", "low")
    if marker == "CI_TYKY_NDUFS8":
        t, s = top_cog(cogs)
        return ("TYKY (COG1143 is top COG)", "medium") if t == "COG1143" else (f"other_FeS_protein (top COG {t})", "low")
    if marker == "PFL_activating_enzyme":
        t, _ = top_cog(cogs)
        return ("PFL-AE (top COG1180)", "medium") if t == "COG1180" else (f"radical_SAM_other (top COG {t})", "low")
    if marker == "SCS_alpha":
        b, _ = best_cog(cogs, ["COG0074", "COG1042"])
        return ("SCS_alpha (best COG0074)", "high") if b == "COG0074" else (f"ambiguous (best {b or 'none'})", "low")
    if marker == "SCS_beta":
        b, _ = best_cog(cogs, ["COG0045", "COG0151", "COG2232"])
        return ("SCS_beta (best COG0045)", "high") if b == "COG0045" else (f"ambiguous_ACL-like (best {b or 'none'})", "low")
    if marker == "F0_c_ATP9_or_V0_proteolipid":
        return ("V0_proteolipid (>=2 PF00137)", "high") if local_counts.get("PF00137", 0) >= 2 else ("F0_c_ATP9-like (1 PF00137)", "medium")
    if marker == "SDH_FRD_flavoprotein":
        b, s = best_cog(cogs, FLAV_COGS)
        t, _ = top_cog(cogs)
        if b == "COG0029":
            return ("L-aspartate_oxidase_NadB (best COG0029; NOT SDH/FRD)", "high")
        if "PF02910" in P:
            return (f"SDH1_or_FRD (PF00890+PF02910, best {b or 'no COG'})", "high")
        if t == "COG1053":
            return ("FRD_or_SDH_flavoprotein_without_PF02910 (top COG1053; candidate soluble fumarate reductase)", "low")
        return None
    if marker == "CI_51kDa_NDUFV1":
        if "PF02906" in P:
            return ("NuoF-like module fused to Fe-hydrogenase", "medium")
        return ("with PF10589" if "PF10589" in P else "PF01512 only", "medium")
    if marker == "CI_24kDa_NDUFV2":
        if "PF02906" in P:
            return ("NuoE-like module fused to Fe-hydrogenase", "medium")
        return ("domain_match", "medium")
    if marker == "malic_enzyme":
        both = "PF00390" in P and "PF03949" in P
        return ("malic_enzyme (PF00390+PF03949)", "high") if both else ("malic_enzyme_partial/COG0281", "medium")
    if marker == "ASCT_Ach1_family":
        both = "PF02550" in P and "PF13336" in P
        return ("Ach1_family (PF02550+PF13336)", "medium") if both else ("Ach1_family_partial", "low")
    if marker == "CIII_Rieske_ISP":
        t, _ = top_cog(cogs)
        if "PF02921" in P:
            return ("RIP1 (PF00355+PF02921 UCR_TM)", "high")
        if t == "COG0723" and "PF07992" not in P:
            return ("RIP1_likely (top COG0723)", "medium")
        return (f"other_Rieske_protein (top COG {t or 'none'})", "low")
    if "mito_encoded" in marker:
        return ("UNEXPECTED_hit_for_mito-encoded_subunit", "check")
    return ("domain_match", "medium")


def load_translation_status(org):
    t = pd.read_csv(INTER / f"kbase_translation_status_{org}.tsv", sep="\t", comment="#")
    return set(t.loc[t.old_translated == 1, "gene_id"]), set(t.loc[t.old_translated == 0, "gene_id"])


def load_cog_full(org):
    c = pd.read_csv(RES / f"cog_hits_{org}.tsv.gz", sep="\t", comment="#")
    out = {}
    for r in c.itertuples(index=False):
        out.setdefault(r.gene_id, {}).setdefault(r.cog, []).append([r.start, r.stop, r.evalue, r.bitscore, r.coverage])
    return out


def load_local(org, variant):
    ipr = pd.read_csv(INTERMEDIATE / f"pfam_local_{org}.tsv", sep="\t", comment="#")[LOCAL_COLS].assign(src="local")
    if variant == "orig":
        return ipr
    p35 = pd.read_csv(RES / f"pfam_domains_{org}.tsv.gz", sep="\t", comment="#")[LOCAL_COLS].assign(src="pfam35")
    return pd.concat([ipr, p35], ignore_index=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", choices=["orig", "full_union", "full_source"], default="full_union")
    variant = ap.parse_args().variant
    desc = json.load(open(CACHE / "dms_2959_59_2.json"))["domain_accession_to_description"]
    desc = {k.split(".")[0] if k.startswith("PF") else k: v for k, v in desc.items()}
    all_rows = []
    for org in ORGS:
        da_raw = load_domain_annotation(org)
        _tr, untr = load_translation_status(org)
        if variant == "orig":
            da = da_raw
        else:
            cog_full = load_cog_full(org)
            da = {}
            genes_all = set(da_raw) | set(cog_full)
            for gid in genes_all:
                kd = {} if variant == "full_source" else {d: v for d, v in da_raw.get(gid, {}).items() if d.startswith("PF")}
                if variant == "full_source" or gid in untr:
                    kd.update(cog_full.get(gid, {}))
                else:
                    kd.update({d: v for d, v in da_raw.get(gid, {}).items() if not d.startswith("PF")})
                da[gid] = kd
        loc = load_local(org, variant)
        loc_by = {g: sub for g, sub in loc.groupby("gene_id")}
        gff = load_gff_genes(org)
        g2p, g2s = gene_protein_map(org)
        rows, n_excl_ndh = [], 0
        genes = set(da) | set(loc_by)
        for gid in genes:
            kd = da.get(gid, {})
            kpf = {d for d in kd if d.startswith("PF")}
            cogs = {d: max(p[3] for p in v) for d, v in kd.items() if d.startswith("COG")}
            ls = loc_by.get(gid)
            lpf = set(ls.pfam_acc) if ls is not None else set()
            lcount = (ls.groupby(["src", "pfam_acc"]).size().groupby(level=1).max().to_dict() if ls is not None else {})
            P = kpf | lpf
            D = P | set(cogs)
            for marker, cat, all_of, any_of, none_of, note in MARKERS:
                if not all(d in D for d in all_of):
                    continue
                if any_of and not any(d in D for d in any_of):
                    continue
                if any(d in D for d in none_of):
                    continue
                if marker == "NDH2_type_II_NADH_DH" and "PF02852" in P:
                    n_excl_ndh += 1
                c = classify(marker, P, lcount, cogs, len(g2s.get(gid, "") or ""))
                if c is None:
                    continue
                cls, conf = c
                req = list(dict.fromkeys(all_of + any_of + (["PF02256"] + FES_EXTRA if marker.startswith("FeFe") else [])
                                         + (["PF00070", "PF02852"] if marker.startswith("NDH2") else [])
                                         + (["PF02910"] if marker.startswith("SDH_FRD_flav") else [])))
                ev = []
                for d in req:
                    if ls is not None and d in lpf:
                        sub = ls[ls.pfam_acc == d]
                        r = sub.sort_values(["dom_score", "src"], ascending=[False, True]).iloc[0]
                        n = int(lcount.get(d, 0))
                        ev.append(f"{d}[{r.src} {int(r.env_from)}-{int(r.env_to)} x{n}]:iE={r.i_evalue:.1e}:bits={r.dom_score:.1f}")
                    elif d in kd:
                        p = min(kd[d], key=lambda x: x[2])
                        ev.append(f"{d}[kbase {p[0]}-{p[1]}]:E={p[2]:.1e}:bits={p[3]:.1f}")
                evals = [ls[ls.pfam_acc == d].i_evalue.min() for d in req if ls is not None and d in lpf] + \
                        [min(x[2] for x in kd[d]) for d in req if d in kd and not (ls is not None and d in lpf)]
                t, ts = top_cog(cogs)
                cog_src = "kbase" if (variant == "orig" or (variant == "full_union" and gid not in untr)) else "rpsblast"
                lsrc = set(ls[ls.pfam_acc.isin(req)].src) if ls is not None else set()
                rows.append({
                    "organism": org, "category": cat, "marker": marker, "classification": cls, "confidence": conf,
                    "gene_id": gid, "protein_id": g2p.get(gid, ""), "protein_length": len(g2s.get(gid, "") or ""),
                    "jgi_product_name": gff.get(gid, {}).get("product_name", ""),
                    "marker_domain_evidence": "; ".join(ev), "min_marker_evalue": min(evals) if evals else "",
                    "evidence_source": "+".join(s for s, ok in (("local_pfam_GA", "local" in lsrc),
                                                               ("pfam35_full_GA", "pfam35" in lsrc),
                                                               ("kbase_DomainAnnotation" if cog_src == "kbase" else "rpsblast_COG",
                                                                any(d in kd for d in req))) if ok),
                    "kbase_best_pfam": ";".join(sorted(kpf)), "local_pfam_all": ";".join(sorted(lpf)),
                    "top_cog": f"{t}:{ts:.0f}" if t else "",
                    "marker_domain_descriptions": "; ".join(f"{d}={desc.get(d, '?')[:55]}" for d in req if d in D),
                    "note": note,
                    "kbase_untranslated_old": int(gid in untr), "cog_source": cog_src,
                })
        df = pd.DataFrame(rows)
        # REVIEW FIX (cazyme_gating review, 2026-11-12), copied verbatim from s05.
        core = {"CI_49kDa_NDUFS2", "CI_30kDa_NDUFS3", "CI_PSST_NDUFS7", "CI_TYKY_NDUFS8"}
        core_pos = df[df.marker.isin(core) & ~df.classification.str.startswith(("other_", "ambiguous"))]
        if core_pos.empty:
            m = df.marker.isin(["CI_51kDa_NDUFV1", "CI_24kDa_NDUFV2"])
            df.loc[m, "classification"] = ("standalone_NuoF/E-like (no CI core subunit in genome; probable hydrogenosomal "
                                           "NADH-oxidising module, NOT Complex I) [" + df.loc[m, "classification"] + "]")
        neg = ("other_", "not_", "NAR1", "L-aspartate", "NuoG-like", "ambiguous", "V1_", "V0_", "radical_SAM_other",
               "NDH2_weak", "UNEXPECTED", "glycyl_radical_enzyme", "PFL_partial", "malic_enzyme_partial", "Ach1_family_partial",
               "FliI", "unresolved", "standalone_NuoF/E-like")
        df["is_positive"] = ~df.classification.str.startswith(neg) & (df.marker != "RQ_uncertain_FAD_oxidoreductase_PF01266")
        df["_g"] = df.gene_id.str.split("_").str[1].astype(int)
        df = df.sort_values(["category", "marker", "_g"]).drop(columns="_g")
        write_tsv(df, RES / f"energy_markers_{org}.{variant}.tsv",
                  f"{org}: energy-metabolism marker genes, variant={variant} (see p05_energy_markers_full.py docstring).\n"
                  f"Rules copied verbatim from cazyme_gating/scripts/s05_energy_markers.py. Nuclear catalog only.\n"
                  f"NDH2 rows exclude {n_excl_ndh} gene(s) carrying PF02852 (DLD/GR/TrxR dimerisation domain).")
        all_rows.append(df)
    big = pd.concat(all_rows)
    summ = []
    for marker, cat, *_ in MARKERS:
        r = {"category": cat, "marker": marker}
        for org in ORGS:
            sub = big[(big.organism == org) & (big.marker == marker)]
            r[f"n_{org}"] = sub.gene_id.nunique()
            r[f"n_positive_{org}"] = sub[sub.is_positive].gene_id.nunique()
            r[f"classes_{org}"] = "; ".join(f"{k}:{v}" for k, v in sub.classification.str.replace(r" \(.*$", "", regex=True).value_counts().items())
        summ.append(r)
    sm = pd.DataFrame(summ)
    write_tsv(sm, RES / f"energy_marker_summary.{variant}.tsv",
              f"Marker gene counts per organism, variant={variant} (0 = no domain hit in any evidence source).")
    pd.set_option("display.width", 250)
    print(sm.to_string(index=False, max_colwidth=70))


if __name__ == "__main__":
    main()
