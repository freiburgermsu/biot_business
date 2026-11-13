#!/usr/bin/env python
"""[Copy of cazyme_gating/scripts/s06; only change: caution code NO_KBASE_DOMAINANNOTATION for genes that had no protein
translation in the old KBase genome, so the KBase DomainAnnotation (CDD best hit, KBase best Pfam) is empty for them
and the GH31 CDD exclusion rule cannot fire. The local full-proteome Pfam GA scan still supplies Pfam/dockerin/CBM1.]
Step 6: split the gated CAZyme genes by catalytic MECHANISM and write per-mechanism GPR OR-strings.

Answers the round-1 review (major): intermediate/gpr_gene_lists_<org>.tsv put AA9 LPMOs and the GH9/GH48 extension
families in one cellulose_endo_exo OR-string with the hydrolases. Here every mechanism (CBH, EG, BGL, LPMO, CDH,
dextrin, CE acetyl esterase; scripts/mechanism_map.py) gets its own gene list, in several gating variants.

This step does NOT recompute evidence or secretion. It re-uses the rows of reaction_group_genes_<org>.tsv (step 4)
and adds per-gene annotation evidence:
  * cdd_best_hit           best-scoring CDD 'cd' model on the gene in the KBase DomainAnnotation object (all CDD hits
                           are stored there; at most one Pfam per gene is)
  * family_pfam_support    Y if the family's own Pfam (group_map.FAMILY_PFAM) is on the gene (KBase or local scan)
  * dockerin / cbm1        fungal dockerin PF02013 (CBM10) = cellulosome component; CBM1 fungal cellulose-binding module
  * identical_sequence_genes  other genes in the proteome with an identical protein sequence (multimapping risk)
  * in_TPM_cazyme_file / in_DESeq_full_table (Phchr4_2 only; review: 4 gated genes are missing from the TPM file)

GPR variants (genes OR-joined, sorted by gene number; a gene appears once per string):
  secreted                   rule-included family AND strict-dbCAN-or-JGI evidence AND Phobius secreted
                             (SP, no TM outside SP)  == step-4 gate_pass, all family roles
  secreted_core_only         secreted, role == core (drops GH48/GH9 extensions and low-confidence CE4)
  secreted_incl_cell_surface secreted OR (SP + single C-terminal TM anchor), strict/JGI evidence
  secreted_dbcan_strict      as secreted but evidence tier must be strict dbCAN (drops JGI-only calls)
  family_only                rule-included family AND strict/JGI evidence, NO secretion requirement
  family_only_core_only      family_only, role == core
  secreted_dockerin          secreted AND fungal dockerin (cellulosome-bound subset; C. churrovis)
  recommended                secreted, role in {core, extension}, minus genes with an EXCLUDE-grade flag
For a mechanism that needs O2 (LPMO, CDH) in the anaerobe, every GPR is empty and applicable == 'N'.

Outputs: reaction_mechanism_gprs_<org>.tsv (one row per mechanism), reaction_mechanism_genes_<org>.tsv (one row per
         gene x mechanism x family with evidence, flags and variant membership), intermediate/s06_summary.json
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (CACHE, DESEQ_FULL, INTERMEDIATE, ORGS, OUT, TPM_CAZ, gene_protein_map, genes_without_old_kbase_translation,
                    load_domain_annotation, write_tsv)
from mechanism_map import (BGL_NAME_CONFLICT_RE, FAMILY_PFAM, GH31_EXCLUDE_CDD, MECHANISM_ORDER, MECHANISMS,
                           ORG_AEROBIC, RULE_DIFFERENCES)

STRONG = {"strict", "jgi"}
# codes left out of secreted_genes_with_specific_cautions: family-wide caveats (FAMILY_LEVEL_CBH, CA_INFERENCE, CE4_...) and
# DOCKERIN (per gene, but informational and already reported by gpr_secreted_dockerin); all still counted in secreted_caution_flag_counts
MECH_WIDE_CODES = {"FAMILY_LEVEL_CBH", "CA_INFERENCE", "DOCKERIN", "CE4_CHITIN_DEACETYLASE_LIKE"}
VARIANTS = ["secreted", "secreted_core_only", "secreted_incl_cell_surface", "secreted_dbcan_strict",
            "family_only", "family_only_core_only", "secreted_dockerin", "recommended"]


def gnum(g: str) -> int:
    return int(g.split("_")[-1])


def gpr(genes) -> str:
    return " or ".join(sorted(set(genes), key=gnum))


def truthy(x) -> bool:
    return str(x).strip() == "True"


def subfamily_rule(mode, subset, subs):
    """Same semantics as s02 (group_map.RULES)."""
    subs = [s for s in str(subs).split(",") if s]
    if mode == "include":
        if not subs:
            return False, f"subfamily unresolved; rule requires one of {sorted(subset)}"
        if not set(subs) & subset:
            return False, f"subfamily {','.join(subs)} not in {sorted(subset)}"
    elif mode == "exclude" and subs and set(subs) <= subset:
        return False, f"subfamily {','.join(subs)} excluded (not a dextrin hydrolase)"
    return True, ""


def short_desc(d: str, n: int = 90) -> str:
    """First sentence of a CDD description, cut at n characters."""
    return re.split(r"\.\s+(?=[A-Z])", str(d))[0][:n]


def main():
    desc = json.load(open(CACHE / "dms_2959_59_2.json"))["domain_accession_to_description"]
    tpm_ids = set(pd.read_csv(TPM_CAZ, usecols=["GeneID"]).GeneID)
    deseq_ids = set(pd.read_csv(DESEQ_FULL, usecols=["GeneID"]).GeneID)
    summary = {}
    for org in ORGS:
        rg = pd.read_csv(OUT / f"reaction_group_genes_{org}.tsv", sep="\t", comment="#", dtype=str).fillna("")
        da = load_domain_annotation(org)
        _g2p, g2s = gene_protein_map(org)
        seq2genes = {}
        for g, s in g2s.items():
            seq2genes.setdefault(s, []).append(g)
        aerobic = ORG_AEROBIC[org]
        no_kb_tr = genes_without_old_kbase_translation(org)

        def cdd_best(gid):
            hits = [(max(p[3] for p in pl), acc) for acc, pl in da.get(gid, {}).items() if acc.startswith("cd")]
            if not hits:
                return "", ""
            bits, acc = sorted(hits, key=lambda t: (-t[0], t[1]))[0]
            return acc, f"{acc}({bits:.0f} bits): {short_desc(desc.get(acc, ''))}"

        rows, rule_checks = [], []
        for mech in MECHANISMS:
            for grp, fam, mode, subset, role in mech["families"]:
                sub = rg[(rg.group == grp) & (rg.family == fam)]
                for r in sub.itertuples(index=False):
                    ok, why = subfamily_rule(mode, subset, r.subfamily)
                    s02_ok = truthy(r.include_by_family_rule)
                    if ok != s02_ok:
                        rule_checks.append({"mechanism": mech["mechanism"], "family": fam, "gene_id": r.gene_id,
                                            "subfamily": r.subfamily, "mechanism_rule": ok, "group_map_rule": s02_ok,
                                            "expected": (mech["mechanism"], fam) in RULE_DIFFERENCES})
                    cdd_acc, cdd_txt = cdd_best(r.gene_id)
                    pf_expected = FAMILY_PFAM.get(fam, [])
                    pf_sup = "NA" if not pf_expected else ("Y" if any(p in r.pfam_support for p in pf_expected) else "N")
                    ident = sorted((g for g in seq2genes.get(g2s.get(r.gene_id), []) if g != r.gene_id), key=gnum)
                    dock = "Y" if "CBM10" in r.modules else "N"
                    cbm1 = "Y" if "CBM1_fungal_CBD" in r.modules else "N"
                    # ---- flags ----
                    excl, caut = [], []
                    if fam == "GH31" and cdd_acc in GH31_EXCLUDE_CDD:
                        excl.append(GH31_EXCLUDE_CDD[cdd_acc])
                    if mech["mechanism"] == "BGL" and re.search(BGL_NAME_CONFLICT_RE, r.jgi_product_name, re.I) \
                            and not re.search("glucosidase", r.jgi_product_name, re.I):
                        excl.append(f"BGL_NAME_CONFLICT: JGI product name '{r.jgi_product_name}' states a non-BGL activity")
                    if mech["mechanism"] == "BGL" and re.search("glucosidase-related", r.jgi_product_name, re.I):
                        caut.append("BGL_RELATED_NAME: JGI name 'beta-glucosidase-related glycosidase' (KOG-level; activity unresolved)")
                    if mech["aerobic_only"] and not aerobic:
                        excl.append("NEEDS_O2: O2-dependent mechanism, not applicable to this anaerobic organism")
                    if r.gene_id in no_kb_tr:
                        caut.append("NO_KBASE_DOMAINANNOTATION: gene had no protein translation in the old KBase genome; "
                                    "CDD best hit and KBase best-Pfam are absent (only the local Pfam GA scan applies)")
                    if r.evidence_tier == "jgi":
                        caut.append("JGI_ONLY: family call from JGI CAZ_anno only (no dbCAN domain passing bitscore>=100 and cov>=35%)")
                    if pf_sup == "N":
                        caut.append(f"NO_FAMILY_PFAM: family Pfam {'/'.join(pf_expected)} absent (KBase best-Pfam and local GA scan)")
                    if mech["mechanism"] == "CBH" and fam in ("GH6", "GH7"):
                        caut.append(f"FAMILY_LEVEL_CBH: {fam} also contains endoglucanases; CBH call is family-level")
                    if mech["mechanism"] == "CE_acetyl_esterase":
                        caut.append("CA_INFERENCE: cellulose-acetate activity is an inference")
                    if role == "low_confidence":
                        caut.append("CE4_CHITIN_DEACETYLASE_LIKE: fungal CE4 mostly chitin N-deacetylases (amide), weak fit for O-acetyl ester")
                    if r.probable_cell_surface_anchor == "Y":
                        caut.append("CELL_SURFACE_ANCHOR: SP + single C-terminal TM, probable GPI/cell-surface anchor (only in incl_cell_surface)")
                    try:
                        ntm = int(float(r.tm_count_outside_sp or 0))
                    except ValueError:
                        ntm = 0
                    if ntm >= 2:
                        caut.append(f"MEMBRANE_PROTEIN: {ntm} TM helices outside SP")
                    if r.n_term_Met == "N":
                        caut.append("NO_MET: no N-terminal Met, partial gene model, SP call unreliable")
                    if ident:
                        caut.append("IDENTICAL_SEQUENCE: identical protein to " + ",".join(ident) + " (multimapping reads)")
                    if org == "Phchr4_2" and r.gene_id not in tpm_ids:
                        caut.append("NOT_IN_TPM_FILE: absent from TPM_filtered_DESeq_cazyme_anno file"
                                    + (" (present in Pc_DESeq_jgi)" if r.gene_id in deseq_ids else ""))
                    if dock == "Y":
                        caut.append("DOCKERIN: fungal dockerin PF02013, cellulosome component")
                    strong = r.evidence_tier in STRONG
                    sec = r.secreted == "Y"
                    applicable = aerobic or not mech["aerobic_only"]
                    m = {
                        "secreted": ok and strong and sec,
                        "secreted_incl_cell_surface": ok and strong and (sec or r.probable_cell_surface_anchor == "Y"),
                        "secreted_dbcan_strict": ok and r.evidence_tier == "strict" and sec,
                        "family_only": ok and strong,
                    }
                    m["secreted_core_only"] = m["secreted"] and role == "core"
                    m["family_only_core_only"] = m["family_only"] and role == "core"
                    m["secreted_dockerin"] = m["secreted"] and dock == "Y"
                    m["recommended"] = m["secreted"] and role in ("core", "extension") and not excl
                    if not applicable:
                        m = {k: False for k in m}
                    rows.append({
                        "organism": org, "mechanism": mech["mechanism"], "family": fam, "family_role": role,
                        "gene_id": r.gene_id, "protein_id": r.protein_id, "protein_length": r.protein_length,
                        "jgi_product_name": r.jgi_product_name, "subfamily": r.subfamily,
                        "mechanism_rule_pass": ok, "mechanism_rule_reason": why,
                        "evidence_tier": r.evidence_tier, "evidence_sources": r.evidence_sources,
                        "dbcan_max_domain_bitscore": r.dbcan_max_domain_bitscore, "dbcan_hmm_cov": r.dbcan_hmm_cov,
                        "dbcan_best_hmm": r.dbcan_best_hmm, "pfam_support": r.pfam_support,
                        "family_pfam_support": pf_sup, "cdd_best_hit": cdd_txt, "modules": r.modules,
                        "dockerin_PF02013": dock, "cbm1": cbm1,
                        "signal_peptide": r.signal_peptide, "tm_count_outside_sp": r.tm_count_outside_sp,
                        "c_term_TM_anchor": r.c_term_TM_anchor, "probable_cell_surface_anchor": r.probable_cell_surface_anchor,
                        "secreted": r.secreted, "step4_gate_pass": r.gate_pass,
                        "identical_sequence_genes": ",".join(ident),
                        "in_TPM_cazyme_file": ("Y" if r.gene_id in tpm_ids else "N") if org == "Phchr4_2" else "NA",
                        "in_DESeq_full_table": ("Y" if r.gene_id in deseq_ids else "N") if org == "Phchr4_2" else "NA",
                        **{f"in_gpr_{k}": m[k] for k in VARIANTS},
                        "exclude_flags": " | ".join(excl), "caution_flags": " | ".join(caut),
                    })
        g = pd.DataFrame(rows)
        g["_m"] = g.mechanism.map({k: i for i, k in enumerate(MECHANISM_ORDER)})
        g["_n"] = g.gene_id.map(gnum)
        g = g.sort_values(["_m", "family", "_n"]).drop(columns=["_m", "_n"]).reset_index(drop=True)
        write_tsv(g, OUT / f"reaction_mechanism_genes_{org}.tsv",
                  f"{org}: genes per catalytic mechanism (scripts/mechanism_map.py) with evidence, flags and GPR-variant membership.\n"
                  "One row per gene x mechanism x family; rows failing a rule or gate are kept (in_gpr_* = False) so the gate can be re-applied.\n"
                  "Variants: see scripts/s06_mechanism_gprs.py docstring. PRIMARY = in_gpr_recommended (see reaction_mechanism_gprs_<org>.tsv).")

        # ---- one row per mechanism ----
        out = []
        for mech in MECHANISMS:
            s = g[g.mechanism == mech["mechanism"]]
            applicable = aerobic or not mech["aerobic_only"]
            row = {"organism": org, "mechanism": mech["mechanism"], "label": mech["label"],
                   "chemistry": mech["chemistry"], "ec_from_cazy_family": mech["ec"],
                   "applicable": "Y" if applicable else "N (needs O2; organism is anaerobic)",
                   "families_core": ";".join(f for _g, f, _m, _s, ro in mech["families"] if ro == "core"),
                   "families_extension": ";".join(f for _g, f, _m, _s, ro in mech["families"] if ro == "extension"),
                   "families_low_confidence": ";".join(f for _g, f, _m, _s, ro in mech["families"] if ro == "low_confidence"),
                   "subfamily_rules": ";".join(f"{f}:{m_}{sorted(ss)}" for _g, f, m_, ss, _r in mech["families"] if m_ != "all")}
            for v in VARIANTS:
                gl = s[s[f"in_gpr_{v}"]].gene_id.unique()
                row[f"n_{v}"] = len(gl)
                row[f"gpr_{v}"] = gpr(gl)
            sec = s[s.in_gpr_secreted]
            row["secreted_by_family"] = ";".join(f"{f}:{n}" for f, n in sec.groupby("family").gene_id.nunique().items())
            fo = s[s.in_gpr_family_only]
            row["family_only_by_family"] = ";".join(f"{f}:{n}" for f, n in fo.groupby("family").gene_id.nunique().items())
            # unique protein sequences among the secreted genes (identical copies collapse)
            seqs = {g2s.get(x) for x in sec.gene_id.unique()}
            row["n_secreted_unique_sequences"] = len(seqs)
            row["secreted_not_recommended"] = "; ".join(
                f"{x.gene_id}({x.family}: {x.exclude_flags or 'role=' + x.family_role})"
                for x in sec[~sec.in_gpr_recommended].drop_duplicates("gene_id").itertuples(index=False))
            # caution codes among the secreted genes; mechanism-wide codes (every row carries them) are not repeated per gene
            secu = sec.drop_duplicates("gene_id")
            codes = {x.gene_id: sorted({c.split(":")[0].strip() for c in x.caution_flags.split(" | ") if c}) for x in secu.itertuples(index=False)}
            counts = {}
            for cl in codes.values():
                for c in cl:
                    counts[c] = counts.get(c, 0) + 1
            row["secreted_caution_flag_counts"] = ";".join(f"{c}:{n}" for c, n in sorted(counts.items()))
            row["secreted_genes_with_specific_cautions"] = "; ".join(
                f"{gid}[{','.join(c for c in cl if c not in MECH_WIDE_CODES)}]"
                for gid, cl in sorted(codes.items(), key=lambda kv: gnum(kv[0])) if set(cl) - MECH_WIDE_CODES)
            row["caveat"] = mech["caveat"]
            out.append(row)
        o = pd.DataFrame(out)
        write_tsv(o, OUT / f"reaction_mechanism_gprs_{org}.tsv",
                  f"{org}: per-MECHANISM GPR OR-strings for the custom extracellular reactions (replaces the mixed per-group strings of "
                  "intermediate/gpr_gene_lists_<org>.tsv).\n"
                  "Use gpr_recommended for the model; LPMO (AA9) is a separate O2 + reductant reaction, never an OR-member of a hydrolysis GPR.\n"
                  "Evidence per gene: reaction_mechanism_genes_<org>.tsv. Phobius secretion confidence MEDIUM (no SignalP 6/DeepTMHMM).")

        # ---- consistency checks against step 4 ----
        old = pd.read_csv(INTERMEDIATE / f"gpr_gene_lists_{org}.tsv", sep="\t", comment="#", dtype=str).fillna("")
        old_sets = {r.group: set(filter(None, r.gpr_or_list_gate_pass.split(" or "))) for r in old.itertuples(index=False)}

        def mset(*ms):
            return set().union(*[set(g[(g.mechanism == mm) & g.in_gpr_secreted].gene_id) for mm in ms])

        checks = {
            "cellulose_endo_exo == CBH|EG|LPMO": old_sets.get("cellulose_endo_exo", set()) ==
            (mset("CBH", "EG", "LPMO") if aerobic else mset("CBH", "EG") | set(
                g[(g.mechanism == "LPMO") & g.step4_gate_pass.map(truthy)].gene_id)),
            "beta_glucosidase == BGL": old_sets.get("beta_glucosidase", set()) == mset("BGL"),
            "dextrin_hydrolysis == dextrin": old_sets.get("dextrin_hydrolysis", set()) == mset("dextrin"),
            "acetyl_esterase_CA_deacetylation == CE_acetyl_esterase":
                old_sets.get("acetyl_esterase_CA_deacetylation", set()) == mset("CE_acetyl_esterase"),
            "cellulose_auxiliary_oxidative == LPMO_electron_donor_CDH":
                old_sets.get("cellulose_auxiliary_oxidative", set()) ==
                (mset("LPMO_electron_donor_CDH") if aerobic else set(
                    g[(g.mechanism == "LPMO_electron_donor_CDH") & g.step4_gate_pass.map(truthy)].gene_id)),
            "no gene in two of CBH/EG/LPMO (secreted)": not (mset("CBH") & mset("EG") or mset("CBH") & mset("LPMO")
                                                            or mset("EG") & mset("LPMO")),
        }
        unexpected = [c for c in rule_checks if not c["expected"]]
        summary[org] = {
            "per_mechanism": {r["mechanism"]: {v: r[f"n_{v}"] for v in VARIANTS} | {"applicable": r["applicable"],
                                                                                      "secreted_by_family": r["secreted_by_family"]}
                              for r in out},
            "secreted_genes_in_any_mechanism": int(g[g.in_gpr_secreted].gene_id.nunique()),
            "recommended_genes_in_any_mechanism": int(g[g.in_gpr_recommended].gene_id.nunique()),
            "consistency_with_step4_gate_pass": checks,
            "rule_differences_vs_group_map": rule_checks,
        }
        if not all(checks.values()) or unexpected:
            print(json.dumps(summary[org], indent=1, default=str))
            raise SystemExit(f"{org}: mechanism split inconsistent with step 4 (see above)")
    json.dump(summary, open(INTERMEDIATE / "s06_summary.json", "w"), indent=1, default=str)
    for org in ORGS:
        print(org)
        for mname, d in summary[org]["per_mechanism"].items():
            print(f"  {mname:24s} secreted={d['secreted']:3d} core_only={d['secreted_core_only']:3d} "
                  f"cell_surface={d['secreted_incl_cell_surface']:3d} dbcan_strict={d['secreted_dbcan_strict']:3d} "
                  f"family_only={d['family_only']:3d} dockerin={d['secreted_dockerin']:3d} "
                  f"recommended={d['recommended']:3d}  [{d['secreted_by_family']}] {d['applicable']}")
        print("  checks:", summary[org]["consistency_with_step4_gate_pass"])
        print("  rule differences vs group_map:", summary[org]["rule_differences_vs_group_map"])


if __name__ == "__main__":
    main()
