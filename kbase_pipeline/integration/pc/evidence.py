"""Gene-evidence builders for the Phchr4_2 full-gene integration chain (pc_full.py). READ-ONLY inputs.

  ci_table() / ci_gpr()        P1  Complex I GPR from the full-proteome KOfam CI subunit KOs, per-gene evidence class
  etc_gene_map()               P2  CIII/CIV/F1Fo/SDH/NDI/NDE/ANT GPRs = trackB_v2 gpr_ko_supported (+ Pi carrier, P1 CI)
  crc1_evidence()              P4  acetyl-carnitine carrier gene = reciprocal best hit of S. cerevisiae CRC1 (YOR100C)
  vitamin_candidates()         V1  vitamin-biosynthesis KOs (full proteome) -> ECs -> Fungi-template reactions, plus
                               KEGG-module route evidence (inputs/kegg_modules_2026-11-13.tsv; verifier fix F4) for the
                               vitamins and the bio1 precursor routes spermidine / purines (F2)
  o2_h2o2_creation()           C1-type acceptance test: O2 / H2O2 made with O2 exchange closed (every compartment)

Every table records the source file it was read from. Nothing here touches KBase.
"""
import csv
import gzip
import json
import os
import re
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))            # .../kbase_pipeline
ORG = "Phchr4_2"
PFK = os.path.join(PIPE, "full_annotation", "pfam_kofam")
KO_TSV = os.path.join(PFK, "results", f"gene_ko_{ORG}.tsv")
KO_FOCUS_TSV = os.path.join(PFK, "results", f"ko_focus_{ORG}.tsv")
PFAM_GENE_TSV = os.path.join(PFK, "results", f"gene_pfam_{ORG}.tsv")
KO_LIST = os.path.join(PFK, "intermediate", "ko_list_2025-11-03.tsv")
TB = os.path.join(PIPE, "trackB_v2", "results")
ETC_MAP_TSV = os.path.join(TB, f"etc_gpr_map_{ORG}.tsv")
CI_V5_V3_TSV = os.path.join(TB, "verify", f"platform_v5_vs_v3_complexI_{ORG}.tsv")
CRC1_TSV = os.path.join(HERE, "inputs", "crc1_rbh_evidence.tsv")       # written on poplar by crc1_rbh.py


def _read_tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


_KO = None


def gene_kos(assigned_only=True):
    """{gene: [row,...]} from gene_ko_<org>.tsv (KofamScan adaptive thresholds; every row there is assigned)."""
    global _KO
    if _KO is None:
        _KO = defaultdict(list)
        for r in _read_tsv(KO_TSV):
            _KO[r["gene_id"]].append(r)
    return _KO


def ko_genes():
    out = defaultdict(list)
    for g, rows in gene_kos().items():
        for r in rows:
            out[r["ko"]].append((g, float(r["score_over_threshold"])))
    return out


_PF = None


def gene_pfams():
    global _PF
    if _PF is None:
        _PF = {r["gene_id"]: r for r in _read_tsv(PFAM_GENE_TSV)}
    return _PF


# ------------------------------------------------------------------------------------------------------------------
# P1: Complex I
# ------------------------------------------------------------------------------------------------------------------
# KEGG M00143/M00145/M00146/M00147 nuclear subunits of mitochondrial Complex I (NADH:ubiquinone oxidoreductase).
# K03885 (NDH-2) is NOT Complex I. Mito-encoded ND1-6/ND4L (K03878-K03884) cannot be in a nuclear gene catalogue.
CI_KOS = {f"K0{n}" for n in range(3934, 3967)} | {"K11352", "K11353"}
CI_CORE7 = {"K03934": "NDUFS1 (75 kDa)", "K03935": "NDUFS2 (49 kDa)", "K03936": "NDUFS3 (30 kDa)",
            "K03940": "NDUFS7 (PSST)", "K03941": "NDUFS8 (TYKY)", "K03942": "NDUFV1 (51 kDa)", "K03943": "NDUFV2 (24 kDa)"}
CI_MITO_ENCODED = "ND1, ND2, ND3, ND4, ND4L, ND5, ND6 (K03878-K03884; mitochondrial genome, not in the nuclear catalogue)"
CI_KO_NOT_IN_TRACKB_CANONICAL = {"K11352", "K11353"}   # trackB verify table has_CI_KO=0 for these (Janaka's canonical list)


def ci_table():
    """One row per Phchr4_2 gene with an ASSIGNED Complex I subunit KO (full-proteome KOfam), with the evidence class:
      KO+BBH_v5_platform   also a CI gene of the KBase platform build Phchr4_2_CFCMMv5_core (276551/18/1)
      KO+BBH_v3            also a CI gene of the Track B v3 emulation (393/1 platform rule)
      KO_only              KOfam only (no BBH into any CI GPR)
    plus Pfam support (full-proteome Pfam 35 GA) and the trackB V5-vs-v3 classification."""
    v5v3 = {r["gene"]: r for r in _read_tsv(CI_V5_V3_TSV)}
    rows = []
    for g, krs in sorted(gene_kos().items(), key=lambda x: int(x[0].split("_")[1])):
        ci = [r for r in krs if r["ko"] in CI_KOS]
        if not ci:
            continue
        best = max(ci, key=lambda r: float(r["score_over_threshold"]))
        vv = v5v3.get(g, {})
        in_v5 = vv.get("in_v5_platform") == "1"
        in_v3 = vv.get("in_v3_t393_emulated") == "1"
        cls = "KO+BBH_v5_platform+BBH_v3" if (in_v5 and in_v3) else "KO+BBH_v5_platform" if in_v5 else \
            "KO+BBH_v3" if in_v3 else "KO_only"
        pf = gene_pfams().get(g, {})
        other = [r for r in krs if r["ko"] not in CI_KOS]
        rows.append({
            "gene": g, "ci_ko": best["ko"], "ci_ko_definition": best["definition"],
            "score_over_threshold": best["score_over_threshold"], "core7": CI_CORE7.get(best["ko"], ""),
            "other_assigned_kos": ";".join(f"{r['ko']}(rank{r['rank_in_gene']})" for r in other),
            "evidence_class": cls, "in_v5_platform_276551_18_1": int(in_v5), "in_v3_t393_emulated": int(in_v3),
            "pfam_architecture": pf.get("pfam_architecture", ""), "pfam_names": pf.get("pfam_names", ""),
            "pfam_support": "yes" if pf.get("pfam_set") else "no",
            "trackB_v5_v3_class": vv.get("classification", ""),
            "trackB_canonical_CI_KO": 0 if best["ko"] in CI_KO_NOT_IN_TRACKB_CANONICAL else 1,
            "flag": ("DUAL_ROLE: mitochondrial acyl-carrier protein (K02078 rank 1) - also fatty-acid/lipoate synthesis"
                     if best["ko"] == "K03955" else
                     "KO in KEGG M00146 but absent from the trackB canonical CI KO list (24-gene count)"
                     if best["ko"] in CI_KO_NOT_IN_TRACKB_CANONICAL else ""),
            "jgi_product_name": best.get("jgi_product_name", ""),
            "source": os.path.relpath(KO_TSV, PIPE)})
    # genes in the V5 platform CI GPR that have NO CI KO: listed, excluded from the GPR
    for g, vv in sorted(v5v3.items()):
        if any(r["gene"] == g for r in rows):
            continue
        if vv.get("in_v5_platform") == "1" or vv.get("in_t281_emulated") == "1":
            pf = gene_pfams().get(g, {})
            rows.append({"gene": g, "ci_ko": "", "ci_ko_definition": vv.get("kofam_def", ""),
                         "score_over_threshold": "", "core7": "", "other_assigned_kos": vv.get("kofam_ko", ""),
                         "evidence_class": "EXCLUDED:" + ("Pfam_only" if vv.get("pfam_CI_subunit") else "no_CI_KO_no_CI_Pfam"),
                         "in_v5_platform_276551_18_1": int(vv.get("in_v5_platform") == "1"),
                         "in_v3_t393_emulated": int(vv.get("in_v3_t393_emulated") == "1"),
                         "pfam_architecture": pf.get("pfam_architecture", ""), "pfam_names": vv.get("pfam", ""),
                         "pfam_support": "CI_subunit_Pfam:" + vv.get("pfam_CI_subunit", "") if vv.get("pfam_CI_subunit") else "no",
                         "trackB_v5_v3_class": vv.get("classification", ""), "trackB_canonical_CI_KO": "",
                         "flag": "not in the GPR (rule: KOfam CI subunit KO required)", "jgi_product_name": "",
                         "source": os.path.relpath(CI_V5_V3_TSV, PIPE)})
    return rows


def ci_gpr(rows=None, mode="all_ko"):
    """mode 'all_ko' (PRIMARY): AND over every gene with an assigned CI subunit KO (one gene per KO in Phchr4_2, so no
    OR inside). mode 'core7': AND over the 7 nuclear core subunits only (sensitivity)."""
    rows = rows or ci_table()
    genes = [r["gene"] for r in rows if r["ci_ko"] and (mode == "all_ko" or r["core7"])]
    kos = [r["ci_ko"] for r in rows if r["ci_ko"]]
    assert len(kos) == len(set(kos)), "a CI KO has >1 gene: semantics would need OR inside AND"
    return " and ".join(sorted(genes, key=lambda g: int(g.split("_")[1])))


# ------------------------------------------------------------------------------------------------------------------
# P2: the other ETC GPRs
# ------------------------------------------------------------------------------------------------------------------
PI_CARRIER_KO = "K15102"   # SLC25A3 mitochondrial phosphate carrier (MIR1/PIC)


def etc_gene_map(ci_mode="all_ko"):
    """{reaction: GPR} for graft_cfcmm_etc(gene_map=...) and a provenance table."""
    rows = _read_tsv(ETC_MAP_TSV)
    gm, prov = {}, []
    for r in rows:
        rid = r["reaction"]
        if rid == "frxn13726_m0":
            g = ci_gpr(mode=ci_mode)
            src = f"P1: KOfam CI subunit KOs on the full proteome ({ci_mode}); trackB gpr/gpr_ko_supported NOT used"
        elif rid == "frxn16346_m0":
            g = r["gpr_ko_supported"]
            src = "P3: KOfam K17893 (gene_8346); set AFTER graft_cfcmm_etc (add_aox ignores gene_map)"
        elif rid == "rxn09121_c0" and not r["gpr_ko_supported"]:
            pic = sorted(g for g, _ in ko_genes().get(PI_CARRIER_KO, []))
            g = " or ".join(pic)
            src = (f"KOfam {PI_CARRIER_KO} (assigned: {', '.join(pic)}); etc_gpr_map gpr_ko_supported is empty because the "
                   "CFCMM template carries no gene for this carrier")
        else:
            g = r["gpr_ko_supported"]
            src = "P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NOT used: CFX-contaminated)"
        gm[rid] = g
        prov.append({"reaction": rid, "role": r.get("role", ""), "gpr_used": g, "source_rule": src,
                     "propagated_gpr_n_genes": r["n_genes"], "ko_supported_n_genes": r["n_genes_ko_supported"],
                     "propagated_genes_without_subunit_ko": r["genes_without_subunit_ko"][:600],
                     "single_gene_alternatives_in_gpr": ";".join(single_gene_alternatives(g))})
    return gm, prov


def single_gene_alternatives(gpr):
    """Top-level OR members that are one gene (e.g. F1Fo '... or gene_8653'): under max-over-OR expression scoring and
    gene knock-outs such an alternative alone carries the whole complex (platform single-subunit sufficiency)."""
    if not gpr:
        return []
    from cobra.core.gene import GPR
    import ast
    body = GPR.from_string(gpr).body
    if isinstance(body, ast.BoolOp) and isinstance(body.op, ast.Or):
        return sorted({v.id for v in body.values if isinstance(v, ast.Name)})
    return []


# ------------------------------------------------------------------------------------------------------------------
# P4: acetyl-carnitine carrier (CRC1)
# ------------------------------------------------------------------------------------------------------------------
def crc1_evidence():
    """Rows written by crc1_rbh.py (run on poplar against the Track A and Track B BLAST tables)."""
    if not os.path.exists(CRC1_TSV):
        raise FileNotFoundError(f"{CRC1_TSV}: run crc1_rbh.py on poplar first")
    return _read_tsv(CRC1_TSV)


def crc1_gene(rows=None):
    """The gene that is the reciprocal best hit of YOR100C in EVERY BLAST table provided, else None."""
    rows = rows or crc1_evidence()
    rbh = {r["blast_table"]: r["rbh_gene"] for r in rows if r.get("query") == "YOR100C"}
    vals = set(rbh.values())
    return (vals.pop() if len(vals) == 1 and "" not in vals and None not in vals else None), rbh


# ------------------------------------------------------------------------------------------------------------------
# V1: vitamin biosynthesis
# ------------------------------------------------------------------------------------------------------------------
# keyword patterns on the ModelSEED DB 'pathways' field (KEGG map ids and MetaCyc pathway names)
VITAMINS = {
    "folate": dict(uptake="cpd00393", targets=["cpd00087", "cpd00201", "cpd00345"],
                   pat=r"rn00790|folate biosynthesis|tetrahydrofolate biosynthesis|aminobenzoate biosynthesis|"
                       r"6-hydroxymethyl-dihydropterin|folsyn"),
    "thiamine": dict(uptake="cpd00305", targets=["cpd00056"],
                     pat=r"rn00730|thiamin(e)? (diphosphate )?biosynthesis|thiamine metabolism|thiamin formation|thisyn"),
    "riboflavin": dict(uptake="cpd00220", targets=["cpd00220", "cpd00050", "cpd00015"],
                       pat=r"rn00740|riboflavin|flavin biosynthesis|fad biosynthesis|ribosyn"),
    "pantothenate_CoA": dict(uptake="cpd00644", targets=["cpd00644", "cpd00010"],
                             pat=r"rn00770|pantothenate|coenzyme a biosynthesis|coa biosynthesis|phosphopantothenate|pantosyn"),
    "pyridoxal": dict(uptake="cpd00263", targets=["cpd00016"],
                      pat=r"rn00750|vitamin b6|pyridoxal 5'-phosphate (biosynthesis|salvage)|pyridoxsyn"),
    "biotin": dict(uptake="cpd00104", targets=["cpd00104"],
                   pat=r"rn00780|biotin biosynthesis|biotin metabolism|biotin-biosynthesis"),
    "nicotinate_NAD": dict(uptake="cpd00218", targets=["cpd00003", "cpd00006"],
                           pat=r"rn00760|nad de novo biosynthesis|nad biosynthesis|nad salvage|nicotinate|"
                               r"pyridine nucleotide|quinolinate|nadsyn|pyridnucsyn"),
}
EC_FULL = re.compile(r"^\d+\.\d+\.\d+\.\d+$")


def ko_ec():
    """{KO: set(EC)} from the KOfam ko_list definitions ('... [EC:a.b.c.d e.f.g.h]')."""
    out = {}
    for r in _read_tsv(KO_LIST):
        m = re.search(r"\[EC:([^\]]+)\]", r["definition"])
        if m:
            out[r["knum"]] = {e for e in m.group(1).split() if EC_FULL.match(e)}
    return out


def ec_genes():
    """{EC: {gene: (KO, score/threshold)}} over ASSIGNED KOs only."""
    kec = ko_ec()
    out = defaultdict(dict)
    for g, rows in gene_kos().items():
        for r in rows:
            for e in kec.get(r["ko"], ()):
                prev = out[e].get(g)
                if prev is None or float(r["score_over_threshold"]) > prev[1]:
                    out[e][g] = (r["ko"], float(r["score_over_threshold"]))
    return out


# ---- verifier fix F4: KEGG-module route evidence -------------------------------------------------------------------
KEGG_MODULES_TSV = os.path.join(HERE, "inputs", "kegg_modules_2026-11-13.tsv")   # make_kegg_module_table.py (offline)
# bio1 precursor routes handled by the same rule (verifier fix F2: spermidine; purine steps feeding GTP for folate /
# riboflavin). Targets are used for de novo reporting only.
PRECURSORS = {
    "polyamine_spermidine": dict(uptake="cpd00264", targets=["cpd00264"]),
    "purine_IMP_GTP": dict(uptake="cpd00126", targets=["cpd00038"]),
}


def module_lines():
    """Rows of the KEGG module table (module, group, role, ko, definition, ec, rn)."""
    return _read_tsv(KEGG_MODULES_TSV)


def _kegg_alias_index(msdb_rxns):
    """{KEGG R-id: [ModelSEED rxn ids]} from the DB 'aliases' field ('KEGG: R01959; R01960|...')."""
    idx = defaultdict(list)
    for rxn, row in msdb_rxns.items():
        for part in (row.get("aliases", "") or "").split("|"):
            if part.startswith("KEGG:"):
                for rid in re.findall(r"R\d{5}", part):
                    idx[rid].append(rxn)
    return idx


def module_reaction_support(msdb_rxns):
    """{(group, rxn): {'genes': {gene: (ko, score, module)}, 'modules': set, 'match': set, 'role': str}}.
    A module ORTHOLOGY line (KOs, EC, RN) maps to ModelSEED reactions through the DB KEGG aliases of its RN ids; when no
    DB reaction carries any of those aliases, through the line's full EC numbers. Gene support = genes with an ASSIGNED
    KOfam KO of that line (the specific KO, not any gene with the EC)."""
    alias = _kegg_alias_index(msdb_rxns)
    gk = defaultdict(dict)
    for g, rows in gene_kos().items():
        for r in rows:
            gk[r["ko"]][g] = float(r["score_over_threshold"])
    by_line = defaultdict(lambda: {"kos": set(), "ec": set(), "rn": set(), "module": "", "group": "", "role": ""})
    for r in module_lines():
        k = (r["module"], r["ec"], r["rn"], r["group"])
        L = by_line[k]
        L["kos"].add(r["ko"])
        L["ec"].update(e for e in r["ec"].split() if EC_FULL.match(e))
        L["rn"].update(r["rn"].split())
        L.update(module=r["module"], group=r["group"], role=r["role"])
    ec_idx = defaultdict(list)
    for rxn, row in msdb_rxns.items():
        for e in (row.get("ec_numbers", "") or "").split("|"):
            if EC_FULL.match(e):
                ec_idx[e].append(rxn)
    out = {}
    for k in sorted(by_line):
        L = by_line[k]
        rx = sorted({x for rn in L["rn"] for x in alias.get(rn, [])})
        how = "kegg_alias"
        if not rx:
            rx = sorted({x for e in L["ec"] for x in ec_idx.get(e, [])})
            how = "ec_fallback"
        genes = {g: (ko, sc, L["module"]) for ko in sorted(L["kos"]) for g, sc in gk.get(ko, {}).items()}
        for rxn in rx:
            d = out.setdefault((L["group"], rxn), {"genes": {}, "modules": set(), "match": set(), "role": L["role"]})
            for g, v in genes.items():
                if g not in d["genes"] or v[1] > d["genes"][g][1]:
                    d["genes"][g] = v
            d["modules"].add(L["module"])
            d["match"].add(how)
    return out


def vitamin_candidates(msdb_rxns, template_rxn_ids, model_rxn_ids):
    """V1 candidates = the round-2 pattern candidates (_pattern_candidates: DB 'pathways' field) UNION the KEGG-module
    candidates (module_reaction_support; vitamin modules plus the bio1 precursor modules for spermidine and purines),
    restricted to reactions in the Fungi template 12998/5/7. Gene support: module KO genes for module candidates, else
    EC-matched KOfam genes (round 2). Decisions:
      present_in_draft | ADD_gene_supported | ADD_localisation_duplicate (draft has the reaction only outside c0 and the
      template has a cytosolic copy: c0 copy added with the same gene support, flagged; verifier fix F4) | missing_no_gene."""
    pat = {(r["vitamin"], r["reaction"]): r for r in _pattern_candidates(msdb_rxns, template_rxn_ids, model_rxn_ids)}
    mod = module_reaction_support(msdb_rxns)
    tpl_by_base = defaultdict(list)
    for t in template_rxn_ids:
        tpl_by_base[t.rsplit("_", 1)[0]].append(t)
    present = defaultdict(list)
    for rid in model_rxn_ids:
        present[rid.rsplit("_", 1)[0]].append(rid)
    rows = []
    for key in sorted(set(pat) | {k for k in mod if k[1] in tpl_by_base}):
        grp, rxn = key
        row = msdb_rxns.get(rxn, {})
        base = dict(pat.get(key) or {"vitamin": grp, "reaction": rxn, "name": row.get("name", ""),
                                      "ec": ";".join(sorted({e for e in (row.get("ec_numbers", "") or "").split("|")
                                                             if EC_FULL.match(e)})),
                                      "db_reversibility": row.get("reversibility", ""), "db_status": row.get("status", ""),
                                      "db_obsolete": row.get("is_obsolete", ""),
                                      "template_ids": ";".join(sorted(tpl_by_base[rxn])),
                                      "in_draft": ";".join(sorted(present.get(rxn, []))), "genes": "", "kos": "",
                                      "gene_score_over_threshold": "", "decision": "", "pathway_match": ""})
        md = mod.get(key)
        base["role"] = (md or {}).get("role", "vitamin")
        base["kegg_modules"] = ";".join(sorted(md["modules"])) if md else ""
        base["kegg_match"] = ";".join(sorted(md["match"])) if md else ""
        base["candidate_source"] = "+".join(x for x, ok in (("pathways_field", key in pat), ("kegg_module", md is not None)) if ok)
        if md and md["genes"]:
            gs = sorted(md["genes"], key=lambda g: int(g.split("_")[1]))
            base["genes"] = " or ".join(gs)
            base["kos"] = ";".join(sorted({f"{md['genes'][g][0]}({md['genes'][g][2]})" for g in gs}))
            base["gene_score_over_threshold"] = ";".join(f"{g}:{md['genes'][g][1]:.2f}" for g in gs)
            base["gene_support_source"] = "kegg_module_KO"
        else:
            base["gene_support_source"] = "kofam_EC" if base.get("genes") else ""
        pres = sorted(present.get(rxn, []))
        tids = sorted(tpl_by_base[rxn])
        st = row.get("stoichiometry", "") or ""
        if "1.5.1.3" in base["ec"].split(";") and re.search(r":cpd0000[34]:", st):
            # as the Cc chain (cc_full_lib NADPH_ONLY_ECS): eukaryotic DHFR is NADPH-specific; the NAD template variants
            # together with the NADPH ones would form a net NADPH -> NADH transhydrogenase
            base["decision"] = "NOT_added(NAD variant of NADPH-specific DHFR)" if not pres else "present_in_draft"
            rows.append(base)
            continue
        if pres:
            dec = "present_in_draft"
            # only with specific module-KO gene support (not generic EC matches such as acid phosphatases, and not
            # pattern-only mitochondrial enzymes like the glycine cleavage system, which stay where the draft has them)
            if (base["gene_support_source"] == "kegg_module_KO" and not any(p.endswith("_c0") for p in pres)
                    and any(t.endswith("_c") for t in tids)):
                dec = "ADD_localisation_duplicate"
        else:
            dec = "ADD_gene_supported" if base["genes"] else "missing_no_gene"
        base["decision"] = dec
        rows.append(base)
    return rows


def _pattern_candidates(msdb_rxns, template_rxn_ids, model_rxn_ids):
    """For each vitamin: every ModelSEED reaction whose 'pathways' field matches the vitamin pattern AND that exists in
    the Fungi template 12998/5/7 (any compartment). Columns: gene support (assigned KO whose EC equals one of the
    reaction's full ECs), presence in the draft (any compartment), and the decision:
      present_in_draft | ADD_gene_supported (propagation gap) | missing_no_gene (left to gapfill)."""
    eg = ec_genes()
    tpl_by_base = defaultdict(list)
    for t in template_rxn_ids:
        tpl_by_base[t.rsplit("_", 1)[0]].append(t)
    present = defaultdict(list)
    for rid in model_rxn_ids:
        present[rid.rsplit("_", 1)[0]].append(rid)
    rows = []
    for vit, spec in VITAMINS.items():
        pat = re.compile(spec["pat"], re.I)
        for rxn, row in sorted(msdb_rxns.items()):
            if not pat.search(row.get("pathways", "") or ""):
                continue
            if rxn not in tpl_by_base:
                continue
            ecs = sorted({e for e in (row.get("ec_numbers", "") or "").split("|") if EC_FULL.match(e)})
            sup = {}
            for e in ecs:
                for g, (ko, s) in eg.get(e, {}).items():
                    sup.setdefault(g, (ko, s, e))
            genes = sorted(sup, key=lambda g: int(g.split("_")[1]))
            pres = sorted(present.get(rxn, []))
            dec = "present_in_draft" if pres else ("ADD_gene_supported" if genes else "missing_no_gene")
            rows.append({"vitamin": vit, "reaction": rxn, "name": row.get("name", ""), "ec": ";".join(ecs),
                         "db_reversibility": row.get("reversibility", ""), "db_status": row.get("status", ""),
                         "db_obsolete": row.get("is_obsolete", ""),
                         "template_ids": ";".join(sorted(tpl_by_base[rxn])), "in_draft": ";".join(pres),
                         "genes": " or ".join(genes),
                         "kos": ";".join(sorted({f"{sup[g][0]}({sup[g][2]})" for g in genes})),
                         "gene_score_over_threshold": ";".join(f"{g}:{sup[g][1]:.2f}" for g in genes),
                         "decision": dec, "pathway_match": pat.search(row.get("pathways", "")).group(0)})
    return rows


# ------------------------------------------------------------------------------------------------------------------
# O2 / H2O2 creation with O2 closed (C1 acceptance test, applied to Pc as an audit)
# ------------------------------------------------------------------------------------------------------------------
def o2_h2o2_creation(model, bt, carbon_open=True, tol=1e-6):
    """With the O2 exchange closed in BOTH directions, maximise a temporary demand of O2 and of H2O2 in every compartment
    that has the species. carbon_open=True: every exchange that can take up (simulation-type, all boundaries at their
    model bounds except O2) is left as stored, i.e. the test is run on the model as saved with every uptake opened to
    1000 (worst case); False: ATP-test base medium (no carbon). Every value must be 0."""
    import cobra
    rows = []
    cmps = sorted({m.compartment for m in model.metabolites})
    for cpd, nm in (("cpd00007", "O2"), ("cpd00025", "H2O2")):
        for c in cmps:
            mid = f"{cpd}_{c}"
            if mid not in model.metabolites:
                continue
            for mode in (("all_uptakes_open", True), ("atp_test_base_no_carbon", False)):
                with model:
                    for r in model.reactions:
                        if r.id.startswith("bio") or "biomass" in (r.name or "").lower():
                            r.bounds = (0, 0)
                    if mode[1]:
                        for r in model.boundary:
                            r.bounds = (-1000, 1000)
                    else:
                        bt.apply_media(model, bt.atp_test_media(None, True))
                    for r in model.boundary:
                        if any(m.id.startswith(("cpd00007_", "cpd00025_")) for m in r.metabolites):
                            r.bounds = (0, 0)      # O2 closed both ways; H2O2 exchange closed (uptake = trivial)
                    dm = cobra.Reaction(f"TEST_DM_{mid}")
                    dm.add_metabolites({model.metabolites.get_by_id(mid): -1})
                    dm.bounds = (0, 1000)
                    model.add_reactions([dm])
                    model.objective = dm
                    v = model.slim_optimize(error_value=float("nan"))
                    route = ""
                    if v == v and v > tol:
                        dm.bounds = (min(v, 1.0), min(v, 1.0))
                        model.objective = model.problem.Objective(0)
                        try:
                            f = cobra.flux_analysis.pfba(model).fluxes
                            route = " ".join(f"{k}:{round(float(x), 3)}" for k, x in f.items() if abs(x) > 1e-7)[:1500]
                        except Exception as e:  # pragma: no cover
                            route = f"pfba failed: {e}"
                rows.append({"species": nm, "metabolite": mid, "mode": mode[0], "max_production_O2_closed":
                             None if v != v else round(float(v), 6), "pass": (v != v) or v <= tol, "route": route})
    return rows


def jdump(o):
    return json.dumps(o, sort_keys=True, default=str)
