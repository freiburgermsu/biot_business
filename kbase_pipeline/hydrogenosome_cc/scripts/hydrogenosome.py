"""hydrogenosome.py - C. churrovis (Caecom1) hydrogenosome module for a KBase default_temp draft.

Compartment convention: m0 = hydrogenosome (as in iNlan20_KBase1, 25992/306/1). KBase gapfilling
only places reactions in c/m/x, and the Custom path deletes z0 (synthesis.md section 3).

Public functions
----------------
load_gene_evidence(...)          role -> GPR + evidence, from energy_markers_Caecom1.tsv (Pfam/COG
                                 marker calls of the cazyme_gating step) plus an optional, flagged
                                 supplement from the KBase DomainAnnotation 255060/29/1.
block_aerobic_respiration(m)     blocks (bounds 0,0) mitochondrial / bacterial respiration and a few
                                 justified non-respiratory reactions; returns a log.
add_hydrogenosome(m, evidence)   adds the minimal hydrogenosome set (synthesis.md section 3) with
                                 ModelSEED-DB stoichiometry, H+ re-balanced to the model's formulas,
                                 explicit directions, GPRs, c0<->m0 and c0<->e0 transport and exchanges.
make_biomass_variants(m)         bio1_nosterol (variant i) and bio1_ergosterol (variant ii).
product_profile(m, ...)          fermentation products at max ATP (pFBA + FVA).

Nothing here touches KBase. All edits are logged and stored in reaction.notes.
"""
import os
import re
import sys
import csv
import glob
import json

import cobra
from cobra import Reaction, Metabolite

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)                      # .../pipeline/hydrogenosome_cc
PIPE = os.path.dirname(ROOT)                      # .../pipeline
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
import biot_model_tools as bt  # noqa: E402

# BIOT_MSDB_DIR (set by ../run_all.sh) points at a pinned snapshot of the ModelSEED DB TSVs; the live checkout below
# is shared with other projects and its branch can change during a run
MSDB_DIR = os.environ.get("BIOT_MSDB_DIR") or os.path.expanduser("~/Documents/ModelSEEDDatabase/Biochemistry")
ENERGY_MARKERS = os.path.join(PIPE, "cazyme_gating", "energy_markers_Caecom1.tsv")
DOMAIN_ANNOTATION = os.path.join(PIPE, "cazyme_gating", "cache", "domain_Caecom1.json")

HYD = "m0"      # hydrogenosome
CYT = "c0"
EXT = "e0"

# products of anaerobic gut fungi (synthesis.md step 10) + CO2
PRODUCTS = {"cpd11640": "H2", "cpd00047": "formate", "cpd00029": "acetate", "cpd00363": "ethanol",
            "cpd00221": "D-lactate", "cpd00159": "L-lactate", "cpd00036": "succinate", "cpd00011": "CO2"}

# ======================================================================================
# ModelSEED database
# ======================================================================================
_DB = {}


def load_msdb(db_dir=MSDB_DIR):
    """(reactions, compounds) dicts from reaction_*.tsv / compound_*.tsv (csv module; short rows padded)."""
    if _DB:
        return _DB["rxn"], _DB["cpd"]
    csv.field_size_limit(10 ** 9)
    out = {}
    for kind in ("reaction", "compound"):
        d = {}
        for f in sorted(glob.glob(os.path.join(db_dir, f"{kind}_*.tsv"))):
            if not re.search(rf"{kind}_\d+\.tsv$", f):
                continue
            with open(f) as fh:
                rd = csv.reader(fh, delimiter="\t")
                hdr = next(rd)
                for row in rd:
                    row = row + [""] * (len(hdr) - len(row))
                    rec = dict(zip(hdr, row))
                    d[rec["id"]] = rec
        out[kind] = d
    _DB["rxn"], _DB["cpd"] = out["reaction"], out["compound"]
    return _DB["rxn"], _DB["cpd"]


def db_stoich(db_id):
    """[(coef, cpd, compartment_index)] from the DB 'stoichiometry' field."""
    rxn, _ = load_msdb()
    rec = rxn[db_id]
    out = []
    for part in rec["stoichiometry"].split(";"):
        f = part.split(":")
        out.append((float(f[0]), f[1], int(f[2])))
    return out


def db_record(db_id):
    rxn, _ = load_msdb()
    r = rxn[db_id]
    return {"db_id": db_id, "db_name": r["name"], "db_reversibility": r["reversibility"],
            "db_is_obsolete": r["is_obsolete"], "db_ec": r["ec_numbers"], "db_status": r["status"],
            "db_definition": r["definition"]}


# ======================================================================================
# gene evidence
# ======================================================================================
# role -> rule over energy_markers_Caecom1.tsv rows (is_positive == True). Each rule is a list of
# AND-groups; each group is (marker, classification-substring or None); genes inside a group are OR'ed.
MARKER_RULES = {
    "PFOR": [[("PFOR_pyruvate_ferredoxin_oxidoreductase", None)]],
    "PFL": [[("PFL_glycyl_radical", "PFL (")], [("PFL_activating_enzyme", None)]],
    "HYD_FD": [[("FeFe_hydrogenase_or_NAR1", "FeFe_hydrogenase_candidate")]],
    # HydABC-type bifurcating hydrogenase: HydA (gene_12921, NuoG-like + Fd modules) with the orphan
    # NuoF-like (51 kDa) and NuoE-like (24 kDa) subunits (no Complex I core in Caecom1) - an inference.
    "HYD_BIFURC": [[("FeFe_hydrogenase_or_NAR1", "FeFe_hydrogenase_candidate")],
                   [("CI_51kDa_NDUFV1", None)], [("CI_24kDa_NDUFV2", None)]],
    "ASCT": [[("ASCT_Ach1_family", None)]],
    "SCS": [[("SCS_alpha", None)], [("SCS_beta", None)]],
    "ME": [[("malic_enzyme", None)]],
    "ADHE": [[("ADHE_bifunctional", None)]],
    # soluble FRD candidates OR the anchor-less SDH1/FRD flavoprotein + Fe-S pair
    "FRD": [[("SDH_FRD_flavoprotein", "FRD_or_SDH_flavoprotein_without")]],
    "FRD_PAIR": [[("SDH_FRD_flavoprotein", "SDH1_or_FRD")], [("SDH_FRD_FeS", None)]],
}
MARKER_CONFIDENCE = {
    "PFOR": "medium (gene_10504 is a 4,431-aa gene model: possible fusion/misassembly)",
    "PFL": "high (COG1882 PFL + COG1180 activase)",
    "HYD_FD": "medium (PF02906+PF02256 with extra Fe-S/NuoEF modules; NAR1-like gene_7959 excluded)",
    "HYD_BIFURC": "low (subunit assignment inferred from orphan NuoF/NuoE homologs)",
    "ASCT": "medium (Ach1 family; ASCT activity inferred)",
    "SCS": "high", "ME": "high (compartment not resolved)", "ADHE": "medium",
    "FRD": "low (FRD vs SDH flavoprotein not resolvable by Pfam)",
}
# supplement from the KBase DomainAnnotation 255060/29/1 (best Pfam + CDD/COG/PRK/TIGR per gene)
DOMAIN_RULES = {
    "PEPCK_GTP": (["cd00819", "PF00821", "COG1274"], "GTP-dependent PEPCK (EC 4.1.1.32)"),
    "PEPCK_ATP": (["PF01293", "COG1866", "cd00484"], "ATP-dependent PEPCK (EC 4.1.1.49)"),
    "MDH": (["PRK05086", "cd01337"], "malate dehydrogenase (PRK05086 / cd01337)"),
    "DLDH": (["PRK08410"], "D-lactate dehydrogenase (PRK08410; D-2-hydroxyacid DH family)"),
    "FUM": (["PRK00485", "COG1027", "cd01362"], "class II fumarase (FumC)"),
    # [cc_chain round 2] PF01326 / COG0574 are shared by PPDK and PEP synthase. The 5 hits' best CDD model
    # is PRK06241 'phosphoenolpyruvate synthase' (~0.96 coverage); the PPDK-specific PRK09279 hits only
    # gene_14758, weakly (50.9 bits, 9 % coverage). So these are PPS-like; PPDK is NOT gene-supported
    # (the draft's mapping of gene_15484 to PPS rxn00147 is consistent). --ppdk stays an untested option.
    "PPDK": (["PRK09279", "COG0574", "PF01326"], "PEP synthase / PPDK family (PF01326/COG0574); best CDD hit PRK06241 = PEP synthase, so PPDK itself is NOT supported"),
}
# negative-evidence checks reported with the gene-evidence table (same DomainAnnotation)
ABSENCE_CHECKS = {
    "pyruvate_kinase": ["cd00288", "PRK05826", "PRK06247", "TIGR01064", "COG0469", "PF00224", "PF02887"],
    "PDH_E1beta": ["PRK09212", "COG0022"],
    "PDH/OGDH_E2": ["COG0508", "PF00198"],
    "acetate_kinase": ["COG0282", "PF00871"],
    "phosphotransacetylase": ["COG0280", "PF01515"],
    "ATP_PEPCK": ["PF01293", "COG1866", "cd00484"],
    "class_I_fumarase": ["PF05681", "PF05683", "COG1951", "COG1838"],
}


def _read_markers(path=ENERGY_MARKERS):
    rows = []
    with open(path) as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    rd = csv.DictReader(lines, delimiter="\t")
    for r in rd:
        rows.append(r)
    return rows


def _domain_index(path=DOMAIN_ANNOTATION):
    """gene_N -> set of domain ids (Pfam versions stripped)."""
    data = json.load(open(path))["data"]
    out = {}
    for _contig, feats in data.items():
        for gid, _s, _e, _d, doms in feats:
            out.setdefault(gid, set()).update(d.split(".")[0] for d in doms)
    return out


def _gkey(g):
    m = re.search(r"(\d+)$", g)
    return int(m.group(1)) if m else 0


def _or(genes):
    genes = sorted(set(genes), key=_gkey)
    if not genes:
        return ""
    return genes[0] if len(genes) == 1 else "(" + " or ".join(genes) + ")"


def load_gene_evidence(energy_markers=ENERGY_MARKERS, domain_annotation=DOMAIN_ANNOTATION,
                       supplement=True):
    """Return {role: {'gpr','genes','source','confidence','note'}} and a list of evidence rows.

    Primary source: energy_markers_Caecom1.tsv (is_positive rows). Secondary (flagged
    'domain_annotation_supplement'): KBase DomainAnnotation 255060/29/1 for roles the marker scan did
    not cover (PEPCK, MDH, D-LDH, fumarase, PPDK). supplement=False gives the strict marker-only mode.
    """
    rows = _read_markers(energy_markers)
    # [review fix] cazyme_gating now relabels the orphan 51/24 kDa rows 'standalone_NuoF/E-like (...)'
    # with is_positive=False (they are NOT Complex I). For the hydrogenosome they are exactly the
    # NuoF/NuoE module of the bifurcating hydrogenase, so accept them here; otherwise the HYD_BIFURC GPR
    # silently disappears (rxn16350_m0 became no_gene_evidence without any error).
    pos = [r for r in rows if str(r.get("is_positive", "")).strip() == "True"
           or (r.get("marker") in ("CI_51kDa_NDUFV1", "CI_24kDa_NDUFV2")
               and str(r.get("classification", "")).startswith("standalone_NuoF/E-like"))]
    ev, table = {}, []
    for role, groups in MARKER_RULES.items():
        parts, genes = [], []
        for grp in groups:
            g = []
            for marker, cls in grp:
                g += [r["gene_id"] for r in pos if r["marker"] == marker and (cls is None or cls in r["classification"])]
            parts.append(_or(g))
            genes += g
        if all(parts):
            gpr = " and ".join(parts) if len(parts) > 1 else parts[0]
            if gpr.startswith("(") and len(parts) == 1:
                gpr = gpr[1:-1]
            ev[role] = {"gpr": gpr, "genes": sorted(set(genes), key=_gkey), "source": "energy_markers_Caecom1.tsv",
                        "confidence": MARKER_CONFIDENCE.get(role, "medium"), "note": ""}
        table.append({"role": role, "source": "energy_markers_Caecom1.tsv", "genes": ";".join(sorted(set(genes), key=_gkey)),
                      "gpr": ev.get(role, {}).get("gpr", ""), "complete": all(parts),
                      "confidence": MARKER_CONFIDENCE.get(role, "")})
    # combine FRD candidates with the anchor-less SDH1/FRD + Fe-S pair
    if "FRD" in ev or "FRD_PAIR" in ev:
        alts = []
        if "FRD" in ev:
            alts.append(ev["FRD"]["gpr"])
        if "FRD_PAIR" in ev:
            alts.append("(" + ev["FRD_PAIR"]["gpr"] + ")")
        genes = sorted(set(ev.get("FRD", {}).get("genes", []) + ev.get("FRD_PAIR", {}).get("genes", [])), key=_gkey)
        ev["FRD"] = {"gpr": " or ".join(alts), "genes": genes, "source": "energy_markers_Caecom1.tsv",
                     "confidence": MARKER_CONFIDENCE["FRD"], "note": "soluble FRD candidates or SDH1/FRD flavoprotein + Fe-S"}
    if supplement and os.path.exists(domain_annotation):
        idx = _domain_index(domain_annotation)
        for role, (doms, desc) in DOMAIN_RULES.items():
            genes = sorted([g for g, d in idx.items() if d & set(doms)], key=_gkey)
            if genes and role not in ev:
                ev[role] = {"gpr": " or ".join(genes), "genes": genes,
                            "source": "domain_annotation_supplement (KBase 255060/29/1)",
                            "confidence": "medium (domain/family hit only)", "note": desc}
            table.append({"role": role, "source": "domain_annotation_supplement (KBase 255060/29/1)",
                          "genes": ";".join(genes), "gpr": " or ".join(genes), "complete": bool(genes),
                          "confidence": "medium (domain/family hit only)" if genes else "absent",
                          "domains_queried": ";".join(doms), "description": desc})
        for name, doms in ABSENCE_CHECKS.items():
            genes = sorted([g for g, d in idx.items() if d & set(doms)], key=_gkey)
            table.append({"role": f"absence_check:{name}", "source": "domain_annotation (KBase 255060/29/1)",
                          "genes": ";".join(genes), "gpr": "", "complete": bool(genes),
                          "confidence": "present" if genes else "no hit (absence supported, not proven)",
                          "domains_queried": ";".join(doms)})
    return ev, table


# ======================================================================================
# reaction construction from the DB with model-formula H+ re-balancing
# ======================================================================================
def _ensure_met(model, cpd, cmp, log=None):
    """Return metabolite cpd_cmp; create it (formula/charge copied from the same cpd in another
    compartment of the model, else from the ModelSEED DB) if missing."""
    mid = f"{cpd}_{cmp}"
    if mid in model.metabolites:
        return model.metabolites.get_by_id(mid)
    src = next((m for m in model.metabolites if bt.base_id(m) == cpd and m.formula), None)
    _, cpds = load_msdb()
    rec = cpds.get(cpd, {})
    if src is not None:
        formula, charge, name, origin = src.formula, src.charge, src.name.rsplit("_", 1)[0], f"copied from {src.id}"
    else:
        formula, charge, name, origin = rec.get("formula", ""), int(float(rec.get("charge") or 0)), rec.get("name", cpd), "ModelSEED DB"
    met = Metabolite(mid, formula=formula, charge=charge, name=f"{name}_{cmp}", compartment=cmp)
    met.notes["added_by"] = "hydrogenosome.py"
    met.notes["formula_origin"] = origin
    model.add_metabolites([met])
    if log is not None:
        log.append({"action": "add_metabolite", "id": mid, "detail": f"formula {formula} ({origin})"})
    return met


def _h_imbalance(rxn):
    """H balance (products - reactants) with the model's formulas; None if a formula is missing."""
    for m in rxn.metabolites:
        if not m.formula or "*" in m.formula:
            return None
    return rxn.check_mass_balance().get("H", 0.0)


def _non_h_imbalance(rxn):
    """Element imbalances other than H and R (ferredoxin R-groups) with the model's formulas."""
    for m in rxn.metabolites:
        if not m.formula or "*" in m.formula:
            return None
    b = rxn.check_mass_balance()
    return {k: v for k, v in b.items() if k not in ("H", "charge", "R") and abs(v) > 1e-9}


def build_db_reaction(model, db_id, rid, cmap, bounds, name=None, log=None):
    """Create (not add) a cobra Reaction from ModelSEED DB stoichiometry.

    cmap: {DB compartment index: model compartment}. The H+ coefficient is re-balanced against the
    MODEL's own formulas (KBase objects use an older protonation, e.g. NADH C21H27 vs DB C21H26) in
    the compartment of DB index 0, and the change is recorded in notes['h_rebalance']."""
    st = {}
    for coef, cpd, idx in db_stoich(db_id):
        met = _ensure_met(model, cpd, cmap[idx], log)
        st[met] = st.get(met, 0.0) + coef
    rec = db_record(db_id)
    r = Reaction(rid, name=name or rec["db_name"], lower_bound=bounds[0], upper_bound=bounds[1])
    r.add_metabolites(st)
    r.notes.update({"ms_reaction": db_id, "compartment_map": {str(k): v for k, v in cmap.items()},
                    "db_reversibility": rec["db_reversibility"], "db_is_obsolete": rec["db_is_obsolete"],
                    "db_ec": rec["db_ec"], "added_by": "hydrogenosome.py"})
    # H+ re-balance against the model's formulas (reaction is not yet in a model; check_mass_balance
    # only needs the metabolite formulas)
    h = _h_imbalance(r)
    if h is not None and abs(h) > 1e-9:
        hp = _ensure_met(model, bt.HPLUS, cmap[0], log)
        r.add_metabolites({hp: -h})
        r.notes["h_rebalance"] = f"H+_{cmap[0]} coefficient changed by {-h:+g} to balance H with the model's formulas"
    else:
        r.notes["h_rebalance"] = "none needed"
    nh = _non_h_imbalance(r)
    r.notes["non_H_imbalance_model_formulas"] = json.dumps(nh) if nh is not None else "formula missing"
    return r


# ======================================================================================
# hydrogenosome reaction set (synthesis.md section 3, Decision (b))
# ======================================================================================
# bounds are given in the DB orientation of the reaction (negative = DB-reverse).
HYDROGENOSOME_SET = [
    # id, DB id, compartment map, bounds, role/gene key, required, comment
    dict(id="rxn05938_m0", db="rxn05938", cmap={0: HYD}, bounds=(-1000, 0), gene="PFOR", ec="1.2.7.1",
         role="pyruvate:ferredoxin oxidoreductase (PFOR)",
         why="DB stores the reductive (pyruvate synthase) direction; only the oxidative direction pyruvate + CoA + 2 Fd(ox) -> acetyl-CoA + CO2 + 2 Fd(red) is allowed. Replaces obsolete rxn35453 (iNlan20)."),
    dict(id="rxn00157_m0", db="rxn00157", cmap={0: HYD}, bounds=(-1000, 0), gene="PFL", ec="2.3.1.54",
         role="pyruvate formate-lyase (PFL), hydrogenosomal",
         why="DB stores acetyl-CoA + formate -> CoA + pyruvate; only pyruvate + CoA -> acetyl-CoA + formate is allowed. Replaces obsolete rxn34258."),
    dict(id="rxn00157_c0", db="rxn00157", cmap={0: CYT}, bounds=(-1000, 0), gene="PFL", ec="2.3.1.54",
         role="pyruvate formate-lyase (PFL), cytosolic copy",
         why="Optional cytosolic copy (synthesis: 'optionally also _c0'; iNlan20 has PFL in c0 and m0). Dual localisation is background knowledge, not verified here."),
    dict(id="rxn05759_m0", db="rxn05759", cmap={0: HYD}, bounds=(0, 1000), gene="HYD_FD", ec="1.12.7.2",
         role="[FeFe]-hydrogenase, ferredoxin -> H2", why="H2-evolving direction only (DB forward)."),
    dict(id="rxn16350_m0", db="rxn16350", cmap={0: HYD}, bounds=(-1000, 0), gene="HYD_BIFURC", ec="1.12.1.4",
         role="electron-bifurcating hydrogenase NADH + 2 Fd(red) -> 2 H2",
         why="DB stores the H2-oxidising direction; only H2 evolution is allowed."),
    dict(id="rxn25164_m0", db="rxn25164", cmap={0: HYD}, bounds=(-1000, 1000), gene="ASCT", ec="2.8.3.18",
         role="acetate:succinate CoA-transferase (ASCT)", why="Reversible (DB '=')."),
    dict(id="rxn00285_m0", db="rxn00285", cmap={0: HYD}, bounds=(-1000, 1000), gene="SCS", ec="6.2.1.5",
         role="succinyl-CoA synthetase (ADP-forming); the ATP-generating step",
         why="Reversible (DB '='). Preferred over rxn31087 (no EC, mixed compartment indices)."),
    dict(id="rxn00159_m0", db="rxn00159", cmap={0: HYD}, bounds=(0, 1000), gene="ME", ec="1.1.1.38/39",
         role="malic enzyme, NAD", why="Decarboxylating direction only (iNlan20 '>')."),
    dict(id="rxn00161_m0", db="rxn00161", cmap={0: HYD}, bounds=(0, 1000), gene="ME", ec="1.1.1.40",
         role="malic enzyme, NADP", why="Decarboxylating direction only (iNlan20 '>')."),
    dict(id="rxn00247_c0", db="rxn00247", cmap={0: CYT}, bounds=(-1000, 1000), gene="PEPCK_ATP", ec="4.1.1.49",
         role="PEP carboxykinase, ATP (as listed in synthesis.md)",
         why="Reversible (DB '='). Gene evidence supports the GTP-type enzyme instead (see rxn00305_c0)."),
    dict(id="rxn00305_c0", db="rxn00305", cmap={0: CYT}, bounds=(-1000, 1000), gene="PEPCK_GTP", ec="4.1.1.32",
         role="PEP carboxykinase, GTP (gene-supported; iNlan20 R_PEPCK_re)",
         why="Added because Caecom1 has 4 GTP-PEPCK genes (cd00819/PF00821) and 0 ATP-PEPCK genes. Energetically equivalent to rxn00247 through NDK."),
    dict(id="rxn00248_c0", db="rxn00248", cmap={0: CYT}, bounds=(-1000, 1000), gene="MDH", ec="1.1.1.37",
         role="malate dehydrogenase, cytosolic", why="Reversible."),
    dict(id="rxn00171_c0", db="rxn00171", cmap={0: CYT}, bounds=(-1000, 1000), gene="ADHE", ec="1.2.1.10",
         role="acetaldehyde dehydrogenase (acylating), ADHE N-terminal domain", why="Reversible (DB '=')."),
    dict(id="rxn00543_c0", db="rxn00543", cmap={0: CYT}, bounds=(-1000, 1000), gene="ADHE", ec="1.1.1.1",
         role="alcohol dehydrogenase, ADHE C-terminal domain", why="Reversible."),
    dict(id="rxn00500_c0", db="rxn00500", cmap={0: CYT}, bounds=(-1000, 1000), gene="DLDH", ec="1.1.1.28",
         role="D-lactate dehydrogenase (NAD)", why="Reversible. D isomer supported by PRK08410 hits."),
    dict(id="rxn30674_m0", db="rxn30674", cmap={0: HYD, 1: HYD}, bounds=(-1000, 1000), gene="FUM", ec="4.2.1.2",
         role="fumarase, hydrogenosomal (already in the draft; = rxn00799)",
         why="Kept as in the draft (rxn00799 not added to avoid a duplicate)."),
    dict(id="rxn00284_m0", db="rxn00284", cmap={0: HYD}, bounds=(-1000, 0), gene="FRD", ec="1.3.1.6",
         role="fumarate reductase PLACEHOLDER (NADH + fumarate -> NAD + succinate)",
         why="No rhodoquinone-coupled ModelSEED ID exists (iNlan20 R-CMPL1h/2h are custom and proton-pumping). Soluble, non-electrogenic NADH:fumarate reductase used as placeholder; fumarate-reducing direction only (DB '<')."),
]
OPTIONAL_SET = {
    "ppdk": dict(id="rxn00151_c0", db="rxn00151", cmap={0: CYT}, bounds=(-1000, 1000), gene="PPDK", ec="2.7.9.1",
                 role="pyruvate,phosphate dikinase (gene-supported extra, not in synthesis.md)",
                 why="5 PPDK genes and no pyruvate kinase gene; the draft maps one PPDK gene (gene_15484) to PPS rxn00147."),
}
# c0<->m0 transport: suffix = compartment of DB index 0 (KBase convention)
HYD_TRANSPORT = [
    dict(id="rxn05488_m0", db="rxn05488", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd00029",
         role="acetate/H+ symport c0<->m0"),
    dict(id="rxn05654_m0", db="rxn05654", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd00036",
         role="succinate/H+ symport c0<->m0"),
    dict(id="rxn05559_m0", db="rxn05559", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd00047",
         role="formate/H+ symport c0<->m0"),
    dict(id="rxn08691_m0", db="rxn08691", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd11640",
         role="H2 diffusion c0<->m0"),
    dict(id="rxn29240_c0", db="rxn29240", cmap={0: CYT, 1: HYD}, bounds=(-1000, 1000), cpd="cpd00002",
         role="ADP/ATP antiport c0<->m0, not H+-coupled (iNlan20 pattern; no proton pump in the hydrogenosome)"),
    dict(id="rxn09121_c0", db="rxn09121", cmap={0: CYT, 1: HYD}, bounds=(-1000, 1000), cpd="cpd00009",
         role="phosphate c0<->m0 (uncoupled; SCS needs Pi in m0)"),
    dict(id="rxn08730_m0", db="rxn08730", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd00067",
         role="H+ diffusion c0<->m0 (hydrogenases consume 2-3 matrix H+ per H2; no proton pump or ATP synthase remains in m0)",
         require_uniport=True),
    dict(id="rxn09739_c0", db="rxn09739", cmap={0: CYT, 1: HYD}, bounds=(-1000, 1000), cpd="cpd00130",
         role="malate/Pi antiport c0<->m0 (only added if the draft has no malate route)"),
    dict(id="pyruvate_c0_m0_check", db="rxn05312", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd00020",
         role="pyruvate c0<->m0: existence check only (the draft has H+-symport/antiport routes)", skip=True),
    dict(id="CO2_c0_m0_check", db="rxn08691", cmap={0: HYD, 1: CYT}, bounds=(-1000, 1000), cpd="cpd00011",
         role="CO2 c0<->m0: existence check only (the draft has diffusion routes)", skip=True),
]
# c0<->e0 transport for products (added only when the draft has none)
EXT_TRANSPORT = [
    dict(id="rxn05319_c0", db="rxn05319", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd00001",
         role="H2O diffusion e0<->c0 (template 'spontaneous'; the draft has none, and fermentation needs 2 H2O per glucose)"),
    dict(id="rxn05559_c0", db="rxn05559", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd00047", role="formate/H+ symport e0<->c0"),
    dict(id="rxn05488_c0", db="rxn05488", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd00029", role="acetate/H+ symport e0<->c0"),
    dict(id="rxn08350_c0", db="rxn08350", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd00221", role="D-lactate/H+ symport e0<->c0"),
    dict(id="rxn08691_c0", db="rxn08691", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd11640", role="H2 diffusion c0<->e0"),
    dict(id="rxn08427_c0", db="rxn08427", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd00363", role="ethanol/H+ symport e0<->c0"),
    dict(id="rxn05654_c0", db="rxn05654", cmap={0: CYT, 1: EXT}, bounds=(-1000, 1000), cpd="cpd00036", role="succinate/H+ symport e0<->c0"),
]
EXCHANGE_CPDS = ["cpd11640", "cpd00047", "cpd00029", "cpd00363", "cpd00221", "cpd00036"]


def _transports_between(model, cpd, c1, c2):
    """Reactions that move cpd between compartments c1 and c2 (any orientation)."""
    out = []
    for r in model.reactions:
        mets = {m.compartment: c for m, c in r.metabolites.items() if bt.base_id(m) == cpd}
        if c1 in mets and c2 in mets and mets[c1] * mets[c2] < 0:
            out.append(r)
    return out


def _set_gpr(rxn, gene_key, evidence):
    e = evidence.get(gene_key) if gene_key else None
    if e and e.get("gpr"):
        rxn.gene_reaction_rule = e["gpr"]
        rxn.notes["gpr_status"] = "gene_evidence"
        rxn.notes["gene_evidence_source"] = e["source"]
        rxn.notes["gene_evidence_confidence"] = e["confidence"]
        return "gene_evidence", e["source"], e["confidence"]
    rxn.gene_reaction_rule = ""
    rxn.notes["gpr_status"] = "no_gene_evidence"
    return "no_gene_evidence", "", ""


def _stoich_signature(rxn):
    return {(bt.base_id(m), m.compartment): round(c, 6) for m, c in rxn.metabolites.items()
            if bt.base_id(m) != bt.HPLUS}


def add_hydrogenosome(model, gene_evidence, include_optional=(), include_cyt_pfl=True, log=None):
    """Add the minimal hydrogenosome set, transport and exchanges to `model` (in place).

    gene_evidence: output of load_gene_evidence()[0] ({role: {'gpr', ...}}).
    include_optional: e.g. ('ppdk',).
    Returns a list of log rows (one per action)."""
    log = [] if log is None else log
    specs = [s for s in HYDROGENOSOME_SET if include_cyt_pfl or s["id"] != "rxn00157_c0"]
    specs += [OPTIONAL_SET[k] for k in include_optional]
    for s in specs:
        rec = db_record(s["db"])
        new = build_db_reaction(model, s["db"], s["id"], s["cmap"], s["bounds"], name=s["role"], log=log)
        row = {"action": "", "id": s["id"], "db_id": s["db"], "role": s["role"], "ec": s.get("ec", ""),
               "db_reversibility": rec["db_reversibility"], "db_is_obsolete": rec["db_is_obsolete"],
               "bounds": str(tuple(s["bounds"])), "direction_rationale": s["why"]}
        if s["id"] in model.reactions:
            old = model.reactions.get_by_id(s["id"])
            same = _stoich_signature(old) == _stoich_signature(new)
            row["action"] = "existing_reaction_updated" if same else "existing_reaction_updated(STOICH_DIFFERS_FROM_DB)"
            row["detail"] = f"old bounds {old.bounds}; old GPR '{old.gene_reaction_rule[:80]}'; non-H stoichiometry {'matches' if same else 'differs from'} DB"
            old.bounds = tuple(s["bounds"])
            st, src, conf = _set_gpr(old, s.get("gene"), gene_evidence)
            old.notes.update({k: v for k, v in new.notes.items() if k not in ("h_rebalance",)})
            old.notes["hydrogenosome_role"] = s["role"]
            rxn = old
        else:
            model.add_reactions([new])
            rxn = model.reactions.get_by_id(s["id"])
            st, src, conf = _set_gpr(rxn, s.get("gene"), gene_evidence)
            rxn.notes["hydrogenosome_role"] = s["role"]
            row["action"] = "added"
            row["detail"] = rxn.notes.get("h_rebalance", "")
        row.update({"gpr_status": st, "gpr": rxn.gene_reaction_rule[:300], "gene_evidence_source": src,
                    "gene_evidence_confidence": conf, "non_H_imbalance": rxn.notes.get("non_H_imbalance_model_formulas", ""),
                    "equation": rxn.build_reaction_string()[:250]})
        log.append(row)
    # transport
    for s in HYD_TRANSPORT + EXT_TRANSPORT:
        cmps = sorted(set(s["cmap"].values()))
        existing = _transports_between(model, s["cpd"], *cmps)
        existing = [r for r in existing if r.id != s["id"] and r.bounds != (0, 0)]
        if s.get("require_uniport"):
            existing = [r for r in existing if len(r.metabolites) == 2]
        row = {"id": s["id"], "db_id": s["db"], "role": s["role"], "bounds": str(tuple(s["bounds"])),
               "gpr_status": "no_gene_evidence", "db_reversibility": db_record(s["db"])["db_reversibility"],
               "db_is_obsolete": db_record(s["db"])["db_is_obsolete"]}
        if s["id"] in model.reactions:
            r = model.reactions.get_by_id(s["id"])
            row.update(action="transport_exists_same_id", detail=f"bounds {r.bounds}", equation=r.build_reaction_string()[:200])
            log.append(row)
            continue
        if existing:
            # the draft already moves this compound between the two compartments: do not duplicate
            row.update(action="not_added_existing_route",
                       detail=";".join(f"{r.id}{r.bounds}" for r in existing)[:300])
            log.append(row)
            continue
        if s.get("skip"):
            row.update(action="MISSING_route_check_only_not_added", detail="no existing route found")
            log.append(row)
            continue
        new = build_db_reaction(model, s["db"], s["id"], s["cmap"], s["bounds"], name=s["role"], log=log)
        new.notes["gpr_status"] = "no_gene_evidence"
        new.notes["hydrogenosome_role"] = s["role"]
        model.add_reactions([new])
        row.update(action="added", detail=new.notes.get("h_rebalance", ""),
                   equation=new.build_reaction_string()[:200])
        log.append(row)
    # exchanges
    for cpd in EXCHANGE_CPDS:
        met = _ensure_met(model, cpd, EXT, log)
        rid = f"EX_{cpd}_{EXT}"
        if rid in model.reactions:
            log.append({"action": "exchange_exists", "id": rid, "role": PRODUCTS.get(cpd, cpd), "gpr_status": "n/a"})
            continue
        ex = model.add_boundary(met, type="exchange", reaction_id=rid, lb=0, ub=1000)
        ex.notes["added_by"] = "hydrogenosome.py"
        log.append({"action": "added_exchange", "id": rid, "role": PRODUCTS.get(cpd, cpd), "gpr_status": "n/a",
                    "bounds": str(ex.bounds), "detail": "secretion only by default (ub 1000); media set uptake"})
    return log


# ======================================================================================
# blocking respiration
# ======================================================================================
RESPIRATORY_TAGS = {"terminal_oxidase", "Q:cytc_reductase(CIII-like)", "NAD(P)H:Q_oxidoreductase",
                    "O2+quinone(other)", "other_Q_reductase"}
EXTRA_BLOCKS = {
    "rxn00154_m0": ("block", "PDH-type pyruvate:NAD oxidoreductase. Caecom1 has no PDH E1beta (PRK09212/COG0022) and no E2 (COG0508/PF00198); the GPR gene_839 is a COG1249 flavoprotein (E3/mercuric-reductase-like) only. Hydrogenosomes use PFOR/PFL; PDH would bypass them and distort the H2/formate split."),
    "rxn34265_c0": ("block", "Cytosolic PFOR copy without GPR; the PFOR gene (gene_10504) is assigned to the hydrogenosomal rxn05938_m0, and ferredoxin has no c0 re-oxidation route."),
    "rxn31087_m0": ("block", "Succinyl-CoA synthetase duplicate (DB rxn31087: no EC, mixed compartment indices); rxn00285_m0 carries the SCS GPR (its gene_6874 is folded into the SCS rule)."),
    "r0576_c0": ("block", "Elementally unbalanced PLP-synthase variant (with the model's formulas: N +1, O -4, H -6): it creates nitrogen and destroys water. The glutamine-dependent PLP synthase rxn05144_c0 (gene_401) remains. Found because the max-ATP pFBA used it (with the NADH/NADPH homoserine-DH pair) as a hidden H2O/H+ source."),
    "rxn00147_m0": ("forbid_reverse", "PEP synthase (EC 2.7.9.2) is irreversible (ModelSEED DB '>'): the reverse would make ATP from AMP using one PEP (two phosphoanhydride bonds from one)."),
    # [review fix] electron-creating draft reactions. Found by the free-ATP / no-carbon test (selftest):
    # with them open the model exported 10 H2 (or 10 formate from CO2) per 10 ATP with NO carbon source,
    # i.e. electrons/H atoms were created; this inflated the sub-optimal FVA ranges (H2 <= 6, formate <= 2
    # per glucose at 50 % max ATP). They cost ATP, so the ATP matrix itself was not affected.
    "FNADH_c0": ("block", "Custom draft reaction NAD(+) [m63_c0, no formula] -> NADH with no electron donor. With U101_c0 (NADP -> Pi + m63) and NAD kinase rxn00077_c0 it makes NADH from ATP alone (electron creation). atp_harness already blocks it in Phch4_2."),
    "rxn38903_c0": ("block", "ChlamyCyc 'NTPase' mis-mapping ATP + H2O -> dGDP + Pi (ATP and dGTP are formula isomers, so it passes the element check). Together with the reversible ribonucleotide reductase r-12-hm_c0 and thioredoxin reductase r-1024_c0 it converts ATP into GDP + reduced thioredoxin -> NADPH, i.e. creates electrons."),
}


def _allowed_dirs(r):
    d = []
    if r.upper_bound > 0:
        d.append(1)
    if r.lower_bound < 0:
        d.append(-1)
    return d


def _atp_synthesis_allowed(r):
    """True if an allowed direction forms ATP (NTP) from ADP + Pi."""
    ntp = sum(c for m, c in r.metabolites.items() if bt.met_class(m) == "NTP")
    return any(ntp * s > 0 for s in _allowed_dirs(r))


def _is_q_biosynthesis(r):
    """Pure quinone producers (e.g. ubiquinol-8 biosynthesis methyltransferase) - not respiratory."""
    qs = [c for m, c in r.metabolites.items() if bt.met_class(m) == "Q" or bt.base_id(m) in bt.ETC_QUINONES]
    others = {bt.met_class(m) for m in r.metabolites} & {"NAD(P)H", "NAD(P)", "cytc", "O2"}
    return qs and all(c > 0 for c in qs) and not others and len(qs) == 1


def block_aerobic_respiration(model, extra=EXTRA_BLOCKS):
    """Block (0,0) mitochondrial and bacterial-type respiration; returns a log with a justification
    per reaction. Biosynthetic O2-dependent reactions are NOT blocked (they cannot carry flux at O2 = 0,
    and gapfilling must see them as O2-dependent)."""
    log = []

    def _block(r, rule, why, mode="block"):
        before = r.bounds
        if mode == "block":
            r.bounds = (0, 0)
        elif mode == "forbid_reverse":
            r.lower_bound = max(r.lower_bound, 0)
        elif mode == "forbid_forward":
            r.upper_bound = min(r.upper_bound, 0)
        r.notes["hydrogenosome_block"] = f"{rule}: {why}"
        log.append({"reaction": r.id, "rule": rule, "mode": mode, "bounds_before": str(before),
                    "bounds_after": str(r.bounds), "gpr": r.gene_reaction_rule[:80],
                    "tags": ";".join(bt.classify_energy_reaction(r)), "justification": why,
                    "equation": r.build_reaction_string(use_metabolite_names=True)[:220]})

    for r in list(model.reactions):
        if r.boundary or r.id.startswith("bio") or r.bounds == (0, 0):
            continue
        tags = set(bt.classify_energy_reaction(r))
        cmps = bt.reaction_compartments(r)
        has_cytc = any(bt.met_class(m) == "cytc" for m in r.metabolites)
        has_q = any(bt.met_class(m) == "Q" or bt.base_id(m) in bt.ETC_QUINONES for m in r.metabolites)
        if "H+-ATPase/ATP_synthase" in tags and "m0" in cmps:
            _block(r, "mito_F1Fo_ATP_synthase",
                   "F-type ATP synthase across the m0 membrane (rxn08173-type). Caecom1: F1 alpha/beta/gamma only, no OSCP, "
                   "F0 a/b are mitochondrially encoded (no organellar genome in hydrogenosomes), and no proton-motive "
                   "source (0/4 Complex I core, no CIII/CIV/AOX genes).")
        elif "H+-ATPase/ATP_synthase" in tags and _atp_synthesis_allowed(r):
            ntp = sum(c for m, c in r.metabolites.items() if bt.met_class(m) == "NTP")
            _block(r, "non_mito_H+_ATPase_synthesis_direction",
                   "Plasma-membrane / vacuolar / Golgi H+-ATPases are hydrolysis-only (P/V-type); ATP synthesis direction forbidden.",
                   mode="forbid_forward" if ntp > 0 else "forbid_reverse")
        elif has_cytc:
            _block(r, "cytochrome_c",
                   "Uses cytochrome c; Caecom1 has no cytochrome c, no Complex III and no Complex IV genes (energy_markers).")
        elif has_q and not _is_q_biosynthesis(r) and (tags & RESPIRATORY_TAGS or has_q):
            where = "bacterial-type cytosolic quinone reaction (Fungi template domain 'Bacteria')" if cmps <= {"c0"} \
                else "mitochondrial respiratory quinone reaction"
            _block(r, "respiratory_quinone_pool",
                   f"{where}. No quinol oxidase in Caecom1 (no CIII/CIV/AOX genes), 0/4 Complex I core subunits; "
                   "the hydrogenosomal fumarate reductase is represented by the NADH:fumarate reductase placeholder rxn00284_m0 "
                   "(iNlan20's rhodoquinone complexes are custom and proton-pumping).")
    for rid, (mode, why) in (extra or {}).items():
        if rid in model.reactions:
            _block(model.reactions.get_by_id(rid), "justified_non_respiratory", why, mode=mode)
        else:
            log.append({"reaction": rid, "rule": "justified_non_respiratory", "mode": "absent_in_model",
                        "justification": why})
    return log


# ======================================================================================
# biomass variants
# ======================================================================================
STEROLS = {"cpd01170": "ergosterol", "cpd01188": "lanosterol", "cpd02755": "fecosterol",
           "cpd03221": "zymosterol", "cpd14514": "episterol"}


O2_DEPENDENT_COFACTORS = {"cpd15560": "ubiquinone-8"}


def make_biomass_variants(model, base="bio1", log=None, drop_o2_cofactors=True):
    """Add two biomass reactions next to `base` (which is kept unchanged):

    bio1_nosterol    variant (i): the five sterols removed (no replacement).
    bio1_ergosterol  variant (ii): the five sterols replaced by ergosterol at their summed molar
                     coefficient (the four intermediates need O2-dependent squalene epoxidase /
                     C-4 demethylation and cannot be supplied); ergosterol is taken up from the medium
                     (EX_cpd01170_e0 + transport rxn09646_c0; rxn09684 AUS1 is obsolete). Ergosterol is NOT part of the
                     measured malt-extract profile - it must be supplemented (e.g. as in anaerobic yeast media).
    drop_o2_cofactors: also remove ubiquinone-8 (cpd15560, generic cofactor coefficient 0.0049) from
                     BOTH variants: its biosynthesis needs O2-dependent hydroxylations and it has no role
                     without a respiratory chain; with quinone and O2 reactions blacklisted it is the
                     only remaining non-producible bio1 component after a full-template extension.
    Returns log rows."""
    log = [] if log is None else log
    b = model.reactions.get_by_id(base)
    ster = {m: c for m, c in b.metabolites.items() if bt.base_id(m) in STEROLS}
    o2c = {m: c for m, c in b.metabolites.items() if bt.base_id(m) in O2_DEPENDENT_COFACTORS} if drop_o2_cofactors else {}
    v1 = b.copy()
    v1.id, v1.name = f"{base}_nosterol", f"{b.name} - sterols removed (anaerobic variant i)"
    v1.add_metabolites({m: -c for m, c in list(ster.items()) + list(o2c.items())})
    v1.notes["biomass_variant"] = "i: sterols removed" + (" + ubiquinone-8 removed" if o2c else "")
    v2 = b.copy()
    v2.id, v2.name = f"{base}_ergosterol", f"{b.name} - sterol pool as ergosterol uptake (anaerobic variant ii)"
    v2.add_metabolites({m: -c for m, c in list(ster.items()) + list(o2c.items())})
    erg = _ensure_met(model, "cpd01170", CYT, log)
    v2.add_metabolites({erg: sum(ster.values())})
    v2.notes["biomass_variant"] = "ii: 5 sterols -> ergosterol (summed molar coefficient), taken up" + (" + ubiquinone-8 removed" if o2c else "")
    for v in (v1, v2):
        v.bounds = (0, 1000)
        if v.id in model.reactions:
            model.remove_reactions([v.id])
        model.add_reactions([v])
    o2txt = ("; ubiquinone-8 removed: " + ", ".join(f"{m.id} {c:g}" for m, c in o2c.items())) if o2c else ""
    log.append({"action": "biomass_variant", "id": v1.id, "detail": "sterols removed: " + ", ".join(f"{m.id} {c:g}" for m, c in ster.items()) + o2txt})
    log.append({"action": "biomass_variant", "id": v2.id,
                "detail": f"ergosterol coefficient {sum(ster.values()):g} (sum of {len(ster)} sterols)" + o2txt})
    # ergosterol uptake route
    erg_e = _ensure_met(model, "cpd01170", EXT, log)
    if f"EX_cpd01170_{EXT}" not in model.reactions:
        ex = model.add_boundary(erg_e, type="exchange", reaction_id=f"EX_cpd01170_{EXT}", lb=0, ub=1000)
        log.append({"action": "added_exchange", "id": ex.id, "detail": "ergosterol (closed for uptake unless the medium opens it)"})
    if not _transports_between(model, "cpd01170", CYT, EXT):
        # rxn09684 (AUS1 permease) is is_obsolete=1 in the DB; its linked, non-obsolete rxn09646 has the
        # same stoichiometry (Ergosterol[1] <=> Ergosterol[0]) and is used with [0]=c0, [1]=e0.
        t = build_db_reaction(model, "rxn09646", "rxn09646_c0", {0: CYT, 1: EXT}, (-1000, 1000),
                              name="ergosterol uptake (rxn09646 = non-obsolete link of AUS1 rxn09684; ATP cost of AUS1/PDR11 not represented)", log=log)
        t.notes["gpr_status"] = "no_gene_evidence"
        model.add_reactions([t])
        log.append({"action": "added_transport", "id": t.id, "detail": t.build_reaction_string()})
    return log


# ======================================================================================
# analysis helpers
# ======================================================================================
def product_exchanges(model):
    out = {}
    for cpd, name in PRODUCTS.items():
        rid = f"EX_{cpd}_{EXT}"
        if rid in model.reactions:
            out[name] = rid
    return out


def product_profile(model, carbon="cpd00027", aerobic=False, kos=(), fractions=(1.0, 0.5), extra_media=None):
    """Max ATP (CFCMM ATP-test convention via biot_model_tools) then pFBA product fluxes and FVA
    ranges of the product exchanges at the given fractions of max ATP. Returns (summary, rows)."""
    rows = []
    res = bt.atp_yield(model, carbon, aerobic, kos=kos, extra_media=extra_media)
    summ = {"carbon": carbon, "aerobic": aerobic, "kos": ";".join(kos), "ATP_per_carbon": res.get("yield_"),
            "status": res.get("status"), "C_balance": res.get("C_balance")}
    if res.get("status") not in ("optimal", "substrate_not_catabolized", "partial_uptake"):
        return summ, rows
    fl = res.get("_fluxes")
    pex = product_exchanges(model)
    for name, rid in pex.items():
        summ[f"pFBA_{name}"] = round(float(fl[rid]), 4) if fl is not None else None
    with model:
        atp_rxn, sign, _ = bt._setup_atp_problem(model, carbon, aerobic, 1.0, kos, extra_media)
        for frac in fractions:
            fva = cobra.flux_analysis.flux_variability_analysis(model, list(pex.values()), fraction_of_optimum=frac)
            for name, rid in pex.items():
                rows.append({"carbon": carbon, "aerobic": aerobic, "kos": ";".join(kos), "fraction_of_max_ATP": frac,
                             "product": name, "exchange": rid, "pFBA_at_max": summ.get(f"pFBA_{name}"),
                             "FVA_min": round(float(fva.loc[rid, "minimum"]), 4),
                             "FVA_max": round(float(fva.loc[rid, "maximum"]), 4)})
    return summ, rows


def reaction_table(model, ids):
    rows = []
    for rid in ids:
        if rid not in model.reactions:
            continue
        r = model.reactions.get_by_id(rid)
        rows.append({"id": r.id, "name": r.name, "bounds": str(r.bounds), "gpr": r.gene_reaction_rule,
                     "gpr_status": r.notes.get("gpr_status", ""), "ms_reaction": r.notes.get("ms_reaction", ""),
                     "h_rebalance": r.notes.get("h_rebalance", ""), "equation": r.build_reaction_string()})
    return rows
