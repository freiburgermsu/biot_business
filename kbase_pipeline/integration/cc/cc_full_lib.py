"""cc_full_lib.py - library for the C. churrovis (Caecom1) full-gene integration chain (cc_full.py).

Builds on the round-2 code WITHOUT editing it (atp_harness/biot_model_tools.py, hydrogenosome_cc/scripts,
extracellular_gapfill_pc/scripts are imported and wrapped):

  load_trackA_draft            Track A v2 full-gene FBAModel JSON (no KBase call) -> cobra (bt.load_kbase_model path)
  enforce_db_directions        C1: ModelSEED-DB direction enforcement on EVERY reaction, with DB_DIRECTION_WHITELIST
  apply_oxidant_rule           C1: O2 / H2O2 / superoxide chemistry irreversible in the oxidant-consuming direction
                               (custom ids and DB '='/'?' reactions are not covered by the DB layer)
  oxidant_creation_test        C1 acceptance: max production of O2 and H2O2 (temporary demand, every compartment)
                               with O2/H2O2/superoxide exchange closed in both directions
  redox_report_full            bt.redox_creation_report + reduced-ferredoxin drains (every compartment)
  hydrogenosome_gprs           C3: per-reaction GPRs from hydrogenosome_gpr_evidence_Caecom1.tsv + KOfam + Pfam
  etc_kofam_report             C3: KOfam evidence of every CI/CIII/CIV/F1Fo/quinone/cyt-c reaction's GPR genes
  vitamin_gene_additions       V1: KOfam biosynthesis genes -> missing Fungi-template reactions added with GPRs
  add_cazyme_layer_full        X1: full_annotation/dbcan mechanism GPRs, cellulosome-aware, truncated models flagged
  make_biomass_variants_2x2    C2: sterol {none, ergosterol uptake} x heme {none, hemin(heme) uptake}
READ-ONLY with respect to KBase (nothing is fetched here; cached public objects only).
"""
import os
import re
import csv
import sys
import json
import gzip
import copy

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))          # .../kbase_pipeline
for p in (os.path.join(PIPE, "atp_harness"), os.path.join(PIPE, "hydrogenosome_cc", "scripts"),
          os.path.join(PIPE, "extracellular_gapfill_pc", "scripts")):
    if p not in sys.path:
        sys.path.insert(0, p)

import cobra  # noqa: E402
from cobra import Reaction, Metabolite  # noqa: E402
import pandas as pd  # noqa: E402
import biot_model_tools as bt  # noqa: E402
import hydrogenosome as hy  # noqa: E402
import cc_audits as ca  # noqa: E402
import cc_gapfill as cg  # noqa: E402

FA = os.path.join(PIPE, "full_annotation")
TRACKA_CC = os.path.join(PIPE, "trackA_v2", "results", "full", "Caecom1_full.fbamodel.json")
HYD_EVIDENCE = os.path.join(PIPE, "trackB_v2", "results", "hydrogenosome_gpr_evidence_Caecom1.tsv")
GENE_KO = os.path.join(FA, "pfam_kofam", "results", "gene_ko_Caecom1.tsv")
KOFAM_HITS = os.path.join(FA, "pfam_kofam", "results", "kofam_hits_Caecom1.tsv.gz")
GENE_PFAM = os.path.join(FA, "pfam_kofam", "results", "gene_pfam_Caecom1.tsv")
KO_LIST = os.path.join(FA, "pfam_kofam", "intermediate", "ko_list_2025-11-03.tsv")
MECH_GPRS = os.path.join(FA, "dbcan", "reaction_mechanism_gprs_Caecom1.tsv")
MECH_GENES = os.path.join(FA, "dbcan", "reaction_mechanism_genes_Caecom1.tsv")
GAINED = os.path.join(FA, "dbcan", "gained_genes_detail.tsv")
MEDIA_DIR = os.path.join(PIPE, "media", "out")

O2, H2O2, SUPEROX, H2O, HPLUS = "cpd00007", "cpd00025", "cpd00532", "cpd00001", "cpd00067"
FD_RED, FD_OX = "cpd11620", "cpd11621"     # ModelSEED: Reducedferredoxin / Oxidizedferredoxin


def gkey(g):
    m = re.search(r"(\d+)$", g)
    return int(m.group(1)) if m else 0


def gpr_or(genes):
    genes = sorted(set(genes), key=gkey)
    if not genes:
        return ""
    return genes[0] if len(genes) == 1 else "(" + " or ".join(genes) + ")"


def note(r, key, text):
    old = r.notes.get(key, "")
    r.notes[key] = (old + " | " if old else "") + text


# ======================================================================================
# s0 loading
# ======================================================================================
def load_trackA_draft(path=TRACKA_CC, label="Caecom1_full"):
    """Track A v2 full-gene draft (KBaseFBA.FBAModel data, no 'info') -> cobra.Model through the SAME
    bt.load_kbase_model post-processing (id shortening, kbase_id / kbase_direction notes, solver-safe ids,
    sort=True). bt.fetch_kbase_object is replaced for the duration of the call only (no KBase access)."""
    d = json.load(open(path))
    data = d.get("data", d) if "modelreactions" not in d else d
    info = [0, label, "KBaseFBA.FBAModel-local", "", 1, "local", 0, "trackA_v2_full", "", 0, {}]
    orig = bt.fetch_kbase_object
    bt.fetch_kbase_object = lambda *a, **k: {"info": info, "data": copy.deepcopy(data)}
    try:
        m = bt.load_kbase_model(f"trackA_v2_full/{label}", sort=True)
    finally:
        bt.fetch_kbase_object = orig
    m.id = label
    m.notes["source"] = os.path.relpath(path, PIPE)
    m.notes["genome_ref"] = data.get("genome_ref", "")
    return m, data


def drop_orphan_metabolites(model):
    orph = sorted([x for x in model.metabolites if len(x.reactions) == 0], key=lambda x: x.id)
    model.remove_metabolites(orph)
    return len(orph)


# ======================================================================================
# C1: global ModelSEED-DB direction enforcement with an explicit whitelist
# ======================================================================================
# moved to atp_harness/biot_model_tools.py (integration round, verifier fix F1/F3: shared by the Pc and Cc chains);
# same entries, same justifications.
DB_DIRECTION_WHITELIST = bt.DB_DIRECTION_WHITELIST


def _orient_h2o_tolerant(rxn):
    """+1 / -1 / 0: orientation of a model reaction vs its DB stoichiometry ignoring H+ AND H2O (same compartment
    index convention as cc_gapfill._orientation_vs_db: index 0 = c0 if present else the first compartment). Used only
    when cc_gapfill.db_direction cannot resolve the orientation because the model and DB differ in H2O
    (e.g. rxn30701 HMG-CoA synthase, rxn34008 sulfite reductase; adversarial verification 2026-11-13)."""
    base = rxn.id.rsplit("_", 1)[0]
    try:
        st = hy.db_stoich(base)
    except Exception:
        return 0
    cmps = sorted({m.compartment for m in rxn.metabolites})
    primary = "c0" if "c0" in cmps else cmps[0]
    idx_map = {0: primary}
    for i, c in enumerate([c for c in cmps if c != primary], start=1):
        idx_map[i] = c
    mk = {}
    for m, c in rxn.metabolites.items():
        if bt.base_id(m) in (HPLUS, H2O):
            continue
        mk[m.id] = mk.get(m.id, 0) + c
    dk = {}
    for coef, cpd, idx in st:
        if cpd in (HPLUS, H2O):
            continue
        if idx not in idx_map:
            return 0
        k = f"{cpd}_{idx_map[idx]}"
        dk[k] = dk.get(k, 0) + coef
    if not mk or set(mk) != set(dk):
        return 0
    votes = {1 if (mk[k] > 0) == (dk[k] > 0) else -1 for k in mk}
    return votes.pop() if len(votes) == 1 else 0


def db_direction(rxn):
    """'>' / '<' / '=' / '' in the MODEL orientation (cc_gapfill.db_direction: DB reversibility + orientation), with an
    H2O-tolerant orientation fallback when the exact-stoichiometry match fails (C1 must be GLOBAL)."""
    try:
        d = cg.db_direction(rxn)
    except Exception:
        d = ""
    if d:
        return d
    rec = hy.load_msdb()[0].get(rxn.id.rsplit("_", 1)[0])
    if not rec or rec.get("reversibility") not in (">", "<"):
        return d
    o = _orient_h2o_tolerant(rxn)
    if o == 0:
        return ""
    return rec["reversibility"] if o == 1 else {">": "<", "<": ">"}[rec["reversibility"]]


# ======================================================================================
# direction corrections for condensations the round-2 hydrolysis rule mis-oriented (adversarial verification)
# ======================================================================================
# moved to atp_harness/biot_model_tools.py (shared by the Pc and Cc chains; see bt.DIRECTION_CORRECTIONS).
DIRECTION_CORRECTIONS = bt.DIRECTION_CORRECTIONS


def correction_direction(r):
    """+1/-1 = the direction (stored orientation) in which a DIRECTION_CORRECTIONS reaction produces its product, else None."""
    b = r.id.rsplit("_", 1)[0]
    if b not in DIRECTION_CORRECTIONS or r.boundary:
        return None
    prod = DIRECTION_CORRECTIONS[b][0]
    c = sum(co for m, co in r.metabolites.items() if bt.base_id(m) == prod or m.id.rsplit("_", 1)[0] == prod)
    if abs(c) < 1e-12:
        return None
    return 1 if c > 0 else -1


def apply_direction_corrections(model, stage, only_ids=None):
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if only_ids is not None and r.id not in only_ids:
            continue
        s = correction_direction(r)
        if s is None:
            continue
        before = tuple(r.bounds)
        if before == (0, 0):
            continue
        nb = (0.0, 1000.0) if s > 0 else (-1000.0, 0.0)
        if nb != before:
            r.bounds = nb
            note(r, "cc_full", f"{stage}: direction correction {before}->{nb} (verification)")
        b = r.id.rsplit("_", 1)[0]
        rows.append({"stage": stage, "reaction": r.id, "db_direction_model_orientation": db_direction(r),
                     "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "action": "direction_corrected" if nb != before else "already_correct",
                     "justification": DIRECTION_CORRECTIONS[b][1], "gpr": r.gene_reaction_rule[:120],
                     "name": (r.name or "")[:70], "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


def enforce_db_directions(model, stage, whitelist=DB_DIRECTION_WHITELIST, only_ids=None):
    """Restrict every reaction to its ModelSEED-DB direction ('>'/'<', orientation-checked) unless its base id is
    whitelisted. A reaction that an earlier layer had restricted to the DB-forbidden direction only is set to the
    DB direction (flagged 'conflict_db_overrides'). Returns log rows (one per reaction that allowed a DB-forbidden
    direction)."""
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id.startswith("bio") or (only_ids is not None and r.id not in only_ids):
            continue
        base = r.id.rsplit("_", 1)[0]
        if not base.startswith("rxn"):
            continue
        d = db_direction(r)
        if d not in (">", "<"):
            continue
        forbidden_open = (r.lower_bound < 0) if d == ">" else (r.upper_bound > 0)
        if not forbidden_open:
            continue
        before = tuple(r.bounds)
        row = {"stage": stage, "reaction": r.id, "db_direction_model_orientation": d, "bounds_before": str(before),
               "gpr": r.gene_reaction_rule[:120], "name": (r.name or "")[:70],
               "equation": r.build_reaction_string(use_metabolite_names=True)[:200]}
        if base in whitelist:
            row.update(action="whitelisted_kept", bounds_after=str(before), justification=whitelist[base])
            rows.append(row)
            continue
        if d == ">":
            nb = (max(r.lower_bound, 0.0), r.upper_bound)
            if nb[1] <= 0:
                nb, act = (0.0, 1000.0), "conflict_db_overrides(earlier layer allowed only the DB-forbidden direction)"
            else:
                act = "restricted_to_db_direction"
        else:
            nb = (r.lower_bound, min(r.upper_bound, 0.0))
            if nb[0] >= 0:
                nb, act = (-1000.0, 0.0), "conflict_db_overrides(earlier layer allowed only the DB-forbidden direction)"
            else:
                act = "restricted_to_db_direction"
        r.bounds = nb
        note(r, "cc_full", f"{stage}: DB direction '{d}' enforced {before}->{nb}")
        row.update(action=act, bounds_after=str(nb))
        rows.append(row)
    # verification fix: the DIRECTION_CORRECTIONS run wherever the DB layer runs (s1, s3, s4, s6, gapfill integration)
    rows += [x for x in apply_direction_corrections(model, stage, only_ids=only_ids) if x["action"] == "direction_corrected"]
    return rows


def db_violations(model, whitelist=DB_DIRECTION_WHITELIST):
    """Reactions (open) whose bounds allow a DB-forbidden direction, excluding the whitelist."""
    out = []
    for r in model.reactions:
        if r.boundary or r.id.startswith("bio") or r.bounds == (0, 0):
            continue
        base = r.id.rsplit("_", 1)[0]
        if not base.startswith("rxn") or base in whitelist:
            continue
        d = db_direction(r)
        if (d == ">" and r.lower_bound < 0) or (d == "<" and r.upper_bound > 0):
            out.append(r.id)
    return sorted(out)


# ======================================================================================
# C1: oxidant (O2 / H2O2 / superoxide) irreversibility rule
# ======================================================================================
OXIDANTS = (O2, H2O2, SUPEROX)


def oxidant_direction(r):
    """Delegates to atp_harness biot_model_tools.oxidant_direction (moved there unchanged in the integration round so the
    Pc chain applies the same rule; verifier fix F2): catalase/SOD O2-producing; O2 present -> O2-consuming;
    H2O2/O2- without O2 -> peroxide/superoxide-consuming."""
    return bt.oxidant_direction(r)


def apply_oxidant_rule(model, stage, only_ids=None):
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id.startswith("bio") or (only_ids is not None and r.id not in only_ids):
            continue
        s = oxidant_direction(r)
        if s is None:
            continue
        before = tuple(r.bounds)
        nb = (max(r.lower_bound, 0.0), r.upper_bound) if s > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
        action = "already_oxidant_consuming" if nb == before else "restricted_oxidant_consuming"
        if nb != before and nb[0] >= nb[1]:
            nb = (0.0, 1000.0) if s > 0 else (-1000.0, 0.0)
            action = "conflict_oxidant_rule_overrides(earlier layer allowed only the oxidant-forming direction)"
        if nb != before:
            r.bounds = nb
            note(r, "cc_full", f"{stage}: oxidant rule {before}->{nb}")
        rows.append({"stage": stage, "reaction": r.id, "allowed_sign": s, "bounds_before": str(before),
                     "bounds_after": str(r.bounds), "action": action, "db_direction": db_direction(r),
                     "gpr": r.gene_reaction_rule[:100], "name": (r.name or "")[:70],
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


# ======================================================================================
# s1: electron-creating mis-mappings and nucleotide-polymer token reactions
# ======================================================================================
MISMAPPED = {
    # model base id: justification
    "r__DASH__14__DASH__hm": "custom ribonucleotide-reductase reaction 'TPP + reduced thioredoxin <=> H2O + dTDP + oxidised "
                             "thioredoxin' (kbase id r-14-hm) written on cpd00056, which is THIAMIN DIPHOSPHATE in ModelSEED, "
                             "not ribothymidine diphosphate (a non-physiological RNR substrate anyway). Run backwards it makes "
                             "thiamin diphosphate from dTDP: the only 'de novo thiamin' route of the model (found by the s9 "
                             "vitamin route check: thiamin closed, ThDP demand served through it).",
}


def block_mismapped(model, stage):
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        b = r.id.rsplit("_", 1)[0]
        if b in MISMAPPED and r.bounds != (0, 0):
            rows.append({"stage": stage, "reaction": r.id, "bounds_before": str(r.bounds), "bounds_after": "(0, 0)",
                         "action": "blocked", "justification": MISMAPPED[b],
                         "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
            r.bounds = (0.0, 0.0)
            note(r, "cc_full", f"{stage}: blocked (namespace mis-mapping)")
    return rows


def block_electron_creating(model, stage):
    """Block every compartment copy of cc_gapfill.ELECTRON_CREATING (rxn38902 / rxn38903: ChlamyCyc NTPase
    mis-mappings that swap the formula isomers ADP/dGDP and ATP/dGTP; with ribonucleotide reductase and thioredoxin
    reductase they turn ATP into NADPH, i.e. create electrons; round-1 review, atp_harness README)."""
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        b = r.id.rsplit("_", 1)[0]
        if b in cg.ELECTRON_CREATING and r.bounds != (0, 0):
            rows.append({"stage": stage, "reaction": r.id, "bounds_before": str(r.bounds), "bounds_after": "(0, 0)",
                         "action": "blocked", "justification": cg.ELECTRON_CREATING[b],
                         "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
            r.bounds = (0.0, 0.0)
            note(r, "cc_full", f"{stage}: blocked (electron-creating mis-mapping)")
    return rows


def polymer_token_direction(r):
    """+1/-1 = the NTP-consuming direction of a single-compartment 'NTP <=> PPi + polymer-token' reaction (RNA/DNA
    pseudo-polymer with an R group or no formula), else None."""
    if r.boundary or len({m.compartment for m in r.metabolites}) != 1 or len(r.metabolites) != 3:
        return None
    ntp = [(m, c) for m, c in r.metabolites.items() if bt.met_class(m) == "NTP" or bt.base_id(m) in
           ("cpd00115", "cpd00241", "cpd00356", "cpd00357")]
    ppi = [(m, c) for m, c in r.metabolites.items() if bt.base_id(m) == "cpd00012"]
    tok = [(m, c) for m, c in r.metabolites.items() if (not m.formula) or "R" in re.sub(r"Rb|Ru|Rh|Re|Ra|Rn", "", m.formula)]
    if len(ntp) != 1 or len(ppi) != 1 or len(tok) != 1:
        return None
    (_, cn), (_, cp), (_, ct) = ntp[0], ppi[0], tok[0]
    if cp * cn >= 0 or ct * cn >= 0:
        return None
    return 1 if cn < 0 else -1


def apply_polymer_token_rule(model, stage):
    """Nucleic-acid polymer token reactions (NTP -> PPi + RNA/DNA unit) run in the polymerisation direction only:
    polymerisation is pulled by PPi hydrolysis and pyrophosphorolysis is not a physiological NTP source; with both
    directions open, two such tokens interconvert nucleotides (e.g. ATP -> RNA -> GTP) without any purine chemistry
    (element-unbalanced: the token carries an R group)."""
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        s = polymer_token_direction(r)
        if s is None:
            continue
        before = tuple(r.bounds)
        nb = (max(r.lower_bound, 0.0), r.upper_bound) if s > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
        if nb != before:
            r.bounds = nb
            note(r, "cc_full", f"{stage}: polymer-token rule {before}->{nb}")
        rows.append({"stage": stage, "reaction": r.id, "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "action": "restricted_polymerisation" if nb != before else "already_polymerisation",
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


def db_uniports(cpd):
    """Non-obsolete ModelSEED reactions whose stoichiometry is exactly cpd[0] <=> cpd[1]."""
    rxn_db, _ = hy.load_msdb()
    out = []
    for rid, rec in rxn_db.items():
        if rec.get("is_obsolete") != "0":
            continue
        st = rec.get("stoichiometry", "")
        if st.count(";") != 1 or cpd not in st:
            continue
        try:
            terms = hy.db_stoich(rid)
        except Exception:
            continue
        if sorted((c, i, co) for co, c, i in terms) in ([(cpd, 0, -1.0), (cpd, 1, 1.0)], [(cpd, 0, 1.0), (cpd, 1, -1.0)]):
            out.append(rid)
    return sorted(out)


def ensure_diffusion(model, cpd, c_in="m0", c_out="c0", stage="s3", why=""):
    """Add a passive c_in<->c_out uniport for cpd (ModelSEED uniport id) when the model has none."""
    if hy._transports_between(model, cpd, c_in, c_out):
        return {"stage": stage, "cpd": cpd, "action": "route_exists",
                "detail": ";".join(r.id for r in hy._transports_between(model, cpd, c_in, c_out))}
    ids = db_uniports(cpd)
    if not ids:
        return {"stage": stage, "cpd": cpd, "action": "no_db_uniport_found"}
    rid = f"{ids[0]}_{c_in}"
    t = hy.build_db_reaction(model, ids[0], rid, {0: c_in, 1: c_out}, (-1000.0, 1000.0),
                             name=f"{cpd} diffusion {c_in}<->{c_out}")
    t.notes.update({"gpr_status": "no_gene_evidence(passive diffusion)", "cc_full": f"{stage}: {why}"})
    model.add_reactions([t])
    return {"stage": stage, "cpd": cpd, "action": "added", "reaction": rid, "db_candidates": ";".join(ids),
            "equation": t.build_reaction_string(use_metabolite_names=True), "justification": why}


# ======================================================================================
# biotin-dependent carboxylases: ATP-consuming (carboxylating) direction only
# ======================================================================================
def carboxylase_direction(r):
    """Delegates to atp_harness biot_model_tools.carboxylase_direction (moved there in integration round 2 and extended from
    HCO3- to CO2 as the carbon donor; the Caecom1 rxn00250 case that found this rule is unchanged)."""
    return bt.carboxylase_direction(r)


def apply_hydrolysis_rule(model, stage, only_ids=None):
    """Integration round 2: the guarded restore_directions hydrolysis rule (bt.hydrolysis_rule_direction, Caecom1 KOfam
    gene ECs) on reactions that did not pass through restore_directions (integrated gapfill reactions)."""
    ge = bt.load_kofam_gene_ec(GENE_KO)
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if only_ids is not None and r.id not in only_ids:
            continue
        sgn = bt.hydrolysis_rule_direction(r, gene_ec=ge)
        if sgn is None or r.bounds == (0, 0):
            continue
        before = tuple(r.bounds)
        nb = (max(r.lower_bound, 0.0), r.upper_bound) if sgn > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
        if nb[0] >= nb[1]:
            nb = (0.0, 1000.0) if sgn > 0 else (-1000.0, 0.0)
        if nb != before:
            r.bounds = nb
            note(r, "cc_full", f"{stage}: guarded hydrolysis rule {before}->{nb}")
        rows.append({"stage": stage, "reaction": r.id, "rule": "guarded hydrolysis rule", "bounds_before": str(before),
                     "bounds_after": str(r.bounds), "action": "restricted" if nb != before else "already_hydrolysis",
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


def apply_carboxylase_rule(model, stage, only_ids=None):
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if only_ids is not None and r.id not in only_ids:
            continue
        sgn = carboxylase_direction(r)
        if sgn is None:
            continue
        before = tuple(r.bounds)
        nb = (max(r.lower_bound, 0.0), r.upper_bound) if sgn > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
        if nb != before:
            r.bounds = nb
            note(r, "cc_full", f"{stage}: carboxylase rule {before}->{nb}")
        rows.append({"stage": stage, "reaction": r.id, "rule": "biotin-carboxylase ATP-consuming direction",
                     "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "action": "restricted" if nb != before else "already_carboxylating",
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows


def restrict_gapfill_pool(gf):
    """Apply the oxidant, carboxylase, polymer-token and DIRECTION_CORRECTIONS direction rules to the CANDIDATE reactions of an MSGapfill
    object (bounds and penalties), so the gapfill cannot add them in a forbidden direction. Returns log rows."""
    pkg = gf.gfpkgmgr.getpkg("GapfillingPkg")
    rows = []
    for rid in sorted(pkg.base_gapfilling_penalties):
        pen = pkg.base_gapfilling_penalties[rid]
        if not pen.get("added") or rid not in gf.gfmodel.reactions:
            continue
        r = gf.gfmodel.reactions.get_by_id(rid)
        for rule, fn in (("oxidant", oxidant_direction), ("carboxylase", carboxylase_direction),
                         ("polymer_token", polymer_token_direction), ("direction_correction", correction_direction),
                         # integration round 2: guarded hydrolysis rule (bt.hydrolysis_rule_direction), as on the draft
                         ("hydrolysis(guarded)", bt.hydrolysis_rule_direction)):
            sgn = fn(r)
            if sgn is None:
                continue
            if sgn > 0 and "reverse" in pen:
                r.lower_bound = 0
                del pen["reverse"]
                rows.append({"reaction": rid, "rule": rule, "removed": "reverse"})
            elif sgn < 0 and "forward" in pen:
                r.upper_bound = 0
                del pen["forward"]
                rows.append({"reaction": rid, "rule": rule, "removed": "forward"})
    pkg.compute_gapfilling_penalties()
    pkg.build_gapfilling_objective_function()
    return rows


# ======================================================================================
# media helpers
# ======================================================================================
def load_media_bounds(name):
    d = json.load(open(os.path.join(MEDIA_DIR, f"{name}.json")))
    return {c: (v["ex_lb"], v["ex_ub"]) for c, v in d.items()}


def apply_growth_media(m, media):
    """= build_cc_model.apply_growth_media (EX_ uptake closed, medium applied, SK_/DM_ closed, biomass sink open)."""
    for r in m.boundary:
        if r.id.startswith("EX_"):
            r.bounds = (0, 1000)
        elif r.id.startswith(("SK_", "DM_")):
            r.bounds = (0, 0)
    missing = []
    for cpd, (lb, ub) in sorted(media.items()):
        rid = f"EX_{cpd}_e0"
        if rid in m.reactions:
            m.reactions.get_by_id(rid).bounds = (lb, ub)
        else:
            missing.append(cpd)
    if "SK_cpd11416_c0" in m.reactions:
        m.reactions.get_by_id("SK_cpd11416_c0").bounds = (0, 1000)
    return missing


def growth(model, medium, target):
    with model:
        apply_growth_media(model, medium)
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        v = model.slim_optimize(error_value=float("nan"))
    return 0.0 if v != v else round(float(v), 9)


# ======================================================================================
# C1 acceptance: O2 / H2O2 creation test
# ======================================================================================
def _close_oxidant_exchanges(model):
    for x in OXIDANTS:
        rid = f"EX_{x}_e0"
        if rid in model.reactions:
            model.reactions.get_by_id(rid).bounds = (0.0, 0.0)


def oxidant_creation_test(model, media_sets, route=True, tol=1e-7):
    """For every medium in media_sets ({label: bounds dict or 'ALL_OPEN'}), O2/H2O2/superoxide exchange closed in
    BOTH directions, biomass reactions closed: maximise a temporary demand of O2 and of H2O2 in every compartment
    that has the species. Every value must be 0. 'ALL_OPEN' = every EX_ uptake open (-1000) except the oxidants."""
    rows = []
    for mlabel, med in media_sets.items():
        for cpd, nm in ((O2, "O2"), (H2O2, "H2O2")):
            for met in sorted([x for x in model.metabolites if bt.base_id(x) == cpd], key=lambda x: x.id):
                with model:
                    if med == "ALL_OPEN":
                        for r in model.boundary:
                            if r.id.startswith("EX_"):
                                r.bounds = (-1000.0, 1000.0)
                            elif r.id.startswith(("SK_", "DM_")):
                                r.bounds = (0, 0)
                    else:
                        apply_growth_media(model, med)
                    _close_oxidant_exchanges(model)
                    for r in model.reactions:
                        if r.id.startswith("bio"):
                            r.bounds = (0, 0)
                    dm = Reaction(f"TEST_DM_{met.id}", lower_bound=0, upper_bound=1000)
                    dm.add_metabolites({met: -1})
                    model.add_reactions([dm])
                    model.objective = dm
                    v = model.slim_optimize(error_value=float("nan"))
                    rt = ""
                    if route and v == v and v > tol:
                        dm.bounds = (min(v, 1.0), min(v, 1.0))
                        model.objective = model.problem.Objective(0)
                        try:
                            f = cobra.flux_analysis.pfba(model).fluxes
                            rt = " ".join(f"{k}:{round(float(x), 3)}" for k, x in sorted(f.items(), key=lambda t: (-abs(t[1]), t[0]))
                                          if abs(x) > 1e-7 and not k.startswith("TEST_"))[:1200]
                        except Exception as e:  # pragma: no cover
                            rt = f"pfba failed: {e}"
                rows.append({"medium": mlabel, "species": nm, "compartment": met.compartment,
                             "max_production": 0.0 if v != v else round(float(v), 9),
                             "pass": (v != v) or v <= tol, "route_pFBA": rt})
    return rows


# ======================================================================================
# extended redox audit (NAD(P)H / quinols / FADH2 from bt + reduced ferredoxin), every compartment
# ======================================================================================
def redox_report_full(model):
    added = [(FD_RED, FD_OX, False)]
    saved = list(bt.REDOX_DRAIN_PAIRS)
    try:
        bt.REDOX_DRAIN_PAIRS[:] = saved + [p for p in added if p not in saved]
        rows = bt.redox_creation_report(model)
    finally:
        bt.REDOX_DRAIN_PAIRS[:] = saved
    return rows


# ======================================================================================
# KOfam / Pfam tables
# ======================================================================================
_ANN = {}


def annotation():
    if _ANN:
        return _ANN
    gk = pd.read_csv(GENE_KO, sep="\t", comment="#", dtype=str)
    ko_genes, gene_kos = {}, {}
    for r in gk.itertuples():
        ko_genes.setdefault(r.ko, set()).add(r.gene_id)
        gene_kos.setdefault(r.gene_id, set()).add(r.ko)
    best = {}
    with gzip.open(KOFAM_HITS, "rt") as fh:
        rd = csv.reader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        hdr = next(rd)
        ix = {h: i for i, h in enumerate(hdr)}
        for row in rd:
            thr = row[ix["threshold"]]
            try:
                ratio = float(row[ix["used_score"]]) / float(thr)
            except ValueError:
                continue
            k = (row[ix["gene_id"]], row[ix["ko"]])
            if ratio > best.get(k, -1):
                best[k] = ratio
    kl = pd.read_csv(KO_LIST, sep="\t", dtype=str)
    ko_def = dict(zip(kl.knum, kl.definition))
    ko_ec = {k: re.findall(r"\d+\.\d+\.\d+\.[\d-]+", d.split("[EC:")[1]) if "[EC:" in str(d) else []
             for k, d in ko_def.items()}
    gp = pd.read_csv(GENE_PFAM, sep="\t", comment="#", dtype=str)
    pf = {r.gene_id: set(str(r.pfam_set).split(";")) if isinstance(r.pfam_set, str) else set() for r in gp.itertuples()}
    _ANN.update(ko_genes=ko_genes, gene_kos=gene_kos, ratio=best, ko_def=ko_def, ko_ec=ko_ec, pfam=pf)
    return _ANN


# ======================================================================================
# C3: hydrogenosome GPRs (Piromyces-anchored evidence + KOfam + Pfam)
# ======================================================================================
ROLE_KOS = {
    "PFOR": ["K03737", "K00169", "K00170", "K00171", "K00172"], "PFL": ["K00656"], "PFL_AE": ["K04069"],
    "HYD_FeFe": ["K00532", "K00533", "K18330", "K18331", "K18332"], "HYD_BIFURC_NuoF": ["K03942", "K18331"],
    "HYD_BIFURC_NuoE": ["K03943", "K18330"], "ASCT": ["K18118", "K01067"], "SCS_alpha": ["K01899"],
    "SCS_beta": ["K01900"], "ME": ["K00027", "K00028", "K00029"], "MDH": ["K00026", "K00025", "K00024"],
    "PEPCK_GTP": ["K01596"], "ADHE": ["K04072"], "ADH_other": ["K04072", "K00001", "K13951", "K13952", "K13953",
                                                                 "K13954", "K00121"],
    "DLDH_NAD": ["K03778"], "FUM": ["K01679"], "PPS": ["K01007"],
    "FRD_flavo": ["K18561", "K00244", "K00234"], "FRD_FeS": ["K00235", "K00245"],
}
ROLE_PFAMS = {   # role-defining Pfam architecture (all listed domains required)
    "PFOR": ["PF01855", "PF01558"], "PFL": ["PF02901", "PF01228"], "PFL_AE": ["PF04055"], "HYD_FeFe": ["PF02906", "PF02256"],
    "HYD_BIFURC_NuoF": ["PF01512"], "HYD_BIFURC_NuoE": ["PF01257"], "ASCT": ["PF02550", "PF13336"],
    "SCS_alpha": ["PF02629", "PF00549"], "SCS_beta": ["PF08442", "PF00549"], "ME": ["PF00390", "PF03949"],
    "MDH": ["PF00056", "PF02866"], "PEPCK_GTP": ["PF00821"], "ADHE": ["PF00171", "PF00465"], "ADH_other": [],
    "DLDH_NAD": ["PF00389", "PF02826"], "FUM": ["PF00206", "PF10415"], "PPS": ["PF01326", "PF00391"],
    "FRD_flavo": ["PF00890"], "FRD_FeS": ["PF13085"],
}
STRONG = {"confirmed", "new_candidate"}


def _gene_row(g, role, ev_rows):
    a = annotation()
    kos = [k for k in ROLE_KOS.get(role, []) if g in a["ko_genes"].get(k, set())]
    ratios = {k: round(a["ratio"].get((g, k), 0.0), 3) for k in ROLE_KOS.get(role, []) if (g, k) in a["ratio"]}
    pf_need = ROLE_PFAMS.get(role, [])
    pf_ok = bool(pf_need) and set(pf_need) <= a["pfam"].get(g, set())
    piro = sorted({x["agreement"] for x in ev_rows})
    strong = any(p in STRONG for p in piro)
    include = strong or bool(kos)
    cls = []
    if strong:
        cls.append("piromyces_anchored(" + ",".join(piro) + ")")
    elif piro:
        cls.append("piromyces_table_only(" + ",".join(piro) + ")")
    if kos:
        cls.append("KOfam_assigned(" + ",".join(kos) + ")")
    elif ratios:
        cls.append("KOfam_subthreshold(" + ",".join(f"{k}:{v}" for k, v in sorted(ratios.items())) + ")")
    if pf_ok:
        cls.append("Pfam_architecture(" + "+".join(pf_need) + ")")
    return {"gene": g, "role": role, "include": include, "evidence": "; ".join(cls) or "none",
            "piromyces_agreement": ";".join(piro), "kofam_assigned": ";".join(kos),
            "kofam_ratio_best": max(ratios.values()) if ratios else None, "pfam_architecture_ok": pf_ok,
            "pfam_set": ";".join(sorted(a["pfam"].get(g, set()))),
            "weak_support": ";".join(sorted({str(x.get("weak_support", "")) for x in ev_rows}))}


def hydrogenosome_gprs():
    """Returns ({reaction_id: gpr}, gene_rows). Inclusion rule per gene and role: Piromyces-anchored evidence
    (agreement confirmed / new_candidate, i.e. NOT *_weak and NOT current_gpr_unsupported) OR an assigned KOfam KO of
    the role. KOfam-assigned genes of the role KO that are not in the evidence table are added ('kofam_only')."""
    ev = pd.read_csv(HYD_EVIDENCE, sep="\t", comment="#", dtype=str)
    a = annotation()
    rows = []
    by_rr = {}
    for x in ev.to_dict("records"):
        by_rr.setdefault((x["reaction"], x["role"]), {}).setdefault(x["caecom1_gene"], []).append(x)

    def role_genes(rxn, role, ev_role=None, extra_ko_role=None):
        ev_role = ev_role or role
        genes = dict(by_rr.get((rxn, ev_role), {}))
        for k in ROLE_KOS.get(extra_ko_role or role, []):
            for g in a["ko_genes"].get(k, set()):
                genes.setdefault(g, [])
        out = []
        for g in sorted(genes, key=gkey):
            gr = _gene_row(g, extra_ko_role or role, genes[g])
            gr["reaction"] = rxn
            if not genes[g]:
                gr["evidence"] = "kofam_only; " + gr["evidence"]
            rows.append(gr)
            if gr["include"]:
                out.append(g)
        return out

    gpr = {}
    pfor = role_genes("rxn05938_m0", "PFOR")
    gpr["rxn05938_m0"] = gpr_or(pfor)
    for rx in ("rxn00157_m0", "rxn00157_c0"):
        p, ae = role_genes(rx, "PFL"), role_genes(rx, "PFL_AE")
        gpr[rx] = f"{gpr_or(p)} and {gpr_or(ae)}" if p and ae else ""
    fefe = role_genes("rxn05759_m0", "HYD_FeFe")
    gpr["rxn05759_m0"] = gpr_or(fefe)
    hyd = role_genes("rxn16350_m0", "HYD_FeFe")
    # NuoF-like / NuoE-like subunits: the evidence table lists both under HYD_BIFURC; split by Pfam/KO
    bif = by_rr.get(("rxn16350_m0", "HYD_BIFURC"), {})
    nuof = [g for g in bif if "PF01512" in a["pfam"].get(g, set())]
    nuoe = [g for g in bif if "PF01257" in a["pfam"].get(g, set())]
    for g in nuof:
        r = _gene_row(g, "HYD_BIFURC_NuoF", bif[g]); r["reaction"] = "rxn16350_m0"; rows.append(r)
    for g in nuoe:
        r = _gene_row(g, "HYD_BIFURC_NuoE", bif[g]); r["reaction"] = "rxn16350_m0"; rows.append(r)
    gpr["rxn16350_m0"] = " and ".join(x for x in (gpr_or(hyd), gpr_or(nuof), gpr_or(nuoe)) if x) if (hyd and nuof and nuoe) else ""
    gpr["rxn25164_m0"] = gpr_or(role_genes("rxn25164_m0", "ASCT"))
    scs = by_rr.get(("rxn00285_m0", "SCS"), {})
    al = [g for g in scs if {"PF02629"} <= a["pfam"].get(g, set())]
    be = [g for g in scs if {"PF08442"} <= a["pfam"].get(g, set())]
    for g in al:
        r = _gene_row(g, "SCS_alpha", scs[g]); r["reaction"] = "rxn00285_m0"; rows.append(r)
    for g in be:
        r = _gene_row(g, "SCS_beta", scs[g]); r["reaction"] = "rxn00285_m0"; rows.append(r)
    for k in ROLE_KOS["SCS_alpha"]:
        al += [g for g in a["ko_genes"].get(k, set()) if g not in al]
    for k in ROLE_KOS["SCS_beta"]:
        be += [g for g in a["ko_genes"].get(k, set()) if g not in be]
    gpr["rxn00285_m0"] = f"{gpr_or(al)} and {gpr_or(be)}" if al and be else ""
    for rx in ("rxn00159_m0", "rxn00161_m0"):
        gpr[rx] = gpr_or(role_genes(rx, "ME"))
    for rx in ("rxn00248_c0", "rxn00248_m0"):
        gpr[rx] = gpr_or(role_genes(rx, "MDH"))
    gpr["rxn00305_c0"] = gpr_or(role_genes("rxn00305_c0", "PEPCK_GTP"))
    gpr["rxn00171_c0"] = gpr_or(role_genes("rxn00171_c0", "ADHE"))
    gpr["rxn00543_c0"] = gpr_or(role_genes("rxn00543_c0", "ADH_other"))
    gpr["rxn00500_c0"] = gpr_or(role_genes("rxn00500_c0", "DLDH_NAD"))
    for rx in ("rxn30674_m0", "rxn30674_c0"):
        gpr[rx] = gpr_or(role_genes(rx, "FUM"))
    for rx in ("rxn00147_c0", "rxn00147_m0"):
        gpr[rx] = gpr_or(role_genes(rx, "PPS"))
    # FRD placeholder (soluble NADH:fumarate reductase): soluble flavoprotein candidates (FAD_binding_2 WITHOUT the
    # Succ_DH_flav_C capping domain that marks membrane SdhA/FrdA) OR (membrane-type flavoprotein AND Fe-S subunit)
    frd = by_rr.get(("rxn00284_m0", "FRD"), {})
    sol, flav, fes = [], [], []
    for g in sorted(frd, key=gkey):
        p = a["pfam"].get(g, set())
        if "PF13085" in p or "PF13534" in p:
            role = "FRD_FeS"
        elif "PF00890" in p:
            role = "FRD_flavo"
        else:
            role = "FRD_other(" + ";".join(sorted(p)) + ")"
        r = _gene_row(g, role, frd[g]); r["reaction"] = "rxn00284_m0"
        if role.startswith("FRD_other"):
            r["include"] = False
            r["evidence"] += "; not a catalytic FRD subunit (e.g. CybS membrane anchor) - not in the soluble placeholder GPR"
        rows.append(r)
        if not r["include"]:
            continue
        if role == "FRD_FeS":
            fes.append(g)
        elif "PF02910" in p:
            flav.append(g)
        elif role == "FRD_flavo":
            sol.append(g)
    alts = [gpr_or(sol)] if sol else []
    if flav and fes:
        alts.append(f"({gpr_or(flav)} and {gpr_or(fes)})")
    gpr["rxn00284_m0"] = " or ".join(alts)
    return gpr, rows


# ======================================================================================
# C3: KOfam evidence for respiratory-chain reactions
# ======================================================================================
ETC_KO_SETS = {
    "CI_nuclear": [f"K{n:05d}" for n in range(3934, 3967)] + ["K11352", "K11353"],
    "CIII": ["K00411", "K00412", "K00413", "K00414", "K00415", "K00416", "K00417", "K00418", "K00419", "K00420"],
    "CIV": ["K02256", "K02258", "K02259", "K02260", "K02261", "K02262", "K02263", "K02264", "K02265", "K02266", "K02267"],
    "F1Fo": ["K02126", "K02127", "K02128", "K02129", "K02130", "K02131", "K02132", "K02133", "K02134", "K02135",
             "K02136", "K02137", "K02138", "K02139", "K02140", "K02141", "K02142", "K02143"],
    "AOX": ["K17893"], "NDH2": ["K03885"], "SDH": ["K00234", "K00235", "K00236", "K00237"],
}


def etc_kofam_report(model, blocked_ids):
    a = annotation()
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        tags = set(bt.classify_energy_reaction(r)) if not r.boundary else set()
        has_q = any(bt.met_class(m) == "Q" or bt.base_id(m) in bt.ETC_QUINONES for m in r.metabolites)
        has_c = any(bt.met_class(m) == "cytc" for m in r.metabolites)
        if not (tags & {"H+-ATPase/ATP_synthase", "terminal_oxidase", "Q:cytc_reductase(CIII-like)",
                        "NAD(P)H:Q_oxidoreductase", "O2+quinone(other)", "other_Q_reductase"} or has_q or has_c):
            continue
        genes = sorted((g.id for g in r.genes), key=gkey)
        hits = {}
        for g in genes:
            for cls, kos in ETC_KO_SETS.items():
                ks = sorted(set(kos) & a["gene_kos"].get(g, set()))
                if ks:
                    hits.setdefault(cls, []).append(f"{g}:{','.join(ks)}")
        rows.append({"reaction": r.id, "tags": ";".join(sorted(tags)), "quinone": has_q, "cytochrome_c": has_c,
                     "blocked_in_s2": r.id in blocked_ids, "bounds_after_s2": str(r.bounds), "n_gpr_genes": len(genes),
                     "gpr_genes_with_ETC_KO": " ".join(f"{k}[{' '.join(v)}]" for k, v in sorted(hits.items())) or "none",
                     "gpr": r.gene_reaction_rule[:200], "name": (r.name or "")[:70],
                     "equation": r.build_reaction_string()[:200]})
    summ = {cls: sorted({g for k in kos for g in a["ko_genes"].get(k, set())}, key=gkey) for cls, kos in ETC_KO_SETS.items()}
    return rows, summ


# ======================================================================================
# V1: vitamin biosynthesis genes (KOfam) -> gene-supported additions
# ======================================================================================
VITAMIN_ECS = {   # biosynthesis steps (EC) per vitamin; KOs are taken from the KOfam ko_list by EC
    "folate": ["3.5.4.16", "3.6.1.67", "5.1.99.7", "4.1.2.25", "2.7.6.3", "2.5.1.15", "6.3.2.12", "1.5.1.3",
               "2.6.1.85", "4.1.3.38"],
    "thiamine": ["2.4.2.60", "4.1.99.17", "2.7.1.49", "2.7.4.7", "2.5.1.3", "2.7.1.50", "2.7.6.2", "2.7.4.16"],
    "riboflavin": ["3.5.4.25", "3.5.4.29", "4.1.99.12", "3.5.4.26", "1.1.1.193", "1.1.1.302",
                   "3.1.3.104", "2.5.1.78", "2.5.1.9", "2.7.1.26", "2.7.7.2"],
    "pantothenate_CoA": ["2.1.2.11", "1.1.1.169", "6.3.2.1", "4.1.1.11", "2.7.1.33", "6.3.2.5", "4.1.1.36",
                         "2.7.7.3", "2.7.1.24"],
    "pyridoxal": ["4.3.3.6", "2.7.1.35", "1.4.3.5", "1.1.1.65", "2.6.99.2", "1.1.1.290", "1.2.1.72", "1.1.1.262"],
    "biotin": ["2.3.1.47", "2.6.1.62", "6.3.3.3", "2.8.1.6", "6.2.1.14", "2.3.1.29"],
    "nicotinate_NAD": ["1.13.11.11", "1.13.11.52", "3.5.1.9", "1.14.13.9", "3.7.1.3", "1.13.11.6", "2.4.2.19",
                       "2.5.1.72", "1.4.3.16", "2.7.7.18", "2.7.7.1", "6.3.5.1", "6.3.1.5", "6.3.4.21",
                       "3.5.1.19", "2.4.2.12", "2.4.2.11"],
}
# integration round 2 (verifier fix F2, applied to Caecom1 too): bio1 precursor route for spermidine, as in the Pc chain
# (KEGG M00133 / M00134 / M00034 from ../pc/inputs/kegg_modules_2026-11-13.tsv; the generic aminotransferase step of
# M00034, ECs 2.6.1.5/2.6.1.57/2.6.1.117, is left out). Found after the first round-2 rerun: Caecom1 has spermidine synthase
# rxn01406 (gene_14690) in the draft but no MTA sink although KOfam assigns MTAP K00772 to gene_12630 / gene_19993, so the
# gapfill made spermidine through the non-canonical gene-less homospermidine route (rxn01405 '<' + rxn00015), and before
# the guarded hydrolysis rule through reverse ACC synthase / ACC deaminase (MTA + ACC -> SAM).
PRECURSOR_ECS = {
    "polyamine_spermidine(bio1 precursor)": ["4.1.1.17", "4.1.1.19", "3.5.3.11", "3.5.3.1", "4.1.1.50", "2.5.1.16",
                                             "2.5.1.6", "3.2.2.9", "3.2.2.16", "2.7.1.100", "2.4.2.28", "5.3.1.23",
                                             "4.2.1.109", "3.1.3.77", "5.3.2.5", "3.1.3.87", "1.13.11.53"],
}
# eukaryotic dihydrofolate reductase is NADPH-specific; the NAD-dependent template variants of EC 1.5.1.3 (rxn00684,
# rxn01601, rxn14120) together with the NADPH ones (rxn00686, rxn01602, rxn12649) form a net NADPH -> NADH
# transhydrogenase (fungi have no soluble transhydrogenase), so they are not added
NADPH_ONLY_ECS = {"1.5.1.3"}
VITAMIN_EXCHANGE = {"folate": "cpd00393", "thiamine": "cpd00305", "riboflavin": "cpd00220",
                    "pantothenate_CoA": "cpd00644", "pyridoxal": "cpd00263", "biotin": "cpd00104",
                    "nicotinate_NAD": "cpd00218"}
VITAMIN_TARGET = {"folate": "cpd00087", "thiamine": "cpd00056", "riboflavin": "cpd00015",
                  "pantothenate_CoA": "cpd00010", "pyridoxal": "cpd00016", "biotin": "cpd00104",
                  "nicotinate_NAD": "cpd00003"}


def _template_reactions(tpl_data):
    out = {}
    for r in tpl_data["reactions"]:
        b, c = r["id"].rsplit("_", 1)
        st = {}
        for x in r["templateReactionReagents"]:
            cc = x["templatecompcompound_ref"].split("/")[-1]
            st[cc] = st.get(cc, 0) + x["coefficient"]
        out.setdefault(b, []).append({"id": r["id"], "cmp": c, "direction": r.get("direction", "="),
                                      "type": r.get("type", ""), "name": r.get("name", ""), "stoich": st})
    return out


def vitamin_gene_additions(model, tpl_data, stage="s4_vitamin_genes"):
    """For every vitamin step EC: KOs (ko_list), assigned Caecom1 genes (gene_ko), ModelSEED reactions with that EC
    (non-obsolete, in the Fungi template 12998/5/7). A reaction missing from the draft whose EC has an assigned gene
    is ADDED (template compartment c, else m, else the first) with GPR = OR(genes) - a propagation gap. O2-dependent
    reactions are not added (cannot carry flux in the anaerobic model) and are listed. Returns (rows, added_ids)."""
    a = annotation()
    rxn_db, _ = hy.load_msdb()
    ec_rxns = {}
    for rid, rec in rxn_db.items():
        if rec.get("is_obsolete") == "1":
            continue
        for e in (rec.get("ec_numbers") or "").split("|"):
            if e:
                ec_rxns.setdefault(e.strip(), set()).add(rid)
    tpl = _template_reactions(tpl_data)
    present = {}
    for r in model.reactions:
        present.setdefault(r.id.rsplit("_", 1)[0], []).append(r.id)
    rows, added = [], []
    for vit, ecs in list(VITAMIN_ECS.items()) + list(PRECURSOR_ECS.items()):
        for ec in ecs:
            kos = sorted(k for k, e in a["ko_ec"].items() if ec in e)
            genes = sorted({g for k in kos for g in a["ko_genes"].get(k, set())}, key=gkey)
            sub = []
            for k in kos:
                bestg = sorted(((r, g) for (g, kk), r in a["ratio"].items() if kk == k), reverse=True)[:1]
                if bestg and k not in {kk for g in genes for kk in a["gene_kos"].get(g, set())}:
                    sub.append(f"{k}:{bestg[0][1]}@{round(bestg[0][0], 3)}")
            cands = sorted(r for r in ec_rxns.get(ec, set()) if r in tpl)
            base_row = {"vitamin": vit, "ec": ec, "kos": ";".join(kos),
                        "ko_definitions": " | ".join(f"{k}:{a['ko_def'].get(k, '')[:60]}" for k in kos)[:400],
                        "assigned_genes": " ".join(genes), "best_subthreshold_hits": " ".join(sub),
                        "template_reactions_with_ec": ";".join(cands)}
            if not cands:
                rows.append({**base_row, "reaction": "", "status": "no_template_reaction_for_ec"})
                continue
            for rb in cands:
                row = dict(base_row, reaction=rb)
                if rb in present:
                    ids = present[rb]
                    gg = {g.id for i in ids for g in model.reactions.get_by_id(i).genes}
                    row.update(status="present_in_draft", model_ids=";".join(ids),
                               draft_gpr_shares_kofam_gene=bool(gg & set(genes)))
                    rows.append(row)
                    continue
                if not genes:
                    row.update(status="missing_no_gene(gapfill_candidate)")
                    rows.append(row)
                    continue
                choices = sorted(tpl[rb], key=lambda t: {"c": 0, "m": 1}.get(t["cmp"], 2))
                t = choices[0]
                bases = {k.rsplit("_", 1)[0] for k in t["stoich"]}
                if ec in NADPH_ONLY_ECS and bases & {"cpd00003", "cpd00004"}:
                    row.update(status="missing_with_gene_NOT_added(NAD variant of an NADPH-specific enzyme)")
                    rows.append(row)
                    continue
                if O2 in bases or H2O2 in bases:
                    row.update(status="missing_with_gene_NOT_added(O2/H2O2-dependent)")
                    rows.append(row)
                    continue
                cmps = sorted({k.rsplit("_", 1)[1] for k in t["stoich"]})
                if len(cmps) > 1:
                    row.update(status="missing_with_gene_NOT_added(multi-compartment template reaction)")
                    rows.append(row)
                    continue
                cmp = cmps[0] + "0"
                rid = f"{rb}_{cmp}"
                rec = rxn_db[rb]
                rev = rec.get("reversibility", "=")
                try:
                    new = hy.build_db_reaction(model, rb, rid, {0: cmp}, (-1000.0, 1000.0), name=rec.get("name", rb))
                except Exception as e:
                    row.update(status=f"missing_with_gene_NOT_added(build failed: {type(e).__name__})")
                    rows.append(row)
                    continue
                # DB '>'/'<' in the DB orientation (build_db_reaction keeps it); DB '='/'?' stay reversible here and
                # pass through the global DB/oxidant enforcement and the audits of the stage like every reaction
                if rev == ">":
                    new.bounds = (0.0, 1000.0)
                elif rev == "<":
                    new.bounds = (-1000.0, 0.0)
                model.add_reactions([new])
                r = model.reactions.get_by_id(rid)
                r.gene_reaction_rule = " or ".join(genes)
                r.notes.update({"cc_full": f"{stage}: added ({vit}, EC {ec}; KOfam genes; propagation gap)",
                                "gpr_status": "kofam_gene_supported", "vitamin": vit, "kos": ";".join(kos)})
                present.setdefault(rb, []).append(rid)
                added.append(rid)
                row.update(status="ADDED_gene_supported", model_ids=rid, bounds=str(r.bounds),
                           gpr=r.gene_reaction_rule[:200], db_reversibility=rev,
                           non_H_imbalance=r.notes.get("non_H_imbalance_model_formulas", ""),
                           equation=r.build_reaction_string(use_metabolite_names=True)[:200])
                rows.append(row)
    return rows, added


# ======================================================================================
# X1: extracellular CAZyme layer (full_annotation/dbcan; cellulosome-aware; truncated models flagged)
# ======================================================================================
def add_cazyme_layer_full(model, ds_by_substrate=None):
    """extracellular.add_mechanism_reactions (round-2 builder, unchanged) on the full-proteome mechanism tables, then
    the separate CBH_e0 / EG_e0 are replaced by one cellulosome-aware CELLULASE_e0 = (CBH genes) and (EG genes).
    Truncated JGI gene models (gained_genes_detail.tsv: no KBase translation, CAZy family gained) that are family-only
    members of a mechanism join that mechanism's GPR as OR-members WITHOUT the secretion gate, flagged
    'truncated_model' (their signal peptide / dockerin cannot be observed on the partial model)."""
    import extracellular as xc
    g = pd.read_csv(MECH_GPRS, sep="\t", comment="#", dtype=str)
    n = pd.read_csv(MECH_GENES, sep="\t", comment="#", dtype=str)
    gained = pd.read_csv(GAINED, sep="\t", comment="#", dtype=str)
    gained = set(gained[gained.organism == "Caecom1"].gene_id)
    trunc_rows = []
    fam_only = n["in_gpr_family_only"].map(xc._truthy)
    rec = n["in_gpr_recommended"].map(xc._truthy)
    mask = n.gene_id.isin(gained) & fam_only & ~rec
    for i in n[mask].index:
        trunc_rows.append({"gene": n.at[i, "gene_id"], "mechanism": n.at[i, "mechanism"], "family": n.at[i, "family"],
                           "protein_length": n.at[i, "protein_length"], "jgi_product_name": n.at[i, "jgi_product_name"],
                           "secreted_call": n.at[i, "secreted"], "dockerin_PF02013": n.at[i, "dockerin_PF02013"],
                           "flag": "truncated_model (family-only member; no secretion gate)"})
        n.at[i, "in_gpr_recommended"] = "True"
        n.at[i, "caution_flags"] = (str(n.at[i, "caution_flags"]) + "; truncated_model").strip("; ")
    # already-recommended truncated genes (gained genes that passed the gate) are flagged too
    for i in n[n.gene_id.isin(gained) & rec].index:
        trunc_rows.append({"gene": n.at[i, "gene_id"], "mechanism": n.at[i, "mechanism"], "family": n.at[i, "family"],
                           "protein_length": n.at[i, "protein_length"], "jgi_product_name": n.at[i, "jgi_product_name"],
                           "secreted_call": n.at[i, "secreted"], "dockerin_PF02013": n.at[i, "dockerin_PF02013"],
                           "flag": "truncated_model (already in gpr_recommended: passed the gate)"})
    rep = xc.add_mechanism_reactions(model, g, n, ds_by_substrate=ds_by_substrate, organism="Caecom1")
    rep_rows = rep if isinstance(rep, list) else rep.get("reactions", rep)
    # cellulosome-aware CELLULASE_e0
    cbh = model.reactions.get_by_id("CBH_e0") if "CBH_e0" in model.reactions else None
    eg = model.reactions.get_by_id("EG_e0") if "EG_e0" in model.reactions else None
    cell_row = {}
    if cbh is not None and eg is not None:
        cg_ = sorted((x.id for x in cbh.genes), key=gkey)
        eg_ = sorted((x.id for x in eg.genes), key=gkey)
        st = dict(cbh.metabolites)
        model.remove_reactions([cbh, eg])
        r = Reaction("CELLULASE_e0", name="cellulose -> cellobiose (CBH + EG on the cellulosome, lumped)",
                     lower_bound=0.0, upper_bound=1000.0)
        r.add_metabolites(st)
        model.add_reactions([r])
        r.gene_reaction_rule = f"{gpr_or(cg_)} and {gpr_or(eg_)}"
        dock = n[(n.dockerin_PF02013 == "Y") & n.mechanism.isin(["CBH", "EG"])]
        r.notes.update({"added_by": "cc_full_lib.add_cazyme_layer_full", "mechanism": "CBH+EG (cellulosome)",
                        "gpr_source": "full_annotation/dbcan gpr_recommended (+ truncated_model family-only members)",
                        "note": "anaerobic-fungal cellulosome: exo (CBH) AND endo (EG) activity both required on the "
                                "dockerin-bearing complex; dockerin genes: " + " ".join(sorted(set(dock.gene_id), key=gkey))})
        cell_row = {"reaction": "CELLULASE_e0", "mechanism": "CBH+EG", "gpr": r.gene_reaction_rule,
                    "n_genes": len(r.genes), "equation": r.build_reaction_string(),
                    "notes": "replaces CBH_e0 and EG_e0 of extracellular.add_mechanism_reactions (cellulosome-aware AND)"}
    return rep_rows, cell_row, trunc_rows


# ======================================================================================
# C2: biomass variants 2 x 2
# ======================================================================================
HEME = "cpd00028"
VARIANTS = ["bio1_nosterol_noheme", "bio1_nosterol_hemin", "bio1_ergosterol_noheme", "bio1_ergosterol_hemin"]
SUPPLEMENTS = {"ergosterol": {"cpd01170": (-1.0, 1000.0)}, "hemin": {HEME: (-1.0, 1000.0)}}


def variant_supplements(v):
    s = {}
    if "ergosterol" in v:
        s.update(SUPPLEMENTS["ergosterol"])
    if "hemin" in v:
        s.update(SUPPLEMENTS["hemin"])
    return s


def variant_media(name, v):
    m = load_media_bounds(name)
    m.update(variant_supplements(v))
    return m


def make_biomass_variants_2x2(model, tpl_data):
    """hy.make_biomass_variants (sterols removed / replaced by ergosterol uptake; ubiquinone-8 removed) x heme
    {removed, kept and taken up}. The heme (cpd00028) supply stands for a hemin supplement: the ModelSEED DB has no
    separate hemin compound; Fe(III)-heme reduction is not represented. Returns log rows."""
    log = hy.make_biomass_variants(model)
    for sv in ("bio1_nosterol", "bio1_ergosterol"):
        b = model.reactions.get_by_id(sv)
        heme = {m: c for m, c in b.metabolites.items() if bt.base_id(m) == HEME}
        for hv in ("noheme", "hemin"):
            v = b.copy()
            v.id = f"{sv}_{hv}"
            v.name = f"{b.name}; heme {'removed' if hv == 'noheme' else 'kept, taken up (hemin supplement)'}"
            if hv == "noheme":
                v.add_metabolites({m: -c for m, c in heme.items()})
            v.notes["biomass_variant"] = b.notes.get("biomass_variant", "") + (
                "; heme removed" if hv == "noheme" else "; heme kept (uptake EX_cpd00028_e0)")
            v.bounds = (0, 1000)
            if v.id in model.reactions:
                model.remove_reactions([v.id])
            model.add_reactions([v])
            log.append({"action": "biomass_variant", "id": v.id,
                        "detail": v.notes["biomass_variant"] + "; heme coef " + ";".join(f"{m.id}:{c:g}" for m, c in heme.items())})
        model.remove_reactions([b])
        log.append({"action": "removed_intermediate", "id": sv})
    model.reactions.get_by_id("bio1").bounds = (0, 0)
    log.append({"action": "closed", "id": "bio1", "detail": "original Fungi biomass (aerobic sterols, UQ8, heme) closed"})
    # heme uptake route
    erg = hy._ensure_met(model, HEME, "e0")
    if f"EX_{HEME}_e0" not in model.reactions:
        model.add_boundary(erg, type="exchange", reaction_id=f"EX_{HEME}_e0", lb=0, ub=1000)
        log.append({"action": "added_exchange", "id": f"EX_{HEME}_e0", "detail": "heme (hemin supplement proxy)"})
    if not hy._transports_between(model, HEME, "c0", "e0"):
        tpl_tr = [r for r in tpl_data["reactions"]
                  if {x["templatecompcompound_ref"].split("/")[-1] for x in r["templateReactionReagents"]} >= {f"{HEME}_c", f"{HEME}_e"}]
        rxn_db, _ = hy.load_msdb()
        cand = sorted(r["id"].rsplit("_", 1)[0] for r in tpl_tr)
        db_uni = sorted(rid for rid, rec in rxn_db.items() if rec.get("is_obsolete") == "0"
                        and sorted(rec.get("stoichiometry", "").split(";")) in
                        (sorted([f"-1:{HEME}:0:0:\"Heme\"", f"1:{HEME}:1:0:\"Heme\""]),))
        if cand:
            t = hy.build_db_reaction(model, cand[0], f"{cand[0]}_c0", {0: "c0", 1: "e0"}, (-1000, 1000),
                                     name=f"heme transport (Fungi template {cand[0]})")
            src = f"Fungi template {cand[0]}"
        else:
            t = Reaction("HEMEt_c0", name="heme (hemin) uptake, facilitated (custom; no template/DB transport)",
                         lower_bound=-1000, upper_bound=1000)
            t.add_metabolites({model.metabolites.get_by_id(f"{HEME}_e0"): -1, hy._ensure_met(model, HEME, "c0"): 1})
            src = "custom uniport (no Fungi-template heme transport" + (f"; DB uniports {db_uni}" if db_uni else "") + ")"
        t.notes.update({"gpr_status": "no_gene_evidence", "cc_full": "s6: heme uptake for the hemin variants"})
        model.add_reactions([t])
        log.append({"action": "added_transport", "id": t.id, "detail": src + ": " + t.build_reaction_string()})
    return log
