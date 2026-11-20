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
        for cpd, nm in ((O2, "O2"), (H2O2, "H2O2"), (SUPEROX, "superoxide")):   # v2: superoxide added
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
# v2: + bio1_tetrahymanol_hemin (C-5; recommended). The 4 v1 variants are kept for comparison.
VARIANTS = ["bio1_nosterol_noheme", "bio1_nosterol_hemin", "bio1_ergosterol_noheme", "bio1_ergosterol_hemin",
            "bio1_tetrahymanol_hemin"]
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


# ======================================================================================================================
# v2 (2026-11-20): C-D2 polymer / carrier carbon accounting, C-4 gene links (KEGG-module pass + post-gapfill KOfam GPRs),
# C-5 tetrahymanol. Everything below is new in v2; nothing above was changed except where marked 'v2'.
# ======================================================================================================================
def _elements(formula):
    """{element: count} of a formula string ('R' kept as an element); {} for empty/None."""
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*\.?\d*)", formula or ""):   # decimals: cellulose-acetate units (DS)
        out[el] = out.get(el, 0) + ((float(n) if "." in n else int(n)) if n else 1)
    return out


def _formula(el):
    """Hill order (C, H, then alphabetical) from an element dict; zero counts dropped."""
    keys = [k for k in ("C", "H") if el.get(k)] + sorted(k for k in el if k not in ("C", "H") and el[k])
    return "".join(f"{k}{el[k] if el[k] != 1 else ''}" for k in keys)


def explicit_carbon(met):
    """Carbon atoms written in the formula (an R group counts 0 C); None if the species has no formula at all."""
    if not met.formula or "*" in met.formula:
        return None
    return _elements(met.formula).get("C", 0)


# ---------------------------------------------------------------------------------------------------------------- C-D2
# One glycogen unit = one anhydroglucosyl residue C6H10O5 (162.14 g/mol). ModelSEED stores glycogen cpd00155 as
# C24H42O21 (4 residues + H2O), while every DB / Fungi-template glycogen synthase, phosphorylase and glucosidase adds or
# removes ONE residue per turnover (rxn13300, rxn13297, rxn10533, rxn05740; template rxn09398/rxn08615 through the
# glycogen(n-1) carrier). The v1 chain had instead rewritten the branching enzyme rxn09399 to 4 amylose + H2O ->
# glycogen (C24); v2 uses the residue as the unit everywhere and rescales the biomass coefficient at constant mass.
GLYCOGEN, AMYLOSE, GLYCOGEN_N1, BRANCHING_GLYCOGEN, STARCH = "cpd00155", "cpd11735", "cpd15302", "cpd15413", "cpd11657"
GLYCOGEN_DB_FORMULA, GLUCOSYL_UNIT = "C24H42O21", "C6H10O5"
UNIT_FORMULAS = {
    GLYCOGEN: (GLUCOSYL_UNIT, "glycogen = one anhydroglucosyl residue (v2 C-D2; DB C24H42O21 = 4 residues + H2O, but every "
                              "DB/template glycogen reaction transfers one residue per turnover)"),
    AMYLOSE: (GLUCOSYL_UNIT, "amylose = one anhydroglucosyl residue (v1 repair of the draft formula 'C6H10O52' = C6H10O5R2 "
                             "with R dropped; template C30H52O26)"),
    BRANCHING_GLYCOGEN: (GLUCOSYL_UNIT, "branching glycogen (template rxn08605 product) = one residue, as glycogen"),
}
# reactions rewritten to the residue basis ({cpd: coef} without H+; H+ is re-balanced from the formulas in the
# reaction's compartment). Every other reaction that touches a polymer species and is carbon-unbalanced with these
# formulas is BLOCKED (model: never the case; gapfill pool: the starch reactions rxn06094/rxn06096, which write starch
# as C36 and amylose as C30).
POLYMER_UNIT_REWRITES = {
    "rxn09399": ({AMYLOSE: -1, GLYCOGEN: 1}, "1,4-alpha-glucan branching enzyme: one amylose residue -> one glycogen residue "
                                             "(DB stoichiometry; undoes the v1 4:1 rewrite)"),
    "rxn09398": ({"cpd00026": -1, "cpd00014": 1, GLYCOGEN: 1}, "glycogen synthase (UDPGlc): UDP-glucose -> UDP + one "
                                                                "residue (template glycogen(n-1) carrier dropped; = DB rxn13300)"),
    "rxn08615": ({"cpd00387": -1, "cpd00008": 1, GLYCOGEN: 1}, "glycogen synthase (ADPGlc): ADP-glucose -> ADP + one "
                                                                "residue (glycogen(n-1) carrier dropped)"),
    "rxn05740": ({GLYCOGEN: -1, "cpd00009": -1, "cpd00089": 1}, "glycogen phosphorylase: one residue + Pi -> "
                                                                 "glucose-1-phosphate (glycogen(n-1) carrier dropped)"),
    "rxn10533": ({GLYCOGEN: -1, "cpd00001": -1, "cpd00027": 1}, "glucan 1,4-alpha-glucosidase: one residue + H2O -> "
                                                                 "glucose (glycogen(n-1) carrier dropped; = DB rxn13297)"),
    "rxn10348": ({AMYLOSE: -5, "cpd00001": -1, "cpd15495": 1}, "alpha-amylase: 5 amylose residues + H2O -> maltopentaose "
                                                                "(template wrote 1 amylose(C30) -> maltopentaose)"),
}
POLYMER_CPDS = {GLYCOGEN, AMYLOSE, GLYCOGEN_N1, BRANCHING_GLYCOGEN, STARCH}

# Acyl-carrier protein family: the draft writes ACP as 'HRS' and acyl-ACPs as acyl-RS (the 4'-phosphopantetheine arm
# C11H21N2O7P hidden in R), apo-ACP as 'HOR'. CoA:apo-ACP pantetheinephosphotransferase rxn06023 (CoA + apo-ACP -> PAP +
# ACP) therefore destroys 11 C per ACP made, and bio1 (ACP consumed, apo-ACP released, 0.0049 each) carries that carbon
# into biomass uncounted: the v1 residual 0.0245 C-mmol/gDW/h. v2 writes the whole family as the DB formula with the
# carrier-protein R group omitted (the protein appears unchanged on both sides of every reaction, so balances are kept).
ACP, APO_ACP = "cpd11493", "cpd12370"
ACP_ARM = {"C": 11, "H": 21, "N": 2, "O": 7, "P": 1}
_ACP_NAME = re.compile(r"\bACP\b|acyl-carrier|\[acp\]|-acp\b|acp-c$", re.I)


def _acp_target_formula(met):
    b = bt.base_id(met)
    f = met.formula or ""
    if not f or "*" in f:
        return None
    el = _elements(f)
    if b == APO_ACP:
        el.pop("R", None)
        return _formula(el)
    if "R" not in el or "S" not in el:
        return None
    nm = (met.name or "") + " " + (hy.load_msdb()[1].get(b, {}).get("name") or "")
    if b != ACP and not _ACP_NAME.search(nm):
        return None
    if "N" not in el and "P" not in el:            # draft acyl-RS convention: add the phosphopantetheine arm
        for k, v in ACP_ARM.items():
            el[k] = el.get(k, 0) + v
    el.pop("R", None)
    return _formula(el)


def _set_stoich(model, r, st):
    cmp = r.id.rsplit("_", 1)[1]
    want = {}
    for c, v in st.items():
        mid = f"{c}_{cmp}"
        if mid not in model.metabolites:
            return False
        want[model.metabolites.get_by_id(mid)] = v
    r.subtract_metabolites(dict(r.metabolites))
    r.add_metabolites(want)
    h = hy._h_imbalance(r)
    if h is not None and abs(h) > 1e-9:
        hp = f"{HPLUS}_{cmp}"
        if hp in model.metabolites:
            r.add_metabolites({model.metabolites.get_by_id(hp): -h})
    return True


def reaction_carbon_imbalance(r):
    """products - reactants in explicit C atoms; None if a species has no formula."""
    tot = 0
    for m, c in r.metabolites.items():
        x = explicit_carbon(m)
        if x is None:
            return None
        tot += c * x
    return tot


def apply_polymer_units(model, stage="polymer_units"):
    """v2 C-D2 (replaces cc_curation.apply_polymer_repairs everywhere it is called: s1, the gapfill pool in
    cc_gapfill.make_gapfiller, and after every gapfill integration). Idempotent. Returns log rows (key 'id')."""
    log = []
    for m in sorted(model.metabolites, key=lambda x: x.id):
        b = bt.base_id(m)
        if b in UNIT_FORMULAS and m.formula != UNIT_FORMULAS[b][0]:
            log.append({"stage": stage, "id": m.id, "action": f"formula {m.formula} -> {UNIT_FORMULAS[b][0]}",
                        "justification": UNIT_FORMULAS[b][1]})
            m.notes["cc_full_v2"] = f"{stage}: formula {m.formula} -> {UNIT_FORMULAS[b][0]}"
            m.formula = UNIT_FORMULAS[b][0]
            continue
        t = _acp_target_formula(m)
        if t is not None and t != m.formula:
            log.append({"stage": stage, "id": m.id, "action": f"formula {m.formula} -> {t}",
                        "justification": "ACP family: DB convention (4'-phosphopantetheine arm explicit), carrier-protein "
                                         "R group omitted (v2 C-D2 strict carbon accounting)"})
            m.notes["cc_full_v2"] = f"{stage}: formula {m.formula} -> {t} (ACP family)"
            m.formula = t
    for r in sorted(model.reactions, key=lambda x: x.id):
        b = r.id.rsplit("_", 1)[0]
        if b in POLYMER_UNIT_REWRITES and not r.boundary:
            st, why = POLYMER_UNIT_REWRITES[b]
            cmp = r.id.rsplit("_", 1)[1]
            cur = {m.id: c for m, c in r.metabolites.items() if bt.base_id(m) != HPLUS}
            if cur != {f"{k}_{cmp}": v for k, v in st.items()}:
                before = r.build_reaction_string()
                if _set_stoich(model, r, st):
                    note(r, "cc_full", f"{stage}: polymer residue basis ({why[:60]})")
                    log.append({"stage": stage, "id": r.id, "action": f"{before} -> {r.build_reaction_string()}",
                                "justification": why})
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.bounds == (0, 0) or not any(bt.base_id(m) in POLYMER_CPDS for m in r.metabolites):
            continue
        dc = reaction_carbon_imbalance(r)
        if dc is not None and abs(dc) > 1e-9:
            log.append({"stage": stage, "id": r.id, "action": f"blocked (C imbalance {dc:+g} on the residue basis; bounds "
                                                              f"{tuple(r.bounds)} -> (0, 0))",
                        "justification": "polymer reaction that cannot be written on the residue basis",
                        "equation": r.build_reaction_string()})
            r.bounds = (0.0, 0.0)
            note(r, "cc_full", f"{stage}: blocked (polymer C imbalance {dc:+g})")
    return log


def rescale_glycogen_biomass(model, stage="s1"):
    """bio* glycogen coefficient on the residue basis at constant glycogen MASS:
    coef_new = coef_old x M(C24H42O21) / M(C6H10O5). Must run before apply_polymer_units changes the formula."""
    rows = []
    m_old = Metabolite("x", formula=GLYCOGEN_DB_FORMULA).formula_weight
    m_new = Metabolite("y", formula=GLUCOSYL_UNIT).formula_weight
    for r in sorted(model.reactions, key=lambda x: x.id):
        if not r.id.startswith("bio"):
            continue
        for met, c in list(r.metabolites.items()):
            if bt.base_id(met) != GLYCOGEN:
                continue
            if met.formula and met.formula != GLYCOGEN_DB_FORMULA:
                rows.append({"stage": stage, "id": r.id, "action": f"not rescaled (glycogen formula already {met.formula})"})
                continue
            new = c * m_old / m_new
            r.add_metabolites({met: new - c})
            note(r, "cc_full", f"{stage}: glycogen {c:g} (C24H42O21) -> {new:.10g} anhydroglucosyl residues (constant mass)")
            rows.append({"stage": stage, "id": r.id, "metabolite": met.id, "coef_before": c, "coef_after": new,
                         "M_C24H42O21": round(m_old, 5), "M_C6H10O5": round(m_new, 5),
                         "mass_mg_per_gDW": round(-c * m_old, 4), "C_mmol_before": round(-c * 24, 6),
                         "C_mmol_after": round(-new * 6, 6),
                         "action": f"glycogen coefficient {c:.12g} x {m_old:.5f}/{m_new:.5f} = {new:.12g}"})
    return rows


def strict_carbon_balance(model, medium, target, extra_bounds=None):
    """STRICT carbon balance at max growth (pFBA): C in (uptakes) - C out (secretions) - mu x biomass C, every species
    counted with the carbon atoms written in its model formula (glycogen as written; no unit allowance; an R group
    counts 0 C). Species without any formula on a flux-carrying boundary or in the biomass are listed."""
    out = {"biomass": target}
    with model:
        apply_growth_media(model, medium)
        for rid, b in (extra_bounds or {}).items():
            model.reactions.get_by_id(rid).bounds = b
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        mu = model.slim_optimize(error_value=float("nan"))
        if mu != mu or mu < 1e-9:
            return dict(out, growth=0.0)
        f = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes
    cin = cout = 0.0
    unknown = []
    for r in model.boundary:
        v = float(f[r.id])
        if abs(v) < 1e-12:
            continue
        x = list(r.metabolites)[0]
        if bt.base_id(x) == "cpd11416":
            continue
        c = explicit_carbon(x)
        if c is None:
            unknown.append(f"{r.id}:{v:.4g}")
            continue
        if v < 0:
            cin += -v * c
        else:
            cout += v * c
    br = model.reactions.get_by_id(target)
    cbio = 0.0
    for x, co in br.metabolites.items():
        if bt.base_id(x) == "cpd11416":
            continue
        c = explicit_carbon(x)
        if c is None:
            unknown.append(f"{target}:{x.id}(no formula)")
            continue
        cbio += -co * c
    mu = float(f[target])
    unb = []
    for r in model.reactions:
        v = float(f[r.id])
        if abs(v) < 1e-9 or r.boundary or r.id.startswith("bio"):
            continue
        dc = reaction_carbon_imbalance(r)
        if dc is not None and abs(dc * v) > 1e-9:
            unb.append(f"{r.id}:{dc * v:+.6g}")
    out.update(growth=round(mu, 9), C_in=round(cin, 6), C_out=round(cout, 6), C_biomass=round(mu * cbio, 6),
               residual=round(cin - cout - mu * cbio, 9), unknown_formula_items=";".join(sorted(unknown)),
               C_unbalanced_reactions_with_flux=";".join(sorted(unb)))
    return out


# ------------------------------------------------------------------------------------------------------- C-4a (s4)
# KEGG-module gene-supported additions before gapfill: the Phchr4_2 chain's F4 approach (integration/pc/evidence.py
# module_reaction_support / vitamin_candidates), copied and adapted for Caecom1. Inputs are snapshots in inputs/ (see
# inputs/README_kegg_snapshot.txt): vitamin + bio1-precursor modules (2026-11-13), the amino-acid modules used by the Pc v2
# pass (2026-11-20), and terpenoid backbone M00095 / M00849 / M00367 (2026-11-20, for tetrahymanol).
CC_INPUTS = os.path.join(HERE, "inputs")
KEGG_MODULE_TABLES = [os.path.join(CC_INPUTS, f) for f in ("kegg_modules_2026-11-13.tsv", "kegg_modules_aa_2026-11-20.tsv",
                                                           "kegg_modules_terpenoid_2026-11-20.tsv")]
KEGG_MODULE_REACTIONS = os.path.join(CC_INPUTS, "kegg_module_reactions_cc_2026-11-20.tsv")
EC_FULL = re.compile(r"^\d+\.\d+\.\d+\.\d+$")
# HMG-CoA reductase enters only through C-5 (one cofactor form, chosen from the gene_1025 sequence); the automatic pass
# would otherwise add the NAD (rxn01500) and NADP (rxn01501) forms together = a net NADPH <-> NADH transhydrogenase.
MODULE_PASS_EXCLUDED_ECS = {"1.1.1.34": "HMG-CoA reductase: added by C-5 with the cofactor decision",
                            "1.1.1.88": "HMG-CoA reductase: added by C-5 with the cofactor decision"}


def _read_rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


def gene_ko_rows():
    """Every row of gene_ko_Caecom1.tsv (all are KOfam-ASSIGNED: score >= adaptive threshold), with float score ratio,
    rank and the KO's full ECs (from the definition '[EC:...]')."""
    if "gene_ko_rows" in _ANN:
        return _ANN["gene_ko_rows"]
    rows = []
    for r in _read_rows(GENE_KO):
        m = re.search(r"\[EC:([^\]]+)\]", r.get("definition") or "")
        rows.append({"gene": r["gene_id"], "ko": r["ko"], "rank": int(r["rank_in_gene"]),
                     "ratio": float(r["score_over_threshold"]), "definition": r.get("definition", ""),
                     "ecs": sorted({e for e in (m.group(1).split() if m else []) if EC_FULL.match(e)})})
    _ANN["gene_ko_rows"] = rows
    return rows


def _kegg_rxn_alias_index():
    idx = {}
    for rid, rec in hy.load_msdb()[0].items():
        if rec.get("is_obsolete") == "1":
            continue
        for part in (rec.get("aliases") or "").split("|"):
            if part.startswith("KEGG:"):
                for rn in re.findall(r"R\d{5}", part):
                    idx.setdefault(rn, set()).add(rid)
    return idx


def _kegg_cpd_alias_index():
    idx = {}
    for cid, rec in hy.load_msdb()[1].items():
        for part in (rec.get("aliases") or "").split("|"):
            if part.strip().startswith("KEGG:"):
                for c in re.findall(r"C\d{5}", part):
                    idx.setdefault(c, set()).add(cid)
    return idx


def module_reaction_support():
    """{(group, rxn): {'genes': {gene: (ko, ratio, module)}, 'modules', 'match', 'role', 'rn', 'ec'}} (Pc
    evidence.module_reaction_support logic): a module ORTHOLOGY line maps to ModelSEED reactions through the DB KEGG
    aliases of its RN ids, else through its full EC numbers; gene support = genes with an ASSIGNED KOfam KO of that
    line (the specific KO, not any gene with the EC)."""
    alias = _kegg_rxn_alias_index()
    gk = {}
    for x in gene_ko_rows():
        gk.setdefault(x["ko"], {})[x["gene"]] = x["ratio"]
    lines = {}
    for path in KEGG_MODULE_TABLES:
        for r in _read_rows(path):
            k = (r["module"], r["ec"], r["rn"], r["group"])
            L_ = lines.setdefault(k, {"kos": set(), "ec": set(), "rn": set(), "module": r["module"], "group": r["group"],
                                      "role": r.get("role", "")})
            L_["kos"].add(r["ko"])
            L_["ec"].update(e for e in r["ec"].split() if EC_FULL.match(e))
            L_["rn"].update(r["rn"].split())
    ec_idx = {}
    for rid, rec in hy.load_msdb()[0].items():
        if rec.get("is_obsolete") == "1":
            continue
        for e in (rec.get("ec_numbers") or "").split("|"):
            if EC_FULL.match(e):
                ec_idx.setdefault(e, set()).add(rid)
    out = {}
    for k in sorted(lines):
        L_ = lines[k]
        rx = sorted({x for rn in L_["rn"] for x in alias.get(rn, ())})
        how = "kegg_alias"
        if not rx:
            rx = sorted({x for e in L_["ec"] for x in ec_idx.get(e, ())})
            how = "ec_fallback"
        genes = {g: (ko, sc, L_["module"]) for ko in sorted(L_["kos"]) for g, sc in gk.get(ko, {}).items()}
        for rxn in rx:
            d = out.setdefault((L_["group"], rxn), {"genes": {}, "modules": set(), "match": set(), "role": L_["role"],
                                                     "rn": set(), "ec": set(), "kos": set()})
            for g, v in genes.items():
                if g not in d["genes"] or v[1] > d["genes"][g][1]:
                    d["genes"][g] = v
            d["modules"].add(L_["module"])
            d["match"].add(how)
            d["rn"].update(L_["rn"])
            d["ec"].update(L_["ec"])
            d["kos"].update(L_["kos"])
    return out


def _orient_vs_stoich(r, ref):
    """+1/-1/0: model reaction orientation vs a reference stoichiometry {cpd_<cmp letter>: coef} (H+, H2O ignored)."""
    votes = set()
    for m, c in r.metabolites.items():
        b = bt.base_id(m)
        if b in (HPLUS, H2O):
            continue
        k = f"{b}_{m.compartment[0]}"
        if k in ref and abs(ref[k]) > 1e-12:
            votes.add(1 if (c > 0) == (ref[k] > 0) else -1)
    return votes.pop() if len(votes) == 1 else 0


def rxn_kegg_aliases(rb):
    """KEGG R ids in the ModelSEED DB 'aliases' field of reaction rb."""
    rec = hy.load_msdb()[0].get(rb, {})
    return sorted({rn for part in (rec.get("aliases") or "").split("|") if part.startswith("KEGG:")
                   for rn in re.findall(r"R\d{5}", part)})


def kegg_module_direction(r, rns, kegg_cpd=None, mrx=None):
    """(+1/-1, line) when a KEGG module REACTION line of one of rns (the reaction's OWN KEGG aliases) gives the step
    direction (main substrates -> main products, '->' in the module) that the model reaction's orientation can be
    matched to (all matched main compounds vote the same way); else (0, '')."""
    kegg_cpd = kegg_cpd or _kegg_cpd_alias_index()
    mrx = mrx if mrx is not None else _read_rows(KEGG_MODULE_REACTIONS)
    bases = {}
    for m, c in r.metabolites.items():
        bases[bt.base_id(m)] = bases.get(bt.base_id(m), 0) + c
    for x in mrx:
        if not set(x["rn"].split()) & set(rns) or str(x.get("reversible_in_module")) == "True":
            continue
        s = {c for t in re.findall(r"C\d{5}", x["substrates"]) for c in kegg_cpd.get(t, ())}
        p = {c for t in re.findall(r"C\d{5}", x["products"]) for c in kegg_cpd.get(t, ())}
        # forward = module direction when the main substrates are consumed (coef < 0) and the products made (coef > 0)
        votes = {(1 if bases[b] < 0 else -1) for b in s if b in bases} | {(1 if bases[b] > 0 else -1) for b in p if b in bases}
        if len(votes) == 1:
            return votes.pop(), f"{x['module']}:{x['rn']} {x['substrates']} -> {x['products']}"
    return 0, ""


def addition_direction(r, tpl_entry, rns=()):
    """C-4a direction rule for a gene-supported addition: Fungi template '>'/'<' (orientation-checked), then the
    ModelSEED DB '>'/'<' (orientation-checked, H2O-tolerant), then the KEGG module REACTION direction (evidence), else
    reversible. Returns (bounds, rule)."""
    if tpl_entry and tpl_entry["direction"] in (">", "<"):
        o = _orient_vs_stoich(r, tpl_entry["stoich"])
        if o:
            d = tpl_entry["direction"] if o == 1 else {">": "<", "<": ">"}[tpl_entry["direction"]]
            return ((0.0, 1000.0) if d == ">" else (-1000.0, 0.0)), f"fungi_template:{tpl_entry['direction']}"
    d = db_direction(r)
    if d in (">", "<"):
        return ((0.0, 1000.0) if d == ">" else (-1000.0, 0.0)), f"modelseed_db:{d}"
    ecs = {e for e in (hy.load_msdb()[0].get(r.id.rsplit("_", 1)[0], {}).get("ec_numbers") or "").split("|") if e}
    if any(e.startswith("2.6.1.") for e in ecs):
        # aminotransferases are near-equilibrium; a module's direction is pathway context only (M00119 even runs the
        # valine aminotransferase in the degradation direction), so they stay reversible
        return (-1000.0, 1000.0), "reversible (aminotransferase EC 2.6.1.-: module direction not applied)"
    s, line = kegg_module_direction(r, rns)
    if s:
        return ((0.0, 1000.0) if s > 0 else (-1000.0, 0.0)), f"kegg_module_direction:{line}"
    return (-1000.0, 1000.0), "reversible (template and DB '='/'?', no module direction)"


def kegg_module_additions(model, tpl_data, stage="s4_kegg_modules"):
    """C-4a: for every (module group, ModelSEED reaction) of module_reaction_support that is in the Fungi template:
      ADD_gene_supported          missing from the model and the module KO has an assigned Caecom1 gene;
      ADD_localisation_duplicate  in the model only outside c0 (open), the template has a c copy: c0 copy, same genes,
                                  flagged (the in vivo location is not resolved);
      GPR_SET(gene-less model reaction)  an open model copy without GPR gets the module-KO genes;
      present / missing_no_gene / NOT_added(O2|NAD variant of NADPH-only EC|multi-compartment|HMGR) otherwise.
    O2/H2O2/superoxide reactions are never added. Returns (rows, added_ids, gpr_set_ids)."""
    sup = module_reaction_support()
    rxn_db = hy.load_msdb()[0]
    tpl = _template_reactions(tpl_data)
    kegg_cpd = _kegg_cpd_alias_index()
    mrx = _read_rows(KEGG_MODULE_REACTIONS)
    present = {}
    for r in model.reactions:
        present.setdefault(r.id.rsplit("_", 1)[0], []).append(r.id)
    rows, added, gset = [], [], []
    for (grp, rb) in sorted(sup):
        d = sup[(grp, rb)]
        rec = rxn_db.get(rb, {})
        ecs = sorted({e for e in (rec.get("ec_numbers") or "").split("|") if EC_FULL.match(e)})
        genes = sorted(d["genes"], key=gkey)
        row = {"group": grp, "role": d["role"], "reaction": rb, "name": (rec.get("name") or "")[:70], "db_ec": ";".join(ecs),
               "kegg_modules": ";".join(sorted(d["modules"])), "kegg_rn": " ".join(sorted(d["rn"])),
               "kegg_match": ";".join(sorted(d["match"])), "module_kos": ";".join(sorted(d["kos"])),
               "genes": " ".join(genes),
               "gene_evidence": ";".join(f"{g}:{d['genes'][g][0]}@{d['genes'][g][1]:.3f}" for g in genes),
               "in_template": ";".join(sorted(t["id"] for t in tpl.get(rb, []))),
               "in_model": ";".join(sorted(present.get(rb, [])))}
        if rb not in tpl:
            rows.append(dict(row, decision="not_in_fungi_template"))
            continue
        excl = sorted({MODULE_PASS_EXCLUDED_ECS[e] for e in ecs if e in MODULE_PASS_EXCLUDED_ECS})
        if excl:
            rows.append(dict(row, decision="excluded(" + "; ".join(excl) + ")"))
            continue
        pres = sorted(present.get(rb, []))
        if pres:
            open_ = [i for i in pres if model.reactions.get_by_id(i).bounds != (0, 0)]
            did_gpr = False
            if genes:
                for i in open_:
                    r = model.reactions.get_by_id(i)
                    if not r.gene_reaction_rule.strip() and not r.boundary:
                        r.gene_reaction_rule = " or ".join(genes)
                        r.notes.update({"gpr_status": "kegg_module_gene_supported(GPR set on gene-less model reaction)",
                                        "kegg_modules": row["kegg_modules"], "kos": row["gene_evidence"]})
                        note(r, "cc_full", f"{stage}: GPR set from KEGG module KOs ({row['kegg_modules']})")
                        gset.append(i)
                        did_gpr = True
                        rows.append(dict(row, decision="GPR_SET(gene-less model reaction)", model_ids=i,
                                         bounds=str(r.bounds)))
            c_copy = [t for t in tpl[rb] if t["cmp"] == "c"]
            if not (genes and open_ and c_copy and not any(i.endswith("_c0") for i in pres)):
                if not did_gpr:
                    rows.append(dict(row, decision="present" if open_ else "present(blocked in the model; not duplicated)"))
                continue
            t = c_copy[0]
            decision = "ADD_localisation_duplicate"
        else:
            if not genes:
                rows.append(dict(row, decision="missing_no_gene"))
                continue
            t = sorted(tpl[rb], key=lambda t: {"c": 0, "m": 1}.get(t["cmp"], 2))[0]
            decision = "ADD_gene_supported"
        bases = {k.rsplit("_", 1)[0] for k in t["stoich"]}
        if bases & {O2, H2O2, SUPEROX}:
            rows.append(dict(row, decision="NOT_added(O2/H2O2/superoxide-dependent)"))
            continue
        if set(ecs) & NADPH_ONLY_ECS and bases & {"cpd00003", "cpd00004"}:
            rows.append(dict(row, decision="NOT_added(NAD variant of an NADPH-specific enzyme)"))
            continue
        cmps = sorted({k.rsplit("_", 1)[1] for k in t["stoich"]})
        if len(cmps) > 1:
            rows.append(dict(row, decision="NOT_added(multi-compartment template reaction)"))
            continue
        cmp = cmps[0] + "0"
        rid = f"{rb}_{cmp}"
        if rid in model.reactions:
            rows.append(dict(row, decision="present", model_ids=rid))
            continue
        try:
            new = hy.build_db_reaction(model, rb, rid, {0: cmp}, (-1000.0, 1000.0), name=rec.get("name", rb))
        except Exception as e:  # pragma: no cover
            rows.append(dict(row, decision=f"NOT_added(build failed: {type(e).__name__})"))
            continue
        bnds, rule = addition_direction(new, t, rxn_kegg_aliases(rb))
        new.bounds = bnds
        model.add_reactions([new])
        r = model.reactions.get_by_id(rid)
        r.gene_reaction_rule = " or ".join(genes)
        r.notes.update({"cc_full": f"{stage}: added ({grp}; {decision}; KEGG {row['kegg_modules']})",
                        "gpr_status": "kegg_module_gene_supported", "kegg_group": grp, "kegg_modules": row["kegg_modules"],
                        "kos": row["gene_evidence"], "direction_rule": rule})
        if grp in VITAMIN_ECS:
            r.notes["vitamin"] = grp
        if decision == "ADD_localisation_duplicate":
            r.notes["localisation_duplicate"] = (f"c0 copy of {';'.join(pres)} (the model had it only outside the cytosol); "
                                                 "the in vivo location of the activity is not resolved here")
        present.setdefault(rb, []).append(rid)
        added.append(rid)
        rows.append(dict(row, decision=decision, model_ids=rid, bounds=str(r.bounds), direction_rule=rule,
                         gpr=r.gene_reaction_rule[:200], db_reversibility=rec.get("reversibility", ""),
                         equation=r.build_reaction_string(use_metabolite_names=True)[:200]))
    return rows, added, gset


# ------------------------------------------------------------------------------------------------------- C-4b (s7/s8)
GAPFILL_KOFAM_STATUS = "gapfilled_kofam_gene(EC-exact)"


def attach_kofam_gprs_to_gapfilled(model, rows_integrated, stage, variant):
    """C-4b: after gapfill integration, a gapfilled reaction WITHOUT a GPR gets GPR = OR(genes) only when a Caecom1 gene
    is KOfam-ASSIGNED (score/threshold >= 1, any rank) to a KO whose EC equals one of the reaction's full ModelSEED-DB
    ECs (4-field, exact string). Pfam/CDD-domain or sub-threshold evidence is never used. Single-compartment,
    non-boundary, non-pseudo-token reactions only. Returns one row per gapfilled reaction examined."""
    rxn_db = hy.load_msdb()[0]
    by_ec = {}
    for x in gene_ko_rows():
        if x["ratio"] < 1.0:
            continue
        for e in x["ecs"]:
            by_ec.setdefault(e, []).append(x)
    out = []
    for gr in rows_integrated:
        rid = gr["reaction"]
        if rid not in model.reactions:
            continue
        r = model.reactions.get_by_id(rid)
        b = rid.rsplit("_", 1)[0]
        ecs = sorted({e for e in (rxn_db.get(b, {}).get("ec_numbers") or "").split("|") if EC_FULL.match(e)})
        row = {"biomass": variant, "stage": stage, "reaction": rid, "db_ec": ";".join(ecs), "name": (r.name or "")[:60],
               "gpr_before": r.gene_reaction_rule}
        if r.boundary or len({m.compartment for m in r.metabolites}) > 1 or b in cg.PSEUDO_TOKENS:
            out.append(dict(row, action="not_eligible(boundary/transport/pseudo-token)"))
            continue
        if r.gene_reaction_rule.strip():
            out.append(dict(row, action="has_gpr(kept)"))
            continue
        hits = [x for e in ecs for x in by_ec.get(e, ())]
        if not hits:
            out.append(dict(row, action="no_EC_exact_assigned_KOfam_gene"))
            continue
        best = {}
        for x in hits:
            if x["gene"] not in best or x["ratio"] > best[x["gene"]]["ratio"]:
                best[x["gene"]] = x
        genes = sorted(best, key=gkey)
        r.gene_reaction_rule = " or ".join(genes)
        ev = ";".join(f"{g}:{best[g]['ko']}@{best[g]['ratio']:.3f}(rank{best[g]['rank']},EC {','.join(sorted(set(best[g]['ecs']) & set(ecs)))})"
                      for g in genes)
        matched = sorted({e for g in genes for e in best[g]["ecs"]} & set(ecs))
        multi = (f"multi-EC DB record: matched {','.join(matched)} of {';'.join(ecs)} (the gene's KO is defined for the "
                 "matched EC; activity on this reaction's substrate is an inference)") if len(ecs) > 1 and set(matched) != set(ecs) else ""
        r.notes.update({"gpr_status": GAPFILL_KOFAM_STATUS, "kofam_ec_exact": ev})
        if multi:
            r.notes["kofam_ec_exact_multi_ec"] = multi
        note(r, "cc_full", f"{stage}: GPR attached from EC-exact KOfam-assigned genes ({ev[:120]})")
        out.append(dict(row, action="GPR_attached", gpr_after=r.gene_reaction_rule, evidence=ev, multi_ec_flag=multi,
                        n_genes=len(genes), n_rank1_genes=sum(1 for g in genes if best[g]["rank"] == 1),
                        rank1_only_gpr=" or ".join(g for g in genes if best[g]["rank"] == 1)))
    return out


# ------------------------------------------------------------------------------------------------------- C-5 (s4, s6)
# Tetrahymanol (literature: Takishita 2012 Biol Direct; Wiersma 2020 AEM; Murphy 2019 AEM; Butkovich 2025 Metabolites;
# genome: gene_7790 = JGI 456585 squalene-tetrahymanol cyclase, SQHop_cyclase_N/C, tetrahymanol-type His at the AacSHC
# Phe601 position; ../../research/sterol/genome_evidence_Caecom1_vs_Phchr4_2.tsv). O2-independent route:
# acetyl-CoA -> HMG-CoA (draft) -> mevalonate (HMGR, class II gene_1025, ADDED here) -> IPP/DMAPP -> GPP -> FPP (draft,
# gene_1643) -> squalene (draft, gene_12122) -> tetrahymanol (squalene + H2O, EC 4.2.1.123, gene_7790, ADDED here).
TETRAHYMANOL, SQUALENE = "cpd03625", "cpd00559"
TETRAHYMANOL_COEF = 0.005          # mmol/gDW; ASSUMPTION (~2.1 mg/gDW at 428.7 g/mol); no measured content exists
TETRAHYMANOL_VARIANT = "bio1_tetrahymanol_hemin"
HMGR_FORMS = {"NADPH": "rxn01501", "NADH": "rxn01500"}
HMGR_COFACTOR = "NADPH"            # decision and evidence: inputs/hmgr_cofactor_evidence/ (see README, C-5)
HMGR_EVIDENCE = ("gene_1025 (JGI 445132, KOfam K00054 class II HMGR, score/threshold 2.094; no class I K00021 gene): at "
                 "the P. mevalonii NAD-specificity position Asp146 (Friesen et al. 1996 Biochemistry 35:11945) gene_1025 "
                 "has Cys, where every NAD(H)-specific (P. mevalonii, B. cenocepacia, D. acidovorans) and the dual "
                 "(A. fulgidus) class II enzyme has Asp, and it has Arg at the Leu152 position before the GGG loop, as the "
                 "NADPH-preferring S. pneumoniae (Miller & Kung 2018 Biochemistry 57:654) and E. faecalis MvaE (K-R-GGG); "
                 "inference from sequence, no measured activity")
TETRAHYMANOL_ROUTE_GENES = {"rxn01213": "gene_1643", "rxn01466": "gene_1643", "rxn04147": "gene_12122",
                            "rxn00498": "gene_12122", "rxn02062": "gene_12122", "rxn28880": "gene_12122"}
MVA_STEPS = {"rxn00178": "ACAT gene_5850", "rxn30701": "HMGS gene_1463", "rxn01607": "MVK gene_2484",
             "rxn02322": "PMVK gene_8190", "rxn00829": "MVD gene_4933", "rxn00830": "IDI gene_106"}


def _side_sign(r, cpd):
    c = sum(co for m, co in r.metabolites.items() if bt.base_id(m) == cpd)
    return 0 if abs(c) < 1e-12 else (1 if c > 0 else -1)


def add_tetrahymanol_route(model, stage="s4_tetrahymanol", hmgr=HMGR_COFACTOR):
    """C-5: add HMGR (one cofactor form, reductive only, GPR gene_1025) and squalene-tetrahymanol cyclase rxn02064
    (forward only, GPR gene_7790; added by hand: the Fungi template maps rxn02064 to a wrong role and stores it
    reversible). Checks that GPP/FPP synthase and squalene synthase carry their genes. Returns log rows."""
    rows = []
    rb = HMGR_FORMS[hmgr]
    rid = f"{rb}_c0"
    if rid not in model.reactions:
        new = hy.build_db_reaction(model, rb, rid, {0: "c0"}, (-1000.0, 1000.0),
                                   name=f"HMG-CoA reductase ({hmgr}), class II (gene_1025)")
        s = _side_sign(new, "cpd00292")          # HMG-CoA; the reductive direction consumes it
        new.bounds = (-1000.0, 0.0) if s > 0 else (0.0, 1000.0)
        model.add_reactions([new])
        r = model.reactions.get_by_id(rid)
        r.gene_reaction_rule = "gene_1025"
        r.notes.update({"gpr_status": "evidence_gpr(C-5: KOfam K00054 class II HMGR)", "cofactor_decision": HMGR_EVIDENCE,
                        "cc_full": f"{stage}: added, reductive direction only (HMG-CoA + 2 {hmgr} -> mevalonate + CoA)"})
        rows.append({"stage": stage, "reaction": rid, "action": "added", "gpr": "gene_1025", "bounds": str(r.bounds),
                     "evidence": HMGR_EVIDENCE, "equation": r.build_reaction_string(use_metabolite_names=True)})
    rid = "rxn02064_c0"
    if rid not in model.reactions:
        new = hy.build_db_reaction(model, "rxn02064", rid, {0: "c0"}, (-1000.0, 1000.0),
                                   name="squalene-tetrahymanol cyclase (squalene + H2O -> tetrahymanol), gene_7790")
        s = _side_sign(new, TETRAHYMANOL)
        new.bounds = (0.0, 1000.0) if s > 0 else (-1000.0, 0.0)
        model.add_reactions([new])
        r = model.reactions.get_by_id(rid)
        r.gene_reaction_rule = "gene_7790"
        r.notes.update({"gpr_status": "evidence_gpr(C-5: squalene-tetrahymanol cyclase gene_7790 = JGI 456585)",
                        "cc_full": f"{stage}: added by hand, forward only (EC 4.2.1.123; O2-independent); the Fungi template "
                                   "maps rxn02064 to a wrong role and stores it reversible"})
        rows.append({"stage": stage, "reaction": rid, "action": "added", "gpr": "gene_7790", "bounds": str(r.bounds),
                     "evidence": "SQHop_cyclase_N/C domains; tetrahymanol-type His at the AacSHC Phe601 position; "
                                 "Butkovich 2025 names JGI 456585 as the C. churrovis STC",
                     "equation": r.build_reaction_string(use_metabolite_names=True)})
    for b, g in sorted(TETRAHYMANOL_ROUTE_GENES.items()):
        ids = [r.id for r in model.reactions if r.id.rsplit("_", 1)[0] == b]
        for i in ids:
            r = model.reactions.get_by_id(i)
            act = "present_with_gene"
            if g not in {x.id for x in r.genes}:
                r.gene_reaction_rule = f"({r.gene_reaction_rule}) or {g}" if r.gene_reaction_rule.strip() else g
                act = "gene_added_to_gpr"
            rows.append({"stage": stage, "reaction": i, "action": act, "gpr": r.gene_reaction_rule, "bounds": str(r.bounds),
                         "equation": r.build_reaction_string(use_metabolite_names=True)})
        if not ids:
            rows.append({"stage": stage, "reaction": b, "action": "absent (not added; see C-4a module pass)", "gpr": g})
    for b, lab in sorted(MVA_STEPS.items()):
        ids = [r.id for r in model.reactions if r.id.rsplit("_", 1)[0] == b]
        rows.append({"stage": stage, "reaction": ";".join(ids) or b, "action": "mevalonate step " + ("present" if ids else "ABSENT"),
                     "gpr": " | ".join(model.reactions.get_by_id(i).gene_reaction_rule for i in ids), "evidence": lab,
                     "bounds": " ".join(str(model.reactions.get_by_id(i).bounds) for i in ids)})
    return rows


def make_tetrahymanol_variant(model, coef=TETRAHYMANOL_COEF, base="bio1_nosterol_hemin", vid=TETRAHYMANOL_VARIANT):
    """C-5 biomass: bio1 with the 5 template sterols removed (and UQ8, as in every variant), heme kept and supplied
    (= bio1_nosterol_hemin), plus tetrahymanol cpd03625 at `coef` mmol/gDW (ASSUMPTION). Returns log rows."""
    b = model.reactions.get_by_id(base)
    t = hy._ensure_met(model, TETRAHYMANOL, "c0")
    v = b.copy()
    v.id = vid
    v.name = f"{b.name}; tetrahymanol {coef:g} mmol/gDW (C-5, literature + genome; coefficient an assumption)"
    v.add_metabolites({t: -coef})
    v.notes["biomass_variant"] = (b.notes.get("biomass_variant", "") + f"; tetrahymanol {coef:g} mmol/gDW (de novo, "
                                  "O2-independent: squalene-tetrahymanol cyclase gene_7790)")
    v.bounds = (0, 1000)
    if vid in model.reactions:
        model.remove_reactions([vid])
    model.add_reactions([v])
    mw = t.formula_weight
    return [{"action": "biomass_variant", "id": vid,
             "detail": f"{base} + tetrahymanol {t.id} {coef:g} mmol/gDW (= {coef * mw:.3f} mg/gDW at {mw:.2f} g/mol; "
                       "ASSUMPTION, no measured content) | " + v.notes["biomass_variant"]}]


def net_o2_production_o2_open(model, medium, target):
    """v2 acceptance: O2 uptake opened (EX_cpd00007_e0 -1000..1000) on the simulation medium: (a) maximum net O2
    SECRETION with the biomass closed, (b) at maximum growth, the O2 exchange flux range (FVA). Every value must be
    <= 0 (no net O2 production)."""
    out = {"biomass": target}
    ex = f"EX_{O2}_e0"
    if ex not in model.reactions:
        return dict(out, note="no O2 exchange")
    with model:
        apply_growth_media(model, medium)
        model.reactions.get_by_id(ex).bounds = (-1000.0, 1000.0)
        for r in model.reactions:
            if r.id.startswith("bio"):
                r.bounds = (0, 0)
        model.objective = ex
        model.objective_direction = "max"
        v = model.slim_optimize(error_value=float("nan"))
        out["max_net_O2_secretion_biomass_closed"] = 0.0 if v != v else round(float(v), 9)
    with model:
        apply_growth_media(model, medium)
        model.reactions.get_by_id(ex).bounds = (-1000.0, 1000.0)
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        mu = model.slim_optimize(error_value=float("nan"))
        out["growth_O2_open"] = 0.0 if mu != mu else round(float(mu), 9)
        if mu == mu and mu > 1e-9:
            fva = cobra.flux_analysis.flux_variability_analysis(model, [ex], fraction_of_optimum=1.0)
            out["O2_exchange_FVA_min_at_max_growth"] = round(float(fva.loc[ex, "minimum"]), 9)
            out["O2_exchange_FVA_max_at_max_growth"] = round(float(fva.loc[ex, "maximum"]), 9)
    return out


def _demand(model, cpd_cmp):
    dm = Reaction(f"TEST_DM_{cpd_cmp}", lower_bound=0, upper_bound=1000)
    dm.add_metabolites({model.metabolites.get_by_id(cpd_cmp): -1})
    model.add_reactions([dm])
    return dm


def atp_turnover_at_max_growth(model, medium, target):
    """(growth, ATP-forming flux) at max growth (pFBA): sum of positive ATP production over non-boundary, non-biomass,
    single-compartment reactions (substrate-level phosphorylation and kinases run forward)."""
    with model:
        apply_growth_media(model, medium)
        for r in model.reactions:
            if r.id.startswith("bio") and r.id != target:
                r.bounds = (0, 0)
        model.objective = target
        mu = model.slim_optimize(error_value=float("nan"))
        if mu != mu or mu < 1e-9:
            return 0.0, 0.0
        f = cobra.flux_analysis.pfba(model, fraction_of_optimum=1.0).fluxes
    tot = 0.0
    for r in model.reactions:
        v = float(f[r.id])
        if abs(v) < 1e-12 or r.boundary or r.id.startswith("bio") or len({m.compartment for m in r.metabolites}) > 1:
            continue
        c = sum(co for m, co in r.metabolites.items() if bt.base_id(m) == "cpd00002")
        if c * v > 0:
            tot += c * v
    return round(float(mu), 9), round(tot, 6)


def tetrahymanol_route_checks(model, medium, target=TETRAHYMANOL_VARIANT):
    """C-5 acceptance for the tetrahymanol route (biomass reactions closed in every test):
      1 max tetrahymanol demand on the simulation medium with every O2 / H2O2 / superoxide exchange closed (> 0: the
        route needs no O2) and the O2-containing reactions in its pFBA route (must be none);
      2 tetrahymanol demand with NO carbon uptake (only inorganic ions / H2O / H+): must be 0 (the route makes nothing
        from nothing);
      3 ATP cost: max ATP (CFCMM ATP test, glucose 1, anaerobic) with the tetrahymanol demand fixed at 0 and at 0.01
        mmol per mmol glucose; the route must LOWER the ATP yield (cost > 0), never raise it;
      4 reductant: max NADH/NADPH/reduced-Fd drain with no carbon while tetrahymanol synthesis is open (= 0)."""
    rows = []
    t = f"{TETRAHYMANOL}_c0"
    if t not in model.metabolites:
        return [{"test": "tetrahymanol species absent", "value": None}]
    with model:
        apply_growth_media(model, medium)
        _close_oxidant_exchanges(model)
        for r in model.reactions:
            if r.id.startswith("bio"):
                r.bounds = (0, 0)
        dm = _demand(model, t)
        model.objective = dm
        v = model.slim_optimize(error_value=float("nan"))
        v = 0.0 if v != v else float(v)
        o2r, route = [], []
        if v > 1e-9:
            dm.bounds = (min(v, 1.0), min(v, 1.0))
            model.objective = model.problem.Objective(0)
            f = cobra.flux_analysis.pfba(model).fluxes
            route = sorted(k for k, x in f.items() if abs(x) > 1e-9 and not k.startswith("TEST_"))
            o2r = [k for k in route if any(bt.base_id(m) in (O2, H2O2, SUPEROX) for m in model.reactions.get_by_id(k).metabolites)]
        rows.append({"test": "1 max tetrahymanol demand, simulation medium, O2/H2O2/O2- exchanges closed", "value": round(v, 6),
                     "expected": "> 0", "pass": v > 1e-9,
                     "detail": f"O2/H2O2/O2- reactions in the pFBA route: {o2r or 'none'}; route key steps: " +
                               " ".join(k for k in route if k.rsplit('_', 1)[0] in set(MVA_STEPS) | set(TETRAHYMANOL_ROUTE_GENES)
                                        | set(HMGR_FORMS.values()) | {"rxn02064"})})
        rows.append({"test": "1b O2-dependent reactions carrying flux in that route", "value": len(o2r), "expected": 0,
                     "pass": not o2r, "detail": ";".join(o2r)})
    with model:
        for r in model.boundary:
            if r.id.startswith("EX_"):
                r.bounds = (0.0, 1000.0)
            elif r.id.startswith(("SK_", "DM_")):
                r.bounds = (0, 0)
        for c in ("cpd00001", "cpd00067", "cpd00009", "cpd00013", "cpd00048", "cpd10515", "cpd00971", "cpd00205",
                  "cpd00254", "cpd00099"):
            if f"EX_{c}_e0" in model.reactions:
                model.reactions.get_by_id(f"EX_{c}_e0").bounds = (-1000.0, 1000.0)
        for r in model.reactions:
            if r.id.startswith("bio"):
                r.bounds = (0, 0)
        dm = _demand(model, t)
        model.objective = dm
        v = model.slim_optimize(error_value=float("nan"))
        v = 0.0 if v != v else float(v)
        rows.append({"test": "2 tetrahymanol demand with no carbon source (inorganic ions, H2O, H+ only)", "value": round(v, 9),
                     "expected": 0, "pass": v <= 1e-9})
    res = {}
    for fix in (0.0, 0.01):
        with model:
            # bt.atp_yield closes every non-exchange boundary, so the fixed demand is added after the test set-up
            bt._setup_atp_problem(model, bt.GLUCOSE, False, 1.0, ())
            dm = _demand(model, t)
            dm.bounds = (fix, fix)
            v = model.slim_optimize(error_value=float("nan"))
            res[fix] = None if v != v else round(float(v), 6)
    cost = None if (res[0.0] is None or res[0.01] is None) else round((res[0.0] - res[0.01]) / 0.01, 4)
    rows.append({"test": "3 ATP per glucose (anaerobic, CFCMM test) with tetrahymanol demand 0 / 0.01 per glucose",
                 "value": f"{res[0.0]} / {res[0.01]}", "expected": "second <= first (route costs ATP)",
                 "pass": cost is not None and cost >= -1e-6,
                 "detail": f"ATP cost per tetrahymanol = {cost} mol ATP/mol (from the yield difference)"})
    with model:
        for r in model.boundary:
            if r.id.startswith("EX_"):
                r.bounds = (0.0, 1000.0)
        for c in ("cpd00001", "cpd00067", "cpd00009", "cpd00013", "cpd00048"):
            if f"EX_{c}_e0" in model.reactions:
                model.reactions.get_by_id(f"EX_{c}_e0").bounds = (-1000.0, 1000.0)
        for r in model.reactions:
            if r.id.startswith("bio"):
                r.bounds = (0, 0)
        worst = 0.0
        for red, ox in (("cpd00004", "cpd00003"), ("cpd00005", "cpd00006"), (FD_RED, FD_OX)):
            for cmp in ("c0", "m0"):
                if f"{red}_{cmp}" not in model.metabolites or f"{ox}_{cmp}" not in model.metabolites:
                    continue
                with model:
                    d = Reaction(f"TEST_drain_{red}_{cmp}", lower_bound=0, upper_bound=1000)
                    d.add_metabolites({model.metabolites.get_by_id(f"{red}_{cmp}"): -1,
                                       model.metabolites.get_by_id(f"{ox}_{cmp}"): 1})
                    model.add_reactions([d])
                    model.objective = d
                    v = model.slim_optimize(error_value=0.0)
                    worst = max(worst, float(v))
        rows.append({"test": "4 NADH / NADPH / reduced-Fd drain (c0, m0) with no carbon, tetrahymanol route open",
                     "value": round(worst, 9), "expected": 0, "pass": worst <= 1e-9})
    for x in rows:
        x["biomass"] = target
    return rows


def tetrahymanol_atp_cost(model, step=0.01):
    """mol ATP per mol tetrahymanol: drop of the anaerobic glucose ATP yield (CFCMM test, glucose 1) when a tetrahymanol
    demand of `step` per glucose is forced, divided by `step` (well defined, unlike pFBA flux sums)."""
    t = f"{TETRAHYMANOL}_c0"
    res = {}
    for fix in (0.0, step):
        with model:
            bt._setup_atp_problem(model, bt.GLUCOSE, False, 1.0, ())
            dm = _demand(model, t)
            dm.bounds = (fix, fix)
            v = model.slim_optimize(error_value=float("nan"))
            res[fix] = None if v != v else float(v)
    if res[0.0] is None or res[step] is None:
        return None
    return round((res[0.0] - res[step]) / step, 4)


def tetrahymanol_sensitivity(model, sim_medium, gf_medium, coefs=(0.0, 0.002, 0.005, 0.012), target=TETRAHYMANOL_VARIANT):
    """C-5 sensitivity: the bio1_tetrahymanol_hemin tetrahymanol coefficient set to each value (no re-gapfill): growth on
    the simulation and gapfill media, anaerobic glucose ATP yield, ATP-forming flux at max growth, strict C residual;
    plus the HMGR cofactor alternative (NADH form rxn01500 instead of the NADPH form) at the default coefficient."""
    rows = []
    t = model.metabolites.get_by_id(f"{TETRAHYMANOL}_c0")
    b = model.reactions.get_by_id(target)
    c0 = b.metabolites.get(t, 0.0)
    cost = tetrahymanol_atp_cost(model)
    gam = -sum(c for m, c in b.metabolites.items() if bt.base_id(m) == "cpd00002")
    for coef in coefs:
        with model:
            b.add_metabolites({t: -coef - c0})
            mu = growth(model, sim_medium, target)
            y = bt.atp_yield(model, bt.GLUCOSE, False, pfba=False).get("yield_")
            sc = strict_carbon_balance(model, sim_medium, target)
            rows.append({"case": f"tetrahymanol {coef:g} mmol/gDW" + (" (default)" if abs(coef - TETRAHYMANOL_COEF) < 1e-12 else ""),
                         "coef": coef, "mg_per_gDW": round(coef * t.formula_weight, 3),
                         "growth_simulation_medium": mu, "growth_gapfill_medium": growth(model, gf_medium, target),
                         "ATP_per_glucose_anaerobic": y, "ATP_cost_mol_per_mol_tetrahymanol": cost,
                         "tetrahymanol_ATP_cost_mmol_per_gDW": None if cost is None else round(coef * cost, 5),
                         "percent_of_bio1_ATP_(GAM)": None if cost is None else round(100 * coef * cost / gam, 3),
                         "tetrahymanol_flux_at_max_growth": round(coef * mu, 9),
                         "strict_C_residual": sc.get("residual")})
    alt = HMGR_FORMS["NADH" if HMGR_COFACTOR == "NADPH" else "NADPH"]
    cur = f"{HMGR_FORMS[HMGR_COFACTOR]}_c0"
    with model:
        new = hy.build_db_reaction(model, alt, f"{alt}_c0", {0: "c0"}, (-1000.0, 1000.0))
        new.bounds = (-1000.0, 0.0) if _side_sign(new, "cpd00292") > 0 else (0.0, 1000.0)
        model.add_reactions([new])
        if cur in model.reactions:
            model.reactions.get_by_id(cur).bounds = (0.0, 0.0)
        mu = growth(model, sim_medium, target)
        y = bt.atp_yield(model, bt.GLUCOSE, False, pfba=False).get("yield_")
        rows.append({"case": f"HMGR cofactor alternative: {alt} ({'NADH' if HMGR_COFACTOR == 'NADPH' else 'NADPH'}) instead "
                             f"of {cur}, tetrahymanol {TETRAHYMANOL_COEF:g}", "coef": TETRAHYMANOL_COEF,
                     "growth_simulation_medium": mu, "growth_gapfill_medium": growth(model, gf_medium, target),
                     "ATP_per_glucose_anaerobic": y, "ATP_cost_mol_per_mol_tetrahymanol": tetrahymanol_atp_cost(model)})
    with model:
        if cur in model.reactions:
            model.reactions.get_by_id(cur).bounds = (0.0, 0.0)
        rows.append({"case": f"HMGR blocked ({cur} off): tetrahymanol route closed", "coef": TETRAHYMANOL_COEF,
                     "growth_simulation_medium": growth(model, sim_medium, target),
                     "growth_gapfill_medium": growth(model, gf_medium, target)})
    return rows
