"""Phanerochaete chrysosporium (Phchr4_2) FULL-GENE integration chain. READ-ONLY with respect to KBase.

Input: the Track A v2 full-gene draft (exact emulation of kb_fungalmodeling release default_temp, platform-verified):
  trackA_v2/results/full/Phchr4_2_full.fbamodel.json   (1,195 reactions, 689 genes, every stored direction reversible)

Stages (each one changes the model of the previous stage; ATP matrix + all-compartment energy/redox/O2 audits after
EVERY stage -> results/stage_table.tsv; stage models -> models/pc_full_<stage>.json):
  s0  load draft + direction_report                         (no change)
  s1  restore_directions (CFCMM / rules / Fungi template) + all-compartment audits        (un-fitted)
  s2  CFCMM ETC graft with P1 (CI from KOfam), P2 (gpr_ko_supported), P3 (AOX gene_8346) GPRs + audits;
      then m0 H+ bookkeeping (round-2 a1) + audits.  Diagnostic rows (not carried forward): round-2 a2 constraints,
      Cyb2 rxn00145_m0 closed, CI core-7 GPR
  s3  quinone (one Q6 pool in m0) + acetate routes (P5) + acetyl-carnitine carrier gene (P4) + audits
  s4  V1 vitamin-biosynthesis reactions with full-proteome KOfam gene support (propagation gaps), then (v2) the A1
      amino-acid pass (aa_pass.py: KEGG amino-acid modules, same rule as V1/F4) + audits
  s5  X1 mechanism-split extracellular reactions (full_annotation/dbcan gpr_recommended; AA9 oxidative) + audits
  s6  ATP-safe MSGapfill ONCE on MaltExtract_aerobic_gapfill (vitamin-open) + audits
  s7  ATP-safe MSGapfill of the remainder on the SIMULATION medium MaltExtract_aerobic (V1) + audits
  s8  acceptance audits (per-exchange ATP/C, carbon balance, no-carbon ATP/electrons, O2/H2O2 with O2 closed)
  s9  scenarios on MaltExtract_aerobic (blank/+cellulose/+GFCA/+SACA) + E1 expression (E-Flux shared normaliser,
      GIMME, pFBA/FVA agreement)

  python -I pc_full.py [--from-stage s3] [--to-stage s9] [--ds SACA=2.45,GFCA=1.8] [--skip-fva]
Environment (set by run_pc_full.sh): BIOT_MSDB_DIR (pinned ModelSEED snapshot), BIOT_TPM_ANNO, GRB_LICENSE_FILE.
No benchmark value is used as a target anywhere; greedy_overyield_fix is never called.

Version 2 (2026-11-20, user decisions D1-D3; v2_fixes.py, aa_pass.py):
  D1  s1: gene_10045 (KOfam K00467 lactate 2-monooxygenase) dropped from rxn00499_c0 (NAD-L-LDH); the gene-less reaction
      is removed and blacklisted for gapfill
  D2  s1: glycogen = one glucosyl residue C6H10O5 in every compartment; glycogen reactions element-balanced (H2O added to
      r0441_e0); glycogen and oligomer-polymer hydrolases hydrolysis-only; bio1 glycogen rescaled at constant mass
      (0.347863 mmol C24H42O21 = 231.88 mg/gDW = 1.430104 mmol C6H10O5); s8: strict carbon balance
  D3  s1: amino-acid route namespace bridge (custom L-2-aminoadipate s-0861 -> cpd00705); s4: A1 amino-acid pass;
      s7/s8: prototrophy on the amino-acid-free defined medium KirkDefined_aerobic (media/scripts/build_defined_media.py)

Version 3 (2026-11-24, task T3; v3_gpr.py):
  s7  after the s7 gapfill and audits: every open gene-less reaction (gapfilled or not; transports only through a
      transporter KO; never exchanges, biomass, pseudo tokens or spontaneous steps) gets GPR = OR(genes KOfam-ASSIGNED,
      score/threshold >= 1, any rank, to a KO whose EC equals one of its full ModelSEED-DB ECs) - the Caecom1 v2 C-4b
      rule; gpr_status 'kofam_gene(EC-exact)', 'secondary_ec' flag for a subset match on a multi-EC DB record.
      GPRs only: no bound, stoichiometry or reaction changes (s7_v3_kofam_gpr_attachments.tsv)
  s8  census of every reaction without a GPR (category, EC-exact genes, best sub-threshold KOfam hit, flux)

Version 4 (2026-12-23, user decisions; v4_links.py):
  s1  r-14-hm_c0 (thiamin diphosphate from dTDP, a namespace mis-mapping) blocked: thiamine is uptake-only
  s7  4 approved gene links through the KEGG reaction (ferrochelatase, ERG1, COQ4, ERG25); GPRs only
  media: thiamine uptake cap 0.02 mmol/gDW/h in MaltExtract_aerobic and KirkDefined_aerobic (media/README.md)
"""
import argparse
import collections
import csv
import json
import logging
import math
import os
import sys
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
os.environ.setdefault("BIOT_DOMAIN_SOURCE", "full")          # media_connect: full-proteome Pfam/COG evidence
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts"))
sys.path.insert(0, HERE)
warnings.filterwarnings("ignore")

import cobra  # noqa: E402

cobra.Configuration().processes = int(os.environ.get("BIOT_PROCESSES", "4"))   # FVA workers (poplar is shared)

import pc_steps as ps  # noqa: E402
from common import apply_media_json, bt, load_media_json, msdb_compounds, msdb_reactions, write_tsv  # noqa: E402
import atp_safe_gapfill as asg  # noqa: E402
import carbon_audit as ca  # noqa: E402
import extracellular as xc  # noqa: E402
import media_connect as mc  # noqa: E402
import evidence as ev  # noqa: E402
import aa_pass as aa  # noqa: E402
import v2_fixes as v2  # noqa: E402
import v3_gpr as v3g  # noqa: E402
import v4_links as v4  # noqa: E402

for _n in ("cobra", "modelseedpy", "cobrakbase", "optlang", "gurobipy", "biot_model_tools", "atp_safe_gapfill",
           "extracellular_gapfill_pc"):
    logging.getLogger(_n).setLevel(logging.ERROR)

DRAFT = os.path.join(PIPE, "trackA_v2", "results", "full", "Phchr4_2_full.fbamodel.json")
DRAFT_REF = "trackA_v2_full/Phchr4_2_full/1"
RES = os.environ.get("PC_FULL_RESULTS") or os.path.join(HERE, "results")
MODELS = os.environ.get("PC_FULL_MODELS") or os.path.join(HERE, "models")
DBCAN = os.path.join(PIPE, "full_annotation", "dbcan")
ROUND2_TABLE = os.path.join(PIPE, "extracellular_gapfill_pc", "results", "stage_table.tsv")
os.makedirs(RES, exist_ok=True)
os.makedirs(MODELS, exist_ok=True)
ps.PC_RES = RES                       # every pc_steps helper writes here (never into the round-2 results)
ORDER = ["s0", "s1", "s2", "s3", "s4", "s5", "s6", "s7", "s8", "s9"]
TABLE = os.path.join(RES, "stage_table.tsv")
META = os.path.join(RES, "pc_full_meta.json")
TOL = 1e-6
DIAG_ROWS = []      # s8 diagnostics on the final model (appended to the stage table)


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def out(name):
    return os.path.join(RES, name)


def wtsv(rows, name):
    write_tsv(rows, out(name))


def notes(m):
    return m.notes.setdefault("pc_chain", {"protect": [], "stages": []})


def protect_add(m, ids):
    n = notes(m)
    n["protect"] = sorted(set(n["protect"]) | set(ids))


# ----------------------------------------------------------------------------------------------------------------
# solver hygiene on a shared machine: every solver object single-thread + deterministic (MSGapfill copies the model)
# ----------------------------------------------------------------------------------------------------------------
_orig_make_gapfiller = asg.make_gapfiller


def _make_gapfiller_det(model, *a, **k):
    gf, info = _orig_make_gapfiller(model, *a, **k)
    bt.make_deterministic(gf.gfmodel)
    # template candidates may not run in an O2- or H2O2-FORMING direction of an O2/H2O2-consuming enzyme (oxidases,
    # oxygenases, peroxidases are irreversible). Without this the s6 gapfill met the O2 demand of sterol/heme synthesis by
    # reversed oxidases (rxn00056 '<', rxn00962 '<', rxn01401 '<', ...) instead of adding O2 diffusion - the C. churrovis
    # internal-O2 artefact class. Logged in the stage info.
    blocked = []
    for r in gf.gfmodel.reactions:
        if r.id in model.reactions or r.boundary:
            continue
        for sgn in (1, -1):
            if _oxygen_forming(r, sgn) and ((sgn > 0 and r.upper_bound > 0) or (sgn < 0 and r.lower_bound < 0)):
                if sgn > 0:
                    r.upper_bound = 0.0
                else:
                    r.lower_bound = 0.0
                blocked.append(f"{r.id}:{'fwd' if sgn > 0 else 'rev'}")
    info["oxygen_forming_directions_blocked"] = len(blocked)
    GATE["oxygen_blocked"] = sorted(blocked)
    # verifier fixes F2/F3 (as cc_gapfill db_direction_filter): candidates restricted to their ModelSEED-DB direction
    # (H2O-tolerant orientation; shared whitelist), the DIRECTION_CORRECTIONS and the oxidant rule
    pool = []
    for r in sorted(gf.gfmodel.reactions, key=lambda x: x.id):
        if r.id in model.reactions or r.boundary or r.id.startswith(("EX_", "DM_", "SK_", "bio")):
            continue
        before = tuple(r.bounds)
        b = r.id.rsplit("_", 1)[0]
        cs = bt.correction_direction(r)
        if cs is not None:
            r.bounds = (0.0, max(r.upper_bound, 0.0)) if cs > 0 else (min(r.lower_bound, 0.0), 0.0)
        elif b not in PC_DB_WHITELIST:
            d = bt.db_direction(r)
            if d == ">" and r.lower_bound < 0:
                r.lower_bound = 0.0
            elif d == "<" and r.upper_bound > 0:
                r.upper_bound = 0.0
        if b in ELECTRON_CREATING:
            r.bounds = (0.0, 0.0)
        for fn in (bt.oxidant_direction, bt.carboxylase_direction, bt.hydrolysis_rule_direction):
            so = fn(r)
            if so is not None:
                if so > 0 and r.lower_bound < 0:
                    r.lower_bound = 0.0
                elif so < 0 and r.upper_bound > 0:
                    r.upper_bound = 0.0
        if tuple(r.bounds) != before:
            pool.append(f"{r.id}:{before}->{tuple(r.bounds)}")
    info["candidate_direction_restrictions"] = len(pool)
    GATE["pool_restricted"] = pool
    return gf, info


asg.make_gapfiller = _make_gapfiller_det
asg.PC_EXTRA_BLACKLIST.update(v2.LDH_GAPFILL_BLACKLIST)      # v2 D1: the gene-less NAD-L-LDH is not re-added by gapfill
DEFINED_MEDIUM = "KirkDefined_aerobic"                      # v2 D3: amino-acid-free defined medium (prototrophy tests)

# ATP-safe acceptance on a GAPPY base. Round 2 capped every ATP check at its pre-gapfill value (the fixture base already
# respired: glucose aerobic 30). The full-gene draft has no gene-less transporters (keep_nogene_rxn=0), e.g. no
# mitochondrial pyruvate carrier, so its pre-gapfill aerobic yield is substrate-level only, and that cap would reject
# every reaction that reconnects respiration. For the AEROBIC carbon checks the cap is therefore max(pre-gapfill value,
# the substrate's electron-based ceiling bt.substrate_ceiling at the network's own P/O) - an independent bound, no CFCMM
# value. Acetate: the round-2 constant 8.25 (a CFCMM value) is replaced by the same electron ceiling. Unchanged: no-carbon
# checks (0), anaerobic glucose (pre-gapfill value), growth without carbon, joint co-feeding ATP/carbon screens.
ELECTRON_CAP_CHECKS = {"glucose_aerobic": ("cpd00027", 6), "glucose_aerobic_noCI": ("cpd00027", 6),
                       "acetate_aerobic": ("cpd00029", 2)}
GATE = {}
_orig_atp_violations = asg.atp_violations


def _atp_violations_full(prof, baseline, tol=1e-6):
    b2 = dict(baseline)
    for k, cap in GATE.get("caps", {}).items():
        if k in b2 and not k.startswith("acetate"):
            b0 = b2[k] if (b2[k] is not None and b2[k] == b2[k]) else 0.0
            b2[k] = max(b0, cap)
    return _orig_atp_violations(prof, b2, tol)


asg.atp_violations = _atp_violations_full


def set_gate(m, po_e):
    caps = {}
    for k, (cpd, nC) in ELECTRON_CAP_CHECKS.items():
        mid = f"{cpd}_e0"
        if mid in m.metabolites:
            c, _ = bt.substrate_ceiling(m.metabolites.get_by_id(mid), nC, po_e)
            if c is not None:
                caps[k] = round(c, 6)
    GATE["caps"] = caps
    if "acetate_aerobic" in caps:
        asg.ACETATE_CAP = caps["acetate_aerobic"]
    return caps


# ----------------------------------------------------------------------------------------------------------------
# audits used after every model-changing stage (all compartments)
# ----------------------------------------------------------------------------------------------------------------
def atp_compartments(m):
    return sorted({x.compartment for x in m.metabolites
                   if all(f"{c}_{x.compartment}" in m.metabolites
                          for c in (bt.ATP, bt.ADP, bt.PI, bt.H2O, bt.HPLUS))})


def audit_atp_other_compartments(m, protect, max_iter=200):
    """audit_energy_cycles maximises c0 ATP only; this applies the SAME fix rule (bt._choose_fix priority) to no-carbon
    ATP hydrolysis in every other compartment with ATP/ADP/Pi/H2O/H+ (aerobic and anaerobic, CFCMM H+ convention)."""
    rows, it = [], 0
    for c in [x for x in atp_compartments(m) if x != "c0"]:
        for aer in (True, False):
            while it < max_iter:
                with m:
                    atp_rxn, sign, _ = bt._setup_atp_problem(m, None, aer, 1.0, (), compartment=c)
                    obj_id = atp_rxn.id
                    v = m.slim_optimize(error_value=float("nan"))
                    fl = bt._pfba_at(m, atp_rxn, sign, min(v, 1.0)) if (v == v and v > TOL) else None
                if not (v == v and v > TOL):
                    rows.append({"iter": it, "condition": f"atp_no_carbon:{c}:aer={aer}", "atp_before": 0.0 if v == v else "infeasible",
                                 "action": "clean"})
                    break
                fl = fl[[k for k in fl.index if k in m.reactions]]
                pick = bt._choose_fix(m, fl, set(protect) | {obj_id})
                if pick is None:
                    rows.append({"iter": it, "condition": f"atp_no_carbon:{c}:aer={aer}", "atp_before": v, "action": "no_candidate"})
                    break
                r, sgn, cat = pick
                before = r.bounds
                if sgn > 0:
                    r.upper_bound = 0
                else:
                    r.lower_bound = 0
                route = [f"{k}:{round(float(x), 3)}" for k, x in fl.items() if abs(x) > 1e-7 and not m.reactions.get_by_id(k).boundary]
                rows.append({"iter": it, "condition": f"atp_no_carbon:{c}:aer={aer}", "atp_before": round(float(v), 4),
                             "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id),
                             "action": "forbid_forward" if sgn > 0 else "forbid_reverse", "category": cat,
                             "bounds_before": str(before), "bounds_after": str(r.bounds),
                             "equation": r.build_reaction_string()[:200], "route_size": len(route), "route": " ".join(route)[:1500]})
                it += 1
    return rows


def all_redox_carriers(m):
    """REDOX_DRAIN_PAIRS (NADH, NADPH, ubiquinol-6/-8, generic QH2, FADH2) in EVERY compartment that has both forms."""
    out_ = []
    for red, ox, h in bt.REDOX_DRAIN_PAIRS:
        for x in sorted(m.metabolites, key=lambda y: y.id):
            if bt.base_id(x) == red and f"{ox}_{x.compartment}" in m.metabolites:
                out_.append((f"{ox}_{x.compartment}", x.id, h))
    return out_


O2_IDS, H2O2_IDS = ("cpd00007",), ("cpd00025",)


def _oxygen_forming(r, sgn):
    """True when reaction r, run in direction sgn, forms O2 or H2O2 against its chemistry: O2 net production by
    anything but catalase-type dismutation (only H2O2 consumed), or H2O2 net production without O2 consumption
    (peroxidase / thioredoxin peroxidase run backwards). Transport reactions (same species, 2 compartments) excluded."""
    if len({x.compartment for x in r.metabolites}) > 1:
        return False
    net = collections.defaultdict(float)
    for x, c in r.metabolites.items():
        net[bt.base_id(x)] += sgn * c
    o2, h2o2 = net.get("cpd00007", 0.0), net.get("cpd00025", 0.0)
    if o2 > 1e-9:
        others_consumed = [k for k, v in net.items() if v < -1e-9 and k not in ("cpd00025",)]
        return not (h2o2 < 0 and not others_consumed)          # catalase 2 H2O2 -> O2 + 2 H2O allowed
    if h2o2 > 1e-9:
        return not (o2 < -1e-9)                                 # oxidase O2 -> H2O2 allowed
    return False


def _pick(m, fl, prot):
    """Fix choice for creation audits: an O2/H2O2-forming direction of an O2/H2O2-consuming enzyme first (chemistry:
    oxidases/peroxidases are irreversible), else biot_model_tools._choose_fix (mode 'redox')."""
    ox = sorted((rid for rid, v in fl.items() if abs(v) > 1e-7 and rid in m.reactions and rid not in prot
                 and not m.reactions.get_by_id(rid).boundary
                 and _oxygen_forming(m.reactions.get_by_id(rid), 1 if v > 0 else -1)),
                key=lambda k: (len(m.reactions.get_by_id(k).genes) > 0, -abs(fl[k]), k))
    if ox:
        return m.reactions.get_by_id(ox[0]), (1 if fl[ox[0]] > 0 else -1), \
            "O2/H2O2-forming direction of an O2/H2O2-consuming enzyme (oxidase/peroxidase run backwards)"
    return bt._choose_fix(m, fl, prot, mode="redox")


def _creation_loop(m, prot, tests, max_iter=300):
    """tests: [(label, setup(m) -> objective reaction)] ; each must be 0. Same logging as the biot_model_tools audits."""
    rows, it = [], 0
    for label, setup in tests:
        while it < max_iter:
            with m:
                obj = setup(m)
                v = m.slim_optimize(error_value=float("nan"))
                fl = None
                if v == v and v > TOL:
                    obj.bounds = (min(v, 1.0), min(v, 1.0))
                    m.objective = m.problem.Objective(0)
                    fl = cobra.flux_analysis.pfba(m, fraction_of_optimum=1.0).fluxes
                    fl = fl[[k for k in fl.index if not k.startswith("TEST_")]]
            if not (v == v and v > TOL):
                rows.append({"iter": it, "condition": label, "atp_before": 0.0 if v == v else "infeasible", "action": "clean"})
                break
            fl = fl[[k for k in fl.index if k in m.reactions]]
            pick = _pick(m, fl, prot)
            if pick is None:
                rows.append({"iter": it, "condition": label, "atp_before": v, "action": "no_candidate"})
                break
            r, sgn, cat = pick[:3]
            before = r.bounds
            if sgn > 0:
                r.upper_bound = 0
            else:
                r.lower_bound = 0
            route = [f"{k}:{round(float(x), 3)}" for k, x in fl.items() if abs(x) > 1e-7 and not m.reactions.get_by_id(k).boundary]
            rows.append({"iter": it, "condition": label, "atp_before": round(float(v), 4), "reaction": r.id,
                         "kbase_id": r.notes.get("kbase_id", r.id), "action": "forbid_forward" if sgn > 0 else "forbid_reverse",
                         "category": cat, "bounds_before": str(before), "bounds_after": str(r.bounds),
                         "equation": r.build_reaction_string()[:200], "route_size": len(route), "route": " ".join(route)[:1500]})
            it += 1
    return rows


def audit_creation(m, prot):
    """Electron creation (drain of every reduced carrier in every compartment, no carbon, aerobic/anaerobic, CO2 open)
    and O2/H2O2 creation with the O2 exchange closed (every uptake open = worst case; every compartment)."""
    tests = []
    for ox_, red, h in all_redox_carriers(m):
        for aer in (True, False):
            def setup(mm, ox_=ox_, red=red, h=h, aer=aer):
                bt.relax_maintenance(mm)
                for r in mm.reactions:
                    if r.id.startswith("bio") or "biomass" in (r.name or "").lower():
                        r.bounds = (0, 0)
                bt.apply_media(mm, bt.atp_test_media(None, aer))
                t = cobra.Reaction("TEST_drain")
                st = {mm.metabolites.get_by_id(red): -1, mm.metabolites.get_by_id(ox_): 1}
                hid = f"cpd00067_{red.rsplit('_', 1)[-1]}"
                if h and hid in mm.metabolites:
                    st[mm.metabolites.get_by_id(hid)] = 1
                t.add_metabolites(st)
                t.bounds = (0, 1000)
                mm.add_reactions([t])
                mm.objective = t
                return t
            tests.append((f"electron_creation:{red}:aer={aer}", setup))
    for cpd in ("cpd00007", "cpd00025"):
        for x in sorted(m.metabolites, key=lambda y: y.id):
            if bt.base_id(x) != cpd:
                continue
            def setup(mm, mid=x.id):
                for r in mm.reactions:
                    if r.id.startswith("bio") or "biomass" in (r.name or "").lower():
                        r.bounds = (0, 0)
                for r in mm.boundary:
                    r.bounds = (-1000, 1000)
                    if any(y.id.startswith(("cpd00007_", "cpd00025_")) for y in r.metabolites):
                        r.bounds = (0, 0)      # O2 closed both ways; H2O2 uptake closed (else trivially 'made')
                t = cobra.Reaction("TEST_DM_oxygen")
                t.add_metabolites({mm.metabolites.get_by_id(mid): -1})
                t.bounds = (0, 1000)
                mm.add_reactions([t])
                mm.objective = t
                return t
            tests.append((f"oxygen_creation_O2closed:{x.id}", setup))
    return _creation_loop(m, prot, tests)


def full_audit(m, stage, extra_protect=()):
    """The round-2 'ATP test after every edit' rule with the benchmark-free audits, extended to every compartment:
    no-carbon ATP cycles (c0 + all other compartments), electron sinks (all carriers, all compartments), cheap NAD(P)H
    shuttles and PPi energy. Fix priority = biot_model_tools._choose_fix (ModelSEED DB direction first); every pick
    logged. Gene-evidenced additions of this chain and rule-oriented reactions are protected."""
    protect_add(m, extra_protect)
    prot = set(notes(m)["protect"])
    a = bt.audit_energy_cycles(m, protect=prot)
    a += audit_atp_other_compartments(m, prot)
    a += bt.audit_redox_sinks(m, carriers=all_redox_carriers(m), protect=prot)
    a += bt.audit_redox_shuttles(m, protect=prot)
    a += bt.audit_ppi_energy(m, protect=prot)
    a += audit_creation(m, prot)
    a += bt.audit_energy_cycles(m, protect=prot)           # re-check c0 after the other fixes
    for x in a:
        x["stage"] = stage
    wtsv(a, f"{stage}_audit_log.tsv")
    return [f"{x['reaction']}:{x['action']}:{str(x.get('category', ''))[:50]}" for x in a if x.get("reaction")]


# ----------------------------------------------------------------------------------------------------------------
# stage-table row
# ----------------------------------------------------------------------------------------------------------------
def model_counts(m):
    internal = [r for r in m.reactions if not r.boundary]
    open_ = [r for r in internal if r.bounds != (0, 0)]
    return {"n_reactions_internal": len(internal), "n_open_internal": len(open_), "n_genes": len(m.genes),
            "n_open_geneless": sum(1 for r in open_ if not r.genes and not r.id.startswith("bio")),
            "n_open_reversible": sum(1 for r in open_ if r.lower_bound < 0 < r.upper_bound)}


def stage_row(m, stage, label, note, n_changes, kos_extra=None):
    rows = ps.matrix(m, f"pc_full_{stage}")
    wtsv(rows, f"{stage}_atp_matrix.tsv")
    an = bt.atp_from_nothing_by_compartment(m)
    wtsv(an, f"{stage}_atp_from_nothing_by_compartment.tsv")
    rx = bt.redox_creation_report(m)
    wtsv(rx, f"{stage}_redox_creation.tsv")
    oo = ev.o2_h2o2_creation(m, bt)
    wtsv(oo, f"{stage}_o2_h2o2_creation_O2closed.tsv")
    r = ps.table_row(stage, rows, label, note, n_changes)
    r.update(model_counts(m))
    r["atp_from_nothing_fail(of)"] = f"{sum(not x['pass'] for x in an)}/{len(an)}"
    r["atp_from_nothing_max"] = max((x["max_ATP_no_carbon"] or 0) for x in an) if an else None
    r["atp_from_nothing_compartments"] = ",".join(sorted({x["compartment"] for x in an}))
    r["redox_creation_fail(of)"] = f"{sum(not x['pass'] for x in rx)}/{len(rx)}"
    r["O2_H2O2_creation_fail(of)"] = f"{sum(not x['pass'] for x in oo)}/{len(oo)}"
    r["O2_H2O2_creation_max"] = max((x["max_production_O2_closed"] or 0) for x in oo) if oo else None
    dv = bt.db_violations(m, whitelist=PC_DB_WHITELIST)
    ox = oxidant_forming_open(m)
    r["db_direction_violations(open, non-whitelisted)"] = len(dv)
    r["oxidant_forming_open_directions"] = len(ox)
    r["oxidant_forming_open_ids"] = ";".join(ox)[:400]
    return r, rows


def label_for(stage, met, diag=None):
    if diag == "fitted":
        return f"DIAGNOSTIC fitted/benchmark-informed ({met}/6 CFCMM glucose targets); not carried forward"
    if diag:
        return f"DIAGNOSTIC sensitivity ({met}/6); not carried forward"
    return (f"independent, un-fitted ({met}/6 CFCMM glucose targets reproduced; no benchmark-targeted step)"
            if met < 6 else "validated (6/6 CFCMM glucose targets; no benchmark-targeted step)")


# ----------------------------------------------------------------------------------------------------------------
# stages
# ----------------------------------------------------------------------------------------------------------------
def stage_s0():
    m = bt.load_fbamodel_file(DRAFT, DRAFT_REF, name="Phchr4_2_full_trackA_v2", sort=True)
    m.id = "Phchr4_2_pc_full"
    # run_full.sh determinism fix: load_fbamodel_file stores the ABSOLUTE draft path, so every stage model differed
    # between run directories; record it relative to the kbase_pipeline root instead (no reader of this note)
    m.notes["source_file"] = os.path.relpath(DRAFT, PIPE)
    d = json.load(open(DRAFT))
    dr = bt.direction_report(d)
    dr["ref"] = DRAFT_REF + " (" + os.path.relpath(DRAFT, PIPE) + ")"
    dr["stored_direction_counts"] = json.dumps(dr["stored_direction_counts"])
    wtsv([dr], "s0_direction_report.tsv")
    notes(m)["stages"] = ["s0"]
    # gene checks: every model gene is a JGI gene_N of Phchr4_2 (KO table covers all 12,256)
    info = {"direction_report": dr, "n_reactions": len(m.reactions), "n_genes": len(m.genes), "n_changes": 0,
            "jgi_names_loaded": len(mc._jgi_names()), "domain_source": mc.DOMAIN_SOURCE,
            "domain_hits_accessions": len(mc._domain_hits())}
    if info["jgi_names_loaded"] == 0:
        raise RuntimeError("JGI product names not loaded (set BIOT_TPM_ANNO): CAT/ACS gene evidence would be empty")
    return m, info


# verifier fixes (integration round 2): shared direction layers from atp_harness/biot_model_tools
PC_DB_WHITELIST = dict(bt.DB_DIRECTION_WHITELIST)       # shared table (GAPDH, SDH, G3PDH, GDA, SCS, ERG6, ...); one Pc-only entry below
# integration round 3 (adversarial verifier): sulfur assimilation. Pc-only and gene-gated (C. churrovis has no MET3 gene).
PC_DB_WHITELIST["rxn00379"] = (
    "ATP sulfurylase MET3 (EC 2.7.7.4; KOfam K00958 gene_4620, gene_4973, rank 1). DB '<' (APS + PPi -> ATP + sulfate) is the "
    "equilibrium direction of the isolated reaction; in sulfate assimilation the enzyme runs ATP + sulfate -> APS + PPi, pulled "
    "by pyrophosphatase and APS kinase (MET14, K00860 gene_4828). Enforcing '<' (round-2 F3) removed the only sulfate -> sulfide "
    "entry. Set to the APS-forming direction by PC_CORRECTIONS when the reaction has a GPR.")
PC_CORRECTIONS = {"rxn00379": ("cpd00193", "ATP sulfurylase MET3: APS-forming (sulfate-activating) direction; see PC_DB_WHITELIST.")}
# v2 D2: glycogen hydrolases hydrolysis-only (product = the glucose species); rxn13297's DB entry ('<', glucose ->
# glycogen) is mass-imbalanced (MI:C:-18) and would polymerise free glucose without UDP-glucose
PC_DB_WHITELIST["rxn13297"] = v2.GLYCOGEN_HYDROLASES["rxn13297"][1]
PC_CORRECTIONS.update({k: v for k, v in v2.GLYCOGEN_HYDROLASES.items()})
# v2 D2 (polymers outside bio1): extracellular hydrolases whose polymer is written as an oligomer (mannan C18H32O16,
# starch C12) giving ONE monosaccharide; run backwards they polymerise a free sugar without activation and create 12 / 6 C
# per unit (strict carbon-creation LP 120 C-mmol/gDW/h on the defined medium through r1050_e0 + EX_cpd11685_e0)
PC_CORRECTIONS.update({
    "r1050": ("cpd00138", "extracellular mannanase (gene_9133): hydrolysis direction only (mannan + H2O -> mannose); the "
                          "reverse polymerises free mannose and creates 12 C per unit (v2 D2)"),
    "r0442": ("dglc-e", "extracellular glucoamylase (gene_7884): hydrolysis direction only (starch + H2O -> glucose); the "
                        "reverse polymerises free glucose and creates 6 C per unit (v2 D2)")})
# custom draft species that split the cysteine route from the ModelSEED species (round-3 verifier). The Track A draft's
# CGL r-0339 / CBL r-0337 consume the custom 'L-cystathionine' s-0888, which nothing in the Phchr4_2 draft makes (the Cc
# draft has the custom CBS copy r-0338 that does; Pc has only CBS rxn00953 -> cpd00424), and CBS serine-sulfhydrase r910
# consumes the custom 'Hydrogen sulfide' m252 (n_reactions 1) instead of cpd00239 made by sulfite reductase rxn34008.
SULFUR_NAMESPACE = [("r__DASH__0337_c0", "s-0888_c0", "cpd00424_c0", "L-cystathionine (custom s-0888) = ModelSEED cpd00424 (KEGG C02291)"),
                    ("r__DASH__0339_c0", "s-0888_c0", "cpd00424_c0", "L-cystathionine (custom s-0888) = ModelSEED cpd00424 (KEGG C02291)"),
                    ("r910_c0", "m252_c0", "cpd00239_c0", "Hydrogen sulfide (custom m252) = ModelSEED cpd00239 (H2S)")]
# canonical fungal sulfide incorporation missing from the draft (propagation gap): O-acetylhomoserine sulfhydrylase MET17
SULFUR_ADDITIONS = {"rxn00952_c": ("gene_2824 or gene_7816", "O-acetylhomoserine (thiol)-lyase MET17 (EC 2.5.1.49): KOfam "
                                   "K01740 rank 1 for gene_2824 (score/threshold 1.778) and gene_7816 (1.704); Fungi template "
                                   "and ModelSEED DB direction '>' (O-acetyl-L-homoserine + H2S -> L-homocysteine + acetate).")}


def sulfur_route_fixes(m):
    """Round-3 verifier fix (s1, before restore_directions): namespace bridge of the cysteine route + MET17 addition."""
    rows = []
    for rid, old, new, why in SULFUR_NAMESPACE:
        if rid not in m.reactions or old not in m.metabolites or new not in m.metabolites:
            rows.append({"reaction": rid, "action": "skipped (reaction or species absent)", "old": old, "new": new})
            continue
        r = m.reactions.get_by_id(rid)
        o, n = m.metabolites.get_by_id(old), m.metabolites.get_by_id(new)
        if o not in r.metabolites:
            rows.append({"reaction": rid, "action": "skipped (species not in reaction)", "old": old, "new": new})
            continue
        before = r.build_reaction_string()
        c = r.metabolites[o]
        r.add_metabolites({o: -c, n: c})
        bt._note_append(r, "sulfur_namespace", f"s1: {old} -> {new} (round-3 verifier)")
        rows.append({"reaction": rid, "action": "species_replaced", "old": old, "new": new, "justification": why,
                     "gpr": r.gene_reaction_rule, "equation_before": before, "equation_after": r.build_reaction_string()})
    tpl, _ = asg.load_fungi_template()
    for tid, (gpr, why) in sorted(SULFUR_ADDITIONS.items()):
        rid = tid + "0"
        if rid in m.reactions:
            rows.append({"reaction": rid, "action": "present"})
            continue
        r = tpl.reactions.get_by_id(tid).to_reaction(m, "0")
        m.add_reactions([r])
        r = m.reactions.get_by_id(rid)
        r.bounds = (0.0, 1000.0)
        r.gene_reaction_rule = gpr
        r.notes.update({"added_by": "pc_full s1: gene-supported sulfur-route addition (round-3 verifier)", "evidence": why})
        rows.append({"reaction": rid, "action": "added", "justification": why, "gpr": gpr,
                     "equation_after": r.build_reaction_string()})
    return rows


def apply_pc_corrections(m, stage, only_ids=None):
    rows = []
    for r in sorted(m.reactions, key=lambda x: x.id):
        b = r.id.rsplit("_", 1)[0]
        if b not in PC_CORRECTIONS or (only_ids is not None and r.id not in only_ids) or r.bounds == (0, 0) \
                or not r.gene_reaction_rule.strip():
            continue
        c = sum(co for x, co in r.metabolites.items() if bt.base_id(x) == PC_CORRECTIONS[b][0])
        if abs(c) < 1e-12:
            continue
        before = tuple(r.bounds)
        nb = (0.0, 1000.0) if c > 0 else (-1000.0, 0.0)
        if nb != before:
            r.bounds = nb
            bt._note_append(r, "pc_corrections", f"{stage}: {before}->{nb} (round-3 verifier)")
        rows.append({"stage": stage, "reaction": r.id, "bounds_before": str(before), "bounds_after": str(r.bounds),
                     "action": "direction_corrected" if nb != before else "already_correct",
                     "justification": PC_CORRECTIONS[b][1], "gpr": r.gene_reaction_rule[:120],
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:200]})
    return rows
# electron-creating NTPase mis-mappings (round-1 review; the Cc chain blocks the same ids, hydrogenosome_cc cc_gapfill)
ELECTRON_CREATING = {"rxn38902": "ChlamyCyc NTPase mis-mapping H2O + dGTP <=> ADP + Pi (ADP/dGDP isomer swap); with RNR + "
                                 "thioredoxin reductase it turns ATP into NADPH (round-1 review); DB '<' would make dGTP from ADP + Pi",
                     "rxn38903": "ChlamyCyc NTPase mis-mapping ATP + H2O -> dGDP + Pi (creates electrons via RNR; round-1 review)"}


def gene_ec_map():
    return bt.load_kofam_gene_ec(ev.KO_TSV)


def dedupe_or_gprs(m):
    """'gene_7290 or gene_7290'-type GPRs (pure OR with repeated genes) -> unique genes, canonical order. Logged."""
    rows = []
    for r in sorted(m.reactions, key=lambda x: x.id):
        g = r.gene_reaction_rule
        if not g or " and " in g or "(" in g:
            continue
        toks = [t.strip() for t in g.split(" or ")]
        if len(toks) == len(set(toks)):
            continue
        new = " or ".join(sorted(set(toks), key=lambda x: (len(x), x)))
        r.gene_reaction_rule = new
        rows.append({"reaction": r.id, "gpr_before": g, "gpr_after": new})
    return rows


def oxidant_forming_open(m):
    """Open directions of non-boundary reactions that the oxidant rule forbids (structural O2/H2O2/O2- check; catalase
    and SOD are allowed by the rule itself, so the expected list is empty)."""
    out = []
    for r in m.reactions:
        if r.boundary or r.id.startswith("bio") or r.bounds == (0, 0):
            continue
        s_ = bt.oxidant_direction(r)
        if s_ is None:
            continue
        if (s_ > 0 and r.lower_bound < 0) or (s_ < 0 and r.upper_bound > 0):
            out.append(r.id)
    return sorted(out)


def direction_layers(m, stage, only_ids=None):
    """DIRECTION_CORRECTIONS + global ModelSEED-DB direction enforcement (H2O-tolerant orientation, shared whitelist) +
    electron-creating mis-mapping blocks + oxidant rule + ATP-dependent carboxylase rule, in this order (as the Cc
    chain's C1 layer and its carboxylase rule). Returns (rows, ids_changed)."""
    hyd = []
    if only_ids is not None:
        # reactions that did not pass through restore_directions (V1 additions, integrated gapfill reactions): the same
        # guarded hydrolysis rule (integration round 2)
        ge = gene_ec_map()
        for r in sorted(m.reactions, key=lambda x: x.id):
            if r.id not in only_ids or r.bounds == (0, 0):
                continue
            hs = bt.hydrolysis_rule_direction(r, gene_ec=ge)
            if hs is None:
                continue
            before = tuple(r.bounds)
            nb = (max(r.lower_bound, 0.0), r.upper_bound) if hs > 0 else (r.lower_bound, min(r.upper_bound, 0.0))
            if nb[0] >= nb[1]:
                nb = (0.0, 1000.0) if hs > 0 else (-1000.0, 0.0)
            r.bounds = nb
            hyd.append({"stage": stage, "reaction": r.id, "bounds_before": str(before), "bounds_after": str(r.bounds),
                        "action": "restricted_hydrolysis_direction" if nb != before else "already_hydrolysis_direction",
                        "equation": r.build_reaction_string(True)[:200]})
    cor = bt.apply_direction_corrections(m, stage, only_ids=only_ids)
    dbl = bt.enforce_db_directions(m, stage, whitelist=PC_DB_WHITELIST, only_ids=only_ids)
    pcc = apply_pc_corrections(m, stage, only_ids=only_ids)
    mis = []
    for r in sorted(m.reactions, key=lambda x: x.id):
        b = r.id.rsplit("_", 1)[0]
        if b in ELECTRON_CREATING and r.bounds != (0, 0) and (only_ids is None or r.id in only_ids):
            mis.append({"stage": stage, "reaction": r.id, "action": "blocked", "bounds_before": str(r.bounds),
                        "bounds_after": "(0, 0)", "justification": ELECTRON_CREATING[b]})
            r.bounds = (0.0, 0.0)
    oxl = bt.apply_oxidant_rule(m, stage, only_ids=only_ids, db_direction_fn=bt.db_direction)
    cxl = bt.apply_carboxylase_rule(m, stage, only_ids=only_ids)
    rows = ([dict(x, layer="hydrolysis_rule(guarded)") for x in hyd]
            + [dict(x, layer="direction_correction") for x in cor] + [dict(x, layer="db_direction") for x in dbl]
            + [dict(x, layer="pc_correction(round3)") for x in pcc]
            + [dict(x, layer="electron_creating_mismapping") for x in mis] + [dict(x, layer="oxidant_rule") for x in oxl]
            + [dict(x, layer="carboxylase_rule") for x in cxl])
    changed = sorted({x["reaction"] for x in rows if x.get("bounds_before") != x.get("bounds_after")
                      and not str(x.get("action", "")).startswith(("whitelisted", "protected", "already"))})
    return rows, changed


def stage_s1(m):
    cf = bt.load_kbase_model(ps.CFCMM_REF, sort=True)
    sf = sulfur_route_fixes(m)                       # round-3 verifier: cysteine-route namespace + MET17
    wtsv(sf, "s1_sulfur_route_fixes.tsv")
    d1 = v2.ldh_gene_fix(m)                          # v2 D1: gene_10045 off rxn00499_c0 (removed when gene-less)
    wtsv(d1, "s1_D1_ldh_gene_fix.tsv")
    d2, d2_summ = v2.glycogen_unit_fix(m)            # v2 D2: glycogen = one glucosyl unit; bio1 rescaled at constant mass
    wtsv(d2, "s1_D2_glycogen_unit.tsv")
    a1ns = v2.namespace_fixes(m, v2.AA_NAMESPACE, "aa_namespace", "v2 A1")   # v2 D3: amino-acid route namespace
    wtsv(a1ns, "s1_A1_aa_namespace_fixes.tsv")
    tpl = bt.load_template_directions()
    rlog = bt.restore_directions(m, cfcmm=bt.cfcmm_directions(cf), template=tpl, gene_ec=gene_ec_map())
    wtsv(rlog, "s1_direction_log.tsv")
    dl, dl_changed = direction_layers(m, "s1")
    wtsv(dl, "s1_direction_layers.tsv")
    thi = v4.block_r14hm(m, "s1")                    # v4: thiamine namespace mis-mapping (after every direction layer)
    assert thi, "r-14-hm not found or already closed"
    wtsv(thi, "s1_v4_thiamine_block.tsv")
    dd = dedupe_or_gprs(m)
    wtsv(dd, "s1_gpr_dedupe.tsv")
    # class-pool ('isa') bridges made one-way (member -> class) HERE rather than at gapfill time (round 2 d0): in the
    # full draft the RNA class pool (CTP -> RNA -> UTP) plus reverse CTP synthase rxn00410 forms ATP and NH3 from glucose
    # (glucose anaerobic 4 ATP), a mass-creating route that the no-carbon audits cannot see
    cp = ca.fix_class_pool_bridges(m)
    wtsv(cp, "s1_class_pool_bridges.tsv")
    ub = unbalanced_db_direction(m)
    wtsv(ub, "s1_unbalanced_db_direction.tsv")
    sp = add_spontaneous_diffusion(m)
    wtsv(sp, "s1_spontaneous_diffusion.tsv")
    protect_add(m, [x["reaction"] for x in sp if x["action"] == "added"])
    cp = cp + ub + [x for x in sp if x["action"] == "added"]
    prot = {x["reaction"] for x in rlog if x["rule"].startswith(("cfcmm_", "etc_redox", "pump_rule", "hydrolysis_rule"))}
    prot |= set(dl_changed)
    prot |= {x["reaction"] for x in sf if x["action"] == "added"}
    prot |= {x["id"] for x in d2 if x["item"] == "reaction"} & {r.id for r in m.reactions}
    protect_add(m, prot)
    fixes = full_audit(m, "s1")
    rules = collections.Counter(x["rule"].split(":")[0].split("(")[0] for x in rlog)
    notes(m)["stages"].append("s1")
    return {"direction_rules": dict(rules), "hydrolysis_guard_released": sorted(
                x["reaction"] for x in rlog if "released by guard" in str(x.get("hydrolysis_guard", ""))),
            "direction_layers": {f"{k[0]}|{k[1]}": v for k, v in sorted(collections.Counter(
                (x["layer"], str(x["action"]).split("(")[0]) for x in dl).items())},
            "gpr_dedupe": [x["reaction"] for x in dd],
            "sulfur_route_fixes(round3)": [f'{x["reaction"]}:{x["action"]}' for x in sf],
            "v2_D1_ldh": [f'{x["reaction"]}:{x["action"]}' for x in d1], "v2_D2_glycogen": d2_summ,
            "v2_D2_glycogen_reactions": [f'{x["id"]}:{x.get("note", "")}' for x in d2 if x["item"] == "reaction"],
            "v2_A1_namespace": [f'{x["reaction"]}:{x["action"]}' for x in a1ns],
            "v4_thiamine_block": [x["reaction"] for x in thi],
            "audit_fixes": fixes, "class_pool_bridges_one_way": len(cp), "n_changes": len(thi) + sum(
        1 for x in rlog if x["bounds_before"] != x["bounds_after"]) + len(dl_changed) + len(fixes) + len(cp)
        + sum(1 for x in d1 if x["action"].startswith("gene_removed")) + len(d2)
        + sum(1 for x in a1ns if x["action"] == "species_replaced")}


SPONTANEOUS_DIFFUSION = {"rxn05468_c": "O2", "rxn05467_c": "CO2", "rxn05319_c": "H2O", "rxn05466_c": "NH3"}


def add_spontaneous_diffusion(m):
    """Plasma-membrane diffusion of O2, CO2, H2O and NH3, as typed 'spontaneous' in the Fungi template 12998/5/7. The
    full draft has none for O2/CO2 (gene-less reactions are dropped by keep_nogene_rxn=0), so before this step no O2
    reaches the cell and every aerobic ATP row equals the anaerobic one (glucose 2.0). Added only when no open e0<->c0
    transport of the same species exists; template direction kept (O2: uptake only)."""
    tpl, _ = asg.load_fungi_template()
    rows = []
    for tid, nm in SPONTANEOUS_DIFFUSION.items():
        t = tpl.reactions.get_by_id(tid)
        cpd = {x.id.rsplit("_", 1)[0] for x in t.metabolites}.pop()
        e, c = f"{cpd}_e0", f"{cpd}_c0"
        exist = [r.id for r in m.reactions if r.bounds != (0, 0) and {x.id for x in r.metabolites} == {e, c}] \
            if e in m.metabolites and c in m.metabolites else []
        if exist:
            rows.append({"reaction": tid + "0", "species": nm, "action": "not added (existing transport)",
                         "existing": ";".join(sorted(exist))})
            continue
        r = t.to_reaction(m, "0")
        m.add_reactions([r])
        r = m.reactions.get_by_id(tid + "0")
        r.notes.update({"added_by": "pc_full s1: spontaneous diffusion (template type 'spontaneous', no gene expected)"})
        rows.append({"reaction": r.id, "species": nm, "action": "added", "template_type": t.type,
                     "bounds": str(r.bounds), "equation": r.build_reaction_string(True)})
    return rows


def unbalanced_db_direction(m):
    """Element-unbalanced (beyond H) model reactions whose ModelSEED DB entry is irreversible: the template copy lost a
    species (e.g. rxn15361 fructose-2,6-bisphosphatase written without H2O, so restore_directions' hydrolysis rule and
    the DB orientation check both miss it; run backwards it phosphorylates F6P with Pi, +2 ATP per glucose). Direction =
    DB direction, orientation from the species shared with the DB equation (H2O/H+ ignored). Independent of any
    benchmark; every change logged."""
    db = bt.load_modelseed_reactions()
    rows = []
    for r in sorted(m.reactions, key=lambda x: x.id):
        if r.boundary or r.bounds == (0, 0) or not (r.lower_bound < 0 < r.upper_bound):
            continue
        b = r.id.rsplit("_", 1)[0]
        if b not in db or db[b]["rev"] not in (">", "<"):
            continue
        if not all(bt._formula_ok(x.formula) for x in r.metabolites):
            continue
        mb = {k: v for k, v in r.check_mass_balance().items() if k != "charge" and abs(v) > 1e-9}
        if not mb or set(mb) == {"H"}:
            continue
        dbs = {cpd: c for (cpd, _), c in db[b]["stoich"].items() if cpd not in ("cpd00001", "cpd00067")}
        ms = {bt.base_id(x): c for x, c in r.metabolites.items() if bt.base_id(x) not in ("cpd00001", "cpd00067")}
        shared = set(dbs) & set(ms)
        if not shared:
            continue
        same = sum(1 for k in shared if dbs[k] * ms[k] > 0)
        if same not in (0, len(shared)):
            continue
        o = 1 if same == len(shared) else -1
        d = db[b]["rev"] if o == 1 else bt._flip(db[b]["rev"])
        before = r.bounds
        if d == ">":
            r.lower_bound = 0.0
        else:
            r.upper_bound = 0.0
        r.notes["direction_rule"] = f"pc_full s1: element-unbalanced model copy, ModelSEED DB '{db[b]['rev']}'"
        rows.append({"reaction": r.id, "db_reversibility": db[b]["rev"], "orientation_vs_db": o,
                     "model_imbalance": json.dumps(mb, sort_keys=True), "bounds_before": str(before),
                     "bounds_after": str(r.bounds), "gpr": r.gene_reaction_rule, "equation": r.build_reaction_string(True)[:200]})
    return rows


AOX_GENE = "gene_8346"


def stage_s2(m, table):
    cf = bt.load_kbase_model(ps.CFCMM_REF, sort=True)
    ci_rows = ev.ci_table()
    wtsv(ci_rows, "s2_P1_complexI_genes.tsv")
    gm, prov = ev.etc_gene_map(ci_mode="all_ko")
    wtsv(prov, "s2_P2_etc_gpr_provenance.tsv")
    gm_graft = {k: v for k, v in gm.items() if k != bt.AOX_ID}
    g = bt.graft_cfcmm_etc(m, cf, gene_map=gm_graft, add_aox=True)
    aox = m.reactions.get_by_id(bt.AOX_ID)
    aox.gene_reaction_rule = AOX_GENE                      # P3: graft_cfcmm_etc(add_aox=True) ignores gene_map
    aox.notes.update({"gpr_status": "KOfam K17893 (gene_8346), set after graft",
                      "source": "251530/107/1 frxn16346_m0 stoichiometry (atp_harness), irreversible"})
    ci = m.reactions.get_by_id("frxn13726_m0")
    ci.notes.update({"gpr_status": "P1 KOfam Complex I subunit KOs (full proteome); AND over all KO-supported nuclear subunits",
                     "partial_complex": "PARTIAL: mitochondrially encoded " + ev.CI_MITO_ENCODED + " cannot appear"})
    glog = [{"step": k, **x} for k in ("added", "replaced", "quinone", "quarantined", "constrained", "support_transport")
            for x in g[k]]
    wtsv(glog, "s2_graft_log.tsv")
    grafted = set(bt.CFCMM_ETC_GRAFT) | {bt.AOX_ID} | {x["reaction"] for x in g["support_transport"] if x["action"] == "added"}
    fixes_a = full_audit(m, "s2a_post_graft", extra_protect=grafted)
    gpr_rows = [{"reaction": rid, "in_model": rid in m.reactions,
                 "gpr_in_model": m.reactions.get_by_id(rid).gene_reaction_rule if rid in m.reactions else "",
                 "n_genes": len(m.reactions.get_by_id(rid).genes) if rid in m.reactions else 0,
                 "gpr_status": m.reactions.get_by_id(rid).notes.get("gpr_status", "") if rid in m.reactions else "",
                 "bounds": str(m.reactions.get_by_id(rid).bounds) if rid in m.reactions else ""}
                for rid in sorted(grafted)]
    wtsv(gpr_rows, "s2_grafted_reaction_gprs.tsv")
    r, _ = stage_row(m, "s2a_graft", label_for("s2a", 0), "graft + P1/P2/P3 GPRs + all-compartment audits (as round-2 a0)",
                     len(g["added"]) + len(g["quarantined"]) + len(fixes_a))
    r["benchmark_label"] = label_for("s2a", r["CFCMM_glucose_targets_met(of 6)"])
    table.append(r)
    # m0 H+ bookkeeping (round-2 a1)
    hrows = bt.rebalance_h_compartment(m, "m0")
    wtsv(hrows, "s2_m0_H_rebalance.tsv")
    fixes_b = full_audit(m, "s2b_post_H")
    notes(m)["stages"].append("s2")
    return {"graft_counts": {k: len(v) for k, v in g.items()}, "audit_fixes_post_graft": fixes_a,
            "n_H_rebalanced": sum(1 for x in hrows if x["action"] == "rebalanced"), "audit_fixes_post_H": fixes_b,
            "ci_gpr": ci.gene_reaction_rule, "n_ci_genes": len(ci.genes),
            "n_changes": len(g["added"]) + len(g["quarantined"]) + len(g["quinone"]) + len(fixes_a)
            + sum(1 for x in hrows if x["action"] == "rebalanced") + len(fixes_b)}


def diagnostics_s2(m, table, pre="s2"):
    """Labelled sensitivities on the current model (`with m:`; nothing is carried forward). Run after s2 and on the
    final model (s8)."""
    diags = []
    # (1) round-2 a2 constraints kept 'with evidence' (benchmark-informed): DB-direction constraints that exist here
    a2 = [(rid, sgn) for rid, sgn, _ in ps.ROUND1_CONSTRAINTS if rid in ("rxn00690_c0", "rxn00506_m0", "rxn34265_c0")]
    with m:
        applied = []
        for rid, sgn in a2:
            if rid in m.reactions:
                ps.apply_forbid(m.reactions.get_by_id(rid), sgn)
                applied.append(f"{rid}:{'forbid_fwd' if sgn > 0 else 'forbid_rev'}")
        r, rows = stage_row(m, f"{pre}_diag_round2_a2", "", "", 0)
    r["benchmark_label"] = label_for("", r["CFCMM_glucose_targets_met(of 6)"], "fitted")
    r["note"] = "round-2 a2 DB-direction constraints applied in a `with` block: " + ";".join(applied) + \
                " (rxn34265 PFOR absent from the full draft)"
    diags.append(r)
    # (2) Cyb2 lactate shuttle closed (round-2 open question; localisation unverified)
    with m:
        if "rxn00145_m0" in m.reactions:
            m.reactions.get_by_id("rxn00145_m0").bounds = (0, 0)
        r, _ = stage_row(m, f"{pre}_diag_cyb2_closed", "", "", 0)
    r["benchmark_label"] = label_for("", r["CFCMM_glucose_targets_met(of 6)"], "sens")
    r["note"] = "rxn00145_m0 (Cyb2, gene_7290) closed: tests the round-2 lactate-shuttle explanation of the AOX rows"
    diags.append(r)
    if pre == "s8":
        # (3) mitochondrial pyruvate carrier: template rxf10424_m (pyruvate/H+ symport, type 'gapfilling', gene-less in the
        # template) with the KOfam MPC genes K22138 (gene_5568) AND K22139 (gene_8085); without it pyruvate reaches m0 as
        # lactate (r-1379_m0 + Cyb2 rxn00145_m0), which bypasses Complex III for the glycolytic NADH electrons
        tpl, _ = asg.load_fungi_template()
        mpc = [g for g, _ in ev.ko_genes().get("K22138", [])] + [g for g, _ in ev.ko_genes().get("K22139", [])]
        open_pyr = [r.id for r in m.reactions if r.bounds != (0, 0) and {"cpd00020_c0", "cpd00020_m0"} <= {x.id for x in r.metabolites}]
        for tag, cyb2_fwd in (("mpc_kofam_cyb2_reversible", False), ("mpc_kofam_cyb2_forward", True)):
            with m:
                if "rxf10424_m0" not in m.reactions:
                    r = tpl.reactions.get_by_id("rxf10424_m").to_reaction(m, "0")
                    m.add_reactions([r])
                    m.reactions.get_by_id("rxf10424_m0").gene_reaction_rule = " and ".join(sorted(mpc))
                    m.reactions.get_by_id("rxf10424_m0").bounds = (0.0, 1000.0)      # import (physiological direction)
                if cyb2_fwd and "rxn00145_m0" in m.reactions:
                    m.reactions.get_by_id("rxn00145_m0").lower_bound = 0.0       # lactate -> pyruvate, cyt c reduced
                r, _ = stage_row(m, f"{pre}_diag_{tag}", "", "", 0)
            r["benchmark_label"] = label_for("", r["CFCMM_glucose_targets_met(of 6)"], "sens")
            r["note"] = (f"+ rxf10424_m0 pyruvate/H+ import c0->m0, GPR {' and '.join(sorted(mpc))} (KOfam MPC1/MPC2)"
                         + ("; Cyb2 rxn00145_m0 forward-only (lactate->pyruvate reduces cyt c; the reverse is ~0.44 V uphill)"
                            if cyb2_fwd else "; Cyb2 rxn00145_m0 left reversible as in the final model (latent loop test)")
                         + f". Open pyruvate c0<->m0 reactions in the final model: {';'.join(open_pyr) or 'none'}")
            diags.append(r)
    table.extend(diags)
    return [{k: d[k] for k in ("stage", "glc_aer_CI(30)", "glc_aer_noCI(22)", "glc_aer_AOX_CIIIko(12)",
                               "glc_aer_noCI_AOX_CIIIko(4)", "glc_anaer_CI(2)")} for d in diags]


def stage_s3(m):
    """Quinone harmonisation + acetate routes (round-2 stages b and c, guarded for the full draft) + P4."""
    logq = []
    # --- quinone (round-2 stage b) ---
    b = m.reactions.get_by_id("bio1")
    q8 = m.metabolites.get_by_id(ps.Q8_C0) if ps.Q8_C0 in m.metabolites else None
    if q8 is not None and q8 in b.metabolites:
        coef = b.metabolites[q8]
        q6 = m.metabolites.get_by_id(ps.Q6_M0)
        b.add_metabolites({q8: -coef, q6: coef})
        logq.append({"change": "bio1 quinone", "reaction": "bio1", "before": f"{coef:g} cpd15560_c0 (Ubiquinone-8, c0)",
                     "after": f"{coef:g} cpd15290_m0 (Ubiquinone-6, m0)", "evidence":
                     "gene-linked Coq pathway in the draft ends in m0 at ubiquinol-6 (r-0571_m0 / rxn03224_m0: gene_2447 COQ7 "
                     "or gene_3575 COQ3); the grafted CFCMM chain re-oxidises Q6H2 in m0 (round-2 stage b)"})
    for r in sorted(m.reactions, key=lambda x: x.id):
        if r.boundary or r.bounds == (0, 0) or r.id == "bio1":
            continue
        qs = [x for x in r.metabolites if ps._is_quinone_species(x)]
        if not qs:
            continue
        reason = None
        if all(bt._formula_ok(x.formula) for x in r.metabolites) and abs(r.check_mass_balance().get("C", 0)) > 1e-9:
            reason = f"quinone reaction C-unbalanced under model formulas (chain-length mismatch) {json.dumps(r.check_mass_balance())}"
        elif r.id.endswith("_m0") and not any(x.compartment == "m0" for x in qs):
            reason = "m0-labelled quinone reaction using only c0 quinones (no open c0 re-oxidiser)"
        if reason:
            logq.append({"change": "closed (0,0)", "reaction": r.id, "before": str(r.bounds), "after": "(0, 0)",
                         "evidence": reason, "gpr": r.gene_reaction_rule, "equation": r.build_reaction_string(True)[:200]})
            r.bounds = (0.0, 0.0)
            r.notes["quarantined_by"] = "pc_full s3: " + reason[:80]
    wtsv(logq, "s3_quinone_changes.tsv")
    wtsv(bt.quinone_inventory(m), "s3_quinone_inventory_after.tsv")
    # --- acetate routes (round-2 stage c) ---
    loga, added = [], []
    nm = ps.jgi_names()
    if "rxn34265_c0" in m.reactions:
        r = m.reactions.get_by_id("rxn34265_c0")
        loga.append({"change": "blocked (0,0)", "reaction": r.id, "before": str(r.bounds), "evidence": "PFOR, no gene"})
        r.bounds = (0, 0)
    else:
        loga.append({"change": "absent (nothing to block)", "reaction": "rxn34265_c0",
                     "evidence": "gene-less anaerobe-type PFOR route: not propagated into the full draft (keep_nogene_rxn=0); "
                                 "also blacklisted for gapfill (atp_safe_gapfill PC_EXTRA_BLACKLIST)"})
    pp = ps.gene_evidence(["PF00719"])
    g_pp = sorted({x["gene"] for x in pp})
    if "rxn00001_c0" in m.reactions:
        r = m.reactions.get_by_id("rxn00001_c0")
        before = (r.bounds, r.gene_reaction_rule)
        if r.lower_bound < 0 and r.upper_bound > 0:
            r.lower_bound = 0.0      # DB '>' (PPi hydrolysis)
        if not r.gene_reaction_rule:
            r.gene_reaction_rule = " or ".join(g_pp)
        loga.append({"change": "present (direction/GPR checked)", "reaction": r.id, "before": str(before),
                     "after": str((r.bounds, r.gene_reaction_rule)), "genes": r.gene_reaction_rule,
                     "evidence": "PF00719 inorganic pyrophosphatase (full Pfam): " + "; ".join(
                         f"{x['gene']} {x['bitscore']:g} '{x['jgi_name'][:30]}'" for x in pp) + "; DB '>'"})
        added.append(r.id)
    else:
        rr, hf = ps._add_db_reaction(m, "rxn00001", "c0", " or ".join(g_pp), "PF00719 PPase", (0.0, 1000.0))
        loga.append({"change": "added", "reaction": rr.id, "genes": rr.gene_reaction_rule, "evidence": "PF00719; " + hf})
        added.append(rr.id)
    cat_all = ps.gene_evidence(["PF00755"])
    g_cat = sorted({x["gene"] for x in cat_all if "carnitine acetyl" in x["jgi_name"].lower()})
    ev_cat = ("PF00755 + JGI 'carnitine acetyl transferase': " + ", ".join(g_cat) + "; other PF00755 genes: "
              + ", ".join(sorted({x['gene'] for x in cat_all} - set(g_cat))))
    for cmp_ in ("c0", "m0"):
        rid = f"rxn01726_{cmp_}"
        if rid in m.reactions:
            loga.append({"change": "present", "reaction": rid, "genes": m.reactions.get_by_id(rid).gene_reaction_rule})
            continue
        if not g_cat:
            loga.append({"change": "NOT added (no named CAT gene)", "reaction": rid, "evidence": ev_cat})
            continue
        rr, hf = ps._add_db_reaction(m, "rxn01726", cmp_, " or ".join(g_cat), ev_cat, (-1000.0, 1000.0))
        loga.append({"change": "added", "reaction": rr.id, "genes": rr.gene_reaction_rule,
                     "evidence": ev_cat + "; DB '='; " + (hf or "H balanced"), "equation": rr.build_reaction_string(True)})
        added.append(rr.id)
    # P4: acetyl-carnitine carrier
    crc = ev.crc1_evidence()
    wtsv(crc, "s3_P4_crc1_rbh_evidence.tsv")
    gcrc, per_table = ev.crc1_gene(crc)
    car_id = "r__DASH__1171_m0"
    pf = ev.gene_pfams().get(gcrc or "", {})
    kos = ";".join(r["ko"] for r in ev.gene_kos().get(gcrc or "", []))
    if car_id in m.reactions:
        car = m.reactions.get_by_id(car_id)
        before = car.gene_reaction_rule
        if gcrc:
            car.gene_reaction_rule = gcrc
            car.notes["gpr_status"] = f"P4: {gcrc} = RBH of S. cerevisiae CRC1 YOR100C in {sorted(per_table)}"
        else:
            car.gene_reaction_rule = ""
            car.notes["gpr_status"] = "P4: no RBH of YOR100C -> gene-less (flagged)"
        loga.append({"change": "P4 carrier GPR", "reaction": car_id, "before": before, "after": car.gene_reaction_rule,
                     "genes": car.gene_reaction_rule, "equation": car.build_reaction_string(True),
                     "evidence": f"RBH(YOR100C) per BLAST table: {json.dumps(per_table, sort_keys=True)}; {gcrc} Pfam "
                                 f"architecture '{pf.get('pfam_architecture', '')}' (C-terminal Mito_carr after fasciclin "
                                 f"domains: KBase DomainAnnotation keeps one best Pfam per gene), KOfam {kos}; PF00153 alone "
                                 "(whole carrier family) NOT used"})
        added.append(car_id)
    else:
        loga.append({"change": "P4 carrier absent from draft", "reaction": car_id, "genes": gcrc or ""})
    acs = m.reactions.get_by_id("rxn00175_c0") if "rxn00175_c0" in m.reactions else None
    if acs is not None:
        named = sorted(g for g, n in nm.items() if n.lower().startswith("acetyl-coenzyme a synthetase")
                       and g in ps.pfam_hits().get("PF00501", {}))
        before = acs.gene_reaction_rule
        add = [g for g in named if g not in acs.genes and g not in before.split()]
        if add:
            acs.gene_reaction_rule = " or ".join([before] + add) if before else " or ".join(add)
        loga.append({"change": "GPR check" + (" (extended)" if add else ""), "reaction": acs.id, "before": before,
                     "after": acs.gene_reaction_rule, "genes": acs.gene_reaction_rule,
                     "evidence": "PF00501 + JGI 'acetyl-coenzyme a synthetase' (named ACS genes): " + ", ".join(named)})
        added.append(acs.id)
    # F5 (verifier fix): mitochondrial pyruvate carrier MPC1/MPC2 (KOfam K22138 / K22139), template rxf10424_m (pyruvate/H+
    # symport, type 'gapfilling', gene-less in the template), heterodimer -> AND; import (c0 -> m0) only. Without it
    # pyruvate reaches m0 only as lactate (r-1379_m0 + Cyb2), which bypasses Complex III for glycolytic NADH electrons.
    kg = ev.ko_genes()
    g1 = sorted({g for g, _ in kg.get("K22138", [])}, key=lambda g: int(g.split("_")[1]))
    g2 = sorted({g for g, _ in kg.get("K22139", [])}, key=lambda g: int(g.split("_")[1]))
    if g1 and g2 and "rxf10424_m0" not in m.reactions:
        tpl_, _ = asg.load_fungi_template()
        rr = tpl_.reactions.get_by_id("rxf10424_m").to_reaction(m, "0")
        m.add_reactions([rr])
        rr = m.reactions.get_by_id("rxf10424_m0")
        part = lambda gs: gs[0] if len(gs) == 1 else "(" + " or ".join(gs) + ")"
        rr.gene_reaction_rule = f"{part(g1)} and {part(g2)}"
        sgn = 1 if rr.metabolites.get(m.metabolites.get_by_id("cpd00020_m0"), 0) > 0 else -1
        rr.bounds = (0.0, 1000.0) if sgn > 0 else (-1000.0, 0.0)
        rr.notes.update({"added_by": "pc_full s3 (F5 verifier fix: mitochondrial pyruvate carrier)",
                         "evidence": f"KOfam K22138 MPC1 {g1}, K22139 MPC2 {g2}; heterodimer (AND); import only"})
        loga.append({"change": "added (F5 MPC)", "reaction": rr.id, "genes": rr.gene_reaction_rule,
                     "evidence": rr.notes["evidence"], "equation": rr.build_reaction_string(True)})
        added.append(rr.id)
    tadd, _ = mc.add_evidence_transporters(m, [], include_acetate=True)
    for a in tadd:
        loga.append({"change": "added", "reaction": a["reaction"], "genes": a["genes"],
                     "evidence": a["family_evidence"] + " | " + a["gene_hits"][:200], "equation": a["equation"]})
        added.append(a["reaction"])
    wtsv(loga, "s3_acetate_route_changes.tsv")
    wtsv(pp + cat_all + ps.gene_evidence(["PF00153"]) + ps.gene_evidence(ps.PFOR_PFAM) + ps.gene_evidence(["PF00501"]),
         "s3_gene_evidence_pfam_full.tsv")
    fixes = full_audit(m, "s3", extra_protect=added)
    notes(m)["stages"].append("s3")
    return {"quinone_changes": len(logq), "acetate_changes": [f"{x['change']}:{x['reaction']}" for x in loga],
            "crc1_gene": gcrc, "cat_genes": g_cat, "ppase_genes": g_pp, "audit_fixes": fixes,
            "n_changes": len(logq) + sum(1 for x in loga if x["change"].startswith(("added", "blocked", "P4"))) + len(fixes)}


# ---------------- V1 ----------------
def _template_bounds(m, r, tpl_dirs, db):
    """Direction for a gene-supported template addition: Fungi template '>'/'<' (orientation-checked), else the ModelSEED
    DB '>'/'<' (orientation-checked), else reversible. Returns (bounds, rule)."""
    tid = r.id[:-1]   # rxnXXXXX_c0 -> rxnXXXXX_c
    if tid in tpl_dirs and tpl_dirs[tid][0] in (">", "<"):
        o = bt._orientation_vs_template(r, tpl_dirs[tid][1])
        if o:
            d = tpl_dirs[tid][0] if o == 1 else bt._flip(tpl_dirs[tid][0])
            return ((0.0, 1000.0) if d == ">" else (-1000.0, 0.0)), f"fungi_template:{tpl_dirs[tid][0]}"
    b = r.id.rsplit("_", 1)[0]
    if b in db and db[b]["rev"] in (">", "<"):
        o = bt._orientation_vs_db(r, db[b]["stoich"])
        if o:
            d = db[b]["rev"] if o == 1 else bt._flip(db[b]["rev"])
            return ((0.0, 1000.0) if d == ">" else (-1000.0, 0.0)), f"modelseed_db:{db[b]['rev']}"
    return (-1000.0, 1000.0), "reversible (template '=' and DB '='/'?')"


def vitamin_denovo(m, md_name="MaltExtract_aerobic", tag=""):
    """Max de novo production (demand on the cofactor, bio1 closed) on the medium with THIS vitamin's uptake closed."""
    md = load_media_json(md_name)
    rows = []
    for vit, spec in ev.VITAMINS.items():
        for tgt in spec["targets"]:
            mid = f"{tgt}_c0"
            if mid not in m.metabolites:
                rows.append({"stage": tag, "vitamin": vit, "target": mid, "max_denovo": None, "note": "species absent"})
                continue
            with m:
                apply_media_json(m, md)
                ex = f"EX_{spec['uptake']}_e0"
                if ex in m.reactions:
                    m.reactions.get_by_id(ex).lower_bound = 0.0
                m.reactions.get_by_id("bio1").bounds = (0, 0)
                dm = cobra.Reaction(f"TEST_DM_{mid}")
                dm.add_metabolites({m.metabolites.get_by_id(mid): -1})
                dm.bounds = (0, 1000)
                m.add_reactions([dm])
                m.objective = dm
                v = m.slim_optimize(error_value=float("nan"))
            rows.append({"stage": tag, "vitamin": vit, "target": mid, "name": m.metabolites.get_by_id(mid).name,
                         "uptake_closed": spec["uptake"], "max_denovo": None if v != v else round(float(v), 6)})
    return rows


def stage_s4(m):
    tpl, _ = asg.load_fungi_template()
    tpl_dirs = bt.load_template_directions()
    db = bt.load_modelseed_reactions()
    cands = ev.vitamin_candidates(msdb_reactions(), [r.id for r in tpl.reactions], [r.id for r in m.reactions])
    pre = vitamin_denovo(m, tag="s4_before")
    added, done = [], set()
    for c in cands:
        if c["decision"] not in ("ADD_gene_supported", "ADD_localisation_duplicate") or c["reaction"] in done:
            continue
        tids = c["template_ids"].split(";")
        pick = [t for t in tids if t.endswith("_c")] or tids[:1]     # cytosol unless the template has no c copy
        if c["decision"] == "ADD_localisation_duplicate":
            pick = [t for t in tids if t.endswith("_c")]
        for tid in pick:
            rid = tid + "0"
            if rid in m.reactions:
                continue
            r = tpl.reactions.get_by_id(tid).to_reaction(m, "0")
            r.id = rid
            m.add_reactions([r])
            r = m.reactions.get_by_id(rid)
            r.gene_reaction_rule = c["genes"]
            r.bounds, rule = _template_bounds(m, r, tpl_dirs, db)
            loc = c["decision"] == "ADD_localisation_duplicate"
            r.notes.update({"added_by": "pc_full s4 (V1 gene-supported " + ("localisation duplicate of " + c["in_draft"]
                                                                            if loc else "propagation gap") + ")",
                            "evidence": f"KOfam {c['kos']} ({c['gene_score_over_threshold']})", "direction_rule": rule,
                            "kegg_modules": c.get("kegg_modules", "")})
            if loc:
                r.notes["localisation_duplicate"] = (f"c0 copy of {c['in_draft']} (draft has it only outside the cytosol); "
                                                     "the in vivo location of the activity is not resolved here")
            added.append({"vitamin": c["vitamin"], "role": c.get("role", ""), "reaction": rid, "name": r.name,
                          "decision": c["decision"], "genes": c["genes"], "kos": c["kos"], "ec": c["ec"],
                          "kegg_modules": c.get("kegg_modules", ""), "candidate_source": c.get("candidate_source", ""),
                          "bounds_template_db": str(r.bounds), "direction_rule": rule,
                          "equation": r.build_reaction_string(True)[:250]})
        done.add(c["reaction"])
        c["added_ids"] = ";".join(t + "0" for t in pick)
    # F2/F3 direction layers on the additions (DB direction, corrections, oxidant rule), as on the draft at s1
    dl4, _ = direction_layers(m, "s4", only_ids={a["reaction"] for a in added})
    wtsv(dl4, "s4_direction_layers.tsv")
    for a in added:
        a["bounds"] = str(m.reactions.get_by_id(a["reaction"]).bounds)
    wtsv(cands, "s4_V1_vitamin_candidates.tsv")
    wtsv(added, "s4_V1_vitamin_reactions_added.tsv")
    a1 = aa_pass_s4(m, tpl, tpl_dirs, db)             # v2 D3: the A1 amino-acid pass (after V1, before the s4 audits)
    # protect only additions with an evidence-based direction; reversible ones stay open to the audit fix rule
    fixes = full_audit(m, "s4", extra_protect=[a["reaction"] for a in added + a1["added"]
                                               if not a["direction_rule"].startswith("reversible")])
    post = vitamin_denovo(m, tag="s4_after")
    wtsv(pre + post, "s4_V1_vitamin_denovo.tsv")
    a1_after = aa.candidates(m, msdb_reactions(), msdb_compounds(), [r.id for r in tpl.reactions])
    wtsv(a1_after, "s4_A1_aa_steps_after.tsv")
    dn_after = [dict(x, stage="s4_after_audits", medium=nm) for nm in ("MaltExtract_aerobic", DEFINED_MEDIUM)
                for x in aa.denovo(m, load_media_json(nm), apply_media_json)]
    wtsv(a1["denovo_before"] + dn_after, "s4_A1_aa_denovo.tsv")
    kos_used = sorted({k.split("(")[0] for c in cands for k in c["kos"].split(";") if k})
    notes(m)["stages"].append("s4")
    notes(m)["v1_added"] = [a["reaction"] for a in added]
    notes(m)["a1_added"] = [a["reaction"] for a in a1["added"]]
    summ = collections.Counter((c["vitamin"], c["decision"]) for c in cands)
    return {"n_added": len(added), "added_by_vitamin": dict(collections.Counter(a["vitamin"] for a in added)),
            "candidate_counts": {f"{k[0]}|{k[1]}": v for k, v in sorted(summ.items())}, "kos_used": kos_used,
            "A1_n_added": len(a1["added"]), "A1_added": [f'{a["reaction"]}:{a["decision"]}:{a["bounds"]}' for a in a1["added"]],
            "A1_decisions": a1["decision_counts"],
            "A1_denovo_after": {f'{x["medium"]}|{x["group"]}': x["max_denovo"] for x in dn_after},
            "audit_fixes": fixes, "n_changes": len(added) + len(a1["added"]) + len(fixes)}


def aa_pass_s4(m, tpl, tpl_dirs, db):
    """v2 D3, the A1 amino-acid pass (same rule as V1/F4): aa_pass.candidates() on the current model (KEGG amino-acid
    modules, inputs/kegg_modules_aa_2026-11-20.tsv); every ADD_* step gets the Fungi-template c0 copy with the assigned
    module-KO genes (ADD_spontaneous: gene-less, flagged), plus aa_pass.EXTRA_ADDITIONS (justified individually).
    Direction: Fungi template, then ModelSEED DB, else reversible (_template_bounds); then the F1-F3 direction layers."""
    tpl_ids = [r.id for r in tpl.reactions]
    sim_md, def_md = load_media_json("MaltExtract_aerobic"), load_media_json(DEFINED_MEDIUM)
    before = [dict(x, stage="s4_before_A1", medium=nm) for nm, md in (("MaltExtract_aerobic", sim_md), (DEFINED_MEDIUM, def_md))
              for x in aa.denovo(m, md, apply_media_json)]
    cands = aa.candidates(m, msdb_reactions(), msdb_compounds(), tpl_ids)
    wtsv(cands, "s4_A1_aa_steps_before.tsv")
    todo = []
    for c in cands:
        if c["decision"].startswith("ADD"):
            for t in c["template_c_picked"].split(";"):
                if t:
                    todo.append((t, c["group"], c["decision"], c["genes"], f'{c["module"]}:{c["rn"]}:{c["kos"]}',
                                 c["gene_kos"], c["step"]))
    for t, (grp, gpr, why) in sorted(aa.EXTRA_ADDITIONS.items()):
        todo.append((t, grp, "ADD_explicit(aa_pass.EXTRA_ADDITIONS)", gpr, "", "", why))
    added, done = [], set()
    for t, grp, dec, gpr, step, gk, why in todo:
        rid = t + "0"
        if rid in m.reactions or rid in done:
            continue
        done.add(rid)
        r = tpl.reactions.get_by_id(t).to_reaction(m, "0")
        m.add_reactions([r])
        r = m.reactions.get_by_id(rid)
        r.gene_reaction_rule = gpr
        r.bounds, rule = _template_bounds(m, r, tpl_dirs, db)
        r.notes.update({"added_by": f"pc_full s4 (v2 A1 amino-acid pass: {dec})", "kegg_step": step,
                        "evidence": (f"KOfam {gk}" if gk else "") + (f"; {why}" if dec.startswith("ADD_explicit") else ""),
                        "direction_rule": rule})
        if dec == "ADD_spontaneous":
            r.notes["geneless_flag"] = "spontaneous (KEGG module REACTION line without KO); gene-less by design"
        if "localisation" in dec or "localisation_duplicate" in why:
            r.notes["localisation_duplicate"] = ("c0 copy of a reaction the draft has only outside the cytosol; the in vivo "
                                                 "location of the activity is not resolved here")
        added.append({"group": grp, "reaction": rid, "name": r.name, "decision": dec, "genes": gpr, "gene_kos": gk,
                      "kegg_step": step, "step": why[:300], "bounds_template_db": str(r.bounds), "direction_rule": rule,
                      "equation": r.build_reaction_string(True)[:250]})
    dl, _ = direction_layers(m, "s4_A1", only_ids={a["reaction"] for a in added})
    wtsv(dl, "s4_A1_direction_layers.tsv")
    for a in added:
        a["bounds"] = str(m.reactions.get_by_id(a["reaction"]).bounds)
    wtsv(added, "s4_A1_aa_reactions_added.tsv")
    return {"added": added, "denovo_before": before,
            "decision_counts": dict(collections.Counter(c["decision"].split("(")[0] for c in cands))}


def stage_s5(m, ds):
    rep = xc.add_mechanism_reactions(m, os.path.join(DBCAN, "reaction_mechanism_gprs_Phchr4_2.tsv"),
                                     os.path.join(DBCAN, "reaction_mechanism_genes_Phchr4_2.tsv"), ds)
    wtsv(rep, "s5_extracellular_reactions.tsv")
    wtsv(m.notes["extracellular"].get("closed_draft_reactions", []), "s5_closed_draft_carbon_creating.tsv")
    import run_pipeline as rp
    s, c = rp.substrate_atp(m, "s5_after_extracellular", ds)
    wtsv(s, "s5_substrate_atp.tsv")
    wtsv(c, "s5_deacetylation_atp_check.tsv")
    fixes = full_audit(m, "s5", extra_protect=[r["reaction"] for r in rep])
    notes(m)["stages"].append("s5")
    return {"n_reactions": len(rep), "skipped": m.notes["extracellular"]["skipped_mechanisms"],
            "unbalanced_db": [r["reaction"] for r in rep if r["element_imbalance_dbformulas"] != "balanced"
                              or r["charge_imbalance_dbcharges"] != 0],
            "aa9_in_hydrolysis_gpr": [r["reaction"] for r in rep if r["reaction"] != "LPMO_CDH_e0" and "AA9" in r["families"]],
            "deacetylation_check": [(x["substrate"], x["condition"], x["PRIMARY: ATP(ca)-ATP(co-fed)"]) for x in c],
            "substrate_atp": {x["condition"]: x["ATP_per_glc_eq"] for x in s}, "audit_fixes": fixes,
            "n_changes": len(rep) + len(fixes)}


def _gapfill(m, md_name, tag, min_growth, prep=True):
    import run_pipeline as rp
    md = load_media_json(md_name)
    info_prep = ps.prepare_for_gapfill(m, md) if prep else {}
    model_before = m.copy()
    bt.make_deterministic(m)
    po = bt.nadh_po(m, "m0")
    po_src = "nadh_po(model, m0)"
    if po != po:
        # the full draft has no O2/CO2 diffusion into the cell before gapfill (gene-less, not propagated), so NADH_m0
        # cannot be re-oxidised and the network P/O is undefined. Use the P/O of the grafted CFCMM chain in its own
        # source model (a stoichiometric property of the same reactions, not a benchmark target).
        po = bt.nadh_po(bt.load_kbase_model(ps.CFCMM_REF, sort=True), "m0")
        po_src = "nadh_po(CFCMM 251530/2/2, m0): model P/O undefined before gapfill (no O2 import)"
    po_e = po / 2.0
    asg.SCREEN.clear()
    asg.SCREEN.update({"po_e": po_e, "carbon_count": ps.carbon_counter})
    gate_caps = set_gate(m, po_e)
    scan_pre = bt.atp_per_carbon_scan(m, po_e, carbon_count=ps.carbon_counter)
    wtsv(scan_pre, f"{tag}_atp_per_carbon_scan_pre.tsv")
    tpl, td = asg.load_fungi_template()
    bl = asg.build_blacklist(tpl, td, pc_extra=True)
    wtsv(bl, f"{tag}_gapfill_blacklist.tsv")
    blids = {r["reference_id"] for r in bl}
    protected = {r.id for r in m.reactions}
    g0, _ = asg.growth_carbon_residual(m, md)
    if g0 is not None and g0 == g0 and g0 >= min_growth - 1e-9:
        res, rows, diag, info = {"rounds": [], "bisection_log": []}, [], [], {"skipped": f"growth {g0} >= {min_growth} already"}
    else:
        res, rows, diag, info = rp.gapfill_stage(m, tpl, blids, md, md_name, min_growth, f"pc_full_{tag}_{md_name}", protected)
    dlg, _ = direction_layers(m, tag, only_ids={r["reaction"] for r in rows})   # F2/F3 on the integrated reactions
    wtsv(dlg, f"{tag}_direction_layers_gapfilled.tsv")
    wtsv([{"candidate_restriction": x} for x in GATE.get("pool_restricted", [])], f"{tag}_gapfill_pool_direction_restrictions.tsv")
    tpl_idx = ps._template_index()
    for r in rows:
        r.update(ps.evidence_class(r["reaction"], model_before, tpl_idx))
        rr = m.reactions.get_by_id(r["reaction"])
        el, ch, unk = ps.balance(rr, "db")
        r["element_imbalance_db"] = json.dumps(el) if el else "balanced"
        r["charge_imbalance_db"] = ch
    rows = rp.classify_gapfilled(rows) if rows else rows
    for r in rows:
        r["gpr"] = "none (template gapfill)"
    wtsv(rows, f"{tag}_gapfilled_reactions.tsv")
    wtsv(res.get("rounds", []), f"{tag}_gapfill_rounds.tsv")
    wtsv(diag, f"{tag}_gapfill_rejected.tsv")
    wtsv(res.get("bisection_log", []), f"{tag}_bisection_log.tsv")
    scan_post = bt.atp_per_carbon_scan(m, po_e, carbon_count=ps.carbon_counter)
    wtsv(scan_post, f"{tag}_atp_per_carbon_scan_post.tsv")
    pre_v = {(x["cpd"], x["aerobic"]) for x in scan_pre if x.get("violation")}
    new_v = [x for x in scan_post if x.get("violation") and (x["cpd"], x["aerobic"]) not in pre_v]
    gf_md, sim_md = load_media_json("MaltExtract_aerobic_gapfill"), load_media_json("MaltExtract_aerobic")
    g_gf, c_gf = asg.growth_carbon_residual(m, gf_md)
    g_sim, c_sim = asg.growth_carbon_residual(m, sim_md)
    wtsv(rp.limitation_table(m, sim_md, f"{tag}_simulation_medium") + rp.limitation_table(m, gf_md, f"{tag}_gapfill_medium"),
         f"{tag}_growth_limiting_exchanges.tsv")
    wtsv(rp.prototrophy_checks(m, sim_md, f"{tag}_simulation_medium"), f"{tag}_nutrient_requirements_simulation_medium.tsv")
    notes(m)["po_e"] = po_e
    notes(m).setdefault("gapfilled", {})[tag] = [r["reaction"] for r in rows]
    cls = collections.Counter(r["evidence_class"].split("(")[0] for r in rows)
    return {"prep": info_prep, "gapfill_info": {k: v for k, v in info.items() if k != "baseline_profile"},
            "n_added": len(rows), "n_rejected": len(diag), "evidence_classes": dict(cls), "growth_before": g0,
            "gate_electron_caps": gate_caps, "oxygen_forming_directions_blocked": GATE.get("oxygen_blocked", []), "acetate_cap_used": asg.ACETATE_CAP, "growth_gapfill_medium": g_gf, "C_residual_gapfill_medium": c_gf, "growth_simulation_medium": g_sim,
            "C_residual_simulation_medium": c_sim, "po_NADH_m0": po, "po_source": po_src,
            "po_NADH_m0_after": bt.nadh_po(m, "m0"),
            "scan_new_violations": [(x["exchange"], x["aerobic"], x["ATP_per_molecule"], x["C_balance"]) for x in new_v]}


def stage_s6(m, min_growth):
    info = _gapfill(m, "MaltExtract_aerobic_gapfill", "s6", min_growth, prep=True)
    info["audit_fixes"] = full_audit(m, "s6")
    notes(m)["stages"].append("s6")
    info["n_changes"] = info["n_added"] + len(info["audit_fixes"])
    return info


def vitamin_cases(m):
    """V1 classification per vitamin (plus the spermidine precursor route) on the final model (simulation medium, this
    vitamin's uptake closed). Verifier fixes F4 / minor item: the essential reactions are split by stage (s6 vitamin-open
    gapfill, s7 simulation-medium gapfill, s4 gene-supported additions) and gapfilled ones are reported as GENE-LESS IN
    THE MODEL GPR, with post-hoc KOfam-EC candidate genes listed separately (not assigned)."""
    gfd = notes(m).get("gapfilled", {})
    stage_of = {rid: st for st in ("s6", "s7") for rid in gfd.get(st, [])}
    gf = sorted(stage_of)
    v1 = set(notes(m).get("v1_added", []))
    rows = []
    md = load_media_json("MaltExtract_aerobic")
    db = msdb_reactions()
    egn = ev.ec_genes()
    specs = dict(ev.VITAMINS)
    specs["polyamine_spermidine(bio1 precursor)"] = ev.PRECURSORS["polyamine_spermidine"]
    for vit, spec in specs.items():
        tgt = next((f"{t}_c0" for t in spec["targets"] if f"{t}_c0" in m.metabolites), None)

        def denovo_with_closed(closed):
            with m:
                apply_media_json(m, md)
                ex = f"EX_{spec['uptake']}_e0"
                if ex in m.reactions:
                    m.reactions.get_by_id(ex).lower_bound = 0.0
                m.reactions.get_by_id("bio1").bounds = (0, 0)
                for rid in closed:
                    if rid in m.reactions:
                        m.reactions.get_by_id(rid).bounds = (0, 0)
                dm = cobra.Reaction("TEST_DM_vit")
                dm.add_metabolites({m.metabolites.get_by_id(tgt): -1})
                dm.bounds = (0, 1000)
                m.add_reactions([dm])
                m.objective = dm
                v = m.slim_optimize(error_value=float("nan"))
            return 0.0 if v != v else float(v)
        d0 = denovo_with_closed([]) if tgt else None
        ess_gf, ess_v1 = [], []
        if tgt and d0 and d0 > TOL:
            ess_gf = [rid for rid in gf if denovo_with_closed([rid]) <= TOL]
            ess_v1 = [rid for rid in sorted(v1) if denovo_with_closed([rid]) <= TOL]
        with m:   # growth on the simulation medium with this vitamin's uptake closed
            apply_media_json(m, md)
            ex = f"EX_{spec['uptake']}_e0"
            if ex in m.reactions:
                m.reactions.get_by_id(ex).lower_bound = 0.0
            m.objective = "bio1"
            gclosed = m.slim_optimize(error_value=float("nan"))
        geneless = [rid for rid in ess_gf if not m.reactions.get_by_id(rid).gene_reaction_rule]
        kofam_gpr = [rid for rid in ess_gf if m.reactions.get_by_id(rid).notes.get("gpr_status") == v3g.STATUS]
        posthoc = []
        for rid in geneless:
            ecs = [e for e in (db.get(rid.rsplit("_", 1)[0], {}).get("ec_numbers", "") or "").split("|") if e]
            cand = sorted({g for e in ecs for g in egn.get(e, {})}, key=lambda g: int(g.split("_")[1]))
            posthoc.append(f"{rid}[EC {','.join(ecs) or 'none'}]:" + (",".join(cand) if cand else "no KOfam gene"))
        n6 = sum(1 for x in ess_gf if stage_of[x] == "s6")
        n7 = sum(1 for x in ess_gf if stage_of[x] == "s7")
        if not tgt:
            case = "not applicable (cofactor not in the model)"
        elif not (d0 and d0 > TOL):
            case = "uptake only (no de novo route in the final model)"
        elif ess_gf:
            nev = sum(1 for x in posthoc if not x.endswith("no KOfam gene"))
            case = (f"de novo needs {len(ess_gf)} gapfilled reaction(s) (s6: {n6}, s7: {n7}): {len(kofam_gpr)} with a v3 "
                    f"KOfam EC-exact GPR, {len(geneless)} gene-less in the model GPR ({nev} of those with sub-rule KOfam-EC "
                    "candidates)" + (f"; plus {len(ess_v1)} s4 gene-supported addition(s)" if ess_v1 else ""))
        elif ess_v1:
            case = "de novo via gene-supported reactions added in s4 (propagation gap closed; genes in the model GPRs)"
        else:
            case = "de novo via draft reactions (genes already propagated)"
        in_bio = any(x.id.startswith(tuple(spec["targets"])) for x in m.reactions.get_by_id("bio1").metabolites)
        rows.append({"vitamin": vit, "target": tgt or "", "in_bio1": in_bio, "max_denovo_final": d0, "case": case,
                     "n_essential_gapfilled_s6": n6, "n_essential_gapfilled_s7": n7,
                     "n_essential_s4_gene_supported": len(ess_v1),
                     "essential_gapfilled_reactions": ";".join(f"{x}({stage_of[x]})" for x in ess_gf),
                     "essential_gapfilled_geneless_posthoc_kofam_ec": " | ".join(posthoc),
                     "essential_gapfilled_with_v3_kofam_gpr": ";".join(kofam_gpr),
                     "essential_s4_gene_supported_reactions": ";".join(ess_v1),
                     "growth_simulation_medium_uptake_closed": None if gclosed != gclosed else round(gclosed, 6)})
    return rows


def defined_medium_checks(m, tag):
    """v2 D3: growth on the amino-acid-free defined medium (thiamine offered / closed), its essential components and
    growth-limiting uptakes, and the per-amino-acid case table (A1 additions and gapfilled reactions essential for each
    target, all amino acids + niacin closed)."""
    import run_pipeline as rp
    md = load_media_json(DEFINED_MEDIUM)
    out_ = {}
    for lab, extra in (("thiamine_offered", {}), ("thiamine_closed", {"EX_cpd00305_e0": (0.0, 1000.0)})):
        with m:
            apply_media_json(m, md, extra=extra)
            m.objective = "bio1"
            g = m.slim_optimize(error_value=float("nan"))
        out_[f"growth_{DEFINED_MEDIUM}_{lab}"] = None if g != g else round(float(g), 6)
    wtsv(rp.prototrophy_checks(m, md, f"{tag}_{DEFINED_MEDIUM}"), f"{tag}_nutrient_requirements_defined_medium.tsv")
    wtsv(rp.limitation_table(m, md, f"{tag}_{DEFINED_MEDIUM}"), f"{tag}_growth_limiting_exchanges_defined_medium.tsv")
    cases = aa.aa_cases(m, md, apply_media_json, notes(m).get("a1_added", []), notes(m).get("gapfilled", {}),
                        msdb_reactions(), ev.ec_genes())
    wtsv(cases, f"{tag}_A1_aa_cases_defined_medium.tsv")
    out_["A1_aa_cases_defined_medium"] = {r["target_group"]: f'{r["max_denovo_all_aa_closed"]}: {r["case"]}' for r in cases}
    return out_


V3_KW = dict(msdb_dir=os.environ.get("BIOT_MSDB_DIR") or os.path.join(PIPE, "atp_harness", "cache",
                                                                       "ModelSEEDDatabase_5389554a", "Biochemistry"),
             gene_ko_tsv=ev.KO_TSV, template_json=os.path.join(PIPE, "atp_harness", "cache", "12998_5_7.json"))


def gapfilled_ids(m):
    return {rid for st in ("s6", "s7") for rid in notes(m).get("gapfilled", {}).get(st, [])}


def v3_kofam_gprs(m, stage="s7_v3"):
    """v3 (T3): EC-exact KOfam GPRs on every eligible open gene-less reaction (v3_gpr.attach_kofam_gprs). GPR strings
    and reaction notes only; no bound or stoichiometry changes, so no flux result can change."""
    def note_fn(r, text):
        r.notes["gpr_attached"] = text
    rows = v3g.attach_kofam_gprs(m, stage=stage, org=ev.ORG, gapfilled_ids=gapfilled_ids(m), note_fn=note_fn, **V3_KW)
    wtsv(rows, "s7_v3_kofam_gpr_attachments.tsv")
    att = [r for r in rows if r["action"] == "GPR_attached"]
    notes(m)["v3_kofam_gpr"] = sorted(r["reaction"] for r in att)
    lk = v4.attach_links(m, gene_ko_tsv=ev.KO_TSV, stage="s7_v4", org=ev.ORG, note_fn=note_fn)
    wtsv(lk, "s7_v4_kegg_rn_gpr_links.tsv")
    notes(m)["v4_kegg_rn_gpr"] = sorted(r["reaction"] for r in lk if r["action"] == "GPR_attached")
    return {"v3_kofam_gpr_attached": [f'{r["reaction"]}[{r["ec_match"]}]={r["gpr_after"]}' for r in att],
            "v4_kegg_rn_gpr": [f'{r["reaction"]}={r.get("gpr_after", "")}:{r["action"]}' for r in lk],
            "v3_kofam_gpr_actions": dict(collections.Counter(r["action"] for r in rows))}


def stage_s7(m, min_growth):
    info = _gapfill(m, "MaltExtract_aerobic", "s7", min_growth, prep=False)
    info["audit_fixes"] = full_audit(m, "s7")
    info.update(v3_kofam_gprs(m))                      # v3 T3: after the last model-changing step that reads GPRs
    vc = vitamin_cases(m)
    wtsv(vc, "s7_V1_vitamin_cases.tsv")
    info["vitamin_cases"] = {r["vitamin"]: r["case"] for r in vc}
    info.update(defined_medium_checks(m, "s7"))       # v2 D3: prototrophy on the amino-acid-free defined medium
    notes(m)["stages"].append("s7")
    info["n_changes"] = info["n_added"] + len(info["audit_fixes"])
    return info


def _is_dismutase(r):
    """catalase / SOD: only O2, H2O2, O2-, H2O, H+ (bt.oxidant_direction allows their O2-producing direction)."""
    ids = {bt.base_id(x) for x in r.metabolites}
    return ids <= {"cpd00007", "cpd00025", "cpd00532", "cpd00001", "cpd00067"} and len(r.compartments) == 1


def o2_open_audit(m, md_name="MaltExtract_aerobic"):
    """F2 acceptance on the SIMULATION medium with O2 OPEN (verifier fix): (1) structural - open directions the oxidant
    rule forbids (expected none); (2) maximal NET O2 production = max EX_O2 secretion with uptake allowed, bio1 off,
    with catalase/SOD open and blocked (both must be <= 0: H2O2 is made only from O2, so dismutation can return at most
    half of it); (3) the pFBA growth optimum: every reaction carrying flux in an oxidant-forming direction (expected
    none) and the catalase/SOD and H2O2-forming fluxes (H2O2 sources vs dismutation)."""
    md = load_media_json(md_name)
    rows = [{"test": "structural_open_oxidant_forming_directions", "value": len(oxidant_forming_open(m)),
             "detail": ";".join(oxidant_forming_open(m)), "pass": not oxidant_forming_open(m)}]
    dis = sorted(r.id for r in m.reactions if not r.boundary and _is_dismutase(r) and r.bounds != (0, 0))
    ex = "EX_cpd00007_e0"
    for label, block in (("catalase_SOD_open", False), ("catalase_SOD_blocked", True)):
        with m:
            apply_media_json(m, md)
            m.reactions.get_by_id("bio1").bounds = (0, 0)
            if block:
                for rid in dis:
                    m.reactions.get_by_id(rid).bounds = (0, 0)
            m.objective = ex
            m.objective_direction = "max"
            v = m.slim_optimize(error_value=float("nan"))
        rows.append({"test": f"max_net_O2_secretion[{md_name},O2 uptake open,{label}]", "value": v,
                     "detail": f"dismutases: {';'.join(dis)}", "pass": (v != v) or v <= TOL})
    # O2 CLOSED on the simulation medium: demand of O2 / H2O2 in every compartment must be 0
    for cpd, nm in (("cpd00007", "O2"), ("cpd00025", "H2O2")):
        for x in sorted((y for y in m.metabolites if bt.base_id(y) == cpd), key=lambda y: y.id):
            with m:
                apply_media_json(m, md)
                m.reactions.get_by_id("bio1").bounds = (0, 0)
                for r in m.boundary:
                    if any(y.id.startswith(("cpd00007_", "cpd00025_")) for y in r.metabolites):
                        r.bounds = (0, 0)
                dm = cobra.Reaction(f"TEST_DM_{x.id}")
                dm.add_metabolites({x: -1})
                dm.bounds = (0, 1000)
                m.add_reactions([dm])
                m.objective = dm
                v = m.slim_optimize(error_value=float("nan"))
            rows.append({"test": f"max_{nm}_demand[{md_name},O2 closed]:{x.id}", "value": v, "detail": "",
                         "pass": (v != v) or v <= TOL})
    with m:
        apply_media_json(m, md)
        m.objective = "bio1"
        try:
            sol = cobra.flux_analysis.pfba(m)
            fl = sol.fluxes
            g = float(fl["bio1"])
        except Exception as e:  # pragma: no cover
            fl, g = None, float("nan")
            rows.append({"test": "pfba_growth", "value": None, "detail": str(e)[:200], "pass": False})
    if fl is not None:
        bad, h2o2_src, dis_fl = [], [], []
        for rid, x in fl.items():
            if abs(x) <= 1e-9 or rid not in m.reactions:
                continue
            r = m.reactions.get_by_id(rid)
            if r.boundary:
                continue
            so = bt.oxidant_direction(r)
            if so is not None and so * x < 0:
                bad.append(f"{rid}:{x:.4g}")
            if _is_dismutase(r):
                dis_fl.append(f"{rid}:{x:.4g}")
            h = sum(c for y, c in r.metabolites.items() if bt.base_id(y) == "cpd00025")
            if h * x > 1e-12 and not _is_dismutase(r) and len(r.compartments) == 1:
                h2o2_src.append(f"{rid}:{h * x:.4g}")
        rows.append({"test": f"pfba_growth[{md_name}]: reactions in an oxidant-forming direction", "value": len(bad),
                     "detail": ";".join(bad), "pass": not bad, "growth": g})
        rows.append({"test": "pfba_growth: catalase/SOD fluxes", "value": len(dis_fl), "detail": ";".join(dis_fl),
                     "pass": True, "growth": g})
        rows.append({"test": "pfba_growth: H2O2-forming fluxes (non-dismutase, mmol H2O2/gDW/h)", "value": len(h2o2_src),
                     "detail": ";".join(h2o2_src), "pass": True, "growth": g})
    return rows


def v2_acceptance(m):
    """v2 s8 tables: D2 strict carbon balance (every species by its model formula; = the verifier's test F convention and
    carbon_audit glycogen_as_unit=False) at the pFBA growth optimum and the strict carbon-creation LP, on the simulation
    and the defined medium; the polymer-reaction scan with flux capacity; D1 check (rxn00499 absent, where gene_10045 is
    still used)."""
    rows, out_ = [], {}
    for nm in ("MaltExtract_aerobic", DEFINED_MEDIUM):
        md = load_media_json(nm)
        with m:
            apply_media_json(m, md)
            m.objective = "bio1"
            g = m.slim_optimize(error_value=float("nan"))
            fl = cobra.flux_analysis.pfba(m).fluxes if (g == g and g > 1e-9) else None
        row = {"medium": nm, "growth": None if g != g else round(float(g), 6)}
        if fl is not None:
            row.update(v2.strict_carbon_balance(m, fl))
            for flag in (False, True):
                cr = ca.carbon_residual(m, fl, "bio1", glycogen_as_unit=flag)
                row[f"carbon_audit_residual(glycogen_as_unit={flag})"] = cr["C_residual"]
        lp, mu = v2.strict_carbon_creation(m, md, apply_media_json)
        row["strict_carbon_creation_LP_max"] = round(lp, 6)
        row["strict_carbon_creation_LP_growth"] = round(mu, 6)
        rows.append(row)
        out_[f"D2_strict_carbon[{nm}]"] = {k: row.get(k) for k in ("growth", "C_in", "C_out", "C_biomass",
                                                                  "C_residual_strict", "C_created_pct_of_uptake",
                                                                  "strict_carbon_creation_LP_max")}
    wtsv(rows, "s8_D2_carbon_balance_strict.tsv")
    md = load_media_json("MaltExtract_aerobic")
    with m:
        apply_media_json(m, md)
        m.objective = "bio1"
        fl = cobra.flux_analysis.pfba(m).fluxes
    pol = v2.polymer_scan(m, fl)
    cre = [x["reaction"] for x in pol if x["C_creating_direction_open"]]
    if cre:
        for nm in ("MaltExtract_aerobic", DEFINED_MEDIUM):
            with m:
                apply_media_json(m, load_media_json(nm))
                fv = cobra.flux_analysis.flux_variability_analysis(m, cre, fraction_of_optimum=0.0)
            for x in pol:
                if x["reaction"] in cre:
                    x[f"FVA_min[{nm}]"], x[f"FVA_max[{nm}]"] = round(float(fv.loc[x["reaction"], "minimum"]), 6), \
                        round(float(fv.loc[x["reaction"], "maximum"]), 6)
    wtsv(pol, "s8_D2_polymer_reactions.tsv")
    gly = sorted(f"{x.id}:{x.formula}" for x in m.metabolites if x.id.rsplit("_", 1)[0] == v2.GLYCOGEN)
    out_["D2_glycogen_species"] = gly
    out_["D2_bio1_glycogen_coefficient"] = -m.reactions.bio1.metabolites[m.metabolites.get_by_id(f"{v2.GLYCOGEN}_c0")]
    out_["D2_polymer_reactions_with_open_C_creating_direction"] = cre
    out_["D1_rxn00499_present"] = sorted(r.id for r in m.reactions if r.id.startswith("rxn00499_"))
    out_["D1_gene_10045_reactions"] = sorted(r.id for r in m.genes.get_by_id("gene_10045").reactions) \
        if "gene_10045" in m.genes else []
    out_.update(defined_medium_checks(m, "s8"))
    return out_


def v3_census(m):
    """v3 (T3): every reaction without a GPR on the final model (v3_gpr.census), flux at the simulation-medium optimum."""
    with m:
        apply_media_json(m, load_media_json("MaltExtract_aerobic"))
        m.objective = "bio1"
        fl = cobra.flux_analysis.pfba(m).fluxes
    rows = v3g.census(m, kofam_hits_gz=os.path.join(ev.PFK, "results", f"kofam_hits_{ev.ORG}.tsv.gz"),
                      ko_list_tsv=ev.KO_LIST, org=ev.ORG, gapfilled_ids=gapfilled_ids(m), fluxes=fl, **V3_KW)
    wtsv(rows, "s8_v3_geneless_census.tsv")
    op = [r for r in rows if not r["closed_0_0"]]
    return {"v3_geneless_open_by_category": dict(sorted(collections.Counter(r["category"] for r in op).items())),
            "v3_geneless_closed": len(rows) - len(op),
            "v3_geneless_open_with_ec_exact_gene": [r["reaction"] for r in op if r["ec_exact_assigned_genes"]]}


def stage_s8(m):
    po = bt.nadh_po(m, "m0")
    if po == po:
        notes(m)["po_e"] = po / 2.0          # the final network's own P/O for the electron ceilings
    summ = ps.stage_e(m, "s8_")
    summ["po_NADH_m0_final"] = po
    oo = ev.o2_h2o2_creation(m, bt)
    wtsv(oo, "s8_o2_h2o2_creation_O2closed.tsv")
    summ["o2_h2o2_fail"] = [f"{x['metabolite']}|{x['mode']}:{x['max_production_O2_closed']}" for x in oo if not x["pass"]]
    summ["n_o2_h2o2_tests"] = len(oo)
    o2o = o2_open_audit(m)
    wtsv(o2o, "s8_o2_open_simulation_medium_audit.tsv")
    summ["o2_open_simulation_medium"] = [{k: x.get(k) for k in ("test", "value", "pass")} for x in o2o]
    summ["db_direction_violations"] = bt.db_violations(m, whitelist=PC_DB_WHITELIST)
    summ.update(v2_acceptance(m))
    summ.update(v3_census(m))
    summ["diagnostics_final_model"] = diagnostics_s2(m, DIAG_ROWS, pre="s8")
    with open(out("s8_0_audit_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=1, default=str, sort_keys=True)
    notes(m)["stages"].append("s8")
    summ["n_changes"] = 0
    return summ


def stage_s9(m, skip_fva=False):
    import gpr_expression as gx
    info = ps.stage_g(m, fva_vmax=() if skip_fva else (1000.0,))
    # rename stage_g outputs to s9_*
    for a, b in (("g1_pfba_scenarios.tsv", "s9_pfba_scenarios.tsv"), ("g2_eflux_shared_pfba_agreement.tsv",
                 "s9_eflux_shared_pfba_agreement.tsv"), ("g3_eflux_shared_fva_agreement.tsv", "s9_eflux_shared_fva_agreement.tsv"),
                 ("g0_shared_normaliser.json", "s9_shared_normaliser.json")):
        if os.path.exists(out(a)):
            os.replace(out(a), out(b))
    X = gx.load_expression_matrix()
    with m:
        m.objective = "bio1"
        S = gx.score_matrix(m, X)
    genes = sorted(g.id for g in m.genes)
    unmeasured = [g for g in genes if g not in X.index]
    cov = {"model_genes": len(genes), "genes_in_expression_matrix": len(genes) - len(unmeasured),
           "unmeasured_genes": unmeasured, "scored_reactions": int(S.shape[0])}
    # GIMME per condition on the simulation medium (shared threshold)
    md = load_media_json("MaltExtract_aerobic")
    grows = []
    for cond in ["blank", "SACA", "GFCA", "cellulose"]:
        with m:
            ps._set(m, md, cond)
            try:
                g = gx.gimme(m, X, cond, scores=S)
                grows.append({"condition": cond, **{k: v for k, v in gx.public(g).items()
                                                    if not isinstance(v, (list, dict))},
                              "required_penalised": ";".join(g.get("required_penalised", []) or [])})
            except Exception as e:  # pragma: no cover
                grows.append({"condition": cond, "error": str(e)[:300]})
    wtsv(grows, "s9_gimme.tsv")
    # Complex I expression under min-over-AND: which gene sets the score (all-KO vs core-7)
    ci_rows = []
    lin = X
    ci_all = [g.id for g in m.reactions.get_by_id("frxn13726_m0").genes]
    core = [r["gene"] for r in ev.ci_table() if r.get("core7")]
    for cond in ["blank", "SACA", "GFCA", "cellulose"]:
        for label, gs in (("all_KO_AND(primary)", ci_all), ("core7_AND(sensitivity)", core)):
            vals = {g: float(lin.loc[g, cond]) for g in gs if g in lin.index}
            gmin = min(vals, key=vals.get) if vals else ""
            ci_rows.append({"condition": cond, "gpr_mode": label, "n_genes": len(gs), "n_measured": len(vals),
                            "min_gene": gmin, "min_tpmlike": round(vals.get(gmin, float("nan")), 4) if vals else None,
                            "log2_score(min over AND)": round(math.log2(vals[gmin] + 1), 4) if vals else None,
                            "median_tpmlike": round(sorted(vals.values())[len(vals) // 2], 4) if vals else None,
                            "max_gene": max(vals, key=vals.get) if vals else "",
                            "max_tpmlike": round(max(vals.values()), 4) if vals else None})
    wtsv(ci_rows, "s9_E1_complexI_expression_min_over_AND.tsv")
    with open(out("s9_E1_coverage.json"), "w") as fh:
        json.dump(cov, fh, indent=1, sort_keys=True)
    notes(m)["stages"].append("s9")
    info["expression_coverage"] = {k: (len(v) if isinstance(v, list) else v) for k, v in cov.items()}
    info["gimme"] = grows
    info["n_changes"] = 0
    return info


def compare_round2(table):
    """Side-by-side with the round-2 fixture chain (extracellular_gapfill_pc/results/stage_table.tsv)."""
    if not os.path.exists(ROUND2_TABLE):
        return []
    r2 = list(csv.DictReader(open(ROUND2_TABLE), delimiter="\t"))
    pairs = [("a0", "s2a_graft"), ("a1", "s2"), ("b", "s3"), ("c", "s3"), ("d", "s6"), ("f", "s7"), ("a2", "s2_diag_round2_a2"), ("a2", "s8_diag_round2_a2"), ("f", "s8_diag_cyb2_closed"), ("f", "s8_diag_mpc_kofam_cyb2_forward")]
    cols = ["glc_aer_CI(30)", "glc_aer_noCI(22)", "glc_aer_AOX_CIIIko(12)", "glc_aer_noCI_AOX_CIIIko(4)", "glc_anaer_CI(2)",
            "noC_max_any_variant(0)", "ac_aer_CI(8.25)", "ac_aer_noCI(5.25)"]
    rows = []
    for a, b in pairs:
        x = next((r for r in r2 if r["stage"] == a), None)
        y = next((r for r in table if r["stage"] == b), None)
        if x is None or y is None:
            continue
        rows.append({"round2_fixture_stage": a, "full_gene_stage": b,
                     **{f"{c}|round2": x.get(c) for c in cols}, **{f"{c}|full": y.get(c) for c in cols}})
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-stage", default="s0", choices=ORDER)
    ap.add_argument("--to-stage", default="s9", choices=ORDER)
    ap.add_argument("--ds", default=None, help="SACA=2.45,GFCA=1.8 (PLACEHOLDERS by default)")
    ap.add_argument("--min-growth", type=float, default=0.1)
    ap.add_argument("--skip-fva", action="store_true")
    a = ap.parse_args()
    ds = dict(xc.DEFAULT_DS) if not a.ds else {k: float(v) for k, v in (x.split("=") for x in a.ds.split(","))}
    i0, i1 = ORDER.index(a.from_stage), ORDER.index(a.to_stage)
    meta = json.load(open(META)) if (os.path.exists(META) and i0 > 0) else {}
    meta.update({"DS": ds, "DS_status": xc.DS_PLACEHOLDER_NOTE, "cobra": cobra.__version__, "draft": DRAFT_REF,
                 "msdb": os.environ.get("BIOT_MSDB_DIR", ""), "domain_source": mc.DOMAIN_SOURCE,
                 "processes": cobra.Configuration().processes})
    table = []
    if i0 > 0 and os.path.exists(TABLE):
        prev = list(csv.DictReader(open(TABLE), delimiter="\t"))
        keep_prefix = set(ORDER[:i0])
        table = [r for r in prev if r["stage"][:2] in keep_prefix]
    m = None
    if i0 > 0:
        m = bt.make_deterministic(cobra.io.load_json_model(os.path.join(MODELS, f"pc_full_{ORDER[i0 - 1]}.json")))
    T0 = time.time()
    for st in ORDER[i0:i1 + 1]:
        t = time.time()
        log(f"stage {st}")
        if m is not None:
            m = bt.sort_model(m)
        if st == "s0":
            m, info = stage_s0()
        elif st == "s1":
            info = stage_s1(m)
        elif st == "s2":
            table[:] = [r for r in table if not r["stage"].startswith("s2")]
            info = stage_s2(m, table)
        elif st == "s3":
            info = stage_s3(m)
        elif st == "s4":
            info = stage_s4(m)
        elif st == "s5":
            info = stage_s5(m, ds)
        elif st == "s6":
            info = stage_s6(m, a.min_growth)
        elif st == "s7":
            info = stage_s7(m, a.min_growth)
        elif st == "s8":
            info = stage_s8(m)
        elif st == "s9":
            info = stage_s9(m, a.skip_fva)
        notes_ = {"s0": "Track A v2 full-gene draft as built (all stored directions reversible)",
                  "s1": "restore_directions (CFCMM, ETC-redox, pump, hydrolysis, Fungi template, MetaCyc tokens) + all-compartment audits",
                  "s2": "+ m0 H+ bookkeeping (round-2 a1) + audits",
                  "s3": "+ one Q6 pool in m0, acetate routes, P4 carrier GPR",
                  "s4": "+ V1 gene-supported vitamin reactions (KOfam) + v2 A1 amino-acid pass",
                  "s5": "+ X1 extracellular mechanism reactions (DS PLACEHOLDERS)",
                  "s6": "+ ATP-safe gapfill on MaltExtract_aerobic_gapfill",
                  "s7": "+ ATP-safe gapfill remainder on MaltExtract_aerobic (simulation medium)",
                  "s8": "acceptance audits only", "s9": "scenarios + E1 (no model change)"}
        r, _ = stage_row(m, st, "", notes_[st], info.get("n_changes", ""))
        r["benchmark_label"] = label_for(st, r["CFCMM_glucose_targets_met(of 6)"])
        table[:] = [x for x in table if x["stage"] != st]
        table.append(r)
        if st == "s2":
            info["diagnostics"] = diagnostics_s2(m, table)
        if st == "s8":
            table[:] = [x for x in table if not x["stage"].startswith("s8_diag")] + DIAG_ROWS
        order_key = {s: i for i, s in enumerate(ORDER)}
        sub = {"s2a_graft": 0, "s2": 1}
        table.sort(key=lambda x: (order_key.get(x["stage"][:2], 99), sub.get(x["stage"], 2), x["stage"]))
        write_tsv(table, TABLE)
        log(f"  {st}: glc aer CI/noCI/AOX/noCI+AOX = {r['glc_aer_CI(30)']}/{r['glc_aer_noCI(22)']}/"
            f"{r['glc_aer_AOX_CIIIko(12)']}/{r['glc_aer_noCI_AOX_CIIIko(4)']}, anaer {r['glc_anaer_CI(2)']}, "
            f"noC {r['noC_max_any_variant(0)']}, acetate {r['ac_aer_CI(8.25)']}/{r['ac_aer_noCI(5.25)']}; "
            f"ATP-nothing fail {r['atp_from_nothing_fail(of)']}, redox fail {r['redox_creation_fail(of)']}, "
            f"O2/H2O2 fail {r['O2_H2O2_creation_fail(of)']}")
        info["seconds"] = round(time.time() - t, 1)
        meta[st] = info
        cobra.io.save_json_model(m, os.path.join(MODELS, f"pc_full_{st}.json"), sort=True)
        with open(META, "w") as fh:
            json.dump(meta, fh, indent=1, default=str, sort_keys=True)
        log(f"  {st} done in {info['seconds']} s")
    if i1 >= ORDER.index("s7"):
        cobra.io.save_json_model(m, os.path.join(MODELS, "Phchr4_2_pc_full_final.json"), sort=True)
    write_tsv(compare_round2(table), os.path.join(RES, "compare_round2_fixture_vs_full.tsv"))
    meta["runtime_s"] = round(time.time() - T0, 1)
    with open(META, "w") as fh:
        json.dump(meta, fh, indent=1, default=str, sort_keys=True)
    log(f"done in {meta['runtime_s']} s; stage table: {TABLE}")


if __name__ == "__main__":
    main()
