"""Round-2 P. chrysosporium fix chain (pc_chain): the stage functions called by ../../pc_pipeline.py.

Every stage takes the model of the previous stage, changes it in place, writes its evidence tables to
results/pc_chain/ and returns an info dict. No step uses a CFCMM benchmark value as a target: benchmark
agreement is computed afterwards (stage table) and labelled.

  a0  raw fixture 255060/31/1 (sorted, deterministic solver) -> direction restoration -> cycle / redox-sink /
      shuttle audits -> CFCMM ETC graft -> audits again                      (round-1 stages B-D, no greedy)
  a1  global matrix H+ bookkeeping: every single-compartment m0 reaction unbalanced only in H (model formulas)
  a2  the 5 round-1 greedy constraints + the Hfix acetate constraint, each kept ONLY with independent evidence
  b   quinone strategy: one ubiquinone-6 pool in m0 (bio1 Q8[c0] -> Q6[m0]; chain-length-unbalanced quinone
      reactions and compartment-inconsistent c0-quinone SDH duplicates closed)
  c   acetate routes: PFOR blocked; cytosolic PPase, carnitine acetyltransferase (c0, m0), ACS GPR, acetate
      transporter, each with Phchr4_2 gene evidence
  d   ATP-safe gapfill ONCE on MaltExtract_aerobic_gapfill (vitamin-open) with the pc blacklist, joint
      co-feeding/carbon screens inside the bisection and a per-exchange ATP-per-carbon gate afterwards
  e   acceptance audits (ATP from nothing in every compartment, redox creation, per-exchange scan, carbon)
  f   mechanism-split extracellular reactions (CBH / EG / BGL / LPMO+CDH / dextrin / CE with DS parameter)
  g   scenarios on MaltExtract_aerobic (simulation medium): pFBA, E-Flux (shared normaliser), agreement metrics
  h   direction_report on the KBase drafts (QC for new Track A drafts)
"""
import collections
import json
import math
import os
import time

import cobra
import numpy as np
import pandas as pd

from common import (DOMAIN_JSON, GATING_DIR, MODELS, RESULTS, TEMPLATE_CACHE, apply_media_json, atp_matrix, balance,
                    base_id, bt, load_media_json, msdb_reactions, write_tsv)
import atp_safe_gapfill as asg
import carbon_audit as ca
import extracellular as xc
import media_connect as mc

PC_RES = os.path.join(RESULTS, "pc_chain")
os.makedirs(PC_RES, exist_ok=True)
FIXTURE_REF = "255060/31/1"
CFCMM_REF = "251530/2/2"
TPM_ANNO = mc.TPM_ANNO
STAGE_CONDITIONS = list(bt.DEFAULT_CONDITIONS) + [("no_carbon_anaerobic", None, False)]
CFCMM_TARGETS = {("CI", "glucose_aerobic"): 30.0, ("noCI", "glucose_aerobic"): 22.0,
                 ("AOX_CIIIko", "glucose_aerobic"): 12.0, ("noCI_AOX_CIIIko", "glucose_aerobic"): 4.0,
                 ("CI", "glucose_anaerobic"): 2.0, ("CI", "no_carbon_aerobic"): 0.0}


def out(name):
    return os.path.join(PC_RES, name)


# ------------------------------------------------------------------------------------------------
# evidence helpers
# ------------------------------------------------------------------------------------------------
_HITS = None
_NAMES = None


def pfam_hits():
    """{Pfam/COG accession: {gene_id: best bitscore}} from the Phchr4_2 DomainAnnotation 255060/27/1
    (cazyme_gating cache, read-only)."""
    global _HITS
    if _HITS is None:
        _HITS = mc._domain_hits()
    return _HITS


def jgi_names():
    global _NAMES
    if _NAMES is None:
        _NAMES = mc._jgi_names()
    return _NAMES


def gene_evidence(accs):
    h = pfam_hits()
    nm = jgi_names()
    rows = []
    for a in accs:
        for g, s in sorted(h.get(a, {}).items(), key=lambda x: -x[1]):
            rows.append({"accession": a, "gene": g, "bitscore": s, "jgi_name": nm.get(g, "")})
    return rows


def matrix(model, label):
    rows = atp_matrix(model, label, conditions=STAGE_CONDITIONS)
    for r in rows:
        r.pop("unknown_formula_secreted", None)
    return rows


def table_row(stage, rows, label, note, changes):
    def get(v, c):
        return next((r["ATP_per_carbon"] for r in rows if r["variant"] == v and r["condition"] == c), None)
    met = 0
    for (v, c), t in CFCMM_TARGETS.items():
        y = get(v, c)
        if y is not None and y == y and abs(y - t) < 1e-3:
            met += 1
    noc = [get(v, c) for v in ("CI", "noCI", "AOX_CIIIko", "noCI_AOX_CIIIko")
           for c in ("no_carbon_aerobic", "no_carbon_anaerobic")]
    return {"stage": stage,
            "glc_aer_CI(30)": get("CI", "glucose_aerobic"), "glc_aer_noCI(22)": get("noCI", "glucose_aerobic"),
            "glc_aer_AOX_CIIIko(12)": get("AOX_CIIIko", "glucose_aerobic"),
            "glc_aer_noCI_AOX_CIIIko(4)": get("noCI_AOX_CIIIko", "glucose_aerobic"),
            "glc_anaer_CI(2)": get("CI", "glucose_anaerobic"), "glc_anaer_noCI": get("noCI", "glucose_anaerobic"),
            "noC_max_any_variant(0)": max((x for x in noc if x is not None and x == x), default=None),
            "ac_aer_CI(8.25)": get("CI", "acetate_aerobic"), "ac_aer_noCI(5.25)": get("noCI", "acetate_aerobic"),
            "ac_aer_AOX_CIIIko(2.25)": get("AOX_CIIIko", "acetate_aerobic"),
            "ac_aer_noCI_AOX_CIIIko(0)": get("noCI_AOX_CIIIko", "acetate_aerobic"),
            "ac_anaer_CI(0)": get("CI", "acetate_anaerobic"),
            "CFCMM_glucose_targets_met(of 6)": met, "benchmark_label": label, "n_model_changes": changes,
            "note": note}


def post_audit(m, stage, extra_protect=()):
    """The round-1 harness rule 'ATP test after every edit', applied with the same benchmark-free audits
    (no-carbon ATP cycles, electron sinks, cheap NAD(P)H shuttles; biot_model_tools fix priority, every pick
    logged). Gene-evidenced reactions added by this chain are protected."""
    prot = set(m.notes["pc_chain"]["protect"]) | set(extra_protect)
    m.notes["pc_chain"]["protect"] = sorted(prot)
    a = bt.audit_energy_cycles(m, protect=prot) + bt.audit_redox_sinks(m, protect=prot) \
        + bt.audit_redox_shuttles(m, protect=prot) + bt.audit_ppi_energy(m, protect=prot)
    for x in a:
        x["stage"] = f"post-{stage}"
    write_tsv(a, out(f"{stage}_post_audit_log.tsv"))
    return [f"{x['reaction']}:{x['action']}:{x['category'][:60]}" for x in a if x.get("reaction")]


# ------------------------------------------------------------------------------------------------
# (a) un-fitted ATP baseline
# ------------------------------------------------------------------------------------------------
def stage_a0():
    cf = bt.load_kbase_model(CFCMM_REF, sort=True)
    m = bt.load_kbase_model(FIXTURE_REF, sort=True)
    m.id = "Phch4_2_pc_chain"
    tpl = bt.load_template_directions()
    rlog = bt.restore_directions(m, cfcmm=bt.cfcmm_directions(cf), template=tpl)
    protect = {x["reaction"] for x in rlog if x["rule"].startswith(("cfcmm_", "etc_redox", "pump_rule", "hydrolysis_rule"))}
    a = bt.audit_energy_cycles(m, protect=protect) + bt.audit_redox_sinks(m, protect=protect) \
        + bt.audit_redox_shuttles(m, protect=protect)
    for x in a:
        x["stage"] = "pre-graft"
    g = bt.graft_cfcmm_etc(m, cf, gene_map=None, add_aox=False)
    protect |= set(bt.CFCMM_ETC_GRAFT) | {x["reaction"] for x in g["support_transport"] if x["action"] == "added"}
    a2 = bt.audit_energy_cycles(m, protect=protect) + bt.audit_redox_sinks(m, protect=protect) \
        + bt.audit_redox_shuttles(m, protect=protect)
    for x in a2:
        x["stage"] = "post-graft"
    write_tsv(rlog, out("a0_direction_log.tsv"))
    write_tsv(a + a2, out("a0_audit_log.tsv"))
    glog = [{"step": k, **x} for k in ("added", "replaced", "quinone", "quarantined", "constrained", "support_transport")
            for x in g[k]]
    write_tsv(glog, out("a0_graft_log.tsv"))
    m.notes["pc_chain"] = {"protect": sorted(protect), "stages": ["a0"]}
    fixes = [x for x in a + a2 if x.get("reaction")]
    return m, {"audit_fixes_pre_graft": sum(1 for x in a if x.get("reaction")),
               "audit_fixes_post_graft": sum(1 for x in a2 if x.get("reaction")),
               "graft_counts": {k: len(v) for k, v in g.items()},
               "n_changes": len(fixes) + len(g["added"]) + len(g["quarantined"]) + len(g["quinone"])}


ROUND1_HFIX_H = ["rxn00616_m0", "rxn00097_m0", "rxn12212_m0"]


def stage_a1(m):
    rows = bt.rebalance_h_compartment(m, "m0")
    for r in rows:
        r["round1_Hfix_member"] = r["reaction"] in ROUND1_HFIX_H
    write_tsv(rows, out("a1_m0_H_rebalance.tsv"))
    n = sum(1 for r in rows if r["action"] == "rebalanced")
    m.notes["pc_chain"]["stages"].append("a1")
    fixes = post_audit(m, "a1")
    return {"post_audit_fixes": fixes, "n_rebalanced": n, "n_listed_multicompartment": len(rows) - n,
            "round1_Hfix_covered": sorted(r["reaction"] for r in rows if r["round1_Hfix_member"] and r["action"] == "rebalanced"),
            "n_changes": n + len(fixes)}


ROUND1_CONSTRAINTS = [  # (reaction, forbidden sign in stored orientation, round-1 origin)
    ("rxn00690_c0", -1, "greedy E, glucose anaerobic (2.42 -> 2)"),
    ("rxn34265_c0", +1, "greedy E, glucose aerobic CI (32 -> 30.5)"),
    ("rxn00379_c0", -1, "greedy E, glucose aerobic noCI (24 -> 22.5)"),
    ("rxn00145_m0", +1, "greedy E, AOX + CIII KO (13.5 -> 12.5)"),
    ("r__DASH__1182_m0", +1, "greedy E, noCI + AOX + CIII KO (5 -> 4.5)"),
    ("rxn00506_m0", -1, "Hfix acetate-route greedy (test-only CFCMM acetate module)"),
]
PFOR_PFAM = ["PF01558", "PF01855", "PF17147", "PF10371"]


def decide_constraint(ev):
    """Evidence rule (task a): keep only with (1) a ModelSEED DB direction that forbids the constrained
    direction, (2) an anaerobe-type (ferredoxin) route with no gene and no Pfam evidence in an aerobe, or
    (3) an element imbalance (non-H) under DB formulas. Everything else is dropped."""
    if ev.get("db_supports_constraint") is True:
        return "keep", f"ModelSEED DB reversibility '{ev['db_reversibility']}' forbids exactly this direction"
    if ev.get("db_contradicts_constraint"):
        return "drop", (f"ModelSEED DB '{ev['db_reversibility']}' ALLOWS only the direction the constraint forbids "
                        f"(allowed in model orientation: '{ev.get('db_allowed_direction_in_model_orientation')}')")
    if ev["ferredoxin_dependent"] and ev["n_genes"] == 0 and ev.get("pfor_pfam_genes", 1) == 0:
        return "keep", ("ferredoxin-dependent anaerobe-type route in an aerobe: no GPR, no PFOR Pfam "
                        f"({'/'.join(PFOR_PFAM)}) hit in Phchr4_2; DB is_obsolete={ev['db_obsolete']}")
    return "drop", ("no independent evidence: DB reversibility "
                    f"'{ev['db_reversibility'] or 'n/a'}', gene-linked ({ev['n_genes']} genes), "
                    f"formula-less species: {ev['formula_less_species'] or 'none'}; "
                    f"model-formula balance {ev['mass_balance_model_formulas']} (cyt c / custom species carry R or no formula)")


def apply_forbid(r, sign, tag=None):
    """Forbid one direction; the note is written only when tag is given (never inside a `with model:` diagnostic:
    notes are not reverted by the model context)."""
    before = r.bounds
    if sign > 0:
        r.upper_bound = min(r.upper_bound, 0.0)
    else:
        r.lower_bound = max(r.lower_bound, 0.0)
    if tag:
        r.notes["constrained_by"] = tag
    return before


def stage_a2(m):
    pfor = sum(len(pfam_hits().get(a, {})) for a in PFOR_PFAM)
    rows, kept, dropped = [], [], []
    for rid, sgn, origin in ROUND1_CONSTRAINTS:
        ev = bt.constraint_evidence(m, rid, sgn)
        ev["pfor_pfam_genes"] = pfor
        ev["round1_origin"] = origin
        ev["bounds_in_a1_model"] = str(m.reactions.get_by_id(rid).bounds)
        dec, why = decide_constraint(ev)
        ev["decision"], ev["reason"] = dec, why
        (kept if dec == "keep" else dropped).append((rid, sgn))
        rows.append(ev)
    for rid, sgn in kept:
        r = m.reactions.get_by_id(rid)
        b = apply_forbid(r, sgn, "pc_chain a2: independent evidence (see a2_round1_constraint_evidence.tsv)")
        next(x for x in rows if x["reaction"] == rid)["bounds_after"] = str(r.bounds)
        next(x for x in rows if x["reaction"] == rid)["bounds_before_apply"] = str(b)
    write_tsv(rows, out("a2_round1_constraint_evidence.tsv"))
    m.notes["pc_chain"]["stages"].append("a2")
    fixes = post_audit(m, "a2")
    return {"kept": [k[0] for k in kept], "dropped": [d[0] for d in dropped], "n_changes": len(kept) + len(fixes),
            "post_audit_fixes": fixes,
            "dropped_items": dropped}


def fitted_comparison(m, dropped):
    """DIAGNOSTIC only (not applied): the matrix with the dropped round-1 constraints re-applied."""
    with m:
        for rid, sgn in dropped:
            apply_forbid(m.reactions.get_by_id(rid), sgn)
        rows = matrix(m, "a2+dropped_round1_constraints(DIAGNOSTIC, fitted)")
    return rows


# ------------------------------------------------------------------------------------------------
# (b) quinone strategy
# ------------------------------------------------------------------------------------------------
Q8_C0, Q6_M0, Q6H2_M0 = "cpd15560_c0", "cpd15290_m0", "cpd15291_m0"
QUINONE_LIKE = bt.ETC_QUINONES | {"cpd15290", "cpd15291"}


def _is_quinone_species(met):
    nm = (met.name or "").lower()
    return base_id(met.id) in QUINONE_LIKE or nm.startswith(("ubiquinon", "ubiquinol", "menaquinon"))


def stage_b(m):
    log = []
    b = m.reactions.get_by_id("bio1")
    q8 = m.metabolites.get_by_id(Q8_C0)
    coef = b.metabolites[q8]
    q6 = m.metabolites.get_by_id(Q6_M0)
    b.add_metabolites({q8: -coef, q6: coef})
    b.notes["pc_chain_quinone"] = f"bio1 ubiquinone-8[c0] ({coef:g}) replaced by ubiquinone-6[m0] (same molar coefficient)"
    log.append({"change": "bio1 quinone", "reaction": "bio1", "before": f"{coef:g} cpd15560_c0 (Ubiquinone-8, c0)",
                "after": f"{coef:g} cpd15290_m0 (Ubiquinone-6, m0)",
                "evidence": "native, gene-linked Coq pathway in the draft ends in m0 at ubiquinol-6 (r-0571_m0: gene_2447 COQ7 "
                            "or gene_3575 COQ3; rxn03224/rxn03390/rxn03391/rxn03392_m0; COQ4 gene_6669 in the genome); the "
                            "grafted CFCMM chain (CI/CII/CIII/AOX) re-oxidises ubiquinol-6 in m0; the c0 ubiquinone-8 route "
                            "of the Fungi template is gene-less and bacterial (octaprenyl, UbiD/H/G type)"})
    # close respiratory-quinone reactions that are carbon-unbalanced (chain-length mismatch) under model formulas
    for r in sorted(m.reactions, key=lambda x: x.id):
        if r.boundary or r.bounds == (0, 0) or r.id == "bio1":
            continue
        if not any(_is_quinone_species(x) for x in r.metabolites):
            continue
        if not all(bt._formula_ok(x.formula) for x in r.metabolites):
            continue
        mb = r.check_mass_balance()
        if abs(mb.get("C", 0)) > 1e-9:
            before = r.bounds
            r.bounds = (0.0, 0.0)
            r.notes["quarantined_by"] = "pc_chain b: quinone reaction element-unbalanced (chain-length mismatch)"
            log.append({"change": "closed (0,0)", "reaction": r.id, "before": str(before), "after": "(0, 0)",
                        "evidence": f"element imbalance under model formulas {json.dumps(mb)} (quinone chain-length mismatch)",
                        "gpr": r.gene_reaction_rule, "equation": r.build_reaction_string(True)[:200]})
    # compartment-inconsistent: reaction labelled _m0 whose quinone species are all in c0
    for r in sorted(m.reactions, key=lambda x: x.id):
        if r.boundary or r.bounds == (0, 0):
            continue
        qs = [x for x in r.metabolites if _is_quinone_species(x)]
        if not qs or not r.id.endswith("_m0") or any(x.compartment == "m0" for x in qs):
            continue
        before = r.bounds
        r.bounds = (0.0, 0.0)
        r.notes["quarantined_by"] = "pc_chain b: m0-labelled quinone reaction using c0 quinones"
        log.append({"change": "closed (0,0)", "reaction": r.id, "before": str(before), "after": "(0, 0)",
                    "evidence": "labelled _m0 (mitochondrial SDH) but reduces c0 quinones that no open reaction re-oxidises; "
                                "the SDH function is carried by rxn09417_m0 (CFCMM, Q6 m0, GPR gene_7347) and rxn38995_m0 / "
                                "rxn06109_m0 (gene-linked, Q6 m0)",
                    "gpr": r.gene_reaction_rule, "equation": r.build_reaction_string(True)[:200]})
    write_tsv(log, out("b_quinone_changes.tsv"))
    write_tsv(bt.quinone_inventory(m), out("b_quinone_inventory_after.tsv"))
    m.notes["pc_chain"]["stages"].append("b")
    fixes = post_audit(m, "b")
    return {"n_changes": len(log) + len(fixes), "post_audit_fixes": fixes,
            "closed": [x["reaction"] for x in log if x["change"].startswith("closed")]}


# ------------------------------------------------------------------------------------------------
# (c) acetate routes
# ------------------------------------------------------------------------------------------------
def _add_db_reaction(m, seed, cmp_, gpr, evidence, bounds):
    """Add ModelSEED reaction `seed` in compartment cmp_ (all species in cmp_) with DB stoichiometry; H+ is then
    adjusted to the model's own formula convention (H-only imbalance), as in stage a1."""
    row = msdb_reactions()[seed]
    rid = f"{seed}_{cmp_}"
    st = {}
    for part in row["stoichiometry"].split(";"):
        coef, cpd = part.split(":")[:2]
        mid = f"{cpd}_{cmp_}"
        if mid not in m.metabolites:
            raise KeyError(f"{mid} missing for {rid}")
        st[m.metabolites.get_by_id(mid)] = st.get(m.metabolites.get_by_id(mid), 0) + float(coef)
    r = cobra.Reaction(rid, name=row["name"], lower_bound=bounds[0], upper_bound=bounds[1])
    r.add_metabolites(st)
    m.add_reactions([r])
    r.gene_reaction_rule = gpr
    r.notes.update({"added_by": "pc_chain c", "evidence": evidence, "source": f"ModelSEED DB {seed} (rev '{row['reversibility']}')"})
    hfix = ""
    mb = r.check_mass_balance() if all(bt._formula_ok(x.formula) for x in r.metabolites) else {}
    if mb and not (set(mb) - {"H", "charge"}) and abs(mb.get("H", 0)) > 1e-9:
        r.add_metabolites({m.metabolites.get_by_id(f"cpd00067_{cmp_}"): -mb["H"]})
        hfix = f"H+ {-mb['H']:+g} (model-formula convention)"
    return r, hfix


def stage_c(m):
    log = []
    nm = jgi_names()
    # 1. PFOR fully blocked
    r = m.reactions.get_by_id("rxn34265_c0")
    log.append({"change": "blocked (0,0)", "reaction": r.id, "before": str(r.bounds), "after": "(0, 0)",
                "genes": "", "evidence": "pyruvate synthase/PFOR (ferredoxin): no GPR, no PF01558/PF01855/PF17147/PF10371 "
                                         "gene in Phchr4_2, is_obsolete=1 in the ModelSEED DB; review: reverse PFOR was the "
                                         "only cytosol->matrix acetyl-CoA route and a latent NADPH(c)->NADH(m) shuttle"})
    r.bounds = (0.0, 0.0)
    r.notes["quarantined_by"] = "pc_chain c: anaerobe-type PFOR, no gene evidence"
    # 2. cytosolic inorganic pyrophosphatase
    ppase = gene_evidence(["PF00719"])
    g_pp = sorted({x["gene"] for x in ppase})
    rr, hf = _add_db_reaction(m, "rxn00001", "c0", " or ".join(g_pp),
                              "PF00719 (inorganic pyrophosphatase): " + "; ".join(f"{x['gene']} {x['bitscore']:g} bits '{x['jgi_name'][:40]}'" for x in ppase),
                              (0.0, 1000.0))
    log.append({"change": "added", "reaction": rr.id, "after": str(rr.bounds), "genes": rr.gene_reaction_rule,
                "evidence": rr.notes["evidence"] + "; DB rev '>'; " + hf, "equation": rr.build_reaction_string(True)})
    # 3. carnitine acetyltransferase c0 + m0 (only the gene named CAT; the other PF00755 genes carry CPT/COT reactions)
    cat_all = gene_evidence(["PF00755"])
    g_cat = sorted({x["gene"] for x in cat_all if "carnitine acetyl" in x["jgi_name"].lower()})
    ev_cat = ("PF00755 carnitine acyltransferase + JGI name 'carnitine acetyl transferase': " + ", ".join(g_cat)
              + "; other PF00755 genes (" + ", ".join(sorted({x['gene'] for x in cat_all} - set(g_cat)))
              + ") are named ChoActase/COT/CPT and already carry long-chain acylcarnitine reactions in the draft")
    for cmp_ in ("c0", "m0"):
        rr, hf = _add_db_reaction(m, "rxn01726", cmp_, " or ".join(g_cat), ev_cat, (-1000.0, 1000.0))
        log.append({"change": "added", "reaction": rr.id, "after": str(rr.bounds), "genes": rr.gene_reaction_rule,
                    "evidence": ev_cat + "; DB rev '='; " + (hf or "H balanced"), "equation": rr.build_reaction_string(True)})
    # 4. acetylcarnitine carrier: already in the draft
    car = m.reactions.get_by_id("r__DASH__1171_m0")
    crc = [g for g, n in nm.items() if "carnitine/acyl carnitine carrier" in n.lower()]
    log.append({"change": "kept (exists)", "reaction": car.id, "after": str(car.bounds), "genes": car.gene_reaction_rule,
                "evidence": f"carnitine/acetylcarnitine antiporter c0<->m0 already in the draft ({car.build_reaction_string()}); "
                            f"GPR {car.gene_reaction_rule} (JGI '{nm.get('gene_5649', '')[:40]}'); PF00153 gene(s) named "
                            f"'carnitine/acyl carnitine carrier': {', '.join(crc)} (not added to the draft GPR; reported)"})
    # 5. ACS GPR check
    acs = m.reactions.get_by_id("rxn00175_c0")
    acs_named = sorted(g for g, n in nm.items() if n.lower().startswith("acetyl-coenzyme a synthetase")
                       and g in pfam_hits().get("PF00501", {}))
    before = acs.gene_reaction_rule
    add = [g for g in acs_named if g not in before]
    if add:
        acs.gene_reaction_rule = " or ".join([before] + add) if before else " or ".join(add)
    log.append({"change": "GPR check" + (" (extended)" if add else ""), "reaction": acs.id, "before": before,
                "after": acs.gene_reaction_rule, "genes": acs.gene_reaction_rule,
                "evidence": f"draft GPR {before} (JGI '{nm.get(before, '')[:30]}', PF00501 {pfam_hits().get('PF00501', {}).get(before, 0):g} bits); "
                            + (f"added {', '.join(add)} (JGI 'acetyl-coenzyme a synthetase', PF00501 "
                               + ", ".join(f"{pfam_hits()['PF00501'][g]:g}" for g in add) + " bits)" if add else "no named ACS gene missing")
                            + "; PF16177 (ACAS_N) is not in this DomainAnnotation, so ACS vs other AMP-binding ligases is resolved by name only"})
    # 6. acetate transporter (FUN34, evidence-gated) for the acetate ATP tests and the deacetylation product
    added, cands = mc.add_evidence_transporters(m, [], include_acetate=True)
    for a in added:
        log.append({"change": "added", "reaction": a["reaction"], "after": a["bounds"], "genes": a["genes"],
                    "evidence": a["family_evidence"] + " | " + a["gene_hits"][:200], "equation": a["equation"]})
    write_tsv(log, out("c_acetate_route_changes.tsv"))
    write_tsv(ppase + cat_all + gene_evidence(["PF00153"]) + gene_evidence(PFOR_PFAM) + gene_evidence(["PF00501", "PF00365"]),
              out("c_gene_evidence_pfam.tsv"))
    m.notes["pc_chain"]["stages"].append("c")
    fixes = post_audit(m, "c", extra_protect=[x["reaction"] for x in log if x["change"] == "added"])
    return {"post_audit_fixes": fixes,
            "n_changes": sum(1 for x in log if x["change"] not in ("kept (exists)", "GPR check")) + len(fixes),
            "ppase_genes": g_pp, "cat_genes": g_cat, "acs_gpr": acs.gene_reaction_rule}


# ------------------------------------------------------------------------------------------------
# (d) ATP-safe gapfill
# ------------------------------------------------------------------------------------------------
def carbon_counter(met):
    """Polymer-aware carbon count for screens (carbon_audit polymer units; pseudo-compounds exact)."""
    pu = ca.polymer_unit_c(met)
    if pu is not None:
        return pu
    if not bt._formula_ok(met.formula):
        return None
    return float(met.elements.get("C", 0))


MACRO_NAME = ("trna", "protein", "rna", "acp", "acyl-carrier", "dolich", "chitin", "glucan", "cellulose", "polymer",
              "holo-[", "apo-", "cytochrome", "ceramide", "acyl-coa", "carboxylic acid")
import re as _re
_CRE = _re.compile(r"C(\d*)(?![a-z])")


def close_db_mass_imbalanced(m):
    """Close (0,0) every open reaction that (1) the ModelSEED DB itself marks mass-imbalanced in carbon (status
    'MI:...C:...'), (2) is carbon-unbalanced under the model's formulas (R groups tolerated; polymer units), and
    (3) has no macromolecule / polymer / class species (tRNA, protein, RNA, ACP, dolichol, glucans, acyl-CoA
    class, ...), which biomass assembly still needs. Evidence = DB status + model element balance."""
    db = msdb_reactions()
    log = []
    for r in sorted(m.reactions, key=lambda x: x.id):
        if r.boundary or r.bounds == (0, 0) or r.id.startswith("bio"):
            continue
        st = db.get(r.id.rsplit("_", 1)[0], {}).get("status", "")
        if not st.startswith("MI") or "C:" not in st.split("|")[0]:
            continue
        if any(k in (x.name or "").lower() for x in r.metabolites for k in MACRO_NAME):
            continue
        tot, unk = 0.0, False
        for x, c in r.metabolites.items():
            pu = ca.polymer_unit_c(x)
            if pu is None:
                f = x.formula or ""
                if not f or "*" in f:
                    unk = True
                    break
                pu = float(sum(int(n) if n else 1 for n in _CRE.findall(f)))
            tot += c * pu
        if unk or abs(tot) < 1e-9:
            continue
        log.append({"step": "closed_db_mass_imbalanced", "reaction": r.id, "before": str(r.bounds), "db_status": st,
                    "carbon_created_per_unit_forward": tot, "gpr": r.gene_reaction_rule,
                    "equation": r.build_reaction_string(True)[:200]})
        r.bounds = (0.0, 0.0)
        r.notes["quarantined_by"] = f"pc_chain d0: ModelSEED DB status {st[:30]} and carbon-unbalanced in the model"
    return log


def prepare_for_gapfill(m, gf_media):
    from common import EXTRA_BIOMASS
    rows = []
    for rid in EXTRA_BIOMASS:
        if rid in m.reactions:
            r = m.reactions.get_by_id(rid)
            rows.append({"step": "aux_biomass_closed", "reaction": rid, "before": str(r.bounds)})
            r.bounds = (0, 0)
    cp = ca.fix_class_pool_bridges(m)
    for x in cp:
        rows.append({"step": "class_pool_bridge_one_way", **x})
    poly = xc.close_carbon_creating_polymer_reactions(m)       # round-1 review fix, applied before gapfill now
    for x in poly:
        rows.append({"step": "closed_carbon_creating_polymer_reaction", **x})
    dbmi = close_db_mass_imbalanced(m)
    rows += dbmi
    ex = mc.ensure_exchanges(m, gf_media)
    before = mc.audit_routes(m, gf_media)
    added, cands = mc.add_evidence_transporters(m, before, include_acetate=False)
    after = mc.audit_routes(m, gf_media)
    write_tsv(rows, out("d0_prep_changes.tsv"))
    write_tsv(added + cands, out("d0_transporters_added_and_candidates.tsv"))
    write_tsv(after, out("d0_media_routes_after.tsv"))
    return {"class_pool_fixed": len(cp), "exchanges_added": ex, "transporters_added": [a["reaction"] for a in added],
            "closed_polymer": [x["reaction"] for x in poly], "closed_db_mass_imbalanced": [x["reaction"] for x in dbmi]}


def _template_index():
    d = json.load(open(TEMPLATE_CACHE))["data"]
    return {r["id"]: r for r in d["reactions"]}


def evidence_class(rid, model_before, tpl_idx):
    """CFCMM evidence rule ('(1) the fungal enzyme catalyzes the specific reaction, or (2) the enzyme is known to
    occur in fungi'), approximated with what is available offline:
      E1  the same ModelSEED reaction is gene-linked in this draft in another compartment (genome has the enzyme)
      E2  the Fungi template links the reaction to a functional role/complex ('conditional'; role annotated for fungi)
      E0  no evidence (template 'gapfilling' type: no role) -> flagged
    plus DB status/obsolete and EC."""
    b, cmp_ = rid.rsplit("_", 1)
    db = msdb_reactions().get(b, {})
    same = sorted(r.id for r in model_before.reactions if r.id.rsplit("_", 1)[0] == b and r.genes and r.id != rid)
    t = tpl_idx.get(f"{b}_{cmp_[0]}")
    if same:
        cls = "E1_same_reaction_gene_linked_in_draft(" + ";".join(same)[:80] + ")"
    elif t is not None and t.get("type") == "conditional" and t.get("templatecomplex_refs"):
        cls = "E2_template_role_linked(" + ",".join(c.split("/")[-1] for c in t["templatecomplex_refs"][:3]) + ")"
    else:
        cls = "E0_no_evidence(template '" + (t.get("type", "absent") if t else "absent") + "')"
    return {"evidence_class": cls, "db_status": db.get("status", ""), "db_obsolete": db.get("is_obsolete", ""),
            "ec": db.get("ec_numbers", ""), "db_reversibility": db.get("reversibility", "")}


def stage_d(m, min_growth=0.1, max_rounds=25, po_cmp="m0"):
    import run_pipeline as rp
    gf_md = load_media_json("MaltExtract_aerobic_gapfill")
    sim_md = load_media_json("MaltExtract_aerobic")
    prep = prepare_for_gapfill(m, gf_md)
    model_before = m.copy()
    bt.make_deterministic(m)
    po = bt.nadh_po(m, po_cmp)
    po_e = po / 2.0
    asg.SCREEN.clear()
    asg.SCREEN.update({"po_e": po_e, "carbon_count": carbon_counter})
    t0 = time.time()
    scan_pre = bt.atp_per_carbon_scan(m, po_e, carbon_count=carbon_counter)
    write_tsv(scan_pre, out("d1_atp_per_carbon_scan_pre_gapfill.tsv"))
    tpl, td = asg.load_fungi_template()
    bl = asg.build_blacklist(tpl, td, pc_extra=True)
    write_tsv(bl, out("d2_gapfill_blacklist.tsv"))
    blids = {r["reference_id"] for r in bl}
    protected = {r.id for r in m.reactions}
    res, rows, diag, info = rp.gapfill_stage(m, tpl, blids, gf_md, "MaltExtract_aerobic_gapfill", min_growth,
                                             "pc_chain_d_MaltExtract_aerobic_gapfill", protected)
    info["po_NADH_m0"] = po
    info["seconds_total"] = round(time.time() - t0, 1)
    tpl_idx = _template_index()
    for r in rows:
        r.update(evidence_class(r["reaction"], model_before, tpl_idx))
        rr = m.reactions.get_by_id(r["reaction"])
        el, ch, unk = balance(rr, "db")
        r["element_imbalance_db"] = json.dumps(el) if el else "balanced"
        r["charge_imbalance_db"] = ch
        r["gpr"] = "none (template gapfill)"
    rows = rp.classify_gapfilled(rows) if rows else rows
    for r in rows:   # classify_gapfilled overwrote gpr; keep its suspect labels in 'fungal_evidence'
        r["gpr"] = "none (template gapfill)"
    write_tsv(rows, out("d3_gapfilled_reactions.tsv"))
    write_tsv(res["rounds"], out("d3_gapfill_rounds.tsv"))
    write_tsv(diag, out("d3_gapfill_rejected.tsv"))
    write_tsv(res["bisection_log"], out("d3_bisection_log.tsv"))
    # per-exchange ATP-per-carbon gate after acceptance (too slow inside the bisection)
    scan_post = bt.atp_per_carbon_scan(m, po_e, carbon_count=carbon_counter)
    write_tsv(scan_post, out("d4_atp_per_carbon_scan_post_gapfill.tsv"))
    pre_v = {(x["cpd"], x["aerobic"]) for x in scan_pre if x.get("violation")}
    new_v = [x for x in scan_post if x.get("violation") and (x["cpd"], x["aerobic"]) not in pre_v]
    g_gf, cres_gf = asg.growth_carbon_residual(m, gf_md)
    g_sim, cres_sim = asg.growth_carbon_residual(m, sim_md)
    write_tsv(rp.limitation_table(m, sim_md, "d_simulation_medium") + rp.limitation_table(m, gf_md, "d_gapfill_medium"),
              out("d5_growth_limiting_exchanges.tsv"))
    write_tsv(rp.prototrophy_checks(m, sim_md, "d_simulation_medium"), out("d5_nutrient_requirements_simulation_medium.tsv"))
    m.notes["pc_chain"]["stages"].append("d")
    m.notes["pc_chain"]["po_e"] = po_e
    post_fixes = post_audit(m, "d")
    cls = collections.Counter(r["evidence_class"].split("(")[0] for r in rows)
    return {"prep": prep, "gapfill_info": {k: v for k, v in info.items() if k != "baseline_profile"},
            "baseline_profile": info.get("baseline_profile"), "rounds": res["rounds"], "n_added": len(rows),
            "n_rejected": len(diag), "evidence_classes": dict(cls), "growth_gapfill_medium": g_gf,
            "C_residual_gapfill_medium": cres_gf, "growth_simulation_medium": g_sim, "C_residual_simulation_medium": cres_sim,
            "scan_new_violations": [(x["exchange"], x["aerobic"], x["ATP_per_molecule"], x["C_balance"]) for x in new_v],
            "scan_pre_violations": len(pre_v), "post_audit_fixes": post_fixes,
            "n_changes": len(rows) + prep["class_pool_fixed"] + len(prep["transporters_added"]) + len(post_fixes)
            + len(prep["closed_polymer"]) + len(prep["closed_db_mass_imbalanced"])}


# ------------------------------------------------------------------------------------------------
# (e) acceptance audits
# ------------------------------------------------------------------------------------------------
def stage_e(m, tag="e"):
    po_e = m.notes["pc_chain"].get("po_e") or bt.nadh_po(m) / 2.0
    atp_rows = bt.atp_from_nothing_by_compartment(m)
    write_tsv(atp_rows, out(f"{tag}1_atp_from_nothing_by_compartment.tsv"))
    redox = bt.redox_creation_report(m)
    write_tsv(redox, out(f"{tag}2_redox_creation.tsv"))
    scan = bt.atp_per_carbon_scan(m, po_e, carbon_count=carbon_counter)
    write_tsv(scan, out(f"{tag}3_atp_per_carbon_scan.tsv"))
    js = {aer: bt.joint_screens(m, po_e, carbon_count=carbon_counter, aerobic=aer) for aer in (True, False)}
    gf_md = load_media_json("MaltExtract_aerobic_gapfill")
    sim_md = load_media_json("MaltExtract_aerobic")
    g_sim, c_sim = asg.growth_carbon_residual(m, sim_md)
    g_gf, c_gf = asg.growth_carbon_residual(m, gf_md)
    nc = asg.growth_without_carbon(m)
    viol = [x for x in scan if x.get("violation")]
    flag55 = [x for x in scan if x.get("flag_ATP_per_C_gt_5.5")]
    summ = {"atp_from_nothing_fail": [f"{x['compartment']}|aer={x['aerobic']}|H+open={x['H+_exchange_open']}:{x['max_ATP_no_carbon']}"
                                      for x in atp_rows if not x["pass"]],
            "atp_from_nothing_compartments": sorted({x["compartment"] for x in atp_rows}),
            "redox_creation_fail": [f"{x['test']}|aer={x['aerobic']}|CO2={x['CO2_uptake_open']}:{x['max_flux_no_carbon']}"
                                    for x in redox if not x["pass"]],
            "n_redox_tests": len(redox),
            "scan_rows": len(scan), "scan_violations": [(x["exchange"], x["aerobic"], x.get("ATP_per_molecule"), x.get("C_balance"))
                                                        for x in viol],
            "scan_flag_gt5.5_within_ceiling": [(x["exchange"], x["name"], x["aerobic"], x["ATP_per_C"], x["electron_ceiling"])
                                               for x in flag55 if not x["violation"]],
            "scan_negative_C_balance": [(x["exchange"], x["aerobic"]) for x in scan if x.get("flag_C_balance_negative")],
            "joint_screens": {("aerobic" if k else "anaerobic"): v for k, v in js.items()},
            "growth_simulation_medium": g_sim, "C_residual_simulation_medium": c_sim,
            "growth_gapfill_medium": g_gf, "C_residual_gapfill_medium": c_gf, "growth_without_carbon": nc,
            "po_e_used": po_e}
    with open(out(f"{tag}0_audit_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=1, default=str)
    return summ


# ------------------------------------------------------------------------------------------------
# (f) mechanism-split extracellular reactions
# ------------------------------------------------------------------------------------------------
def stage_f(m, ds):
    rep = xc.add_mechanism_reactions(m, os.path.join(GATING_DIR, "reaction_mechanism_gprs_Phchr4_2.tsv"),
                                     os.path.join(GATING_DIR, "reaction_mechanism_genes_Phchr4_2.tsv"), ds)
    write_tsv(rep, out("f_extracellular_reactions.tsv"))
    write_tsv(m.notes["extracellular"].get("closed_draft_reactions", []), out("f_closed_draft_carbon_creating.tsv"))
    import run_pipeline as rp
    s, c = rp.substrate_atp(m, "f_after_extracellular", ds)
    write_tsv(s, out("f_substrate_atp.tsv"))
    write_tsv(c, out("f_deacetylation_atp_check.tsv"))
    m.notes["pc_chain"]["stages"].append("f")
    fixes = post_audit(m, "f")
    bal = all(r["element_imbalance_dbformulas"] == "balanced" and r["charge_imbalance_dbcharges"] == 0 for r in rep)
    return {"n_reactions": len(rep), "all_balanced_db": bal, "skipped": m.notes["extracellular"]["skipped_mechanisms"],
            "unbalanced": [r["reaction"] for r in rep if r["element_imbalance_dbformulas"] != "balanced"
                           or r["charge_imbalance_dbcharges"] != 0], "n_changes": len(rep) + len(fixes),
            "post_audit_fixes": fixes,
            "deacetylation_check": [(x["substrate"], x["condition"], x["PRIMARY: ATP(ca)-ATP(co-fed)"]) for x in c],
            "substrate_atp": {x["condition"]: x["ATP_per_glc_eq"] for x in s}}


# ------------------------------------------------------------------------------------------------
# (g) scenarios on the SIMULATION medium
# ------------------------------------------------------------------------------------------------
SCEN = {"blank": None, "cellulose": "EX_glucan_unit_e0", "GFCA": "EX_ca_unit_GFCA_e0", "SACA": "EX_ca_unit_SACA_e0"}
SUBSTRATE_CAP = 10.0      # PLACEHOLDER glc-eq / gDW / h (same as round 1)
REPORT = ["CBH_e0", "EG_e0", "BGL_e0", "LPMO_CDH_e0", "CADEAC_GFCA_e0", "CADEAC_SACA_e0", "EX_glucan_unit_e0",
          "EX_ca_unit_GFCA_e0", "EX_ca_unit_SACA_e0", "EX_cpd00029_e0", "EX_cpd00027_e0", "EX_cpd00007_e0",
          "EX_cpd00011_e0", "EX_cpd00801_e0"]


G_MEDIA = {  # medium key -> media JSON; only 'simulation' is the specified medium, the rest are labelled sensitivities
    "simulation(MaltExtract_aerobic)": "MaltExtract_aerobic",
    "SENSITIVITY:vitamins_at_gapfill_level(MaltExtract_aerobic_gapfill)": "MaltExtract_aerobic_gapfill",
}


def _set(m, md, cond, acetate_uptake=True, objective="bio1"):
    apply_media_json(m, md)
    if SCEN[cond]:
        m.reactions.get_by_id(SCEN[cond]).bounds = (-SUBSTRATE_CAP, 1000.0)
    if not acetate_uptake and "rxn05488_c0" in m.reactions:
        m.reactions.get_by_id("rxn05488_c0").bounds = (0.0, 0.0)
    if objective == "bio1":
        m.objective = "bio1"
    else:   # SENSITIVITY: energetic value of the substrate = max non-growth ATP hydrolysis (bio1 closed)
        m.reactions.get_by_id("bio1").bounds = (0.0, 0.0)
        m.reactions.get_by_id("rxn00062_c0").bounds = (0.0, 1000.0)
        m.objective = "rxn00062_c0"
        if objective == "atp_o2free":    # gas/water exchange not limiting (media JSON caps them at the KBase default 100)
            for cpd in ("cpd00007", "cpd00011", "cpd00001", "cpd00067"):
                rid = f"EX_{cpd}_e0"
                if rid in m.reactions:
                    m.reactions.get_by_id(rid).bounds = (-1000.0, 1000.0) if cpd != "cpd00011" else (0.0, 1000.0)


def stage_g(m, vmax_list=(100.0, 1000.0, 10000.0), fva_vmax=(1000.0,)):
    """Static pFBA, E-Flux (ONE shared normaliser) and agreement metrics (pFBA, FVA) for blank / +cellulose / +GFCA
    / +SACA. Primary: MaltExtract_aerobic (simulation medium), objective bio1. Labelled sensitivities: the same with
    the 9 trace organics at the gapfill-medium level, and max non-growth ATP (bio1 closed) as the substrate's
    energetic value (independent of auxotrophies). Substrate supply 10 glc-eq/gDW/h and DS values are PLACEHOLDERS."""
    import gpr_expression as gx
    from cobra.flux_analysis import pfba
    rows = []
    for mkey, mname in G_MEDIA.items():
        md = load_media_json(mname)
        for obj in ("bio1", "ATP_nongrowth(rxn00062_c0)", "ATP_nongrowth_gas_exchange_not_limiting"):
            for acet in (True, False):
                for cond in SCEN:
                    with m:
                        _set(m, md, cond, acet, {"bio1": "bio1", "ATP_nongrowth(rxn00062_c0)": "atp"}.get(obj, "atp_o2free"))
                        g = m.slim_optimize(error_value=float("nan"))
                        row = {"medium": mkey, "objective": obj, "acetate_uptake": acet, "condition": cond,
                               "objective_value": None if g != g else round(g, 6)}
                        if g == g and g > 1e-9:
                            f = pfba(m, fraction_of_optimum=1.0).fluxes
                            for rid in REPORT:
                                if rid in f.index:
                                    row[rid] = round(float(f[rid]), 6)
                            if obj == "bio1":
                                row.update({k: v for k, v in ca.carbon_residual(m, f).items()
                                            if k in ("C_in", "C_out", "C_biomass", "C_residual")})
                        rows.append(row)
    write_tsv(rows, out("g1_pfba_scenarios.tsv"))
    # E-Flux with ONE shared normaliser over the four conditions (expression deliverable round-2 API)
    X = gx.load_expression_matrix()
    with m:
        m.objective = "bio1"
        S = gx.score_matrix(m, X)
    nz = gx.shared_normaliser(scores=S)
    erows, frows = [], []
    for mkey, mname in G_MEDIA.items():
        md = load_media_json(mname)
        for vmax in vmax_list:
            ref_p, ref_f = None, None
            for cond in ["blank", "cellulose", "GFCA", "SACA"]:
                with m:
                    _set(m, md, cond)
                    caps = gx.eflux_bounds(m, X, cond, norm="shared", vmax=vmax, scores=S, normaliser=nz)
                    p = gx.agreement_metrics(m, X, cond, method="pfba", caps=caps, scores=S, reference=ref_p)
                    if cond == "blank":
                        ref_p = p
                    row = {"medium": mkey, "vmax": vmax,
                           **{k: v for k, v in gx.public(p).items() if not isinstance(v, (list, dict))}}
                    if p.get("fluxes") is not None:
                        for rid in REPORT:
                            if rid in p["fluxes"].index:
                                row[rid] = round(float(p["fluxes"][rid]), 6)
                        row["at_cap_extracellular"] = ";".join(r for r in p.get("at_cap_reactions", []) if r.endswith("_e0"))
                    erows.append(row)
                    if vmax in fva_vmax:
                        f = gx.agreement_metrics(m, X, cond, method="fva", caps=caps, scores=S, reference=ref_f)
                        if cond == "blank":
                            ref_f = f
                        frows.append({"medium": mkey, "vmax": vmax,
                                      **{k: (json.dumps(v) if isinstance(v, dict) else v)
                                         for k, v in gx.public(f).items() if not isinstance(v, list)}})
    write_tsv(erows, out("g2_eflux_shared_pfba_agreement.tsv"))
    write_tsv(frows, out("g3_eflux_shared_fva_agreement.tsv"))
    with open(out("g0_shared_normaliser.json"), "w") as fh:
        json.dump(nz, fh, indent=1, default=str)
    m.notes["pc_chain"]["stages"].append("g")
    gr = {f"{r['medium'][:24]}|{r['objective'][:4]}|acet={r['acetate_uptake']}|{r['condition']}": r["objective_value"]
          for r in rows}
    eg = {f"{r['medium'][:24]}|vmax{r['vmax']:g}|{r['condition']}": r.get("objective") for r in erows}
    return {"pfba": gr, "eflux": eg, "normaliser": {k: v for k, v in nz.items() if k != "conditions"}}


# ------------------------------------------------------------------------------------------------
# (h) direction QC
# ------------------------------------------------------------------------------------------------
def stage_h(refs=("255060/31/1", "255060/34/1", "25992/245/2", "251530/2/2")):
    rows = []
    for ref in refs:
        try:
            rows.append(bt.direction_report(ref))
        except Exception as e:  # pragma: no cover
            rows.append({"ref": ref, "flag": f"error: {e}"})
    for r in rows:
        r["stored_direction_counts"] = json.dumps(r.get("stored_direction_counts", {}))
    write_tsv(rows, out("h_direction_report.tsv"))
    return rows
