"""Shared paths and helpers for the extracellular + gapfill step (P. chrysosporium, Phchr4_2).

Upstream deliverables are only READ (never modified):
  ../../atp_harness       biot_model_tools.py, results/Phch4_2_curated_grafted_Hfix.json, cache/
  ../../media/out         MaltExtract_aerobic.json etc.
  ../../cazyme_gating     reaction_group_genes_Phchr4_2.tsv, cache/domain_Phchr4_2.json
  ../../expression/out    Phchr4_2_expression_tpmlike_linear.tsv
All KBase access goes through biot_model_tools (read-only, cached). Nothing is written to KBase.
"""
import csv
import glob
import json
import logging
import math
import os
import re
import sys
from collections import Counter, defaultdict

import cobra

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)                       # .../pipeline/extracellular_gapfill_pc
PIPE = os.path.dirname(OUT)                       # .../pipeline
ATP_DIR = os.path.join(PIPE, "atp_harness")
MEDIA_DIR = os.path.join(PIPE, "media", "out")
GATING_DIR = os.path.join(PIPE, "cazyme_gating")
EXPR_DIR = os.path.join(PIPE, "expression")
RESULTS = os.path.join(OUT, "results")
MODELS = os.path.join(OUT, "models")
MSDB_DIR = os.path.expanduser("~/Documents/ModelSEEDDatabase/Biochemistry")

BASE_MODEL_JSON = {
    "Hfix": os.path.join(ATP_DIR, "results", "Phch4_2_curated_grafted_Hfix.json"),
    "noHfix": os.path.join(ATP_DIR, "results", "Phch4_2_curated_grafted.json"),
}
GATING_TSV = os.path.join(GATING_DIR, "reaction_group_genes_Phchr4_2.tsv")
DOMAIN_JSON = os.path.join(GATING_DIR, "cache", "domain_Phchr4_2.json")
EXPR_LINEAR_TSV = os.path.join(EXPR_DIR, "out", "Phchr4_2_expression_tpmlike_linear.tsv")
TEMPLATE_CACHE = os.path.join(ATP_DIR, "cache", "12998_5_7.json")

sys.path.insert(0, ATP_DIR)
sys.path.insert(0, os.path.join(EXPR_DIR, "scripts"))
import biot_model_tools as bt  # noqa: E402  (read-only KBase access, cached)

for d in (RESULTS, MODELS):
    os.makedirs(d, exist_ok=True)

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(levelname)s %(message)s")
log = logging.getLogger("extracellular_gapfill_pc")
for _n in ("cobra", "modelseedpy", "cobrakbase", "optlang"):
    logging.getLogger(_n).setLevel(logging.WARNING)

H2O, HPLUS, O2, GLC, ACETATE = "cpd00001", "cpd00067", "cpd00007", "cpd00027", "cpd00029"

# ---------------------------------------------------------------------------------------
# ModelSEED database (csv module: some rows lack trailing columns)
# ---------------------------------------------------------------------------------------
_CPD, _RXN = None, None


def _read_tsv_dir(pattern):
    rows = []
    for f in sorted(glob.glob(os.path.join(MSDB_DIR, pattern))):
        with open(f, newline="") as fh:
            rd = csv.reader(fh, delimiter="\t")
            hdr = next(rd)
            for r in rd:
                rows.append(dict(zip(hdr, r)))
    return rows


def msdb_compounds():
    global _CPD
    if _CPD is None:
        _CPD = {r["id"]: r for r in _read_tsv_dir("compound_*.tsv")}
    return _CPD


def msdb_reactions():
    global _RXN
    if _RXN is None:
        _RXN = {r["id"]: r for r in _read_tsv_dir("reaction_*.tsv")}
    return _RXN


def msdb_git_rev():
    head = os.path.join(os.path.dirname(MSDB_DIR), ".git", "HEAD")
    try:
        ref = open(head).read().strip()
        if ref.startswith("ref:"):
            return open(os.path.join(os.path.dirname(MSDB_DIR), ".git", ref.split()[1])).read().strip()[:8]
        return ref[:8]
    except OSError:
        return "unknown"


def db_formula_charge(cpd):
    c = msdb_compounds().get(cpd)
    if not c:
        return None, None
    try:
        ch = int(float(c.get("charge", "0") or 0))
    except ValueError:
        ch = None
    f = c.get("formula", "")
    return (f if f and f != "null" else None), ch


def base_id(met_id):
    return met_id.rsplit("_", 1)[0] if re.search(r"_[a-z]\d+$", met_id) else met_id


# ---------------------------------------------------------------------------------------
# element / charge balance
# ---------------------------------------------------------------------------------------
_EL = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")


def parse_formula(f):
    if not f or "*" in f or "R" in re.sub(r"Rb|Ru|Re|Rh|Ra|Rn", "", f):
        return None
    out = Counter()
    for el, n in _EL.findall(f):
        out[el] += float(n) if n else 1.0
    return out


def balance(rxn, source="db", pseudo=None):
    """Element and charge imbalance of a cobra reaction.
    source='db': ModelSEED DB formula/charge for cpd ids (the KBase objects store charge 1 for
    almost every compound and an older protonation convention, so they are not used for charge);
    pseudo: {met_id: (formula, charge)} for pseudo-compounds. source='model': the model's formulas.
    Returns (element_imbalance dict, charge_imbalance or None, unknown list)."""
    pseudo = pseudo or {}
    el, ch, unknown = Counter(), 0.0, []
    charge_known = True
    for m, c in rxn.metabolites.items():
        if m.id in pseudo:
            f, q = pseudo[m.id]
        elif source == "db" and base_id(m.id).startswith("cpd"):
            f, q = db_formula_charge(base_id(m.id))
        else:
            f, q = m.formula, None
        pf = parse_formula(f)
        if pf is None:
            unknown.append(m.id)
            continue
        for k, v in pf.items():
            el[k] += c * v
        if q is None:
            charge_known = False
        else:
            ch += c * q
    el = {k: round(v, 6) for k, v in el.items() if abs(v) > 1e-6}
    return el, (round(ch, 6) if charge_known else None), unknown


# ---------------------------------------------------------------------------------------
# model loading / saving
# ---------------------------------------------------------------------------------------
EXTRA_BIOMASS = ["biomass_c0", "biomass__DASH__SC5__DASH__notrace_c0"]


def load_base_model(variant="Hfix"):
    """Load the curated + CFCMM-ETC-grafted Phch4_2 model written by the atp_harness step.
    The two auxiliary custom biomass reactions stored reversible (-1000, 1000) in the draft are
    closed: the reverse of biomass_c0 is 48 ADP + 48 Pi -> 48 ATP (+ pseudo-precursors)."""
    m = cobra.io.load_json_model(BASE_MODEL_JSON[variant])
    changes = []
    for rid in EXTRA_BIOMASS:
        if rid in m.reactions:
            r = m.reactions.get_by_id(rid)
            changes.append({"reaction": rid, "bounds_before": str(r.bounds), "bounds_after": "(0, 0)",
                            "reason": "auxiliary custom biomass stored reversible; reverse direction regenerates ATP"})
            r.bounds = (0, 0)
            r.notes["closed_by"] = "extracellular_gapfill_pc.common.load_base_model"
    m.notes["base_model"] = BASE_MODEL_JSON[variant]
    m.objective = "bio1"
    return m, changes


def save_model(model, name):
    path = os.path.join(MODELS, f"{name}.json")
    cobra.io.save_json_model(model, path)
    return path


def write_tsv(rows, path, columns=None):
    if not rows:
        with open(path, "w") as fh:
            fh.write("# no rows\n")
        return path
    cols = columns or list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})
    return path


def load_media_json(name):
    with open(os.path.join(MEDIA_DIR, f"{name}.json")) as fh:
        return json.load(fh)


def apply_media_json(model, media, close_sinks=False, extra=None):
    """Apply a media JSON (ex_lb/ex_ub = cobra bounds of EX_<cpd>_e0; uptake negative).
    Every other EX_ gets (0, 1000) (KBase default). SK_/DM_ keep their bounds unless close_sinks.
    extra: {exchange_id: (lb, ub)} applied last. Returns list of media cpds without an EX_."""
    for r in model.boundary:
        if r.id.startswith("EX_"):
            r.bounds = (0.0, 1000.0)
        elif close_sinks:
            r.bounds = (0.0, 0.0)
    missing = []
    for cpd, v in media.items():
        rid = f"EX_{cpd}_e0"
        if rid in model.reactions:
            model.reactions.get_by_id(rid).bounds = (v["ex_lb"], v["ex_ub"])
        else:
            missing.append(cpd)
    for rid, b in (extra or {}).items():
        model.reactions.get_by_id(rid).bounds = b
    return missing


# ---------------------------------------------------------------------------------------
# ATP matrix helpers (wrap atp_harness)
# ---------------------------------------------------------------------------------------
_AOX = None


def aox_reaction():
    """frxn16346_m0 from 251530/107/1 (cached read-only), made irreversible as in atp_harness."""
    global _AOX
    if _AOX is None:
        src = bt.load_kbase_model("251530/107/1").reactions.get_by_id(bt.AOX_ID).copy()
        src.bounds = (0, 1000)
        _AOX = src
    return _AOX


def etc_variants():
    aox = aox_reaction()
    return {
        "CI": {"kos": []},
        "noCI": {"kos": ["frxn13726_m0"]},
        "AOX_CIIIko": {"kos": ["frxn35348_m0"], "add": [aox]},
        "noCI_AOX_CIIIko": {"kos": ["frxn13726_m0", "frxn35348_m0"], "add": [aox]},
    }


ETC_TARGETS = {"CI": 30.0, "noCI": 22.0, "AOX_CIIIko": 12.0, "noCI_AOX_CIIIko": 4.0}


def atp_matrix(model, label, conditions=None, variants=None):
    rows, _ = bt.run_atp_matrix(model, conditions=conditions, label=label,
                                variants=variants if variants is not None else etc_variants())
    for r in rows:
        r.pop("exchanges", None)
    return rows


def matrix_summary(rows):
    """{(variant, condition): ATP_per_carbon}"""
    return {(r["variant"], r["condition"]): r["ATP_per_carbon"] for r in rows}


def fmt(v, nd=4):
    if v is None:
        return "NA"
    if isinstance(v, float):
        if math.isnan(v):
            return "NaN"
        return f"{round(v, nd):g}"
    return str(v)
