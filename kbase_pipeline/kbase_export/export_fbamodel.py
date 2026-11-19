#!/usr/bin/env python
"""Export a curated cobra model back to a KBaseFBA.FBAModel data dict (no KBase write).

    ~/Documents/py_venv/bin/python export_fbamodel.py <cobra.json> <source_ref> <out.json>
        [--model-id ID] [--name NAME] [--quarantine remove|zero_bounds] [--no-genome-check]

<source_ref> is the KBase FBAModel the curated model was loaded from (e.g. 255060/31/1). It
supplies the metadata (genome_ref, template_ref, compartments, biomass fields, compound and
reaction records, complex-based GPR proteins). It is READ only; nothing is saved to KBase and no
job is submitted. The token is read in biot_model_tools._kbase_api() and is never printed.

Outputs (next to <out.json>, all named <out stem>.*):
  <out>.json                          the FBAModel `data` dict (pass as objects[0]['data'] to
                                      Workspace.save_objects with type KBaseFBA.FBAModel)
  <out>.removed_reactions.tsv         reactions at (0,0) removed from the export (+ reason)
  <out>.changes.tsv                   every difference vs the source object, and every
                                      curated-model property the FBAModel format cannot carry
  <out>.edit_metabolic_model.tsv      the same edits as rows for fba_tools edit_metabolic_model
  <out>.edit_metabolic_model_params.json   EditMetabolicModelParams (minus workspace/ids)
  <out>.export_summary.json           counts

Rules (see README.md for the evidence behind each):
* KBase ids are restored: reactions via notes['kbase_id'] or the inverse of cobrakbase's id
  rewrite ('R-' prefix strip, '-' -> '__DASH__', md5 shortening, bad-character '_');
  compounds via the inverse of cobrakbase build_cpd_id ('M-'/'M_' prefix strip).
* direction from bounds: '>' (lb>=0<ub), '<' (lb<0>=ub), '=' (lb<0<ub). When both bounds have
  the default magnitude (0 or |b|>=1000) maxforflux = maxrevflux = 1000000, which fba_tools
  (FBA.pm createJobDirectory) and cobrakbase both read as "direction only, default flux". Any
  other bound is written explicitly on BOTH sides (fba_tools then sets lb=-maxrevflux,
  ub=maxforflux; writing only one side explicitly hits a fba_tools branch that resets the
  lower bound to -defaultMaxFlux).
* (0,0) reactions are removed (default) or, with --quarantine zero_bounds, kept with
  maxforflux = maxrevflux = 0 (fba_tools turns that into an explicit (0,0) bound).
* EX_ reactions are not FBAModel content (KBase and cobrakbase create one per e0 compound;
  the media sets their bounds) -> listed in changes.tsv when non-default. SK_/DM_ drains go to
  `drain_list` {cpd: [lb, ub]} (typespec field; read by cobrakbase).
* Biomass reactions go to `biomasses` (source record kept, biomasscompounds rebuilt if
  changed; new variants clone bio1's composition fields).
* New reactions: reaction_ref '~/template/reactions/id/<base>_<cmp letter>' when that id is in
  the model's template, else '~/template/reactions/id/rxn00000_<letter>' (the rule fba_tools
  edit_metabolic_model uses). New compounds: '~/template/compounds/id/<base>' or 'cpd00000'.
* GPRs: source modelReactionProteins are kept verbatim when the curated GPR is logically
  unchanged; otherwise rebuilt in fba_tools loadGPRFromString layout (one protein per OR
  term, one subunit per gene of the AND term, feature_refs '~/genome/features/id/<gene>').
"""
import argparse
import ast
import copy
import csv
import json
import logging
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(HERE)
CACHE = os.path.join(HERE, "cache")
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))

import cobra  # noqa: E402
import biot_model_tools as bt  # noqa: E402

logging.getLogger("cobrakbase").setLevel(logging.ERROR)
logging.getLogger("modelseedpy").setLevel(logging.ERROR)

SENTINEL = 1000000          # fba_tools / KBase "use default flux" value for maxforflux/maxrevflux
UNBOUNDED = 1000.0          # cobra default magnitude; |bound| >= this is treated as unbounded
BAD_CHARS = re.compile(r"[^A-Za-z0-9_.\-]")
CMP_SUFFIX = re.compile(r"_([a-z]+)(\d+)$")
NOTE_SKIP = {"kbase_id", "kbase_direction", "ms_probability", "modelseed_complex", "new_genes"}


# --------------------------------------------------------------------------------------
# KBase reads (read-only, cached in kbase_export/cache)
# --------------------------------------------------------------------------------------
def fetch_object(ref):
    """Full object (info + data), cached. READ only."""
    return bt.fetch_kbase_object(ref, cache_dir=CACHE)


def load_source(source, label=None):
    """Source FBAModel as {'info','data'}: a workspace ref (read-only fetch, cached) OR a local file holding a
    KBaseFBA.FBAModel data dict (e.g. trackA_v2/results/full/<org>_full.fbamodel.json, the platform-verified Track A
    v2 drafts that are not workspace objects; integration round 2026-11-13). For a file, info is synthesised exactly
    as biot_model_tools.load_fbamodel_file does (label 'ws/obj/ver'-like, default 'local/<stem>/1')."""
    if os.path.isfile(str(source)):
        with open(source) as fh:
            data = json.load(fh)
        if isinstance(data, dict) and "modelreactions" not in data and "data" in data:
            data = data["data"]
        ref = label or f"local/{os.path.basename(source).split('.')[0]}/1"
        ws, obj, ver = (str(ref).split("/") + ["0", "0", "0"])[:3]
        info = [int(obj) if obj.isdigit() else 0, data.get("id", os.path.basename(source)), "KBaseFBA.FBAModel-15.0",
                "", int(ver) if ver.isdigit() else 0, "", int(ws) if ws.isdigit() else 0, ref, "", 0,
                {"source_file": os.path.abspath(source)}]
        return {"info": info, "data": data}
    return fetch_object(source)


def fetch_included(ref, paths, tag):
    """Read only the listed object paths (Workspace get_objects2 'included'); cached."""
    os.makedirs(CACHE, exist_ok=True)
    path = os.path.join(CACHE, f"{tag}_{ref.replace('/', '_')}.json")
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    api = bt._kbase_api()
    res = api.ws_client.get_objects2({"objects": [{"ref": ref, "included": list(paths)}]})
    obj = res["data"][0]
    out = {"info": obj["info"], "data": obj["data"]}
    with open(path, "w") as fh:
        json.dump(out, fh)
    return out


def template_index(template_ref):
    """ids of reactions/compounds/compartments + reaction reagents of the model template."""
    t = fetch_included(template_ref, ["reactions/[*]/id", "reactions/[*]/templateReactionReagents",
                                      "compounds/[*]/id", "compartments/[*]/id"], "template")
    d = t["data"]
    rxn_reagents = {}
    for r in d.get("reactions", []):
        st = {}
        for x in r.get("templateReactionReagents", []):
            st[x["templatecompcompound_ref"].split("/")[-1]] = x["coefficient"]
        rxn_reagents[r["id"]] = st
    return {"info": t["info"], "reactions": set(rxn_reagents), "reaction_reagents": rxn_reagents,
            "compounds": {c["id"] for c in d.get("compounds", [])},
            "compartments": {c["id"] for c in d.get("compartments", [])},
            "biochem_reagents": biochem_reagents(template_ref)}


def biochem_reagents(template_ref):
    """{biochemistry reaction id: [(cpd, compartment letter, coefficient), ...]} of the template's
    biochemistry (read-only, cached). fba_tools FBAModel.pm edit_metabolic_model falls back to
    template()->biochemistry()->getObject('reactions', id) for a reactions_to_add id that is not in
    the template but matches /rxn\\d+/ (unanchored) and PRE-LOADS those reagents
    (review round 2, kbase_export verifier)."""
    b = fetch_included(template_ref, ["biochemistry_ref"], "template_bioref")
    bref = b["data"].get("biochemistry_ref")
    if not bref:
        return {}
    bio = fetch_included(bref, ["reactions/[*]/id", "reactions/[*]/reagents"], "biochem")
    out = {}
    for r in bio["data"].get("reactions", []):
        out[r["id"]] = [(x["compound_ref"].split("/")[-1], x["compartment_ref"].split("/")[-1], x["coefficient"])
                        for x in r.get("reagents", []) or []]
    return out


def fba_tools_preloaded_reagents(base, cmp, tid, template):
    """Reagents fba_tools edit_metabolic_model puts on a reactions_to_add entry BEFORE
    edit_compound_stoichiometry rows are applied (FBAModel.pm: template reaction <base>_<letter>
    -> templatecompcompound id + compartment index; else, if base =~ /rxn\\d+/, the biochemistry
    reaction -> <cpd>_<biochem compartment letter><index>). Returns (source, [(cpd id, coef)])."""
    idx = re.findall(r"\d+$", cmp)[0] if re.findall(r"\d+$", cmp) else ""
    if template and tid in template.get("reactions", ()):
        return "template", [(c + idx, v) for c, v in sorted(template["reaction_reagents"].get(tid, {}).items())]
    bio = (template or {}).get("biochem_reagents", {})
    if re.search(r"rxn\d+", base) and base in bio:
        return "biochemistry", [(f"{c}_{l}{idx}", v) for c, l, v in bio[base]]
    return "", []


def genome_feature_ids(genome_ref):
    g = fetch_included(genome_ref, ["features/[*]/id", "cdss/[*]/id", "mrnas/[*]/id",
                                    "non_coding_features/[*]/id"], "genome_ids")
    ids = set()
    for k in ("features", "cdss", "mrnas", "non_coding_features"):
        ids |= {x["id"] for x in g["data"].get(k, []) or []}
    return ids


# --------------------------------------------------------------------------------------
# id maps (inverse of the cobrakbase + biot_model_tools rewrite)
# --------------------------------------------------------------------------------------
def kbase_id_maps(source_data):
    """cobra id -> KBase id, for reactions and compounds of the source object, reproducing
    load_kbase_model's rewrite exactly (cobrakbase _build_rxn_id / build_cpd_id,
    _shorten_reaction_ids, bad-character substitution)."""
    from cobrakbase.core.kbasefba.fbamodel_reaction import _build_rxn_id
    from cobrakbase.core.kbasefba.fbamodel_metabolite import build_cpd_id
    data = copy.deepcopy(source_data)
    orig = [r["id"] for r in data["modelreactions"]]
    short = bt._shorten_reaction_ids(data)
    inv_short = {v: k for k, v in short.items()}
    rxn = {}
    for oid in orig:
        sid = inv_short.get(oid, oid)
        cid = BAD_CHARS.sub("_", _build_rxn_id(sid))
        if cid in rxn and rxn[cid] != oid:
            raise ValueError(f"reaction id collision after rewrite: {cid}: {rxn[cid]} / {oid}")
        rxn[cid] = oid
    met = {}
    for c in data["modelcompounds"]:
        cid = BAD_CHARS.sub("_", build_cpd_id(c["id"]))
        if cid in met and met[cid] != c["id"]:
            raise ValueError(f"compound id collision after rewrite: {cid}")
        met[cid] = c["id"]
    return rxn, met


def cobra_rxn_id_for_kbase(kid):
    """Forward rewrite (what cobrakbase + load_kbase_model would make of a KBase id)."""
    from cobrakbase.core.kbasefba.fbamodel_reaction import _build_rxn_id
    return BAD_CHARS.sub("_", _build_rxn_id(kid))


# --------------------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------------------
def gpr_dnf(rule, absorb=True):
    """Absorbed disjunctive normal form of a GPR string: frozenset of frozensets of gene ids.
    absorb=False (integration export round): keep every distinct AND clause, also those that are supersets of
    another clause (logically redundant, e.g. a full F1Fo subunit set next to a 3-gene subset), so the exported
    proteins list every gene of the curated GPR. Logic and min/max expression scores are the same either way."""
    if not rule or not rule.strip():
        return frozenset()
    g = cobra.core.gene.GPR.from_string(rule)

    def rec(node):
        if isinstance(node, ast.Name):
            return {frozenset([node.id])}
        if isinstance(node, ast.BoolOp):
            parts = [rec(v) for v in node.values]
            if isinstance(node.op, ast.Or):
                return set().union(*parts)
            res = {frozenset()}
            for p in parts:
                res = {a | b for a in res for b in p}
            return res
        if isinstance(node, ast.Expression):
            return rec(node.body)
        raise ValueError(f"unsupported GPR node {ast.dump(node)} in '{rule}'")

    s = rec(g.body)
    if absorb:
        s = {c for c in s if not any(o < c for o in s)}
    return frozenset(s)


def dnf_to_string(dnf):
    terms = []
    for clause in sorted(sorted(c) for c in dnf):
        terms.append(clause[0] if len(clause) == 1 else "(" + " and ".join(clause) + ")")
    return " or ".join(terms)


def source_gpr_string(mr):
    from cobrakbase.core.kbasefba.fbamodel_reaction import _get_gpr, _get_gpr_string
    return _get_gpr_string(_get_gpr(mr))


def proteins_from_dnf(dnf, note):
    """fba_tools loadGPRFromString layout: protein per OR term, subunit per gene."""
    out = []
    for clause in sorted(sorted(c) for c in dnf):
        out.append({
            "complex_ref": "",
            "note": note,
            "source": "kbase_export",
            "modelReactionProteinSubunits": [
                {"role": "", "triggering": 0, "optionalSubunit": 0, "note": "Imported GPR",
                 "feature_refs": ["~/genome/features/id/" + g]} for g in clause],
        })
    return out


def norm_direction(d):
    return "=" if d in ("=", "<=>") else d


def bounds_to_kbase(lb, ub):
    """(direction, maxforflux, maxrevflux, tags) for cobra bounds; None for (0,0)."""
    if lb > ub:
        raise ValueError(f"lb>ub: {lb},{ub}")
    if lb == 0 and ub == 0:
        return None
    if lb >= 0:
        d = ">"
    elif ub <= 0:
        d = "<"
    else:
        d = "="
    tags = []
    std_u = ub == 0 or ub >= UNBOUNDED
    std_l = lb == 0 or lb <= -UNBOUNDED
    if std_u and std_l and lb <= 0 <= ub:
        if ub > UNBOUNDED or lb < -UNBOUNDED:
            tags.append(f"bound_magnitude_above_{UNBOUNDED:g}_written_as_default")
        return d, SENTINEL, SENTINEL, tags
    tags.append("explicit_bounds")
    if lb > 0 or ub < 0:
        tags.append("forced_flux(lb>0 or ub<0)")
    return d, float(ub), float(-lb), tags


def kbase_bounds_roundtrip(lb, ub):
    """The bounds cobrakbase reconstructs from what bounds_to_kbase writes."""
    r = bounds_to_kbase(lb, ub)
    if r is None:
        return (0.0, 0.0)
    d, f, rv, _ = r
    if f == SENTINEL and rv == SENTINEL:
        return {">": (0.0, 1000.0), "<": (-1000.0, 0.0), "=": (-1000.0, 1000.0)}[d]
    return (-rv, f)


def compartment_of(kid, known, fallback="c0"):
    m = CMP_SUFFIX.search(kid)
    if m and (m.group(1) + m.group(2)) in known:
        return m.group(1) + m.group(2)
    return fallback


def _r(x):
    """deterministic float: drop -0.0 and float noise."""
    x = float(x)
    return 0.0 if x == 0 else x


def curation_attributes(rxn):
    out = {}
    for k in sorted(rxn.notes):
        if k in NOTE_SKIP:
            continue
        v = rxn.notes[k]
        out["curation_" + k] = (v if isinstance(v, str) else json.dumps(v, sort_keys=True))[:1000]
    return out


def is_biomass(rxn, source_biomass_ids, source_rxn_cobra_ids):
    if rxn.id in source_rxn_cobra_ids:
        return False
    if rxn.id in source_biomass_ids:
        return True
    if any(k.startswith("biomass_") for k in rxn.notes):
        return True
    return bool(re.match(r"^bio\d+(_[A-Za-z0-9]+)*$", rxn.id))


def reaction_category(rxn, source_biomass_ids, source_rxn_cobra_ids):
    if rxn.id in source_rxn_cobra_ids:
        return "reaction"
    if is_biomass(rxn, source_biomass_ids, source_rxn_cobra_ids):
        return "biomass"
    if rxn.boundary and rxn.id.startswith("EX_"):
        return "exchange"
    if rxn.boundary and rxn.id.startswith(("SK_", "DM_")):
        return "drain"
    # any other one-sided reaction (e.g. ModelSEED rxn13782-4 ' --> cpd17041' protein/DNA/RNA
    # synthesis pseudo-reactions from the template) is ordinary FBAModel content
    return "reaction"


# --------------------------------------------------------------------------------------
# export
# --------------------------------------------------------------------------------------
def export_model(model, source, template=None, genome_ids=None, model_id=None, name=None,
                 quarantine="remove", provenance=None, zero_biomass="keep", gpr_layout="absorbed"):
    """Return (fbamodel_data_dict, report). `source` = {'info','data'} of the source FBAModel.
    zero_biomass: 'keep' (default, round-1/2 behaviour: a (0,0) biomass is exported and logged as
    biomass_bounds_not_exportable) or 'remove' (integration round: a biomass at (0,0) in the curated model is
    left out and listed in removed_reactions.tsv, like a (0,0) reaction; KBase biomasses carry no bounds, so a
    kept closed biomass would be OPEN on KBase)."""
    if quarantine not in ("remove", "zero_bounds"):
        raise ValueError(quarantine)
    if zero_biomass not in ("keep", "remove"):
        raise ValueError(zero_biomass)
    if gpr_layout not in ("absorbed", "as_curated"):    # as_curated: rebuilt proteins keep redundant AND clauses
        raise ValueError(gpr_layout)
    src = copy.deepcopy(source["data"])
    rxn_c2k, met_c2k = kbase_id_maps(src)
    src_rxn = {r["id"]: r for r in src["modelreactions"]}
    src_cpd = {c["id"]: c for c in src["modelcompounds"]}
    src_bio = {b["id"]: b for b in src["biomasses"]}
    cmp_ids = {c["id"] for c in src["modelcompartments"]}
    compartments = copy.deepcopy(src["modelcompartments"])
    tpl_rxns = template["reactions"] if template else set()
    tpl_cpds = template["compounds"] if template else set()
    rep = {"changes": [], "removed": [], "edit": {}, "warnings": []}
    provenance = provenance or {}

    def log(kind, kid, cid, before="", after="", note=""):
        rep["changes"].append({"kind": kind, "kbase_id": kid, "cobra_id": cid, "before": str(before),
                               "after": str(after), "note": note})

    # ---- compounds ----
    met_kid = {}
    used_kids = set()
    out_cpds = []
    for met in sorted(model.metabolites, key=lambda m: m.id):
        kid = met.notes.get("kbase_id") or met_c2k.get(met.id) or met.id
        if kid in used_kids:
            raise ValueError(f"two metabolites map to KBase id {kid}")
        used_kids.add(kid)
        met_kid[met.id] = kid
        cmp = met.compartment or compartment_of(kid, cmp_ids)
        if cmp not in cmp_ids:
            letter = re.sub(r"\d+$", "", cmp)
            idx = re.findall(r"\d+$", cmp)
            compartments.append({"id": cmp, "compartment_ref": f"~/template/compartments/id/{letter}",
                                 "compartmentIndex": int(idx[0]) if idx else 0, "label": cmp,
                                 "pH": 7, "potential": 0})
            cmp_ids.add(cmp)
            log("compartment_added", cmp, cmp, note="compartment of a new compound")
        formula = met.formula if met.formula else "null"
        charge = int(met.charge) if met.charge is not None and float(met.charge).is_integer() else (
            float(met.charge) if met.charge is not None else 0)
        if kid in src_cpd:
            e = src_cpd[kid]
            src_formula = e.get("formula") if e.get("formula") not in (None, "", "*", "null") else "null"
            if src_formula != formula:
                log("compound_formula_changed", kid, met.id, src_formula, formula)
                e["formula"] = formula
            if met.charge is not None and float(e.get("charge", 0)) != float(met.charge):
                log("compound_charge_changed", kid, met.id, e.get("charge"), charge)
                e["charge"] = charge
            out_cpds.append(e)
        else:
            if BAD_CHARS.search(kid) or kid.startswith(("M_", "M-")) or "/" in kid:
                raise ValueError(f"new compound id {kid} is not round-trip safe")
            base = kid[: -(len(cmp) + 1)] if kid.endswith("_" + cmp) else kid
            cref = f"~/template/compounds/id/{base}" if base in tpl_cpds else "~/template/compounds/id/cpd00000"
            e = {"id": kid, "name": met.name or kid, "formula": formula, "charge": charge,
                 "compound_ref": cref, "modelcompartment_ref": f"~/modelcompartments/id/{cmp}",
                 "aliases": [], "dblinks": {}, "string_attributes": {}, "numerical_attributes": {}}
            for k in sorted(met.notes):
                e["string_attributes"]["curation_" + k] = str(met.notes[k])[:1000]
            out_cpds.append(e)
            log("compound_added", kid, met.id, "", f"{formula} charge {charge}",
                f"compound_ref {cref.split('/')[-1]}" +
                ("; non-integer formula passed through as a string" if re.search(r"\d\.\d", formula) else ""))
    for kid in sorted(set(src_cpd) - used_kids):
        log("compound_absent_in_curated_model", kid, "", note="dropped from export")
    out_cpds.sort(key=lambda e: e["id"])

    # ---- reactions ----
    src_rxn_cobra_ids = set(rxn_c2k)
    out_rxns, out_bios, drains = [], {}, {}
    seen_k = set()
    exported_cobra = set()
    for r in sorted(model.reactions, key=lambda x: x.id):
        cat = reaction_category(r, set(src_bio), src_rxn_cobra_ids)
        if cat == "exchange":
            if r.bounds != (-1000.0, 1000.0):
                log("exchange_bounds_not_exported", "", r.id, "", str(r.bounds),
                    "media property; KBase/cobrakbase create EX_ for each e0 compound")
            mets = list(r.metabolites)
            if len(mets) != 1 or mets[0].compartment != "e0":
                rep["warnings"].append(f"{r.id}: exchange on non-e0 or multi-metabolite; cannot be exported")
                log("boundary_not_exportable", "", r.id, "", r.build_reaction_string(), "non-e0 exchange")
            continue
        if cat == "drain":
            mets = list(r.metabolites)
            if len(mets) != 1 or list(r.metabolites.values())[0] != -1:
                log("boundary_not_exportable", "", r.id, "", r.build_reaction_string(), "drain is not 'met ->'")
                continue
            ck = met_kid[mets[0].id]
            lb, ub = drains.get(ck, [0.0, 0.0])
            if r.id.startswith("SK_"):
                ub = _r(r.upper_bound)
                if r.lower_bound < 0:
                    log("drain_bound_not_exportable", ck, r.id, str(r.bounds), f"(0,{ub})",
                        "cobrakbase sink is (0,ub); negative lb dropped")
            else:
                lb = _r(r.lower_bound)
                if r.upper_bound > 0:
                    log("drain_bound_not_exportable", ck, r.id, str(r.bounds), f"({lb},0)",
                        "cobrakbase demand is (lb,0); positive ub dropped")
            drains[ck] = [lb, ub]
            continue
        if r.boundary:
            log("one_sided_reaction_exported", "", r.id, "", r.build_reaction_string(),
                "regular modelreaction (not a cobrakbase EX_/SK_/DM_ drain)")
        stoich = {}
        for m, c in r.metabolites.items():
            stoich[met_kid[m.id]] = _r(c)
        if cat == "biomass":
            kid = r.id
            if r.bounds == (0.0, 0.0) and zero_biomass == "remove":
                rep["removed"].append({"kbase_id": kid, "cobra_id": r.id, "in_source": kid in src_bio,
                                       "source_direction": "biomass",
                                       "reason": "biomass at (0,0) in curated model (KBase biomasses have no bounds; "
                                                 "a kept closed biomass would be open on KBase)",
                                       "gpr": "", "equation_kbase_ids": f"{len(stoich)} biomass compounds"})
                exported_cobra.add(r.id)
                continue
            if r.bounds != (0.0, 1000.0):
                log("biomass_bounds_not_exportable", kid, r.id, str(r.bounds), "(0, 1000)",
                    "KBase biomass has no bounds; select the objective per FBA run")
            if kid in src_bio:
                e = src_bio[kid]
                if r.name and r.name != e.get("name"):      # integration export round: renamed variant biomass
                    log("biomass_name_changed", kid, r.id, e.get("name", ""), r.name)
                    e["name"] = r.name
                old = {x["modelcompound_ref"].split("/")[-1]: _r(x["coefficient"]) for x in e["biomasscompounds"]}
                if old != stoich:
                    e["biomasscompounds"] = [{"modelcompound_ref": f"~/modelcompounds/id/{k}", "coefficient": v,
                                              "edits": {}, "gapfill_data": {}} for k, v in sorted(stoich.items())]
                    log("biomass_changed", kid, r.id, f"{len(old)} compounds", f"{len(stoich)} compounds",
                        ";".join(f"{k}:{old.get(k, 0)}->{stoich.get(k, 0)}" for k in sorted(set(old) | set(stoich))
                                 if abs(old.get(k, 0) - stoich.get(k, 0)) > 1e-12)[:2000])
            else:
                base = src_bio.get("bio1") or (src["biomasses"][0] if src["biomasses"] else None)
                e = copy.deepcopy(base) if base else {k: 0.0 for k in ("other", "dna", "rna", "protein",
                                                                       "cellwall", "lipid", "cofactor", "energy")}
                e.update({"id": kid, "name": r.name or kid, "edits": {}, "deleted_compounds": {},
                          "biomasscompounds": [{"modelcompound_ref": f"~/modelcompounds/id/{k}", "coefficient": v,
                                                "edits": {}, "gapfill_data": {}} for k, v in sorted(stoich.items())]})
                e.pop("removedcompounds", None)
                log("biomass_added", kid, r.id, "", f"{len(stoich)} compounds",
                    f"composition fields (dna/rna/...) copied from {base['id'] if base else 'zeros'}")
            out_bios[kid] = e
            exported_cobra.add(r.id)
            continue

        # regular reaction
        kid = r.notes.get("kbase_id") or rxn_c2k.get(r.id) or r.id.replace("__DASH__", "-")
        if kid in seen_k:
            raise ValueError(f"two reactions map to KBase id {kid}")
        seen_k.add(kid)
        if kid not in src_rxn and cobra_rxn_id_for_kbase(kid) != r.id:
            raise ValueError(f"new reaction id {r.id} -> {kid} does not round-trip")
        eq = " + ".join(f"{-c:g} {k}" for k, c in sorted(stoich.items()) if c < 0) + " <=> " + \
             " + ".join(f"{c:g} {k}" for k, c in sorted(stoich.items()) if c > 0)
        b = bounds_to_kbase(r.lower_bound, r.upper_bound)
        reason = "; ".join([f"{k}={r.notes[k]}" for k in sorted(r.notes) if k not in NOTE_SKIP]
                           + provenance.get(r.id, []))
        if b is None and quarantine == "remove":
            rep["removed"].append({"kbase_id": kid, "cobra_id": r.id,
                                   "in_source": kid in src_rxn,
                                   "source_direction": src_rxn[kid]["direction"] if kid in src_rxn else "",
                                   "reason": reason or "bounds (0,0) in curated model (no note/provenance)",
                                   "gpr": r.gene_reaction_rule, "equation_kbase_ids": eq})
            continue
        if b is None:
            d, fwd, rev, tags = ">", 0.0, 0.0, ["quarantine_zero_bounds"]
        else:
            d, fwd, rev, tags = b
        for t in tags:
            log("bounds_note", kid, r.id, str(r.bounds), f"{d} maxforflux={fwd} maxrevflux={rev}", t)
        dnf = gpr_dnf(r.gene_reaction_rule)
        pdnf = dnf if gpr_layout == "absorbed" else gpr_dnf(r.gene_reaction_rule, absorb=False)
        cmp = compartment_of(kid, cmp_ids, fallback=None)
        if cmp is None:
            cmps = {m.compartment for m in r.metabolites}
            cmp = cmps.pop() if len(cmps) == 1 else "c0"
            rep["warnings"].append(f"{kid}: no compartment suffix; modelcompartment_ref {cmp}")
        if kid in src_rxn:
            e = src_rxn[kid]
            sd = norm_direction(e["direction"])
            if sd != d or (e.get("maxforflux"), e.get("maxrevflux")) != (fwd, rev):
                log("direction_changed", kid, r.id, f"{e['direction']} ({e.get('maxrevflux')},{e.get('maxforflux')})",
                    f"{d} ({rev},{fwd})", "; ".join(provenance.get(r.id, [])) or
                    "; ".join(f"{k}={r.notes[k]}" for k in sorted(r.notes) if k not in NOTE_SKIP))
            e["direction"], e["maxforflux"], e["maxrevflux"] = d, fwd, rev
            old = {}
            for x in e["modelReactionReagents"]:
                old[x["modelcompound_ref"].split("/")[-1]] = _r(x["coefficient"])   # cobrakbase: last wins
            if old != stoich:
                e["modelReactionReagents"] = [{"modelcompound_ref": f"~/modelcompounds/id/{k}", "coefficient": v}
                                              for k, v in sorted(stoich.items())]
                diff = ";".join(f"{k}:{old.get(k, 0):g}->{stoich.get(k, 0):g}" for k in sorted(set(old) | set(stoich))
                                if abs(old.get(k, 0) - stoich.get(k, 0)) > 1e-12)
                log("stoichiometry_changed", kid, r.id, "", diff, "; ".join(provenance.get(r.id, [])))
                rep["edit"].setdefault("stoich", []).append((kid, old, stoich))
            sg = source_gpr_string(e)
            if gpr_dnf(sg) != dnf:
                e["modelReactionProteins"] = proteins_from_dnf(pdnf, "Curated GPR (kbase_export)")
                log("gpr_changed", kid, r.id, sg, dnf_to_string(dnf), r.notes.get("gpr_status", ""))
            sa = dict(e.get("string_attributes") or {})
            sa.update(curation_attributes(r))
            e["string_attributes"] = sa
            if b is None:
                e["string_attributes"]["curation_export_quarantine"] = "zero_bounds"
            out_rxns.append(e)
        else:
            letter = re.sub(r"\d+$", "", cmp)
            base = kid[: -(len(cmp) + 1)] if kid.endswith("_" + cmp) else kid
            tid = f"{base}_{letter}"
            rref = f"~/template/reactions/id/{tid}" if tid in tpl_rxns else f"~/template/reactions/id/rxn00000_{letter}"
            prob = r.notes.get("ms_probability", 0)
            e = {"id": kid, "name": r.name or kid, "direction": d, "maxforflux": fwd, "maxrevflux": rev,
                 "reaction_ref": rref, "modelcompartment_ref": f"~/modelcompartments/id/{cmp}",
                 "modelReactionReagents": [{"modelcompound_ref": f"~/modelcompounds/id/{k}", "coefficient": v}
                                           for k, v in sorted(stoich.items())],
                 "modelReactionProteins": proteins_from_dnf(pdnf, "Curated GPR (kbase_export)"),
                 "protons": 0, "probability": float(prob) if prob else 0, "aliases": [], "dblinks": {},
                 "gapfill_data": {}, "numerical_attributes": {}, "string_attributes": curation_attributes(r)}
            out_rxns.append(e)
            log("reaction_added", kid, r.id, "", f"{d} {eq}",
                f"reaction_ref {rref.split('/')[-1]}; GPR '{dnf_to_string(dnf)}'; " +
                (r.notes.get("source", "") or r.notes.get("added_by", "") or ""))
            rep["edit"].setdefault("added", []).append((kid, cmp, base, e, tid in tpl_rxns, tid))
        exported_cobra.add(r.id)
        # genes present in genome?
        if genome_ids is not None:
            for g in sorted({x for c in dnf for x in c}):
                if g not in genome_ids:
                    log("gene_not_in_genome", kid, r.id, "", g, "feature ref will dangle")
    curated_k = seen_k | {x["kbase_id"] for x in rep["removed"]}
    for kid in sorted(set(src_rxn) - curated_k):
        rep["removed"].append({"kbase_id": kid, "cobra_id": "", "in_source": True,
                               "source_direction": src_rxn[kid]["direction"],
                               "reason": "absent from curated cobra model", "gpr": source_gpr_string(src_rxn[kid]),
                               "equation_kbase_ids": ""})
    removed_bio = {x["kbase_id"] for x in rep["removed"] if x["source_direction"] == "biomass"}
    for bid in sorted(set(src_bio) - set(out_bios) - removed_bio):
        log("biomass_absent_in_curated_model", bid, "", note="dropped from export")
    out_rxns.sort(key=lambda e: e["id"])

    out = {k: v for k, v in src.items() if k not in ("modelreactions", "modelcompounds", "biomasses",
                                                      "modelcompartments")}
    out["id"] = model_id or (src["id"] + "_curated")
    out["name"] = name or out["id"]
    out["modelreactions"] = out_rxns
    out["modelcompounds"] = out_cpds
    out["biomasses"] = [out_bios[k] for k in sorted(out_bios, key=lambda x: (x != "bio1", x))]
    out["modelcompartments"] = sorted(compartments, key=lambda c: c["id"])
    out["drain_list"] = {k: [_r(v[0]), _r(v[1])] for k, v in sorted(drains.items())}
    rep["removed"].sort(key=lambda x: x["kbase_id"])
    rep["summary"] = {
        "source_ref": "/".join(str(source["info"][i]) for i in (6, 0, 4)),
        "source_reactions": len(src_rxn), "exported_reactions": len(out_rxns),
        "removed_reactions": len(rep["removed"]),
        "removed_zero_bounds": sum(1 for x in rep["removed"] if x["cobra_id"]),
        "removed_absent": sum(1 for x in rep["removed"] if not x["cobra_id"]),
        "source_compounds": len(src_cpd), "exported_compounds": len(out_cpds),
        "biomasses": sorted(out_bios), "drain_list": out["drain_list"],
        "quarantine_mode": quarantine,
        "change_counts": _count(rep["changes"]),
        "warnings": rep["warnings"],
    }
    rep["_ctx"] = {"src_rxn": {k: source["data"]["modelreactions"][i] for i, k in
                               enumerate(r_["id"] for r_ in source["data"]["modelreactions"])},
                   "template": template, "out_cpds": {e["id"]: e for e in out_cpds},
                   "src_bio": {b_["id"]: b_ for b_ in source["data"]["biomasses"]},
                   "src_cpd_ids": set(src_cpd)}
    return out, rep


def load_provenance(paths):
    """{cobra reaction id: [short provenance strings]} from curation logs: any TSV with a
    'reaction' (or 'id') column (atp_harness audit/greedy/Hfix/graft/direction logs, hydrogenosome logs,
    gapfill tables). Used only to annotate the sidecars."""
    prov = {}
    for path in paths or []:
        tag = os.path.splitext(os.path.basename(path))[0]
        with open(path, newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                rid = (row.get("reaction") or row.get("id") or "").strip()
                if not rid:
                    continue
                what = next((row[k] for k in ("action", "step", "rule", "change", "kind", "decision") if row.get(k)), "")
                why = next((row[k] for k in ("category", "justification", "reason", "direction_rationale", "role",
                                             "evidence", "fungal_evidence", "gpr_evidence_tier", "detail", "condition")
                            if row.get(k)), "")
                txt = f"{tag}:{what}" + (f" ({why})" if why else "")
                lst = prov.setdefault(rid, [])
                if txt[:300] not in lst:
                    lst.append(txt[:300])
    return prov


def _count(rows):
    c = {}
    for x in rows:
        c[x["kind"]] = c.get(x["kind"], 0) + 1
    return dict(sorted(c.items()))


# --------------------------------------------------------------------------------------
# edit_metabolic_model alternative (edits relative to the SOURCE object in KBase)
# --------------------------------------------------------------------------------------
def edit_metabolic_model_params(out, rep):
    """EditMetabolicModelParams (fba_tools) reproducing the export as edits of the source
    object. Follows fba_tools FBAModel.pm edit_metabolic_model: compounds_to_add ->
    compounds_to_change -> biomasses -> reactions_to_remove (comma string) -> reactions_to_add
    -> reactions_to_change -> edit_compound_stoichiometry."""
    ctx = rep["_ctx"]
    src_rxn = ctx["src_rxn"]
    tpl = ctx["template"] or {"reaction_reagents": {}}
    p = {"compounds_to_add": [], "compounds_to_change": [], "biomasses_to_add": [],
         "biomass_compounds_to_change": [], "reactions_to_remove": "", "reactions_to_add": [],
         "reactions_to_change": [], "edit_compound_stoichiometry": []}
    notes = []
    for ch in rep["changes"]:
        if ch["kind"] == "compound_added":
            e = ctx["out_cpds"][ch["kbase_id"]]
            cmp = e["modelcompartment_ref"].split("/")[-1]
            base = e["id"][: -(len(cmp) + 1)] if e["id"].endswith("_" + cmp) else e["id"]
            if f"{base}_{cmp}" != e["id"]:
                notes.append(f"compound {e['id']}: fba_tools would name it {base}_{cmp}")
            p["compounds_to_add"].append({"add_compound_id": base, "add_compartment_id": cmp,
                                          "add_compound_name": e["name"], "add_compound_charge": str(e["charge"]),
                                          "add_compound_formula": e["formula"]})
        elif ch["kind"] in ("compound_formula_changed", "compound_charge_changed"):
            e = ctx["out_cpds"][ch["kbase_id"]]
            p["compounds_to_change"].append({"compound_id": e["id"], "compound_name": e["name"],
                                             "compound_charge": str(e["charge"]), "compound_formula": e["formula"]})
    bios = {b["id"]: b for b in out["biomasses"]}
    src_bio = ctx["src_bio"]
    k = len(src_bio)
    for ch in rep["changes"]:
        if ch["kind"] not in ("biomass_added", "biomass_changed"):
            continue
        b = bios[ch["kbase_id"]]
        new = {x["modelcompound_ref"].split("/")[-1]: x["coefficient"] for x in b["biomasscompounds"]}
        if ch["kind"] == "biomass_added":
            k += 1
            target = f"bio{k}"
            notes.append(f"biomass {b['id']}: biomasses_to_add builds it from the TEMPLATE biomass (fba_tools "
                         f"addBioToModel) under an id fba_tools assigns (expected {target}); the rows below set the "
                         f"curated coefficients but template compounds absent from the curated variant cannot be "
                         f"zeroed offline -> check the result, or use the full FBAModel save for biomass variants")
            p["biomasses_to_add"].append({"biomass_name": b["name"], **{f"biomass_{f}": str(b[f]) for f in
                                          ("dna", "rna", "protein", "cellwall", "lipid", "cofactor", "energy")}})
            old = {}
        else:
            target = b["id"]
            old = {x["modelcompound_ref"].split("/")[-1]: x["coefficient"] for x in src_bio[b["id"]]["biomasscompounds"]}
        for c in sorted(set(old) | set(new)):
            if old.get(c, 0) != new.get(c, 0):
                p["biomass_compounds_to_change"].append({"biomass_id": target, "biomass_compound_id": c,
                                                         "biomass_coefficient": repr(new.get(c, 0))})
    removed = [x["kbase_id"] for x in rep["removed"] if x["in_source"] and x["source_direction"] != "biomass"]
    for x in rep["removed"]:
        if x["source_direction"] == "biomass":
            notes.append(f"biomass {x['kbase_id']} is (0,0) in the curated model and left out of the full export; "
                         "edit_metabolic_model cannot delete a biomass -> it stays (open) in the edited object")
    p["reactions_to_remove"] = ",".join(removed)
    for kid, cmp, base, e, in_tpl, tid in rep["edit"].get("added", []):
        p["reactions_to_add"].append({"add_reaction_id": base, "reaction_compartment_id": cmp,
                                      "add_reaction_name": e["name"], "add_reaction_direction": e["direction"],
                                      "add_reaction_gpr": dnf_to_string(gpr_dnf(_gpr_from_proteins(e)))})
        if f"{base}_{cmp}" != kid:
            notes.append(f"reaction {kid}: fba_tools would name it {base}_{cmp}")
        src_kind, pre = fba_tools_preloaded_reagents(base, cmp, tid, tpl)
        loaded = {}
        dup = set()
        for c, v in pre:
            if c in loaded:
                dup.add(c)
            loaded[c] = v
        new = {x["modelcompound_ref"].split("/")[-1]: x["coefficient"] for x in e["modelReactionReagents"]}
        if src_kind == "template":
            notes.append(f"reaction {kid}: template reaction {tid} reagents are loaded first; stoichiometry rows "
                         f"overwrite them and zero the ones absent from the curated reaction")
        elif src_kind == "biochemistry":
            notes.append(f"reaction {kid}: not in the template but '{base}' matches fba_tools' unanchored /rxn\\d+/, so "
                         f"fba_tools pre-loads the BIOCHEMISTRY reagents ({', '.join(sorted(loaded))}); stoichiometry rows "
                         f"zero the ones absent from the curated reaction")
        known = ctx["src_cpd_ids"] | set(ctx["out_cpds"])
        orphan = sorted(c for c in loaded if c not in new and c not in known)
        if orphan:
            notes.append(f"reaction {kid}: fba_tools creates modelcompound(s) {', '.join(orphan)} while pre-loading "
                         f"{src_kind} reagents; the zero rows remove them from the reaction, but the compound records "
                         f"persist (edit_metabolic_model cannot delete compounds) -> prefer the full FBAModel save")
        if dup:
            notes.append(f"reaction {kid}: {src_kind} reagents repeat {', '.join(sorted(dup))}; fba_tools edits only "
                         f"the first occurrence -> check the result, or use the full FBAModel save")
        for c in sorted(set(loaded) | set(new)):
            if loaded.get(c) != new.get(c, 0):
                p["edit_compound_stoichiometry"].append({"stoich_reaction_id": kid, "stoich_compound_id": c,
                                                         "stoich_coefficient": repr(new.get(c, 0))})
    for kid, old, new in rep["edit"].get("stoich", []):
        for c in sorted(set(old) | set(new)):
            if old.get(c, 0) != new.get(c, 0):
                p["edit_compound_stoichiometry"].append({"stoich_reaction_id": kid, "stoich_compound_id": c,
                                                         "stoich_coefficient": repr(new.get(c, 0))})
    out_r = {e["id"]: e for e in out["modelreactions"]}
    for kid in sorted(out_r):
        if kid not in src_rxn:
            continue
        e, s = out_r[kid], src_rxn[kid]
        row = {}
        if norm_direction(s["direction"]) != e["direction"]:
            row["change_reaction_direction"] = e["direction"]
        sg, eg = gpr_dnf(source_gpr_string(s)), gpr_dnf(_gpr_from_proteins(e))
        if sg != eg:
            row["change_reaction_gpr"] = dnf_to_string(eg)
        if (e["maxforflux"], e["maxrevflux"]) != (SENTINEL, SENTINEL):
            notes.append(f"reaction {kid}: explicit bounds maxforflux={e['maxforflux']} maxrevflux={e['maxrevflux']} "
                         "cannot be set by edit_metabolic_model (direction only)")
        if row:
            p["reactions_to_change"].append({"change_reaction_id": kid, **row})
    if out.get("drain_list"):
        notes.append("drain_list (SK_/DM_ bounds) cannot be set by edit_metabolic_model")
    return p, sorted(set(notes))


def _gpr_from_proteins(e):
    from cobrakbase.core.kbasefba.fbamodel_reaction import _get_gpr, _get_gpr_string
    return _get_gpr_string(_get_gpr(e))


# --------------------------------------------------------------------------------------
# writing
# --------------------------------------------------------------------------------------
def write_tsv(rows, path, cols):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})


def write_outputs(out, rep, out_path):
    stem = out_path[:-5] if out_path.endswith(".json") else out_path
    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, "w") as fh:
        json.dump(out, fh, sort_keys=True, indent=None, separators=(",", ":"))
    write_tsv(rep["removed"], stem + ".removed_reactions.tsv",
              ["kbase_id", "cobra_id", "in_source", "source_direction", "reason", "gpr", "equation_kbase_ids"])
    write_tsv(rep["changes"], stem + ".changes.tsv", ["kind", "kbase_id", "cobra_id", "before", "after", "note"])
    params, notes = edit_metabolic_model_params(out, rep)
    with open(stem + ".edit_metabolic_model_params.json", "w") as fh:
        json.dump({"_comment": "fba_tools EditMetabolicModelParams; add workspace, fbamodel_id (the SOURCE "
                               "object) and fbamodel_output_id. reactions_to_remove is a comma-separated string "
                               "(fba_tools functions.pm splits it on ',').",
                   "_limitations": notes, **params}, fh, indent=1, sort_keys=True)
    rows = []
    for sec in ("compounds_to_add", "compounds_to_change", "biomasses_to_add", "biomass_compounds_to_change",
                "reactions_to_add", "reactions_to_change", "edit_compound_stoichiometry"):
        for x in params[sec]:
            rows.append({"section": sec, **x})
    for kid in [x for x in params["reactions_to_remove"].split(",") if x]:
        rows.append({"section": "reactions_to_remove", "reaction_id": kid})
    cols = ["section", "reaction_id", "add_reaction_id", "reaction_compartment_id", "add_reaction_name",
            "add_reaction_direction", "add_reaction_gpr", "change_reaction_id", "change_reaction_direction",
            "change_reaction_gpr", "stoich_reaction_id", "stoich_compound_id", "stoich_coefficient",
            "add_compound_id", "add_compartment_id", "add_compound_name", "add_compound_charge",
            "add_compound_formula", "compound_id", "compound_name", "compound_charge", "compound_formula",
            "biomass_name", "biomass_id", "biomass_compound_id", "biomass_coefficient"]
    write_tsv(rows, stem + ".edit_metabolic_model.tsv", cols)
    summ = dict(rep["summary"])
    summ["edit_metabolic_model_rows"] = {k: (len(v) if isinstance(v, list) else len([x for x in v.split(",") if x]))
                                         for k, v in params.items()}
    summ["edit_metabolic_model_limitations"] = notes
    with open(stem + ".export_summary.json", "w") as fh:
        json.dump(summ, fh, indent=1, sort_keys=True)
    return stem


def load_curated(path):
    m = cobra.io.load_json_model(path)
    return cobra.io.model_from_dict(cobra.io.model_to_dict(m, sort=True))


BIOMASS_ID = re.compile(r"^bio\d+(_[A-Za-z0-9]+)*$")


def select_biomass(model, keep, rename_to=None):
    """Integration export round (2026-11-19). Keep ONE biomass reaction (`keep`) and remove every other bio*
    reaction; optionally rename the kept one (e.g. 'bio1_ergosterol_hemin' -> 'bio1', so that fba_tools' default
    target_reaction 'bio1' selects it). Mutates `model`; returns log rows. Used for the Caecom1 variant models:
    each variant model was gapfilled for its own biomass only, and a (0,0) biomass would be OPEN on KBase."""
    if keep not in model.reactions:
        raise ValueError(f"biomass {keep} not in model")
    rows = []
    others = sorted(r.id for r in model.reactions if BIOMASS_ID.match(r.id) and r.id != keep)
    for rid in others:
        r = model.reactions.get_by_id(rid)
        rows.append({"biomass": rid, "action": "removed", "bounds_in_curated_model": str(r.bounds),
                     "n_compounds": len(r.metabolites),
                     "reason": "not the variant of this object" + (" (closed (0,0) in the curated model)"
                                                                     if r.bounds == (0.0, 0.0) else "")})
    model.remove_reactions(others)
    r = model.reactions.get_by_id(keep)
    r.notes["biomass_variant"] = keep
    if rename_to and rename_to != keep:
        if rename_to in model.reactions:
            raise ValueError(f"cannot rename {keep} to {rename_to}: id exists")
        r.id = rename_to
        model.repair()
        r.name = f"{keep} (C2 biomass variant; exported as {rename_to})"
        model.objective = rename_to
    rows.append({"biomass": keep, "action": f"kept as {r.id}", "bounds_in_curated_model": str(r.bounds),
                 "n_compounds": len(r.metabolites), "reason": "variant of this object"})
    return rows


def export_file(cobra_json, source_ref, out_json, model_id=None, name=None, quarantine="remove",
                genome_check=True, provenance_tsvs=(), zero_biomass="keep", source_label=None,
                template_ref=None, keep_biomass=None, rename_biomass=None, gpr_layout="absorbed"):
    """template_ref (integration export round): pin out['template_ref'] / out['template_refs'] to this ref (e.g.
    '12998/5/7', the version 'NewKBaseModelTemplates/Fungi' resolves to). keep_biomass / rename_biomass: see
    select_biomass; the model actually exported is written as <stem>.curated_input.json for validation."""
    model = load_curated(cobra_json)
    bio_rows = []
    if keep_biomass:
        bio_rows = select_biomass(model, keep_biomass, rename_biomass)
    source = load_source(source_ref, source_label)
    template = template_index(source["data"]["template_ref"])
    gids = genome_feature_ids(source["data"]["genome_ref"]) if genome_check and source["data"].get("genome_ref") else None
    out, rep = export_model(model, source, template, gids, model_id, name, quarantine,
                            load_provenance(provenance_tsvs), zero_biomass, gpr_layout)
    if template_ref:
        rep["changes"].append({"kind": "template_ref_pinned", "kbase_id": "", "cobra_id": "",
                               "before": f"{out.get('template_ref')} {out.get('template_refs')}",
                               "after": template_ref, "note": "resolved with get_object_info3 (read-only)"})
        out["template_ref"] = template_ref
        out["template_refs"] = [template_ref]
        rep["summary"]["template_ref"] = template_ref
        rep["summary"]["change_counts"] = _count(rep["changes"])
    rep["summary"]["biomass_selection"] = bio_rows
    stem = write_outputs(out, rep, out_json)
    if bio_rows:
        write_tsv(bio_rows, stem + ".biomass_selection.tsv",
                  ["biomass", "action", "bounds_in_curated_model", "n_compounds", "reason"])
    cobra.io.save_json_model(model, stem + ".curated_input.json", sort=True)
    return out, rep, stem


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cobra_json")
    ap.add_argument("source_ref", help="KBase ref of the FBAModel the curated model came from (read only), or a local "
                                       "FBAModel data JSON (e.g. trackA_v2/results/full/<org>_full.fbamodel.json)")
    ap.add_argument("--source-label", help="ref-like label for a local source file (default local/<stem>/1)")
    ap.add_argument("--zero-biomass", choices=["keep", "remove"], default="keep",
                    help="remove: leave (0,0) biomasses out (listed in removed_reactions.tsv)")
    ap.add_argument("out_json")
    ap.add_argument("--model-id")
    ap.add_argument("--name")
    ap.add_argument("--quarantine", choices=["remove", "zero_bounds"], default="remove")
    ap.add_argument("--no-genome-check", action="store_true")
    ap.add_argument("--provenance-tsv", action="append", default=[],
                    help="curation log TSV with a 'reaction' column (repeatable); annotates the sidecars")
    ap.add_argument("--template-ref", help="pin template_ref/template_refs to this ref (e.g. 12998/5/7)")
    ap.add_argument("--keep-biomass", help="keep only this biomass reaction (others removed, listed in "
                                           "<stem>.biomass_selection.tsv)")
    ap.add_argument("--rename-biomass", help="new id of the kept biomass (e.g. bio1)")
    ap.add_argument("--gpr-layout", choices=["absorbed", "as_curated"], default="absorbed",
                    help="as_curated: rebuilt proteins keep logically redundant AND clauses (every curated gene)")
    a = ap.parse_args(argv)
    out, rep, stem = export_file(a.cobra_json, a.source_ref, a.out_json, a.model_id, a.name, a.quarantine,
                                 not a.no_genome_check, a.provenance_tsv, a.zero_biomass, a.source_label,
                                 a.template_ref, a.keep_biomass, a.rename_biomass, a.gpr_layout)
    s = rep["summary"]
    print(json.dumps({k: s[k] for k in ("source_ref", "source_reactions", "exported_reactions", "removed_zero_bounds",
                                        "removed_absent", "exported_compounds", "biomasses", "change_counts")},
                     sort_keys=True))
    print("wrote", a.out_json, "and", stem + ".*")


if __name__ == "__main__":
    main()
