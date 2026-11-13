#!/usr/bin/env python3
"""Track A v2 emulator: KBase Build Fungal Model RELEASE (kb_fungalmodeling 8e62fff, module 1.0.0) with
template_model='default_temp', gapfill_model=0, translation_policy='translate_only'. Rules and line
citations: TRACKA_RULE.md.

Pipeline (each stage a literal port; nothing tuned to a target):
  1. BBH: GenomeProteomeComparison f96f629 BlastProteomes (BLAST+ 2.2.29), genome1 = target genome,
     genome2 = FungalTemplate.genome (25992/104/6). Reuses trackB_v2 propagate.run_blast / bbh_map unchanged.
  2. translate_release: fba_tools b083384 FBAModel.pm::translate_model with keep_nogene_rxn = 0 on
     master_fungal_template_fix (25992/245/2). Protein alternatives are never removed (removeLinkArrayItem
     is a no-op for the modelReactionProteins sub-object); every subunit is translated ([] if unmapped);
     a reaction is removed if no subunit gets a gene, and every gene-less template reaction is removed.
  3. impl_postprocess: kb_fungalmodelingImpl.pm 8e62fff build_fungal_model, default_temp branch:
     source-GEM gene-less filter, <15-reaction compartment drop (except e0 c0 m0 x0), z0 removal and
     re-add of z0 'rxn' reactions as c0 '<=>' with a single-gene GPR.
  4. edit_metabolic_model: fba_tools b083384 FBAModel.pm::edit_metabolic_model (remove, then add from the
     Fungi template 12998/5/7) + ModelReaction.pm::loadGPRFromString.

Subcommands
  replay   --ta DIR               G1/G2: platform protcomp 12/1 -> draft vs 13/1; actual 13/1 -> final vs 15/1
  build    --ta DIR --hits TSV --label L --genome LOCJSON --out DIR [--compare-pc J --compare-draft J --compare-final J]
                                   full chain from an outfmt-6 hits file
  assemble --out TSV --order JSON --src TSV:IDS ...   per-query assembly of hits from several runs
"""
import argparse
import copy
import csv
import hashlib
import json
import os
import re
import sys
from collections import Counter, OrderedDict, defaultdict

TRACKB = os.environ.get("TRACKB_DIR", os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                                   "trackB_v2"))
sys.path.insert(0, TRACKB)
import propagate as P  # noqa: E402  (trackB_v2, imported unchanged)

GEMS = ['iJL1454_KBase', 'iNX804_KBase', 'iCT646_KBase', 'iOD907_KBase', 'iJDZ836_KBase', 'iLC915_KBase',
        'iRL766_KBase', 'iAL1006_KBase', 'iSS884_KBase', 'iNL895_KBase', 'iWV1213_KBase', 'iWV1314_KBase',
        'iMM904_KBase']
FTR = "~/genome/features/id/"


def jdump(o, path):
    with open(path, "w") as fh:
        json.dump(o, fh, indent=1, sort_keys=True)
        fh.write("\n")


def sha256_obj(o):
    return hashlib.sha256(json.dumps(o, sort_keys=True).encode()).hexdigest()


# ----------------------------------------------------------------------------- inputs
def load_inputs(ta):
    tmpl = json.load(open(os.path.join(ta, "master_fungal_template_fix_25992_245_2.json")))["data"]
    g5 = json.load(open(os.path.join(ta, "FungalTemplate_genome_25992_104_5_prot.json")))["data"]["features"]
    gems = {g: json.load(open(os.path.join(ta, f"gem_{g}.json")))["data"] for g in GEMS}
    fungi = json.load(open(os.path.join(ta, "Fungi_template.json")))["data"]
    biochem = json.load(open(os.path.join(ta, "biochem_kbase_default_latest.json")))["data"]
    cpdhash = {c["id"]: c for c in json.load(open(os.path.join(ta, "fba_tools_b083384_Compounds.json")))}
    return tmpl, [f["id"] for f in g5], gems, {"fungi": fungi, "biochem": biochem, "cpdhash": cpdhash}


# ----------------------------------------------------------------------------- 1. translate table
def translate_from_protcomp(pc, model_genome_ids, g1_feature_ids, g2_feature_ids):
    """FBAModel.pm b083384 L2888-2950: side selection by feature-id overlap with the model's genome
    (counted over the genome feature lists, duplicates included), then for every entry with
    percentOfBestScore == 100: push translate{list[i]} <- olist[hit[0]], in stored data order."""
    fh = set(model_genome_ids)
    numftrs = len(model_genome_ids)
    match = sum(1 for i in g1_feature_ids if i in fh)
    omatch = sum(1 for i in g2_feature_ids if i in fh)
    lst, data, olst = pc["proteome1names"], pc["data1"], pc["proteome2names"]
    swapped = False
    if omatch > match:
        swapped, match = True, omatch
        lst, data, olst = pc["proteome2names"], pc["data2"], pc["proteome1names"]
    if match / numftrs < 0.8:
        raise RuntimeError("Proteome comparison does not involve genome used in model!")
    tr = {}
    for i, hits in enumerate(data):
        for h in hits:
            if h[2] == 100:
                tr.setdefault(lst[i], []).append(olst[h[0]])
    return tr, {"swapped_to_genome2": swapped, "match_fraction": match / numftrs, "n_model_genome_features": numftrs,
                "genome1_overlap": sum(1 for i in g1_feature_ids if i in fh),
                "genome2_overlap": sum(1 for i in g2_feature_ids if i in fh)}


# ----------------------------------------------------------------------------- 2. translate_model
def translate_release(template, translate, model_genome_ids, keep_nogene_rxn=0, target_ids=None):
    """Literal port of fba_tools b083384 FBAModel.pm::translate_model (L2882-2992), translate_only.
    - `features()` resolves each feature_ref against the model's genome (104/5); all template refs resolve
      (checked: an unresolved ref raises here, so a silent drop can never happen).
    - removeLinkArrayItem("modelReactionProteins", ...) is a no-op (BaseObject.pm L778-799: the sub-object is
      not a link), so no alternative is ever removed; each subunit gets the translated list (maybe []).
    - `$newgenome->getObject("features",$gene)->_reference()` = "~/genome/features/id/<gene>"; a translated
      gene must be a feature of the target genome (checked when target_ids is given)."""
    gid = set(model_genome_ids)
    md = copy.deepcopy(template)
    kept, removed = [], []
    for rxn in md["modelreactions"]:
        prots = rxn.get("modelReactionProteins", [])
        keeprxn = rxnftrs = 0
        for prot in prots:
            for su in prot.get("modelReactionProteinSubunits", []):
                newftrs = []
                for ref in su.get("feature_refs") or []:
                    f = P.fid(ref)
                    if f not in gid:
                        raise RuntimeError(f"unresolved feature ref {ref} in {rxn['id']}")
                    rxnftrs = 1
                    for g in translate.get(f, []):
                        if target_ids is not None and g not in target_ids:
                            raise RuntimeError(f"translated gene {g} is not a feature of the target genome")
                        newftrs.append(FTR + g)
                if newftrs:
                    keeprxn = 1
                su["feature_refs"] = newftrs
        if len(prots) == 0 or keeprxn == 0:
            if rxnftrs == 1 or keep_nogene_rxn == 0:
                removed.append(rxn["id"])
                continue
        kept.append(rxn)
    md["modelreactions"] = kept
    return md, removed


# ----------------------------------------------------------------------------- 3. Impl post-processing
def _split_us(s):
    """Perl split /_/, $s (trailing empty fields dropped)."""
    parts = s.split("_")
    while parts and parts[-1] == "":
        parts.pop()
    return parts


def impl_postprocess(draft, gems):
    """kb_fungalmodelingImpl.pm 8e62fff build_fungal_model, default_temp + gapfill_model 0.
    Returns (reactions_to_remove [list], reactions_to_add [list of dicts], detail)."""
    # L578-601: per source GEM, exact ids and split('_')[0] prefixes (latest version, loaded by name)
    th, ths = {}, {}
    for g, m in gems.items():
        th[g] = {r["id"] for r in m["modelreactions"]}
        ths[g] = {_split_us(r["id"])[0] for r in m["modelreactions"]}

    def in_gem(rid):
        rid0 = _split_us(rid)[0]
        return any(rid in th[g] or rid0 in ths[g] for g in GEMS)

    # L784-885: classify every draft reaction
    uMGPR, uMNOGPR = OrderedDict(), OrderedDict()
    for r in draft["modelreactions"]:
        prots = r.get("modelReactionProteins") or []
        if not prots:
            if in_gem(r["id"]):
                uMNOGPR[r["id"]] = 1
            continue
        gprflag, arr = 0, []
        for p in prots:                                   # the `last` (L837) exits only the subunit loop:
            for s in p.get("modelReactionProteinSubunits", []):   # arr = first non-empty subunit of the
                if s.get("feature_refs"):                         # LAST alternative that has one
                    gprflag, arr = 1, s["feature_refs"]
                    break
        if gprflag:
            if in_gem(r["id"]):
                uMGPR[r["id"]] = arr
        elif in_gem(r["id"]):
            uMNOGPR[r["id"]] = 1
    # L887-911: $uMcounterHashGPR is never incremented (all increments commented out) -> sortedUmCounterHash
    # is empty -> every uMNOGPRrxns reaction is removed
    remove = list(uMNOGPR)
    # L919-974: compartments
    comp = OrderedDict()
    for r in draft["modelreactions"]:
        comp.setdefault(_split_us(r["id"])[-1], []).append(r["id"])
    mixed, zarr, dropped_comp = {}, [], {}
    for k, ids in comp.items():
        if k in ("e0", "c0", "m0", "x0"):
            for i in ids:
                mixed[_split_us(i)[0]] = k
        elif k == "z0":
            zarr += ids
            remove += ids
        elif len(ids) < 15:
            remove += ids
            dropped_comp[k] = len(ids)
        else:
            for i in ids:
                mixed[_split_us(i)[0]] = k
    # L979-1008: re-add z0 'rxn' reactions as c0 '<=>' with a single gene
    add, skipped = [], []
    for z in zarr:
        if not re.search(r"rxn", z):
            continue
        base = _split_us(z)[0]
        if base in mixed:
            skipped.append(z)
            continue
        arr = uMGPR.get(z)
        gene = arr[0].split("/")[-1] if arr else None
        add.append({"add_reaction_id": base, "reaction_compartment_id": ["c0"], "add_reaction_direction": "<=>",
                    "add_reaction_gpr": gene})
    return remove, add, {"n_uMGPRrxns": len(uMGPR), "uMNOGPRrxns": list(uMNOGPR), "dropped_compartments": dropped_comp,
                         "n_z0": len(zarr), "z0_not_readded_base_present": skipped,
                         "z0_not_rxn": [z for z in zarr if not re.search(r"rxn", z)]}


# ----------------------------------------------------------------------------- 4. edit_metabolic_model
def edit_metabolic_model(model, reactions_to_remove, reactions_to_add, fungi, target_ids, biochem, cpdhash):
    """fba_tools b083384: functions.pm L4785 (reactions_to_remove split on ',') ->
    FBAModel.pm::edit_metabolic_model L2491ff (remove, then add) -> ModelReaction.pm::loadGPRFromString.
    Reaction source: Fungi template 12998/5/7 reaction <id>_<c>; else biochemistry reaction <id> (the template's
    biochemistry_ref 489/6/13 is redirected to the latest kbase/default by KBaseStore.pm L344-347)."""
    md = copy.deepcopy(model)
    rem = [x for x in ",".join(reactions_to_remove).split(",") if x != ""] if reactions_to_remove else []
    rset = set(rem)
    md["modelreactions"] = [r for r in md["modelreactions"] if r["id"] not in rset]
    trx = {r["id"]: r for r in fungi["reactions"]}
    tcc = {c["id"]: c for c in fungi["compcompounds"]}
    tcpd = {c["id"]: c for c in fungi["compounds"]}
    brx = {r["id"]: r for r in biochem["reactions"]}
    bcpd = {c["id"]: c for c in biochem["compounds"]}
    mcpd = {c["id"] for c in md["modelcompounds"]}
    added, new_cpds, source = [], [], {}

    def add_cpd(rec):
        md["modelcompounds"].append(rec)
        mcpd.add(rec["id"])
        new_cpds.append(rec["id"])

    for ra in reactions_to_add:
        ra = dict(ra)
        cid = ra.get("reaction_compartment_id")
        if isinstance(cid, list):
            cid = cid[0]
        if not cid:
            cid = "c0"
        rid = re.sub(r"_[a-z]\d+$", "", ra["add_reaction_id"])
        rxnobj, kind = trx.get(rid + "_" + cid[0]), "template"
        if rxnobj is None and re.search(r"rxn\d+", rid):
            rxnobj, kind = brx.get(rid), "biochemistry"
        if rxnobj is None:
            raise NotImplementedError(f"{rid}: neither template nor biochemistry reaction")
        source[rid + "_" + cid] = kind
        name = ra.get("add_reaction_name") or rxnobj["name"]
        direction = ra.get("add_reaction_direction") or rxnobj["direction"]
        rxnref = "~/template/reactions/id/" + rxnobj["id"] if re.search(r"rxn\d+_[a-z]+", rxnobj["id"]) else \
            "~/template/reactions/id/rxn00000_c"
        new = {"aliases": [], "dblinks": {}, "direction": direction, "edits": {}, "gapfill_data": {},
               "id": rid + "_" + cid, "maxforflux": 1000000, "maxrevflux": 1000000, "modelReactionProteins": [],
               "modelReactionReagents": [], "modelcompartment_ref": "~/modelcompartments/id/" + cid, "name": name,
               "numerical_attributes": {}, "probability": 1, "protons": 0, "reaction_ref": rxnref,
               "string_attributes": {}}
        if kind == "template":
            for rg in rxnobj["templateReactionReagents"]:
                cc = tcc[rg["templatecompcompound_ref"].split("/")[-1]]
                mid = cc["id"] + cid[1:]
                if mid not in mcpd:
                    tc = tcpd[cc["templatecompound_ref"].split("/")[-1]]
                    add_cpd({"id": mid, "compound_ref": "~/template/compounds/" + tc["id"], "aliases": [],
                             "name": tc["name"], "charge": cc["charge"], "maxuptake": cc["maxuptake"],
                             "formula": cc["formula"] if cc.get("formula") is not None else tc.get("formula"),
                             "modelcompartment_ref": "~/modelcompartments/id/" +
                             cc["templatecompartment_ref"].split("/")[-1] + cid[1:]})
                new["modelReactionReagents"].append({"modelcompound_ref": "~/modelcompounds/id/" + mid,
                                                     "coefficient": rg["coefficient"]})
        else:
            rgs = rxnobj["reagents"]
            comps = [g["compartment_ref"].split("/")[-1] for g in rgs]
            multicomp = int(any(c != comps[0] for c in comps[1:]))
            for g, tcomp in zip(rgs, comps):
                reactcomp = tcomp + cid[1:]
                if multicomp == 0 or tcomp == "c":
                    reactcomp = cid
                cpd = g["compound_ref"].split("/")[-1]
                mid = cpd + "_" + reactcomp
                if mid not in mcpd:
                    bc = bcpd[cpd]
                    add_cpd({"id": mid, "compound_ref": "~/template/compounds/" + (cpd if cpd in tcpd else "cpd00000"),
                             "aliases": [], "name": bc["name"] + "_" + reactcomp, "charge": bc.get("defaultCharge"),
                             "maxuptake": 100, "formula": bc.get("formula"),
                             "modelcompartment_ref": "~/modelcompartments/id/" + reactcomp})
                new["modelReactionReagents"].append({"modelcompound_ref": "~/modelcompounds/id/" + mid,
                                                     "coefficient": g["coefficient"]})
        gpr = ra.get("add_reaction_gpr")
        if gpr is not None:
            if not re.fullmatch(r"[A-Za-z0-9_.|-]+", gpr):
                raise NotImplementedError(f"compound GPR string {gpr!r}")
            new["modelReactionProteins"].append({
                "complex_ref": "", "note": "Imported GPR", "source": "",
                "modelReactionProteinSubunits": [{"feature_refs": [FTR + gpr] if gpr in target_ids else [],
                                                  "note": "Imported GPR", "optionalSubunit": 0, "role": "",
                                                  "triggering": 0}]})
        md["modelreactions"].append(new)
        added.append(new["id"])
    return md, {"removed": rem, "added": added, "new_compounds": new_cpds, "added_reaction_source": source}


def save_normalize(md, cpdhash):
    """What util_save_object does to an FBAModel in fba_tools b083384 (BaseObject::serializeToDB ->
    FBAModel::translate_to_localrefs L3064-3110) plus the lazy ModelCompound inchikey/smiles builders
    (ModelCompound.pm L113-141, data/Compounds.json of the module image), and the default empty
    dblinks / string_attributes / numerical_attributes of a new ModelCompound."""
    for c in md.get("modelcompartments", []):
        m = re.search(r"/([^/]+)$", c.get("compartment_ref", ""))
        if m:
            c["compartment_ref"] = "~/template/compartments/id/" + m.group(1)
    for c in md["modelcompounds"]:
        m = re.search(r"/([^/]+)$", c["compound_ref"])
        if m:
            c["compound_ref"] = "~/template/compounds/id/" + m.group(1)
        cm = re.search(r"(cpd\d+)", c["compound_ref"])
        for f in ("inchikey", "smiles"):
            if f not in c:
                # builder returns the hash value if defined, else the false value of the last evaluated
                # condition, which Perl serializes as "" (Typed Str attribute)
                v = cpdhash.get(cm.group(1), {}).get(f) if cm else None
                c[f] = v if v is not None else ""
        for f in ("dblinks", "string_attributes", "numerical_attributes"):
            c.setdefault(f, {})
    for r in md["modelreactions"]:
        comp = re.sub(r"\d+", "", _split_us(r["id"])[-1], count=1)
        m = re.search(r"/([^/]+?)(_[^/])?$", r.get("reaction_ref", ""))
        if m:
            r["reaction_ref"] = "~/template/reactions/id/" + m.group(1) + "_" + comp
        for p in r.get("modelReactionProteins") or []:
            m = re.search(r"/([^/]+)$", p.get("complex_ref") or "")
            if m:
                p["complex_ref"] = "~/template/complexes/name/" + m.group(1)
            for s in p.get("modelReactionProteinSubunits", []):
                s["feature_refs"] = [FTR + re.search(r"/([^/]+)$", f).group(1) if re.search(r"/([^/]+)$", f) else f
                                     for f in s.get("feature_refs") or []]
    return md


def finish_draft(draft, template, model_id, target_ref, sci_name):
    """Model-level fields of a propagated model (functions.pm L1557-1561 clone + id; FBAModel.pm translate_model
    L2989-2990 genome_ref / name; $ref is genome1ref after the side swap, L2922). `attributes` comes from initialize_attributes (FBAModel.pm L568-583), run when
    cloneObject serializes the SOURCE model, so gene_count is the template's unique GPR gene count. The ref chain
    "<protcomp>;<genome>" is resolved by the workspace to the target genome ref."""
    tg = {P.fid(f) for r in template["modelreactions"] for p in r.get("modelReactionProteins") or []
          for s in p.get("modelReactionProteinSubunits", []) for f in s.get("feature_refs") or []}
    draft.update({"id": model_id, "name": sci_name, "genome_ref": target_ref, "loops": [], "other_genome_refs": [],
                  "contig_coverages": {}, "attributes": {"auxotrophy": {}, "fbas": {}, "gene_count": len(tg),
                                                         "pathways": {}}})
    return draft


def canon(o):
    """JSON canonical form for comparison: integral floats as ints (Perl/JSON numeric representation)."""
    if isinstance(o, dict):
        return {k: canon(v) for k, v in o.items()}
    if isinstance(o, list):
        return [canon(v) for v in o]
    if isinstance(o, float) and o.is_integer():
        return int(o)
    return o


# ----------------------------------------------------------------------------- comparison
def rxn_struct(r):
    """Full stored GPR structure: list of alternatives, each a list of subunit feature-id lists (order kept)."""
    return [[[P.fid(f) for f in s.get("feature_refs") or []] for s in p.get("modelReactionProteinSubunits", [])]
            for p in r.get("modelReactionProteins") or []]


def rxn_reagents(r):
    return sorted((g["modelcompound_ref"].split("/")[-1], float(g["coefficient"])) for g in r.get("modelReactionReagents", []))


def compare_models(emu, plat, full_json=True):
    E = OrderedDict((r["id"], r) for r in emu["modelreactions"])
    X = OrderedDict((r["id"], r) for r in plat["modelreactions"])
    both = [k for k in X if k in E]
    gene = lambda r: sorted({g for a in rxn_struct(r) for s in a for g in s})  # noqa: E731
    res = {
        "n_reactions_emulated": len(E), "n_reactions_platform": len(X), "reaction_set_equal": set(E) == set(X),
        "only_emulated": sorted(set(E) - set(X)), "only_platform": sorted(set(X) - set(E)),
        "reaction_order_equal": list(E) == list(X),
        "gene_set_diffs": {k: {"emu": gene(E[k]), "plat": gene(X[k])} for k in both if gene(E[k]) != gene(X[k])},
        "gpr_structure_diffs": [k for k in both if rxn_struct(E[k]) != rxn_struct(X[k])],
        "direction_diffs": {k: (E[k]["direction"], X[k]["direction"]) for k in both if E[k]["direction"] != X[k]["direction"]},
        "compartment_diffs": [k for k in both if E[k].get("modelcompartment_ref") != X[k].get("modelcompartment_ref")],
        "reagent_diffs": [k for k in both if rxn_reagents(E[k]) != rxn_reagents(X[k])],
        "reaction_ref_diffs": [k for k in both if E[k].get("reaction_ref") != X[k].get("reaction_ref")],
    }
    ge = {g for r in E.values() for g in gene(r)}
    gx = {g for r in X.values() for g in gene(r)}
    res.update({"n_genes_emulated": len(ge), "n_genes_platform": len(gx), "gene_universe_equal": ge == gx,
                "n_geneless_emulated": sum(1 for r in E.values() if not gene(r)),
                "n_geneless_platform": sum(1 for r in X.values() if not gene(r)),
                "directions_emulated": dict(Counter(r["direction"] for r in E.values())),
                "directions_platform": dict(Counter(r["direction"] for r in X.values())),
                "compartments_emulated": dict(Counter(_split_us(k)[-1] for k in E)),
                "compartments_platform": dict(Counter(_split_us(k)[-1] for k in X))})
    ce = OrderedDict((c["id"], c) for c in emu["modelcompounds"])
    cx = OrderedDict((c["id"], c) for c in plat["modelcompounds"])
    res.update({"n_compounds_emulated": len(ce), "n_compounds_platform": len(cx), "compound_set_equal": set(ce) == set(cx),
                "compounds_only_emulated": sorted(set(ce) - set(cx)), "compounds_only_platform": sorted(set(cx) - set(ce))})
    keys = ("compound_ref", "name", "charge", "formula", "modelcompartment_ref", "maxuptake")
    res["compound_field_diffs"] = {k: {f: (ce[k].get(f), cx[k].get(f)) for f in keys if ce[k].get(f) != cx[k].get(f)}
                                   for k in cx if k in ce and any(ce[k].get(f) != cx[k].get(f) for f in keys)}
    if full_json:
        res["reaction_json_diffs"] = [k for k in both if canon(E[k]) != canon(X[k])]
        res["compound_json_diffs"] = [k for k in cx if k in ce and canon(ce[k]) != canon(cx[k])]
        res["model_level_json_diffs"] = sorted(k for k in set(emu) | set(plat)
                                               if k not in ("modelreactions", "modelcompounds")
                                               and canon(emu.get(k)) != canon(plat.get(k)))
        res["compartments_json_equal"] = emu.get("modelcompartments") == plat.get("modelcompartments")
        res["biomasses_json_equal"] = emu.get("biomasses") == plat.get("biomasses")
    ok = (res["reaction_set_equal"] and not res["gene_set_diffs"] and not res["gpr_structure_diffs"]
          and not res["direction_diffs"] and not res["compartment_diffs"] and not res["reagent_diffs"]
          and res["gene_universe_equal"] and res["compound_set_equal"] and not res["compound_field_diffs"]
          and not res["reaction_ref_diffs"])
    res["exact_match"] = ok
    return res


def summarize(cmp):
    keys = ["exact_match", "n_reactions_emulated", "n_reactions_platform", "reaction_set_equal", "reaction_order_equal",
            "n_genes_emulated", "n_genes_platform", "n_geneless_emulated", "n_geneless_platform",
            "n_compounds_emulated", "n_compounds_platform", "compound_set_equal"]
    out = {k: cmp[k] for k in keys}
    for k in ("gene_set_diffs", "gpr_structure_diffs", "direction_diffs", "compartment_diffs", "reagent_diffs",
              "reaction_ref_diffs", "compound_field_diffs", "reaction_json_diffs", "compound_json_diffs",
              "only_emulated", "only_platform"):
        if k in cmp:
            out["n_" + k] = len(cmp[k])
    for k in ("compartments_json_equal", "biomasses_json_equal", "model_level_json_diffs"):
        if k in cmp:
            out[k] = cmp[k]
    return out


# ----------------------------------------------------------------------------- driver pieces
def postprocess_and_edit(draft, gems, refdata, target_ids):
    remove, add, detail = impl_postprocess(draft, gems)
    final, elog = edit_metabolic_model(draft, remove, add, refdata["fungi"], target_ids, refdata["biochem"],
                                       refdata["cpdhash"])
    save_normalize(final, refdata["cpdhash"])
    final["id"] = draft["id"]
    return final, {"reactions_to_remove": remove, "reactions_to_add": add, "postprocess": detail, "edit": elog}


def provenance_check(ta, remove, add):
    """Compare the emulated edit_metabolic_model call with the call recorded in 276551/15/1 provenance."""
    prov = json.load(open(os.path.join(ta, "trackA_276551_15_1.json")))["provenance"][0]["method_params"][0]
    prem = prov["reactions_to_remove"].split(",")
    padd = prov["reactions_to_add"]
    norm = lambda L: [{k: v for k, v in d.items() if v is not None} for d in L]  # noqa: E731
    return {"remove_list_equal_as_set": set(prem) == set(remove), "n_remove_platform": len(prem), "n_remove_emulated": len(remove),
            "remove_only_platform": sorted(set(prem) - set(remove)), "remove_only_emulated": sorted(set(remove) - set(prem)),
            "add_list_equal_in_order": norm(padd) == norm(add), "n_add_platform": len(padd), "n_add_emulated": len(add),
            "add_set_equal": sorted(json.dumps(d, sort_keys=True) for d in norm(padd)) ==
            sorted(json.dumps(d, sort_keys=True) for d in norm(add))}


def cmd_replay(a):
    tmpl, g5ids, gems, refdata = load_inputs(a.ta)
    pc = json.load(open(os.path.join(a.ta, "proteinComp_276551_12_1.json")))["data"]
    gen = target_genome(os.path.join(a.ta, "genome_276551_7_1_loc.json"))
    g1 = gen["feature_ids"]
    g2 = [f["id"] for f in json.load(open(os.path.join(a.ta, "FungalTemplate_genome_25992_104_6_prot.json")))["data"]["features"]]
    tr, side = translate_from_protcomp(pc, g5ids, g1, g2)
    draft, removed = translate_release(tmpl, tr, g5ids, keep_nogene_rxn=0, target_ids=set(g1))
    finish_draft(draft, tmpl, gen["name"] + "_draftModel", gen["ref"], gen["scientific_name"])
    save_normalize(draft, refdata["cpdhash"])
    plat_draft = json.load(open(os.path.join(a.ta, "draft_276551_13_1.json")))["data"]
    plat_final = json.load(open(os.path.join(a.ta, "trackA_276551_15_1.json")))["data"]
    g1cmp = compare_models(draft, plat_draft)
    # G2 from the platform's own draft (isolates the post-processing)
    final_from_plat, log2 = postprocess_and_edit(plat_draft, gems, refdata, set(g1))
    g2cmp = compare_models(final_from_plat, plat_final)
    prov2 = provenance_check(a.ta, log2["reactions_to_remove"], log2["reactions_to_add"])
    # chain from the emulated draft
    final_chain, log3 = postprocess_and_edit(draft, gems, refdata, set(g1))
    g12cmp = compare_models(final_chain, plat_final)
    out = {"side_selection": side, "n_translate_keys": len(tr), "n_pairs": sum(len(v) for v in tr.values()),
           "G1_draft_vs_276551_13_1": g1cmp, "G2_final_from_platform_draft_vs_276551_15_1": g2cmp,
           "G2_edit_call_vs_15_1_provenance": prov2, "G1G2_chain_vs_276551_15_1": g12cmp,
           "postprocess_detail": log2["postprocess"], "edit_new_compounds": log2["edit"]["new_compounds"]}
    os.makedirs(a.out, exist_ok=True)
    jdump(out, os.path.join(a.out, "replay_platform_protcomp.json"))
    print(json.dumps({"side": side, "G1": summarize(g1cmp), "G2": summarize(g2cmp), "G2_provenance": prov2,
                      "G1G2": summarize(g12cmp)}, indent=1))


def assemble_hits(out, order, sources):
    """Per-query assembly: for each query id in `order`, take its outfmt-6 lines (in their original order)
    from the source assigned to it. Equivalent to one BLAST run over the ordered query file because
    BLAST results are per-query (chunking already relies on this)."""
    lines = defaultdict(list)
    owner = {}
    for path, ids in sources:
        ids = set(ids)
        for q in ids:
            if q in owner:
                raise ValueError(f"{q} assigned twice")
            owner[q] = path
        with open(path) as fh:
            for ln in fh:
                q = ln.split("\t", 1)[0]
                if q in ids:
                    lines[q].append(ln)
    missing = [q for q in order if q not in owner]
    if missing:
        raise ValueError(f"{len(missing)} queries without a source, e.g. {missing[:3]}")
    n = 0
    with open(out, "w") as fh:
        for q in order:
            for ln in lines.get(q, []):
                fh.write(ln)
                n += 1
    return n


def target_genome(loc_json):
    d = json.load(open(loc_json))
    i = d["info"]
    return {"ref": f"{i[6]}/{i[0]}/{i[4]}", "name": i[1], "scientific_name": d["data"].get("scientific_name"),
            "feature_ids": [f["id"] for f in d["data"]["features"]]}


def build_from_hits(ta, hits, gen, label, outdir):
    tmpl, g5ids, gems, refdata = load_inputs(ta)
    target_ids = set(gen["feature_ids"])
    translate, bstats, near = P.bbh_map(hits)
    draft, removed = translate_release(tmpl, translate, g5ids, keep_nogene_rxn=0, target_ids=target_ids)
    finish_draft(draft, tmpl, gen["name"] + "_draftModel", gen["ref"], gen["scientific_name"])
    save_normalize(draft, refdata["cpdhash"])
    final, log = postprocess_and_edit(draft, gems, refdata, target_ids)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, f"{label}.bbh_pairs.tsv"), "w") as fh:
        fh.write("template_gene\ttarget_gene\n")
        for c in sorted(translate):
            for t in sorted(set(translate[c])):
                fh.write(f"{c}\t{t}\n")
    json.dump(near, open(os.path.join(outdir, f"{label}.near_ties.json"), "w"))
    json.dump(draft, open(os.path.join(outdir, f"{label}.draft.fbamodel.json"), "w"), sort_keys=True)
    json.dump(final, open(os.path.join(outdir, f"{label}.fbamodel.json"), "w"), sort_keys=True)
    return translate, bstats, draft, final, log


def reaction_table(md, path):
    with open(path, "w") as fh:
        fh.write("reaction\tdirection\tn_genes\tgenes\tgpr\n")
        for r in sorted(md["modelreactions"], key=lambda r: r["id"]):
            g = sorted({x for a in rxn_struct(r) for s in a for x in s})
            fh.write(f"{r['id']}\t{r['direction']}\t{len(g)}\t{','.join(g)}\t{P.gpr_string(r)}\n")


def cmd_build(a):
    gen = target_genome(a.genome)
    translate, bstats, draft, final, log = build_from_hits(a.ta, a.hits, gen, a.label, a.out)
    res = {"label": a.label, "hits": a.hits, "hits_sha256": P.sha256(a.hits), "bbh": bstats,
           "n_draft_reactions": len(draft["modelreactions"]), "n_final_reactions": len(final["modelreactions"]),
           "postprocess": log["postprocess"], "n_remove": len(log["reactions_to_remove"]),
           "n_add": len(log["reactions_to_add"]), "new_compounds": log["edit"]["new_compounds"],
           "directions": dict(Counter(r["direction"] for r in final["modelreactions"])),
           "n_genes": len({g for r in final["modelreactions"] for x in rxn_struct(r) for s in x for g in s})}
    reaction_table(final, os.path.join(a.out, f"{a.label}_reactions.tsv"))
    if a.compare_pc:
        pc = json.load(open(a.compare_pc))["data"]
        n1, n2 = pc["proteome1names"], pc["proteome2names"]
        plat = {(n2[j], n1[h[0]]) for j, l in enumerate(pc["data2"]) for h in l if h[2] == 100}
        emu = {(c, t) for c, ts in translate.items() for t in ts}
        order = sum(1 for j, l in enumerate(pc["data2"]) if [n1[h[0]] for h in l if h[2] == 100] and
                    [n1[h[0]] for h in l if h[2] == 100] != translate.get(n2[j]))
        res["bbh_vs_platform"] = {"n_emulated": len(emu), "n_platform": len(plat), "n_identical": len(emu & plat),
                                  "only_emulated": sorted(emu - plat), "only_platform": sorted(plat - emu),
                                  "n_template_genes_with_different_target_order": order}
    if a.compare_draft:
        res["draft_vs_platform"] = compare_models(draft, json.load(open(a.compare_draft))["data"])
    if a.compare_final:
        res["final_vs_platform"] = compare_models(final, json.load(open(a.compare_final))["data"])
    jdump(res, os.path.join(a.out, f"{a.label}_build.json"))
    short = {k: v for k, v in res.items() if k not in ("draft_vs_platform", "final_vs_platform", "postprocess")}
    if "bbh_vs_platform" in res:
        short["bbh_vs_platform"] = {k: (v if not isinstance(v, list) else len(v)) for k, v in res["bbh_vs_platform"].items()}
    for k in ("draft_vs_platform", "final_vs_platform"):
        if k in res:
            short[k] = summarize(res[k])
    print(json.dumps(short, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("replay")
    r.add_argument("--ta", required=True)
    r.add_argument("--out", required=True)
    b = sp.add_parser("build")
    b.add_argument("--ta", required=True)
    b.add_argument("--hits", required=True)
    b.add_argument("--label", required=True)
    b.add_argument("--genome", required=True, help="target genome JSON from fetch_genomes_loc.py (info + features)")
    b.add_argument("--out", required=True)
    b.add_argument("--compare-pc")
    b.add_argument("--compare-draft")
    b.add_argument("--compare-final")
    s = sp.add_parser("assemble")
    s.add_argument("--out", required=True)
    s.add_argument("--order", required=True, help="JSON list of query ids in extractProteome order")
    s.add_argument("--src", action="append", required=True, help="HITS_TSV:IDS_JSON")
    a = ap.parse_args()
    if a.cmd == "replay":
        cmd_replay(a)
    elif a.cmd == "build":
        cmd_build(a)
    else:
        n = assemble_hits(a.out, json.load(open(a.order)),
                          [(x.split(":")[0], json.load(open(x.split(":")[1]))) for x in a.src])
        print(json.dumps({"out": a.out, "n_lines": n, "sha256": P.sha256(a.out)}))


if __name__ == "__main__":
    main()
