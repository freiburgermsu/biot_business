#!/usr/bin/env python
"""QC of the media built by build_media.py.

Checks (outputs in ../out/checks/):
  1. tsv_parse_check.tsv     - each TSV re-parsed with a Python emulation of fba_tools
                               util_parse_input_table + tsv_file_to_media + func_import_media
                               (release b083384) and compared with the JSON (min/max/conc).
  2. modelseed_sanity.tsv    - every media compound vs local ModelSEED DB (exists, obsolete, name,
                               formula vs CSV/expected formula, charge).
  3. exchange_check.tsv      - per fixture model (255060/31/1 Phch4_2, 255060/34/1 Caesom1, loaded with
                               cobrakbase): EX_<cpd>_e0 present? e0 species used by >=1 non-exchange
                               reaction? importable (a non-EX reaction can consume it)? custom-ID synonyms
                               and ModelSEED linked compounds present in e0.
  4. biomass_coverage.tsv    - bio1 inorganic precursors vs each medium; vitamin_ceiling.tsv - growth
                               ceiling implied by the scaled vitamin caps IF the model cannot make the vitamin.
                               vitamin_ceiling.tsv also gives the ceiling under the *_gapfill media.
                               aa_ceiling.tsv - the same ceiling for the k-capped amino acids (kept capped in the
                               gapfill media), compared with the fba_tools gapfill minimum_target_flux of 0.1.
  5. atp_media_vs_cfcmm.tsv  - our ATP-test media vs public 251530/93/2 and 251530/94/7.
  6. gapfill_vs_simulation.tsv - every row of each *_gapfill medium vs its simulation medium; asserts that only
                               maxFlux of the CSV 'vitamin'-subcategory compounds differs.
  checks_summary.json        - headline numbers.
Inputs: ../out/*.tsv|json (build_media.py), ../kbase_cache/*.json (fetch_kbase_fixtures.py).
Usage: ~/Documents/py_venv/bin/python check_media.py [--outdir DIR]   (DIR = build_media.py --outdir; default ../out)
"""
import argparse
import glob
import json
import logging
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import msdb  # noqa: E402

OUT = os.path.join(HERE, "..", "out")
CHK = os.path.join(OUT, "checks")
CACHE = os.path.join(HERE, "..", "kbase_cache")
MODELS = {"Phch4_2_255060_31_1": "fbamodel_Phch4_2_255060_31_1.json",
          "Caesom1_255060_34_1": "fbamodel_Caesom1_255060_34_1.json"}
CFCMM_MEDIA = {"GlucoseMMAerobic_251530_93_2": "media_GlucoseMMAerobic_251530_93_2.json",
               "Glucose-anaerobic_251530_94_7": "media_Glucose-anaerobic_251530_94_7.json"}
MEDIA = ["MaltExtract_aerobic", "MaltExtract_anaerobic", "MaltExtract_aerobic_gapfill",
         "MaltExtract_anaerobic_gapfill", "ATP_glc_aerobic", "ATP_glc_anaerobic",
         "ATP_nocarbon", "ATP_acetate_aerobic", "ATP_acetate_anaerobic"]
MALT_MEDIA = [m for m in MEDIA if m.startswith("Malt")]
GAPFILL_PAIRS = {"MaltExtract_aerobic_gapfill": "MaltExtract_aerobic",
                 "MaltExtract_anaerobic_gapfill": "MaltExtract_anaerobic"}
KBASE_GAPFILL_MIN_TARGET = 0.1  # fba_tools b083384 functions.pm line 925: minimum_target_flux default

# CSV ion notation -> neutral element formula used for comparison
ION_FORMULA = {"K+": "K", "Na+": "Na", "Mg2+": "Mg", "Ca2+": "Ca", "NH4+": "NH4", "Cl-": "Cl",
               "HCO3-": "HCO3", "SO4_2-": "SO4", "MoO4_2-": "MoO4", "HPO4_2-": "HPO4", "Fe2+": "Fe",
               "Fe3+": "Fe", "Mn2+": "Mn", "Zn2+": "Zn", "Cu2+": "Cu"}
EXPECTED_FORMULA_EXTRA = {"cpd00067": "H", "cpd00149": "Co", "cpd00029": "C2H4O2", "cpd00013": "NH3"}


def write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(h) is None else str(r.get(h)) for h in header) + "\n")


# ---------------------------------------------------------------------------------------------
# 1. Perl importer emulation (fba_tools b083384: fba_toolsImpl.pm 160-245, 4557-4569; functions.pm 5418-5495)
def perl_numify(s):
    if s is None:
        return None
    m = re.match(r"^\s*([+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?)", s)
    return float(m.group(1)) if m else 0.0


def emulate_tsv_file_to_media(path):
    with open(path, newline="") as fh:
        text = fh.read()
    lines = text.split("\n")
    header = lines[0].replace("\r", "").replace("\n", "").replace("_", "")
    if "\t" in header:
        delim = "\t"
    elif "," in header:
        delim = ","
    else:
        raise ValueError("no delimiter")
    headings = header.lower().split(delim)
    hcol = {h: i for i, h in enumerate(headings)}
    columns = [("compounds", 1, None), ("concentration", 0, "0.001"), ("minflux", 0, "-100"),
               ("maxflux", 0, "100")]
    for c, req, _ in columns:
        if c not in hcol and req:
            raise ValueError(f"missing required column {c}")
    out = []
    for line in lines[1:]:
        line = line.replace("\r", "").replace("\n", "")
        if not line:
            continue
        fields = [f.strip() for f in line.split(delim)]
        while fields and fields[-1] == "":  # Perl split drops trailing empty fields
            fields.pop()
        obj = []
        for c, _, default in columns:
            v = default
            if c in hcol and hcol[c] < len(fields):
                v = fields[hcol[c]]
            obj.append(v)
        cpd, conc, mn, mx = obj
        out.append({"cpd": cpd, "conc": perl_numify(conc) if conc is not None else 0.001,
                    "minFlux": perl_numify(mn) if mn is not None else -1000.0,
                    "maxFlux": perl_numify(mx) if mx is not None else 1000.0,
                    "used_default": [c for (c, _, _), v in zip(columns, obj) if c not in hcol]})
    return out


def check_tsv(ms):
    rows, n_bad = [], 0
    for m in MEDIA:
        parsed = emulate_tsv_file_to_media(os.path.join(OUT, m + ".tsv"))
        js = json.load(open(os.path.join(OUT, m + ".json")))
        seen = set()
        for p in parsed:
            j = js.get(p["cpd"])
            ok = (j is not None and abs(p["conc"] - j["conc_mM"]) <= 1e-6 * max(1, abs(j["conc_mM"]))
                  and abs(p["minFlux"] - j["min"]) <= 1e-9 and abs(p["maxFlux"] - j["max"]) <= 1e-6 * max(1, abs(j["max"]))
                  and not p["used_default"] and p["cpd"] in ms)
            n_bad += (not ok)
            seen.add(p["cpd"])
            rows.append(dict(medium=m, cpd=p["cpd"], parsed_conc=p["conc"], parsed_minFlux=p["minFlux"],
                             parsed_maxFlux=p["maxFlux"], json_conc=j and j["conc_mM"], json_min=j and j["min"],
                             json_max=j and j["max"], resolves_in_msdb=p["cpd"] in ms, ok=ok))
        missing = set(js) - seen
        n_bad += len(missing)
    write_tsv(os.path.join(CHK, "tsv_parse_check.tsv"), list(rows[0].keys()), rows)
    return {"tsv_rows_checked": len(rows), "tsv_rows_failed": n_bad}


# ---------------------------------------------------------------------------------------------
# 2. ModelSEED sanity
def clean_csv_formula(f):
    f = f.strip()
    if f in ION_FORMULA:
        return ION_FORMULA[f]
    if f.endswith("+") or f.endswith("-"):
        f = f[:-1]
    return f


def check_modelseed(ms, meta):
    rows, flags = [], []
    seen = {}
    for m in MEDIA:
        for e in meta["media"][m]["entries"]:
            seen.setdefault(e["cpd"], {"media": [], "entry": e})["media"].append(m)
    malt_entries = {e["cpd"]: e for e in meta["media"]["MaltExtract_aerobic"]["entries"]}
    # recover CSV formulas from the profile
    import pandas as pd
    # build_media.py stores profile_csv relative to the media/ directory (an absolute path is kept as is by join)
    prof = pd.read_csv(os.path.join(HERE, "..", meta["profile_csv"]), comment="#")
    csv_formula = {}
    for _, r in prof.iterrows():
        ids = str(r["modelseed_id"]).split(";")
        fs = [x.strip() for x in str(r["formula"]).split("/")]
        if len(fs) != len(ids):
            fs = [fs[0]] * len(ids)  # e.g. "HPO4_2-/H2PO4_-" (one cpd, two protonation states)
        for i, f in zip(ids, fs):
            csv_formula[i.strip()] = (f, r["component"])
    dextrin_expected = {"cpd01399": "C24H42O21", "cpd15495": "C30H52O26", "cpd01329": "C36H62O31"}
    for cpd, info in seen.items():
        d = ms.get(cpd)
        if d is None:
            rows.append(dict(cpd=cpd, status="NOT_IN_MSDB"))
            flags.append(f"{cpd} not in ModelSEED DB")
            continue
        if cpd in csv_formula:
            exp, comp = csv_formula[cpd]
            exp_clean = clean_csv_formula(exp)
            src = f"CSV:{comp}"
        elif cpd in dextrin_expected:
            exp_clean, src = dextrin_expected[cpd], "expected (Glc)n alpha-1,4 oligomer"
        else:
            exp_clean, src = EXPECTED_FORMULA_EXTRA.get(cpd, ""), "expected (added compound)"
        status, detail = msdb.compare_formulas(exp_clean, d["formula"], d["charge"])
        note = ""
        if cpd == "cpd00121":
            note = ("ModelSEED primary name 'L-Inositol' is misleading; InChIKey CDAISMWEOUEBRE-GPIVLXJGSA-N "
                    "and aliases (myo-inositol, KEGG C00137) identify myo-inositol - correct ID")
        if cpd == "cpd00013":
            note = "ModelSEED 'NH3' is stored as NH4+ (H4N, charge +1); same compound used for ammonium"
        if cpd == "cpd00242":
            note = "ModelSEED 'H2CO3' is stored as bicarbonate (CHO3, charge -1)"
        if d.get("is_obsolete") not in ("0", ""):
            flags.append(f"{cpd} is_obsolete={d.get('is_obsolete')}")
        if status == "MISMATCH":
            flags.append(f"{cpd} formula mismatch: {detail}")
        rows.append(dict(cpd=cpd, msdb_name=d["name"], msdb_formula=d["formula"], msdb_charge=d["charge"],
                         is_obsolete=d.get("is_obsolete"), linked_compound=d.get("linked_compound"),
                         expected_formula=exp_clean, expected_from=src, formula_check=status,
                         formula_detail=detail, media=",".join(info["media"]), note=note))
    rows.sort(key=lambda r: r["cpd"])
    write_tsv(os.path.join(CHK, "modelseed_sanity.tsv"),
              ["cpd", "msdb_name", "msdb_formula", "msdb_charge", "is_obsolete", "linked_compound",
               "expected_formula", "expected_from", "formula_check", "formula_detail", "media", "note"], rows)
    counts = {}
    for r in rows:
        counts[r.get("formula_check", r.get("status"))] = counts.get(r.get("formula_check", r.get("status")), 0) + 1
    return {"n_unique_media_compounds": len(rows), "formula_check_counts": counts, "flags": flags}, seen


# ---------------------------------------------------------------------------------------------
# 3. exchange check on fixture models
def load_model(fn):
    """Load a cached FBAModel with cobrakbase (same path as KBaseAPI.get_from_ws).

    cobrakbase escapes '-' in custom reaction ids to '__DASH__', which pushes 26 MetaCyc-style ids
    (e.g. TRANS-RXN2T-18-...) past the 255-character solver-name limit of gurobi/glpk. Those ids are
    shortened to LONGRXN<n>_<cmp> in a deep copy before building; the original ids are kept in
    model.notes['long_id_map']. Exchange ids (EX_cpdXXXXX_e0) are unaffected.
    """
    import copy
    from cobrakbase.core.kbase_object_factory import KBaseObjectFactory
    d = json.load(open(os.path.join(CACHE, fn)))
    data = copy.deepcopy(d["data"])
    long_map = {}
    for i, r in enumerate(data["modelreactions"]):
        if len(r["id"]) > 60:
            new = f"LONGRXN{i}_{r['id'].rsplit('_', 1)[-1]}"
            long_map[new] = r["id"]
            r["id"] = new
    model = KBaseObjectFactory().create({"data": [{"info": d["info"], "data": data}]}, None)
    model.notes["long_id_map"] = long_map
    return model, d


def norm(s):
    s = s.lower()
    s = re.sub(r"\[e\]|\(\d?[+-]\)|<[^>]+>", "", s)
    return re.sub(r"[^a-z0-9]", "", s)


def synonyms_for(cpd, ms):
    d = ms[cpd]
    syn = {norm(d["name"]), norm(d["abbreviation"])}
    kegg = set()
    for block in d.get("aliases", "").split("|"):
        if block.startswith("Name:"):
            for a in block[5:].split(";"):
                if a.strip():
                    syn.add(norm(a))
        if block.startswith("KEGG:"):
            kegg |= {a.strip() for a in block[5:].split(";") if a.strip()}
    syn.discard("")
    return syn, kegg


def custom_name_keys(name):
    """Name variants for non-ModelSEED e0 ids, e.g. 'C00095_D-Fructose_C6H12O6', 'M_L_Sorbose_C6H12O6'."""
    keys, keggs = {norm(name)}, set()
    m = re.match(r"^(C\d{5})_(.+)_([A-Za-z0-9]+)$", name)
    if m:
        keggs.add(m.group(1))
        keys.add(norm(m.group(2)))
    m = re.match(r"^M_(.+)_([A-Z][A-Za-z0-9]*)$", name)
    if m:
        keys.add(norm(m.group(1)))
    return keys, keggs


CURRENCY_E0 = {"cpd00001_e0", "cpd00067_e0", "cpd00009_e0"}


def reaches_internal(model, met, depth=3):
    """Graph test: starting at an e0 species, follow non-exchange reactions that stay in e0 (ignoring
    H2O/H+/Pi) up to `depth` steps; return the first reaction that touches a non-e0 species
    (transporter, or a mis-compartmentalised e0/c0 reaction). Structural only: ignores co-substrate
    availability and flux feasibility."""
    frontier, visited = {met}, {met}
    for _ in range(depth):
        nxt = set()
        for m in sorted(frontier, key=lambda x: x.id):  # sorted: deterministic output (review fix)
            for r in sorted(m.reactions, key=lambda x: x.id):
                if r.id.startswith("EX_"):
                    continue
                if any(x.compartment != "e0" for x in r.metabolites):
                    return r.id
                for x in r.metabolites:
                    if x.compartment == "e0" and x not in visited and x.id not in CURRENCY_E0:
                        nxt.add(x)
        visited |= nxt
        frontier = nxt
    return ""


def check_exchanges(ms, seen):
    rows, summary = [], {}
    models = {}
    for tag, fn in MODELS.items():
        model, raw = load_model(fn)
        models[tag] = (model, raw)
        ex_ids = {r.id for r in model.reactions if r.id.startswith("EX_")}
        e0_custom = [m for m in model.metabolites if m.compartment == "e0" and not m.id.startswith("cpd")]
        custom_index = [(m, *custom_name_keys(m.name)) for m in e0_custom]
        kb_id = {}
        for mc in raw["data"]["modelcompounds"]:
            i = mc["id"]
            kb_id[i[2:] if i.startswith(("M-", "M_")) else i] = i
        missing, dead, nonimport, no_internal = [], [], [], []
        for cpd in sorted(seen):
            mid = f"{cpd}_e0"
            has_ex = f"EX_{mid}" in ex_ids
            n_rxn, importable, rxn_examples, transports = 0, False, [], 0
            if mid in model.metabolites:
                met = model.metabolites.get_by_id(mid)
                others = sorted((r for r in met.reactions if not r.id.startswith("EX_")), key=lambda x: x.id)
                n_rxn = len(others)
                for r in others:
                    c = r.metabolites[met]
                    if (c < 0 and r.upper_bound > 0) or (c > 0 and r.lower_bound < 0):
                        importable = True
                    if any(x.compartment != "e0" for x in r.metabolites):
                        transports += 1
                rxn_examples = [r.id for r in others][:6]
            syn, kegg = synonyms_for(cpd, ms)
            syn_hits = []
            for m, keys, keggs in custom_index:
                if (keys & syn) or (keggs & kegg):
                    n_other = len([r for r in m.reactions if not r.id.startswith("EX_")])
                    syn_hits.append(f"{kb_id.get(m.id, m.id)}({n_other} rxn)")
            linked = []
            lc = ms[cpd].get("linked_compound", "")
            if lc and lc != "null":
                for l in lc.split(";"):
                    lid = f"{l.strip()}_e0"
                    if lid in model.metabolites:
                        n_other = len([r for r in model.metabolites.get_by_id(lid).reactions
                                       if not r.id.startswith("EX_")])
                        linked.append(f"{lid}({n_other} rxn)")
            if not has_ex:
                missing.append(cpd)
            elif n_rxn == 0:
                dead.append(cpd)
            elif not importable:
                nonimport.append(cpd)
            path_rxn = reaches_internal(model, model.metabolites.get_by_id(mid)) if mid in model.metabolites else ""
            if has_ex and n_rxn > 0 and not path_rxn:
                no_internal.append(cpd)
            rows.append(dict(model=tag, cpd=cpd, name=ms[cpd]["name"], media=",".join(seen[cpd]["media"]),
                             EX_present=has_ex, n_nonEX_rxns_using_e0=n_rxn, n_transport_rxns=transports,
                             importable=importable, reaches_internal_via=path_rxn,
                             example_rxns=";".join(rxn_examples),
                             custom_e0_synonyms=";".join(syn_hits), linked_cpd_e0=";".join(linked)))
        summary[tag] = {"n_media_compounds": len(seen), "n_EX_rxns_in_model": len(ex_ids),
                        "n_e0_custom_ids": len(e0_custom),
                        "missing_EX": [(c, ms[c]["name"]) for c in missing],
                        "EX_but_dead_end": [(c, ms[c]["name"]) for c in dead],
                        "EX_connected_but_not_importable": [(c, ms[c]["name"]) for c in nonimport],
                        "EX_connected_but_no_graph_path_to_cell_interior": [(c, ms[c]["name"]) for c in no_internal]}
    write_tsv(os.path.join(CHK, "exchange_check.tsv"), list(rows[0].keys()), rows)
    return summary, models


# ---------------------------------------------------------------------------------------------
# 4. biomass coverage + vitamin ceilings
VITAMIN_COFACTORS = {  # media vitamin -> bio1 compounds that carry one vitamin unit
    "cpd00305": ["cpd00056"],                      # thiamin -> TPP
    "cpd00220": ["cpd00220", "cpd00015"],          # riboflavin -> riboflavin, FAD
    "cpd00218": ["cpd00003", "cpd00006"],          # niacin -> NAD, NADP
    "cpd00644": ["cpd00010", "cpd11493"],          # pantothenate -> CoA, ACP (4'-phosphopantetheine)
    "cpd00263": ["cpd00016"],                      # pyridoxol -> PLP
    "cpd00393": ["cpd00087", "cpd00201", "cpd00345"],  # folate -> THF, 10-fTHF, 5-mTHF
    "cpd00104": [],                                # biotin: not in bio1
    "cpd00121": [],                                # myo-inositol: not in bio1 as free compound
    "cpd00098": [],                                # choline: not in bio1 as free compound
}


def check_biomass(models, ms, meta):
    meta_media = {m: json.load(open(os.path.join(OUT, m + ".json"))) for m in MEDIA}
    meta_roles = {}  # cpd -> CSV subcategory, from the build metadata (rows of the simulation medium)
    for e in meta["media"]["MaltExtract_aerobic"]["entries"]:
        meta_roles[e["cpd"]] = e.get("subcategory")
    rows, vit_rows, aa_rows, summary = [], [], [], {}
    for tag, (model, raw) in models.items():
        bio = raw["data"]["biomasses"][0]
        coef = {}
        for c in bio["biomasscompounds"]:
            cid = c["modelcompound_ref"].split("/")[-1]
            coef[cid] = coef.get(cid, 0) + c["coefficient"]
        uncovered, not_importable = {}, []
        for cid, v in sorted(coef.items()):
            base = cid.rsplit("_", 1)[0]
            if base not in ms or v >= 0:
                continue
            f = msdb.parse_formula(ms[base]["formula"])
            inorganic = f is not None and "C" not in f
            if not inorganic:
                continue
            row = dict(model=tag, bio1_cpd=cid, name=ms[base]["name"], coef=v)
            for m in MALT_MEDIA:
                present = base in meta_media[m] and meta_media[m][base]["max"] > 0
                row[m] = present
                if not present:
                    uncovered.setdefault(m, []).append(f"{base} {ms[base]['name']}")
            mid = base + "_e0"
            row["e0_in_model"] = mid in model.metabolites
            row["importable_in_model"] = False
            if mid in model.metabolites:
                met = model.metabolites.get_by_id(mid)
                for r in met.reactions:
                    if r.id.startswith("EX_"):
                        continue
                    c = r.metabolites[met]
                    if (c < 0 and r.upper_bound > 0) or (c > 0 and r.lower_bound < 0):
                        row["importable_in_model"] = True
            if not row["importable_in_model"]:
                not_importable.append(f"{base} {ms[base]['name']}")
            rows.append(row)
        summary[tag] = {"bio1_inorganic_precursors": len([r for r in rows if r["model"] == tag]),
                        "uncovered_in_malt_media": uncovered,
                        "bio1_inorganic_precursors_without_e0_import_route_in_model": not_importable}
        for vit, cofs in VITAMIN_COFACTORS.items():
            need = -sum(coef.get(c + "_c0", 0) for c in cofs if coef.get(c + "_c0", 0) < 0)
            cap = meta_media["MaltExtract_aerobic"][vit]["max"]
            cap_gf = meta_media["MaltExtract_aerobic_gapfill"][vit]["max"]
            assert cap_gf == meta_media["MaltExtract_anaerobic_gapfill"][vit]["max"]
            vit_rows.append(dict(model=tag, vitamin=vit, name=ms[vit]["name"],
                                 bio1_cofactors=";".join(c for c in cofs if c + "_c0" in coef),
                                 mmol_per_gDW=round(need, 6), uptake_cap=cap,
                                 mu_ceiling_if_auxotroph_per_h=(round(cap / need, 6) if need > 0 else "n/a"),
                                 uptake_cap_gapfill=cap_gf,
                                 mu_ceiling_gapfill_per_h=(round(cap_gf / need, 4) if need > 0 else "n/a"),
                                 gapfill_ceiling_over_kbase_min_target=(
                                     round(cap_gf / need / KBASE_GAPFILL_MIN_TARGET, 1) if need > 0 else "n/a")))
        # amino acids stay k-capped in the gapfill media: ceiling if the model can only import them
        for cpd, v in sorted(meta_media["MaltExtract_aerobic"].items()):
            c = coef.get(cpd + "_c0", 0)
            role = meta_roles.get(cpd)
            if role != "amino_acid" or c >= 0:
                continue
            gf = meta_media["MaltExtract_aerobic_gapfill"][cpd]["max"]
            aa_rows.append(dict(model=tag, cpd=cpd, name=ms[cpd]["name"], bio1_mmol_per_gDW=round(-c, 6),
                                uptake_cap_simulation=v["max"], uptake_cap_gapfill=gf,
                                mu_ceiling_if_auxotroph_per_h=round(v["max"] / -c, 4),
                                ceiling_over_kbase_min_target=round(v["max"] / -c / KBASE_GAPFILL_MIN_TARGET, 2)))
    write_tsv(os.path.join(CHK, "biomass_coverage.tsv"),
              ["model", "bio1_cpd", "name", "coef"] + MALT_MEDIA + ["e0_in_model", "importable_in_model"], rows)
    write_tsv(os.path.join(CHK, "vitamin_ceiling.tsv"), list(vit_rows[0].keys()), vit_rows)
    write_tsv(os.path.join(CHK, "aa_ceiling.tsv"), list(aa_rows[0].keys()), aa_rows)
    for tag in models:
        vr = [r for r in vit_rows if r["model"] == tag and r["mmol_per_gDW"] > 0]
        ar = [r for r in aa_rows if r["model"] == tag]
        summary[tag]["vitamin_ceiling_min_simulation"] = min((r["mu_ceiling_if_auxotroph_per_h"], r["name"]) for r in vr)
        summary[tag]["vitamin_ceiling_min_gapfill"] = min((r["mu_ceiling_gapfill_per_h"], r["name"]) for r in vr)
        summary[tag]["aa_ceiling_min_simulation_and_gapfill"] = min((r["mu_ceiling_if_auxotroph_per_h"], r["name"]) for r in ar)
        summary[tag]["kbase_gapfill_minimum_target_flux"] = KBASE_GAPFILL_MIN_TARGET
    return summary, vit_rows


# ---------------------------------------------------------------------------------------------
# 5. ATP media vs CFCMM media
def check_vs_cfcmm(ms, models):
    ref = {}
    for tag, fn in CFCMM_MEDIA.items():
        d = json.load(open(os.path.join(CACHE, fn)))["data"]
        ref[tag] = {c["compound_ref"].split("/")[-1]: (c["minFlux"], c["maxFlux"], c["concentration"])
                    for c in d["mediacompounds"]}
    pairs = {"ATP_glc_aerobic": "GlucoseMMAerobic_251530_93_2",
             "ATP_glc_anaerobic": "Glucose-anaerobic_251530_94_7"}
    rows, summary = [], {}
    for ours, theirs in pairs.items():
        mine = {k: (v["min"], v["max"], v["conc_mM"]) for k, v in json.load(open(os.path.join(OUT, ours + ".json"))).items()}
        r = ref[theirs]
        only_ref = sorted(set(r) - set(mine))
        only_ours = sorted(set(mine) - set(r))
        diff_bounds = sorted(c for c in set(r) & set(mine) if r[c][:2] != mine[c][:2])
        for c in sorted(set(r) | set(mine)):
            e0 = {tag: (f"{c}_e0" in mdl.metabolites) for tag, (mdl, _) in models.items()}
            rows.append(dict(ours=ours, reference=theirs, cpd=c, name=ms[c]["name"] if c in ms else "?",
                             in_ours=c in mine, in_reference=c in r,
                             ours_min_max=mine.get(c, ("", ""))[:2], ref_min_max=r.get(c, ("", ""))[:2],
                             e0_in_Phch4_2=e0["Phch4_2_255060_31_1"], e0_in_Caesom1=e0["Caesom1_255060_34_1"]))
        summary[f"{ours}_vs_{theirs}"] = {
            "only_in_reference": [(c, ms[c]["name"]) for c in only_ref],
            "only_in_ours": [(c, ms[c]["name"]) for c in only_ours],
            "different_bounds": [(c, ms[c]["name"], "ours", mine[c][:2], "ref", r[c][:2]) for c in diff_bounds],
        }
    write_tsv(os.path.join(CHK, "atp_media_vs_cfcmm.tsv"), list(rows[0].keys()), rows)
    return summary


# ---------------------------------------------------------------------------------------------
# 6. gapfill media vs simulation media
def check_gapfill_vs_simulation(meta):
    """Every row of each *_gapfill medium against its simulation medium (TSV-level, i.e. what KBase imports).
    Fails (AssertionError) unless the compound list, order, concentration and minFlux are identical and maxFlux
    differs exactly for the CSV 'vitamin'-subcategory compounds. Also reports the carbon those compounds can
    supply at each cap (a side effect of opening them; README 'Gapfill media')."""
    rows, summary = [], {}
    for gf, sim in GAPFILL_PAIRS.items():
        p_gf = emulate_tsv_file_to_media(os.path.join(OUT, gf + ".tsv"))
        p_sim = emulate_tsv_file_to_media(os.path.join(OUT, sim + ".tsv"))
        assert [r["cpd"] for r in p_gf] == [r["cpd"] for r in p_sim], f"{gf}: compound list/order differs"
        sub = {e["cpd"]: e.get("subcategory", "") for e in meta["media"][sim]["entries"]}
        name_of = {e["cpd"]: e["name"] for e in meta["media"][sim]["entries"]}
        diff = []
        for a, b in zip(p_gf, p_sim):
            assert a["conc"] == b["conc"] and a["minFlux"] == b["minFlux"], f"{gf}: {a['cpd']} conc/minFlux differ"
            changed = a["maxFlux"] != b["maxFlux"]
            if changed:
                diff.append(a["cpd"])
            rows.append(dict(gapfill_medium=gf, simulation_medium=sim, cpd=a["cpd"],
                             name=name_of[a["cpd"]],
                             csv_subcategory=sub[a["cpd"]], minFlux=a["minFlux"], conc=a["conc"],
                             maxFlux_simulation=b["maxFlux"], maxFlux_gapfill=a["maxFlux"], maxFlux_changed=changed))
        expected = sorted(c for c, sc in sub.items() if sc == "vitamin")
        assert sorted(diff) == expected, f"{gf}: changed {sorted(diff)} != CSV vitamin rows {expected}"
        opened = meta["media"][gf]["opened"]
        summary[gf] = {"simulation_counterpart": sim, "n_rows": len(p_gf), "n_rows_changed": len(diff),
                       "changed": sorted(diff), "only_maxFlux_of_csv_vitamin_rows_changed": True,
                       "gapfill_maxFlux": sorted({r["maxFlux"] for r in p_gf if r["cpd"] in diff}),
                       "max_carbon_from_opened_Cmmol_per_gDW_h": opened["max_carbon_from_opened_Cmmol_per_gDW_h"],
                       "max_carbon_from_opened_glc_eq_per_gDW_h": opened["max_carbon_from_opened_glc_eq_per_gDW_h"]}
    write_tsv(os.path.join(CHK, "gapfill_vs_simulation.tsv"), list(rows[0].keys()), rows)
    return summary


def check_kbase_biochem(seen):
    """IDs vs KBase default Biochemistry (cached by fetch_kbase_biochem_ids.py). func_import_media gives
    compound_ref .../cpd00000 to IDs that searchForCompound cannot resolve, so a miss here is silent in KBase."""
    out = {}
    for fn in sorted(glob.glob(os.path.join(CACHE, "biochem_*_ids.json"))):
        d = json.load(open(fn))
        ids = {c["id"] for c in d["compounds"]}
        ref = f"{d['info'][6]}/{d['info'][0]}/{d['info'][4]}"
        out[ref] = {"n_compounds": len(ids), "media_ids_missing": sorted(c for c in seen if c not in ids)}
    return out or "not checked (run fetch_kbase_biochem_ids.py)"


def main():
    global OUT, CHK
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=OUT, help="directory written by build_media.py --outdir (default ../out)")
    args = ap.parse_args()
    OUT = args.outdir
    CHK = os.path.join(OUT, "checks")
    logging.disable(logging.WARNING)
    os.makedirs(CHK, exist_ok=True)
    ms = msdb.load_compounds()
    meta = json.load(open(os.path.join(OUT, "media_build_meta.json")))
    summary = {"modelseed_db": f"{msdb.MSDB_DIR} @ {msdb.msdb_git_rev()}"}
    summary["tsv"] = check_tsv(ms)
    summary["modelseed"], seen = check_modelseed(ms, meta)
    summary["kbase_biochemistry"] = check_kbase_biochem(seen)
    summary["exchanges"], models = check_exchanges(ms, seen)
    summary["biomass"], vit_rows = check_biomass(models, ms, meta)
    summary["vitamin_ceiling"] = [(r["model"], r["name"], r["mu_ceiling_if_auxotroph_per_h"]) for r in vit_rows]
    summary["vitamin_ceiling_gapfill"] = [(r["model"], r["name"], r["mu_ceiling_gapfill_per_h"]) for r in vit_rows]
    summary["atp_vs_cfcmm"] = check_vs_cfcmm(ms, models)
    summary["gapfill_vs_simulation"] = check_gapfill_vs_simulation(meta)
    with open(os.path.join(CHK, "checks_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    print(json.dumps(summary, indent=1, default=str))


if __name__ == "__main__":
    main()
