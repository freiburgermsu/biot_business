#!/usr/bin/env python
"""Build KBase-importable TSV + local-cobra JSON media definitions.

Media produced (in --outdir, default ../out):
  MaltExtract_aerobic, MaltExtract_anaerobic          SIMULATION media (from media_concentration_profile.csv;
                                                      organics capped at k x conc)
  MaltExtract_aerobic_gapfill,                        GAPFILL media: identical to the simulation media except
  MaltExtract_anaerobic_gapfill                       maxFlux of the 9 CSV 'vitamin'-subcategory rows (B vitamins,
                                                      myo-inositol, choline) = --gapfill-open-max (default 1)
  ATP_glc_aerobic, ATP_glc_anaerobic, ATP_nocarbon,
  ATP_acetate_aerobic, ATP_acetate_anaerobic           (FSP237 / CFCMM ATP-yield test recipe)

Which medium each pipeline step uses is recorded per medium in media_build_meta.json ("use") and in README.md.

For each medium:
  <name>.tsv              KBase import (kb_uploadmethods import_tsv_excel_as_media_from_staging ->
                          fba_tools tsv_file_to_media). Columns: compounds, name, formula,
                          concentration, minFlux, maxFlux. Only compounds/concentration/minflux/maxflux
                          are read by the importer; name/formula are ignored extra columns. NO comment lines
                          (the importer takes line 1 as the header unconditionally).
  <name>.json             {cpd_id: {min, max, conc_mM, ex_lb, ex_ub, name}}
                          min/max = KBase minFlux/maxFlux (uptake POSITIVE, identical to the TSV);
                          ex_lb/ex_ub = bounds of cobra exchange EX_<cpd>_e0 (uptake NEGATIVE), derived by
                          cobrakbase's own Media.get_media_constraints (lb = -maxFlux, ub = -minFlux).
  <name>.kbase_media.json KBaseBiochem.Media-shaped data dict (mediacompounds with compound_ref).
  media_build_meta.json   scale factor, carbon totals, dextrin split, per-medium descriptions, assumptions.

Usage:
  ~/Documents/py_venv/bin/python build_media.py [--glc-cap 10] [--carbon-basis carbohydrate|all_organic]
         [--strict-profile] [--gapfill-open-max 1] [--profile CSV] [--outdir DIR]
"""
import argparse
import json
import math
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import msdb  # noqa: E402

MEDIA_DIR = os.path.normpath(os.path.join(HERE, ".."))
# repo-relative (kbase_pipeline/media/scripts -> biot_business/P_chrysosporium/...), no absolute path
PROFILE_CSV = os.path.normpath(os.path.join(HERE, "..", "..", "..", "P_chrysosporium", "Additonal_info",
                                            "media_concentration_profile.csv"))
BIOCHEM_REF = "489/6/5"  # biochemistry ref used in compound_ref of the public 251530 media objects
OPEN = 100.0             # KBase default media bound (fba_tools tsv_file_to_media defaults -100/100)
PH = 5.5                 # typical pH of the unbuffered malt-extract broth (CSV header: ~5.4-5.6)

# Dextrin expansion: species available in ModelSEED for alpha-1,4 glucan oligomers DP4..DP6
DEXTRIN_SPECIES = {4: ("cpd01399", "Maltotetraose"), 5: ("cpd15495", "Maltopentaose"),
                   6: ("cpd01329", "Maltohexaose")}
DEXTRIN_DP_RANGE = (4, 10)
DEXTRIN_MEAN_DP = 6.0

# Trace addition not in the CSV: bio1 of the Fungi-template drafts (255060/31/1, 255060/34/1) needs Co2+.
COBALT = {"cpd": "cpd00149", "name": "Co2+", "formula": "Co", "conc_mM": 1.0e-5}

# FSP237 atp_safe_expand.py ALWAYS_OPEN set (open both ways)
ATP_ALWAYS_OPEN = [
    ("cpd00001", "H2O"), ("cpd00009", "Phosphate"), ("cpd00011", "CO2"), ("cpd00067", "H+"),
    ("cpd00013", "NH3"), ("cpd00048", "Sulfate"), ("cpd10515", "Fe+2"), ("cpd00971", "Na+"),
    ("cpd00205", "K+"),
]

ORGANIC_CATS = {"carbohydrate", "amino_acid", "vitamin"}

# GAPFILL media: the CSV subcategory whose k x conc caps lie far below bio1 cofactor demand (README "Gapfill media").
# 'vitamin' in the CSV = the 7 B vitamins + myo-inositol + choline, i.e. all trace (< 5 uM) organics of the profile.
GAPFILL_OPEN_SUBCATEGORY = "vitamin"
# v4 (2026-12-23): thiamine uptake cap of the P. chrysosporium SIMULATION media (MaltExtract_aerobic, KirkDefined_aerobic).
# P. chrysosporium requires thiamine and grows on both media (Kirk et al. 1978), but k x conc (2.1e-5 / 1.06e-3) would cap
# growth at 0.0043 / 0.216 h-1 through the template TPP coefficient (0.004897 mmol/gDW). 0.02 = 4 x that coefficient
# (ceiling 4.1 h-1, above every simulated scenario); an ASSUMPTION, not a measured uptake rate. README "Thiamine cap".
THIAMINE, THIAMINE_CAP = "cpd00305", 0.02
GAPFILL_OPEN_MAX = 1.0   # mmol/gDW/h; justification in README ("Gapfill media: why maxFlux = 1")
FBA_TOOLS_GAPFILL_MIN_TARGET = 0.1  # fba_tools functions.pm line 925 (b083384): minimum_target_flux default

# which pipeline steps may use which medium (also written to media_build_meta.json)
USE = {
    "simulation": ("FBA / pFBA / FVA growth and flux predictions, expression-constrained FBA, dFBA, validation "
                   "(synthesis steps 7-10). NOT for gapfilling."),
    "gapfill": ("Gapfilling only: KBase fba_tools gapfill_metabolic_model (media_id) and local MSGapfill "
                "(synthesis step 6); yes/no feasibility probes before gapfill. NEVER for reported growth rates, "
                "yields or fluxes."),
    "atp_test": "ATP-yield QC only (synthesis steps 8, 10).",
}


# ----------------------------------------------------------------------------------------------
def truncated_geometric_split(dp_lo, dp_hi, mean_dp):
    """Mole fractions p(k) ~ r**(k-dp_lo), k=dp_lo..dp_hi, with number-average DP = mean_dp (bisection on r)."""
    ks = list(range(dp_lo, dp_hi + 1))

    def mean(r):
        w = [r ** (k - dp_lo) for k in ks]
        return sum(k * x for k, x in zip(ks, w)) / sum(w)

    lo, hi = 1e-6, 1.0
    if not (mean(lo) <= mean_dp <= mean(hi)):
        raise ValueError("mean DP outside the achievable range for a decreasing distribution")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mean(mid) < mean_dp:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    w = [r ** (k - dp_lo) for k in ks]
    s = sum(w)
    return r, {k: x / s for k, x in zip(ks, w)}


def expand_dextrins(total_mM, ms):
    """Split the pooled DP4-10 dextrin row (avg DP6) into DP4/DP5/DP6 species conserving glucose-eq."""
    r, frac = truncated_geometric_split(*DEXTRIN_DP_RANGE, DEXTRIN_MEAN_DP)
    glc_eq_total = total_mM * DEXTRIN_MEAN_DP
    mol = {k: total_mM * f for k, f in frac.items()}
    glc_eq_dp6plus = sum(k * mol[k] for k in mol if k >= 6)
    species = {
        4: mol[4],
        5: mol[5],
        6: glc_eq_dp6plus / 6.0,  # DP>=6 lumped into maltohexaose by glucose-equivalents
    }
    glc_eq_out = sum(dp * c for dp, c in species.items())
    assert abs(glc_eq_out - glc_eq_total) < 1e-9 * max(1.0, glc_eq_total), (glc_eq_out, glc_eq_total)
    out = []
    for dp, conc in species.items():
        cpd, nm = DEXTRIN_SPECIES[dp]
        f = ms[cpd]["formula"]
        out.append(dict(cpd=cpd, name=nm, csv_component="higher_dextrins", category="organic",
                        subcategory="carbohydrate", conc_mM=conc, formula_expected=f"C{6*dp}H{10*dp+2}O{5*dp+1}",
                        note=f"DP{dp} share of pooled DP4-10 dextrins (glc-eq {dp*conc:.4g} mM)"))
    split_doc = {
        "method": ("number-average DP fixed at 6 over DP4..DP10 via a truncated geometric mole distribution "
                   "p(k) ~ r^(k-4); DP4 and DP5 moles kept, DP6..DP10 lumped into maltohexaose (cpd01329) "
                   "conserving glucose-equivalents"),
        "r": r,
        "mole_fractions_DP4_10": {str(k): v for k, v in frac.items()},
        "pooled_conc_mM": total_mM,
        "glc_eq_mM_conserved": glc_eq_total,
        "species_conc_mM": {DEXTRIN_SPECIES[k][0]: v for k, v in species.items()},
        "species_glc_eq_mM": {DEXTRIN_SPECIES[k][0]: k * v for k, v in species.items()},
        "species_total_mM_after_split": sum(species.values()),
        "note": ("total molecules increase from %.4g to %.4g mM because DP7-10 have no ModelSEED species; "
                 "glucose-eq is the conserved quantity. Mass basis (0.92 g/L / 162.14 g/mol anhydroglucose) "
                 "would give %.4g mM glc-eq; the CSV's own 0.93 mM x DP6 basis is used." %
                 (total_mM, sum(species.values()), 0.92 / 162.14 * 1000)),
    }
    return out, split_doc


def read_profile(path, ms):
    df = pd.read_csv(path, comment="#")
    rows = []
    split_doc = None
    for _, r in df.iterrows():
        ids = str(r["modelseed_id"]).strip()
        conc = float(r["concentration_mM"])
        base = dict(csv_component=r["component"], category=r["category"], subcategory=r["subcategory"])
        if ids == "none":
            if r["component"] != "higher_dextrins":
                raise ValueError(f"unexpected 'none' row: {r['component']}")
            ex, split_doc = expand_dextrins(conc, ms)
            rows.extend(ex)
            continue
        parts = [p.strip() for p in ids.split(";")]
        formulas = [f.strip() for f in str(r["formula"]).split("/")]
        if len(formulas) != len(parts):
            formulas = [formulas[0]] * len(parts)
        for cpd, f in zip(parts, formulas):
            note = ""
            if len(parts) > 1:
                note = f"pooled CSV row '{r['component']}' split 1/{len(parts)} by moles"
            rows.append(dict(base, cpd=cpd, name=ms[cpd]["name"], conc_mM=conc / len(parts),
                             formula_csv=f, note=note))
    return rows, split_doc


def media_role(row):
    """Classify a profile compound: 'water', 'o2', 'co2', 'organic' (scaled) or 'inorganic' (open)."""
    if row["cpd"] == "cpd00001":
        return "water"
    if row["cpd"] == "cpd00007":
        return "o2"
    if row["cpd"] == "cpd00011":
        return "co2"
    if row["category"] == "organic" and row["subcategory"] in ORGANIC_CATS:
        return "organic"
    if row["category"] == "ion":
        return "inorganic"
    raise ValueError(f"unclassified row {row}")


def glc_eq(row, ms):
    """Glucose-equivalents per mmol = carbon atoms / 6 (= hexose units for carbohydrates)."""
    return msdb.carbon_count(ms[row["cpd"]]["formula"]) / 6.0


def rnd(x, sig=6):
    if x == 0:
        return 0.0
    return float(f"{x:.{sig}g}")


def build_malt(rows, ms, aerobic, k, strict_profile, gapfill_open_max=None):
    """Malt-extract medium. gapfill_open_max=None -> SIMULATION medium; a number -> GAPFILL medium, identical
    except that maxFlux of every GAPFILL_OPEN_SUBCATEGORY row is set to that number (minFlux and concentration
    unchanged)."""
    entries = []
    for row in rows:
        role = media_role(row)
        note = row.get("note", "")
        if role in ("water", "inorganic", "co2"):
            mn, mx = -OPEN, OPEN
        elif role == "o2":
            mn, mx = (-OPEN, OPEN) if aerobic else (0.0, 0.0)
        else:  # organic nutrient: uptake cap proportional to concentration, excretion allowed
            mn, mx = -OPEN, rnd(k * row["conc_mM"])
            if aerobic and gapfill_open_max is None and row["cpd"] == THIAMINE:
                note = (note + "; " if note else "") + f"thiamine cap {THIAMINE_CAP:g} (k x conc = {mx:g})"
                mx = THIAMINE_CAP
            if gapfill_open_max is not None and row["subcategory"] == GAPFILL_OPEN_SUBCATEGORY:
                role = "organic_gapfill_open"
                sim_cap = mx
                mx = float(gapfill_open_max)
                note = (note + "; " if note else "") + (
                    f"GAPFILL medium: maxFlux opened to {gapfill_open_max:g} (simulation cap k x conc = {sim_cap:g})")
        conc = row["conc_mM"]
        if role == "o2" and not aerobic:
            conc, note = 0.0, "anaerobic: dissolved O2 set to 0 (CSV value 0.25 mM is air-equilibrated)"
        entries.append(dict(cpd=row["cpd"], name=ms[row["cpd"]]["name"], formula=ms[row["cpd"]]["formula"],
                            conc_mM=rnd(conc), minFlux=mn, maxFlux=mx, role=role,
                            subcategory=row.get("subcategory", ""),
                            source=row.get("csv_component", ""), note=note))
    entries.append(dict(cpd="cpd00067", name="H+", formula="H", conc_mM=rnd(10 ** (-PH) * 1000),
                        minFlux=-OPEN, maxFlux=OPEN, role="proton",
                        source="added", note=f"not in CSV; open; concentration from pH {PH}"))
    if not strict_profile:
        entries.append(dict(cpd=COBALT["cpd"], name=COBALT["name"], formula=COBALT["formula"],
                            conc_mM=COBALT["conc_mM"], minFlux=-OPEN, maxFlux=OPEN, role="inorganic",
                            source="added_trace",
                            note="not in CSV; required by Fungi-template bio1; nominal placeholder concentration"))
    ids = [e["cpd"] for e in entries]
    assert len(ids) == len(set(ids)), "duplicate compound in medium"
    return entries


def build_atp(carbon, aerobic):
    entries = []
    for cpd, nm in ATP_ALWAYS_OPEN:
        entries.append(dict(cpd=cpd, name=nm, conc_mM=0.001, minFlux=-OPEN, maxFlux=OPEN, role="always_open",
                            source="FSP237 ALWAYS_OPEN", note=""))
    if carbon == "glucose":
        entries.append(dict(cpd="cpd00027", name="D-Glucose", conc_mM=0.001, minFlux=0.0, maxFlux=1.0,
                            role="carbon", source="FSP237", note="uptake 1, no excretion"))
    elif carbon == "acetate":
        entries.append(dict(cpd="cpd00029", name="Acetate", conc_mM=0.001, minFlux=0.0, maxFlux=1.0,
                            role="carbon", source="CFCMM/synthesis step 4", note="uptake 1, no excretion"))
    if aerobic:
        entries.append(dict(cpd="cpd00007", name="O2", conc_mM=0.001, minFlux=0.0, maxFlux=OPEN, role="o2",
                            source="FSP237", note="uptake only"))
    else:
        entries.append(dict(cpd="cpd00007", name="O2", conc_mM=0.001, minFlux=0.0, maxFlux=0.0, role="o2",
                            source="FSP237", note="closed (anaerobic)"))
    return entries


# ----------------------------------------------------------------------------------------------
def kbase_media_dict(name, entries):
    return {
        "id": name, "name": name, "source_id": name, "type": "custom", "isDefined": 0, "isMinimal": 0,
        "mediacompounds": [
            {"compound_ref": f"{BIOCHEM_REF}/compounds/id/{e['cpd']}", "id": e["cpd"], "name": e["name"],
             "concentration": e["conc_mM"], "minFlux": e["minFlux"], "maxFlux": e["maxFlux"]}
            for e in entries
        ],
    }


def cobra_bounds(kmedia):
    """Use cobrakbase's own converter so the sign flip is the library's, not hand-written."""
    import copy
    from cobrakbase.core.kbasebiochem.media import Media
    return Media(copy.deepcopy(kmedia)).get_media_constraints(cmp="e0")


def fmt(x):
    if x == 0:
        return "0"
    if float(x).is_integer() and abs(x) < 1e6:
        return str(int(x))
    return f"{x:.6g}"


def write_medium(outdir, name, entries, ms):
    km = kbase_media_dict(name, entries)
    bounds = cobra_bounds(km)
    tsv = os.path.join(outdir, name + ".tsv")
    with open(tsv, "w", newline="\n") as fh:
        fh.write("compounds\tname\tformula\tconcentration\tminFlux\tmaxFlux\n")
        for e in entries:
            for v in (e["name"], ms[e["cpd"]]["formula"]):
                assert "\t" not in v and "\n" not in v
            fh.write("\t".join([e["cpd"], e["name"], ms[e["cpd"]]["formula"], fmt(e["conc_mM"]),
                                fmt(e["minFlux"]), fmt(e["maxFlux"])]) + "\n")
    js = {}
    for e in entries:
        lb, ub = bounds[e["cpd"] + "_e0"]
        js[e["cpd"]] = {"min": e["minFlux"], "max": e["maxFlux"], "conc_mM": e["conc_mM"],
                        "ex_lb": lb + 0.0, "ex_ub": ub + 0.0, "name": e["name"]}
    with open(os.path.join(outdir, name + ".json"), "w") as fh:
        json.dump(js, fh, indent=1)
    with open(os.path.join(outdir, name + ".kbase_media.json"), "w") as fh:
        json.dump(km, fh, indent=1)
    return tsv


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--profile", default=PROFILE_CSV)
    ap.add_argument("--glc-cap", type=float, default=10.0,
                    help="glucose-equivalent uptake cap (mmol glc-eq/gDW/h) that sets the scale factor")
    ap.add_argument("--carbon-basis", choices=["carbohydrate", "all_organic"], default="carbohydrate",
                    help="which compounds' glucose-eq (C/6) define the cap (default: carbohydrates only)")
    ap.add_argument("--strict-profile", action="store_true",
                    help="do not add Co2+ (not in the CSV; needed by Fungi-template bio1)")
    ap.add_argument("--gapfill-open-max", type=float, default=GAPFILL_OPEN_MAX,
                    help=("maxFlux (uptake, mmol/gDW/h) of the CSV 'vitamin'-subcategory compounds in the "
                          "*_gapfill media (default 1; see README for why)"))
    ap.add_argument("--outdir", default=os.path.join(HERE, "..", "out"))
    args = ap.parse_args()
    if not args.gapfill_open_max > 0:
        ap.error("--gapfill-open-max must be > 0")
    os.makedirs(args.outdir, exist_ok=True)

    ms = msdb.load_compounds()
    rows, dextrin_doc = read_profile(args.profile, ms)

    # ---- scale factor -------------------------------------------------------------------------
    carb = [r for r in rows if media_role(r) == "organic" and r["subcategory"] == "carbohydrate"]
    org = [r for r in rows if media_role(r) == "organic"]
    glc_eq_carb = sum(r["conc_mM"] * glc_eq(r, ms) for r in carb)
    glc_eq_org = sum(r["conc_mM"] * glc_eq(r, ms) for r in org)
    basis_total = glc_eq_carb if args.carbon_basis == "carbohydrate" else glc_eq_org
    k = args.glc_cap / basis_total  # (mmol/gDW/h) per mM == L/gDW/h
    by_sub = {}
    for r in org:
        by_sub.setdefault(r["subcategory"], 0.0)
        by_sub[r["subcategory"]] += r["conc_mM"] * glc_eq(r, ms)
    caps = {s: k * v for s, v in by_sub.items()}

    meta = {
        "generated_by": "media/scripts/build_media.py",
        # stored relative to the media/ directory (check_media.py resolves it from there)
        "profile_csv": os.path.relpath(os.path.abspath(args.profile), MEDIA_DIR),
        "media_use": USE,
        "modelseed_db": f"{msdb.MSDB_DIR} @ {msdb.msdb_git_rev()}",
        "flux_convention": ("min/max/minFlux/maxFlux follow KBase Media: maxFlux = max UPTAKE (positive), "
                            "minFlux = -(max excretion). Cobra exchange EX_<cpd>_e0 bounds: lb = -maxFlux, "
                            "ub = -minFlux (cobrakbase Media.get_media_constraints; modelseedpy MSMedia). "
                            "Compounds NOT listed: KBase FBA uptake 0 / excretion up to 1000 "
                            "(fba_tools functions.pm default_max_uptake=0, defaultMinDrainFlux=-1000); "
                            "apply the same in cobra (lb 0, ub 1000)."),
        "concentration_units": "mM (prepared medium); for dFBA initial conditions",
        "scale_factor": {
            "glc_cap_mmol_glceq_per_gDW_h": args.glc_cap,
            "carbon_basis": args.carbon_basis,
            "glc_eq_definition": "carbon atoms / 6 (ModelSEED formula); equals hexose units for carbohydrates",
            "glc_eq_mM_carbohydrates": glc_eq_carb,
            "glc_eq_mM_all_organic": glc_eq_org,
            "glc_eq_mM_by_subcategory": by_sub,
            "k_L_per_gDW_h": k,
            "resulting_uptake_caps_glc_eq_per_gDW_h": caps,
            "resulting_total_organic_carbon_cap_glc_eq": k * glc_eq_org,
            "resulting_total_organic_carbon_cap_Cmmol": k * glc_eq_org * 6,
        },
        "dextrin_split": dextrin_doc,
        "media": {},
    }

    # ---- malt extract: SIMULATION media ---------------------------------------------------------
    sim_entries = {}
    for aerobic in (True, False):
        name = "MaltExtract_aerobic" if aerobic else "MaltExtract_anaerobic"
        entries = build_malt(rows, ms, aerobic, k, args.strict_profile)
        sim_entries[name] = entries
        write_medium(args.outdir, name, entries, ms)
        meta["media"][name] = {
            "n_compounds": len(entries),
            "use": "simulation",
            "gapfill_counterpart": name + "_gapfill",
            "description": ("Malt extract 5 g/L + peptone 1.25 g/L broth decomposed to monomers (CSV). "
                            + ("O2 open +-100." if aerobic else "O2 closed (min 0, max 0); CO2 open +-100.")
                            + " SIMULATION medium: organics capped at k x conc."),
            "entries": entries,
        }

    # ---- malt extract: GAPFILL media (identical except the trace organics' maxFlux) -------------
    for aerobic in (True, False):
        sim_name = "MaltExtract_aerobic" if aerobic else "MaltExtract_anaerobic"
        name = sim_name + "_gapfill"
        entries = build_malt(rows, ms, aerobic, k, args.strict_profile, gapfill_open_max=args.gapfill_open_max)
        # invariant: same compounds, order, minFlux and concentration; maxFlux differs only for the opened rows
        sim = sim_entries[sim_name]
        assert [e["cpd"] for e in entries] == [e["cpd"] for e in sim]
        opened = []
        for g, e in zip(entries, sim):
            assert g["minFlux"] == e["minFlux"] and g["conc_mM"] == e["conc_mM"], g["cpd"]
            if g["role"] == "organic_gapfill_open":
                opened.append(g["cpd"])
            else:
                assert g["maxFlux"] == e["maxFlux"], g["cpd"]
        write_medium(args.outdir, name, entries, ms)
        sim_cap = {e["cpd"]: e["maxFlux"] for e in sim}
        n_c = {c: msdb.carbon_count(ms[c]["formula"]) for c in opened}
        meta["media"][name] = {
            "n_compounds": len(entries),
            "use": "gapfill",
            "simulation_counterpart": sim_name,
            "description": (f"GAPFILL medium: identical to {sim_name} except maxFlux of the "
                            f"{len(opened)} CSV '{GAPFILL_OPEN_SUBCATEGORY}'-subcategory compounds (B vitamins, "
                            f"myo-inositol, choline) = {args.gapfill_open_max:g} instead of k x conc. "
                            "Use ONLY for gapfilling (README 'Which medium each step uses')."),
            "opened": {
                "subcategory": GAPFILL_OPEN_SUBCATEGORY,
                "maxFlux": args.gapfill_open_max,
                "compounds": {c: {"name": ms[c]["name"], "simulation_maxFlux": sim_cap[c],
                                  "gapfill_maxFlux": args.gapfill_open_max, "C_atoms": n_c[c]}
                              for c in opened},
                "max_carbon_from_opened_Cmmol_per_gDW_h": {
                    "simulation": sum(sim_cap[c] * n_c[c] for c in opened),
                    "gapfill": sum(args.gapfill_open_max * n_c[c] for c in opened)},
                "max_carbon_from_opened_glc_eq_per_gDW_h": {
                    "simulation": sum(sim_cap[c] * n_c[c] for c in opened) / 6.0,
                    "gapfill": sum(args.gapfill_open_max * n_c[c] for c in opened) / 6.0},
                "fba_tools_gapfill_minimum_target_flux_default": FBA_TOOLS_GAPFILL_MIN_TARGET,
            },
            "entries": entries,
        }

    # ---- ATP test media -------------------------------------------------------------------------
    atp_defs = {
        "ATP_glc_aerobic": ("glucose", True),
        "ATP_glc_anaerobic": ("glucose", False),
        "ATP_nocarbon": (None, True),
        "ATP_acetate_aerobic": ("acetate", True),
        "ATP_acetate_anaerobic": ("acetate", False),
    }
    for name, (carbon, aerobic) in atp_defs.items():
        entries = build_atp(carbon, aerobic)
        for e in entries:
            e["formula"] = ms[e["cpd"]]["formula"]
        write_medium(args.outdir, name, entries, ms)
        meta["media"][name] = {
            "n_compounds": len(entries),
            "use": "atp_test",
            "description": (f"FSP237/CFCMM ATP-yield test: ALWAYS_OPEN set +-{OPEN:g}; carbon={carbon} "
                            f"(uptake 1, no excretion); O2 {'uptake 0..100' if aerobic else 'closed'}. "
                            "All other exchanges: uptake 0 (excretion allowed by KBase default)."),
            "entries": entries,
        }

    with open(os.path.join(args.outdir, "media_build_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)

    # ---- console summary ------------------------------------------------------------------------
    print(f"carbon basis={args.carbon_basis} cap={args.glc_cap} glc-eq/gDW/h")
    print(f"glc-eq (mM): carbohydrates={glc_eq_carb:.4f} all_organic={glc_eq_org:.4f} by_sub={ {s: round(v, 4) for s, v in by_sub.items()} }")
    print(f"k = {k:.6f} (mmol/gDW/h per mM); caps glc-eq/gDW/h: { {s: round(v, 4) for s, v in caps.items()} }; "
          f"total organic = {k*glc_eq_org:.4f} glc-eq = {k*glc_eq_org*6:.3f} C-mmol/gDW/h")
    print("dextrin split (mM):", {c: round(v, 5) for c, v in dextrin_doc["species_conc_mM"].items()},
          "r=%.4f" % dextrin_doc["r"], "glc-eq conserved=%.4f" % dextrin_doc["glc_eq_mM_conserved"])
    for n, m in meta["media"].items():
        print(f"{n}: {m['n_compounds']} compounds (use: {m['use']})")
        if m["use"] == "gapfill":
            o = m["opened"]
            print(f"  opened to maxFlux {o['maxFlux']:g}: {sorted(o['compounds'])}; max carbon from them "
                  f"{o['max_carbon_from_opened_Cmmol_per_gDW_h']['simulation']:.4g} (simulation) -> "
                  f"{o['max_carbon_from_opened_Cmmol_per_gDW_h']['gapfill']:.4g} (gapfill) C-mmol/gDW/h")


if __name__ == "__main__":
    main()
