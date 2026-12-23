#!/usr/bin/env python
"""Build the amino-acid-free DEFINED medium for P. chrysosporium (v2 amino-acid pass, 2026-11-20), in the same format as
build_media.py (KBase TSV + local cobra JSON + KBaseBiochem.Media-shaped dict), without touching the malt-extract and
ATP media or media_build_meta.json:

  KirkDefined_aerobic   glucose, NH4+, phosphate, sulfate, K+, Mg2+, Ca2+, Cl-, Na+, Fe2+/Fe3+, Mn2+, Zn2+, Cu2+, Co2+,
                        molybdate, thiamine; O2, CO2, H2O, H+.  No amino acid, no other vitamin, no organic N.

Sources (recorded per entry and in out/defined_media_build_meta.json):
  * Kirk TK, Schultz E, Connors WJ, Lorenz LF, Zeikus JG (1978) Influence of culture parameters on lignin metabolism by
    Phanerochaete chrysosporium. Arch Microbiol 117:277-285, doi:10.1007/BF00738547 - defined glucose / ammonium
    tartrate / mineral-salts medium; abstract: thiamine was the only vitamin required for growth and lignin
    decomposition; the nitrogen source was not critical (its concentration was).
  * Recipe as transcribed (citing Kirk et al. 1978) in "Phenanthrene degradation by a flavoprotein monooxygenase from
    Phanerodontia chrysosporium" (2025, PMC11921375), HCLN medium per litre: KH2PO4 0.2 g, MgSO4.7H2O 0.05 g,
    CaCl2 0.01 g, mineral solution 1 mL (per litre: nitrilotriacetate 1.5 g, MgSO4.7H2O 3.0 g, MnSO4.H2O 0.5 g,
    NaCl 1.0 g, FeSO4.7H2O 100 mg, CoSO4 100 mg, CaCl2 82 mg, ZnSO4 100 mg, CuSO4.5H2O 10 mg, AlK(SO4)2 10 mg,
    H3BO3 10 mg, Na2MoO4 10 mg), 28 mM glucose, 1.2 mM ammonium tartrate, 20 mM sodium 2,2-dimethylsuccinate pH 4.5.
  * Thiamine at 1 mg/L thiamine.HCl as in PMC9077766 (2018; glucose 10 g/L, KH2PO4, MgSO4, ammonium tartrate,
    thiamine 0.001 g/L, trace elements) - the only vitamin kept, per Kirk et al. 1978.
Model choices (documented in the meta file): ammonium tartrate -> NH4+ only (tartrate carbon not offered); the
dimethylsuccinate buffer, nitrilotriacetate, boron and aluminium are not offered (no ModelSEED exchange is needed for
them); Fe3+ is offered with Fe2+ (FeSO4 autoxidises in the aerated medium; the Fungi-template bio1 needs both).
Flux bounds as build_media.py: inorganics, CO2, H2O, H+ and O2 at -100/+100; organics (glucose, thiamine) capped at
k x conc with k set by the same 10 glucose-equivalent/gDW/h cap that scales the malt-extract media.
Use: SIMULATION and prototrophy tests (README 'Which medium each pipeline step uses').

Usage: BIOT_MSDB_DIR=<pinned snapshot>/Biochemistry ~/Documents/py_venv/bin/python -I build_defined_media.py [--outdir DIR]
"""
import argparse
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_media as bm  # noqa: E402
import msdb  # noqa: E402

GLC_CAP = 10.0         # glucose-equivalent uptake cap (mmol glc-eq/gDW/h), as build_media.py --glc-cap default
PH = 4.5               # HCLN medium (2,2-dimethylsuccinate buffer)
NAME = "KirkDefined_aerobic"
SRC_K78 = "Kirk et al. 1978 Arch Microbiol 117:277-285 (doi:10.1007/BF00738547)"
SRC_HCLN = "HCLN recipe citing Kirk et al. 1978, as transcribed in PMC11921375 (2025)"
SRC_THI = "thiamine.HCl 1 mg/L as in PMC9077766 (2018); only vitamin required per Kirk et al. 1978"

# (cpd, role, conc_mM, source, note); concentrations from the recipe (g/L / molar mass), summed over salts
MW = {"KH2PO4": 136.086, "MgSO4.7H2O": 246.47, "CaCl2": 110.98, "MnSO4.H2O": 169.02, "NaCl": 58.44,
      "FeSO4.7H2O": 278.01, "CoSO4": 155.0, "ZnSO4": 161.47, "CuSO4.5H2O": 249.69, "Na2MoO4": 205.92,
      "thiamine.HCl": 337.27}
G_L = {"KH2PO4": 0.2, "MgSO4.7H2O": 0.05 + 3.0e-3, "CaCl2": 0.01 + 82e-6, "MnSO4.H2O": 0.5e-3, "NaCl": 1.0e-3,
       "FeSO4.7H2O": 100e-6, "CoSO4": 100e-6, "ZnSO4": 100e-6, "CuSO4.5H2O": 10e-6, "Na2MoO4": 10e-6,
       "thiamine.HCl": 1e-3}


def mM(salt):
    return G_L[salt] / MW[salt] * 1000.0


def recipe():
    so4 = sum(mM(s) for s in ("MgSO4.7H2O", "MnSO4.H2O", "FeSO4.7H2O", "CoSO4", "ZnSO4", "CuSO4.5H2O"))
    return [
        ("cpd00027", "carbon", 28.0, SRC_HCLN, "28 mM D-glucose"),
        ("cpd00013", "nitrogen", 2.4, SRC_HCLN, "1.2 mM ammonium tartrate = 2.4 mM NH4+ (N-limited HCLN level; Kirk et al. "
                                                 "1978: N concentration, not N source, is critical); tartrate not offered"),
        ("cpd00009", "inorganic", mM("KH2PO4"), SRC_HCLN, "KH2PO4 0.2 g/L"),
        ("cpd00205", "inorganic", mM("KH2PO4"), SRC_HCLN, "K+ from KH2PO4 (AlK(SO4)2 trace K neglected)"),
        ("cpd00254", "inorganic", mM("MgSO4.7H2O"), SRC_HCLN, "MgSO4.7H2O 0.05 g/L + 3 mg/L from the mineral solution"),
        ("cpd00048", "inorganic", so4, SRC_HCLN, "sulfate of MgSO4, MnSO4, FeSO4, CoSO4, ZnSO4, CuSO4"),
        ("cpd00063", "inorganic", mM("CaCl2"), SRC_HCLN, "CaCl2 0.01 g/L + 82 ug/L from the mineral solution"),
        ("cpd00099", "inorganic", 2 * mM("CaCl2") + mM("NaCl"), SRC_HCLN, "Cl- of CaCl2 and NaCl"),
        ("cpd00971", "inorganic", mM("NaCl") + 2 * mM("Na2MoO4"), SRC_HCLN,
         "Na+ of NaCl and Na2MoO4 (the 20 mM sodium 2,2-dimethylsuccinate buffer adds Na+; not counted)"),
        ("cpd10515", "inorganic", mM("FeSO4.7H2O"), SRC_HCLN, "FeSO4.7H2O 100 ug/L"),
        ("cpd10516", "inorganic", mM("FeSO4.7H2O"), "model choice",
         "Fe3+ offered with Fe2+ (FeSO4 autoxidises in aerated medium; Fungi-template bio1 needs fe3 cpd10516); nominal = Fe2+ conc"),
        ("cpd00030", "inorganic", mM("MnSO4.H2O"), SRC_HCLN, "MnSO4.H2O 0.5 mg/L"),
        ("cpd00034", "inorganic", mM("ZnSO4"), SRC_HCLN, "ZnSO4 100 ug/L"),
        ("cpd00058", "inorganic", mM("CuSO4.5H2O"), SRC_HCLN, "CuSO4.5H2O 10 ug/L"),
        ("cpd00149", "inorganic", mM("CoSO4"), SRC_HCLN, "CoSO4 100 ug/L"),
        ("cpd11574", "inorganic", mM("Na2MoO4"), SRC_HCLN, "Na2MoO4 10 ug/L"),
        ("cpd00305", "vitamin", mM("thiamine.HCl"), SRC_THI, "thiamine.HCl 1 mg/L; the only vitamin offered (" + SRC_K78 + ")"),
        ("cpd00007", "o2", 0.25, "as MaltExtract_aerobic", "air-equilibrated O2; open -100/+100"),
        ("cpd00011", "co2", 0.01, "as MaltExtract_aerobic", "open -100/+100"),
        ("cpd00001", "water", 55500.0, "as MaltExtract_aerobic", "open -100/+100"),
        ("cpd00067", "proton", 10 ** (-PH) * 1000.0, SRC_HCLN, f"pH {PH}; open -100/+100"),
    ]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--outdir", default=os.path.join(HERE, "..", "out"))
    a = ap.parse_args()
    ms = msdb.load_compounds()
    rows = recipe()
    glc = next(r for r in rows if r[0] == "cpd00027")
    k = GLC_CAP / (glc[2] * msdb.carbon_count(ms["cpd00027"]["formula"]) / 6.0)
    entries = []
    for cpd, role, conc, src, note in rows:
        if role in ("carbon", "vitamin"):
            mn, mx = -bm.OPEN, bm.rnd(k * conc)
            if cpd == bm.THIAMINE:
                note += f"; thiamine cap {bm.THIAMINE_CAP:g} (k x conc = {mx:g})"
                mx = bm.THIAMINE_CAP
        else:
            mn, mx = -bm.OPEN, bm.OPEN
        entries.append(dict(cpd=cpd, name=ms[cpd]["name"], formula=ms[cpd]["formula"], conc_mM=bm.rnd(conc), minFlux=mn,
                            maxFlux=mx, role=role, source=src, note=note))
    assert len({e["cpd"] for e in entries}) == len(entries)
    tsv = bm.write_medium(a.outdir, NAME, entries, ms)
    # re-read the TSV as the KBase importer would (header line 1, tab) and compare with the JSON
    js = json.load(open(os.path.join(a.outdir, NAME + ".json")))
    with open(tsv) as fh:
        tr = list(csv.DictReader(fh, delimiter="\t"))
    for r in tr:
        j = js[r["compounds"]]
        assert float(r["maxFlux"]) == j["max"] and float(r["minFlux"]) == j["min"], r
        assert abs(j["ex_lb"] + j["max"]) < 1e-12 and abs(j["ex_ub"] + j["min"]) < 1e-12, r
    meta = {"generated_by": "media/scripts/build_defined_media.py", "modelseed_db": f"{msdb.MSDB_DIR} @ {msdb.msdb_git_rev()}",
            "flux_convention": "as media_build_meta.json (maxFlux = max uptake; EX lb = -maxFlux, ub = -minFlux)",
            "media": {NAME: {"n_compounds": len(entries), "use": "simulation",
                             "description": ("Amino-acid-free defined medium after Kirk et al. 1978 (HCLN salts and trace "
                                             "elements; NH4+ as the only N source; thiamine as the only vitamin). For growth "
                                             "and prototrophy tests; not a gapfill medium."),
                             "scale_factor": {"glc_cap_mmol_glceq_per_gDW_h": GLC_CAP, "k_L_per_gDW_h": k,
                                              "basis": "glucose (the only carbon source)"},
                             "sources": [SRC_K78, SRC_HCLN, SRC_THI],
                             "not_offered": ["tartrate (of ammonium tartrate)", "2,2-dimethylsuccinate buffer",
                                             "nitrilotriacetate", "H3BO3", "AlK(SO4)2 (Al)",
                                             "every vitamin except thiamine", "every amino acid"],
                             "tsv_reparsed_rows": len(tr), "entries": entries}}}
    with open(os.path.join(a.outdir, "defined_media_build_meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    print(f"{NAME}: {len(entries)} compounds, k = {k:.6f} L/gDW/h; glucose maxFlux {k*glc[2]:.6g}; "
          f"thiamine maxFlux {bm.THIAMINE_CAP:g} (k x conc {k*mM('thiamine.HCl'):.6g}); TSV re-parse OK ({len(tr)} rows)")


if __name__ == "__main__":
    main()
