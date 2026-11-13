"""Self-tests for the hydrogenosome module (run after build_cc_model.py and gapfill_cc.py).

Writes ../results/selftest.tsv; exit code 1 if any check fails.
"""
import os
import sys
import json
import logging
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
logging.disable(logging.WARNING)
warnings.filterwarnings("ignore")

import cobra  # noqa: E402
import hydrogenosome as hy  # noqa: E402
from hydrogenosome import bt  # noqa: E402

RES = os.path.join(hy.ROOT, "results")
GFF = "/home/freiburger/Documents/biot_business/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3"
rows = []


def check(name, ok, detail=""):
    rows.append({"check": name, "pass": bool(ok), "detail": str(detail)[:300]})
    print(("PASS " if ok else "FAIL ") + name + ("  " + str(detail)[:160] if detail else ""))


def atp(m, carbon, aerobic):
    r = bt.atp_yield(m, carbon, aerobic)
    return r.get("yield_"), r.get("exchanges", "")


def electron_creation(m, free_atp=10.0):
    """[review addition] No carbon, ATP supplied for free (ATP hydrolysis allowed in reverse up to
    `free_atp`), maximise export of reduced products. Any value > 0 means electrons / H atoms are
    created inside the network (an electron SOURCE; the S3 redox-sink audit cannot see these)."""
    out = {}
    for cpd in ("cpd11640", "cpd00047", "cpd00029", "cpd00363", "cpd00036", "cpd00221"):
        rid = f"EX_{cpd}_e0"
        if rid not in m.reactions:
            continue
        with m:
            atp_rxn, sign, _ = bt._setup_atp_problem(m, None, False, 1.0, ())
            atp_rxn.bounds = (-free_atp, 0) if sign > 0 else (0, free_atp)
            m.objective = m.reactions.get_by_id(rid)
            v = m.slim_optimize(error_value=float("nan"))
        out[cpd] = round(float(v), 6)
    return out


def main():
    path = os.path.join(RES, "Caecom1_hydrogenosome.json")
    m = cobra.io.load_json_model(path)
    # 1 directions of the key module reactions (flux sign in DB orientation)
    exp = {"rxn05938_m0": (-1000, 0), "rxn00157_m0": (-1000, 0), "rxn05759_m0": (0, 1000),
           "rxn16350_m0": (-1000, 0), "rxn00159_m0": (0, 1000), "rxn00284_m0": (-1000, 0)}
    bad = {k: m.reactions.get_by_id(k).bounds for k, v in exp.items() if tuple(m.reactions.get_by_id(k).bounds) != v}
    check("module directions as specified", not bad, bad)
    # 2 obsolete ids not used, every module DB id non-obsolete
    rxn, _ = hy.load_msdb()
    obs = [r.id for r in m.reactions if r.notes.get("ms_reaction") and rxn[r.notes["ms_reaction"]]["is_obsolete"] != "0"]
    check("no obsolete ModelSEED ids in the module", not obs and "rxn35453_m0" not in m.reactions
          and "rxn34258_m0" not in m.reactions, obs)
    # 3 ferredoxin / H2 compound ids
    ok = all(x in m.metabolites for x in ("cpd11620_m0", "cpd11621_m0", "cpd11640_m0", "cpd11640_c0", "cpd11640_e0"))
    check("ferredoxin cpd11620/cpd11621 and H2 cpd11640 species present", ok)
    # 4 H balance of added reactions with the model's formulas
    unbal = []
    for r in m.reactions:
        if r.notes.get("added_by") == "hydrogenosome.py" and not r.boundary:
            if any(not x.formula for x in r.metabolites):
                continue
            mb = {k: v for k, v in r.check_mass_balance().items() if k not in ("charge", "R") and abs(v) > 1e-9}
            if mb:
                unbal.append((r.id, mb))
    check("added reactions element-balanced (model formulas; Fd R-group ignored)", not unbal, unbal)
    # 5 ATP matrix
    ga, ex_an = atp(m, bt.GLUCOSE, False)
    gae, ex_ae = atp(m, bt.GLUCOSE, True)
    nc_an, _ = atp(m, None, False)
    nc_ae, _ = atp(m, None, True)
    ac_an, _ = atp(m, bt.ACETATE, False)
    check("anaerobic glucose ATP within 2..4", 2 - 1e-6 <= ga <= 4 + 1e-6, ga)
    check("O2 offered gives the same ATP as anaerobic (aerobic irrelevant)", abs(gae - ga) < 1e-6, f"{gae} vs {ga}")
    check("O2 not taken up in the O2-offered test", "EX_cpd00007_e0:-" not in ex_ae, ex_ae[:200])
    check("no-carbon ATP = 0 (anaerobic and aerobic)", nc_an < 1e-6 and nc_ae < 1e-6, (nc_an, nc_ae))
    check("acetate anaerobic ATP = 0", ac_an < 1e-6, ac_an)
    check("max-ATP products: H2 secreted", "EX_cpd11640_e0:" in ex_an, ex_an[:200])
    ec = electron_creation(m)
    check("no electron creation: no carbon + 10 free ATP gives 0 H2/formate/acetate/ethanol/succinate/lactate",
          all(v < 1e-6 for v in ec.values()), ec)
    # 6 respiration blocked
    live = [r.id for r in m.reactions if "H+-ATPase/ATP_synthase" in bt.classify_energy_reaction(r)
            and "m0" in bt.reaction_compartments(r) and r.bounds != (0, 0)]
    check("no open F-type ATP synthase across m0", not live, live)
    live_q = [r.id for r in m.reactions if not r.id.startswith("bio") and r.bounds != (0, 0)
              and any(bt.met_class(x) in ("Q", "cytc") for x in r.metabolites) and not hy._is_q_biosynthesis(r)]
    check("no open respiratory quinone / cytochrome c reaction", not live_q, live_q)
    # 7 GPR genes exist in the Caecom1 2017 GFF
    gff_genes = set()
    with open(GFF) as fh:
        for ln in fh:
            f = ln.split("\t")
            if len(f) > 8 and f[2] == "gene":
                gff_genes.add(dict(x.split("=", 1) for x in f[8].strip().split(";") if "=" in x)["ID"])
    mod = [r for r in m.reactions if r.notes.get("hydrogenosome_role")]
    missing = sorted({g.id for r in mod for g in r.genes} - gff_genes)
    check("module GPR genes exist in Caecom1_GeneCatalog_20171213.gff3", not missing, missing)
    # [review addition] upstream marker tables can change; fail loudly if a core enzyme loses its GPR
    core = ("rxn05938_m0", "rxn00157_m0", "rxn05759_m0", "rxn16350_m0", "rxn25164_m0", "rxn00285_m0",
            "rxn00159_m0", "rxn00305_c0")
    lost = [k for k in core if k in m.reactions and not m.reactions.get_by_id(k).gene_reaction_rule]
    check("core hydrogenosome enzymes carry a GPR (upstream energy_markers not silently changed)", not lost, lost)
    no_ev = sorted(r.id for r in mod if r.notes.get("gpr_status") == "no_gene_evidence" and r.gene_reaction_rule)
    check("no_gene_evidence reactions carry no GPR", not no_ev, no_ev)
    # 8 JSON round trip
    tmp = os.path.join(RES, "_roundtrip_tmp.json")
    cobra.io.save_json_model(m, tmp)
    m2 = cobra.io.load_json_model(tmp)
    os.remove(tmp)
    diff = [r.id for r in m.reactions if m2.reactions.get_by_id(r.id).bounds != r.bounds
            or m2.reactions.get_by_id(r.id).notes.get("gpr_status") != r.notes.get("gpr_status")]
    check("JSON round trip keeps bounds and notes", not diff, diff[:5])
    # 9 gapfilled models (round 2: cc_chain.py final models): growth and ATP safety
    for v in ("bio1_nosterol", "bio1_ergosterol"):
        p = os.path.join(RES, f"Caecom1_cc_final_{v}.json")
        if not os.path.exists(p):
            check(f"gapfilled {v} exists", False, p)
            continue
        g = cobra.io.load_json_model(p)
        import build_cc_model as bm
        media = bm.load_media_bounds("MaltExtract_anaerobic_gapfill")
        if v == "bio1_ergosterol":
            media["cpd01170"] = (-1.0, 1000)
        mu = bm.growth(g, media, v)
        check(f"gapfilled {v}: growth > 0 on MaltExtract_anaerobic_gapfill (gapfill medium)", mu > 1e-6, mu)
        a1, _ = atp(g, bt.GLUCOSE, False)
        a0, _ = atp(g, None, True)
        check(f"gapfilled {v}: ATP-safe (glc anaerobic <= 4, no carbon 0)", a1 <= 4 + 1e-6 and a0 < 1e-6, (a1, a0))
        ecg = electron_creation(g)
        check(f"gapfilled {v}: no electron creation (no carbon + 10 free ATP -> 0 reduced products)",
              all(x < 1e-6 for x in ecg.values()), ecg)
        reopened = [rid for rid in ("FNADH_c0", "rxn38903_c0") if rid in g.reactions and g.reactions.get_by_id(rid).bounds != (0, 0)]
        check(f"gapfilled {v}: S1 review blocks not re-opened by the gapfill", not reopened, reopened)
        # [round 2] cc_chain stage (a)-(d) checks
        import cc_audits as ca
        import cc_curation as cc
        import cc_gapfill as cg
        aud = ca.audit_compartments(g, route=False)
        bad = [(x["kind"], x["compartment"], x["H_exchange_open"], x["O2_offered"]) for x in aud if x["artifact"]]
        check(f"final {v}: no ATP/GTP/PPi from nothing in any compartment (H+ open/closed, O2 closed/offered)",
              not bad and len(aud) > 0, f"{len(aud)} tests; artifacts {bad[:4]}")
        check(f"final {v}: no growth on inorganic ions only", ca.growth_without_carbon(g, v) < 1e-9)
        a2, _ = atp(g, bt.GLUCOSE, False)
        check(f"final {v}: anaerobic glucose ATP in 2..4", 2 - 1e-6 <= a2 <= 4 + 1e-6, a2)
        open_ns = [rid for rid, *_ in cc.AUDIT_FIXES if rid in g.reactions and g.reactions.get_by_id(rid).bounds != (0, 0)]
        check(f"final {v}: custom NAD(+) namespace reactions blocked (stage a)", not open_ns, open_ns)
        pk = g.reactions.get_by_id("rxn00305_c0")
        check(f"final {v}: GTP-PEPCK reversible with GPR, ATP-PEPCK blocked (stage b)",
              pk.bounds == (-1000, 1000) and bool(pk.gene_reaction_rule)
              and g.reactions.get_by_id("rxn00247_c0").bounds == (0, 0), (pk.bounds, g.reactions.get_by_id("rxn00247_c0").bounds))
        gf = [r for r in g.reactions if "cc_chain C" in r.notes.get("gapfill", "")]
        against = []
        for r in gf:
            d = cg.db_direction(r)
            if (d == ">" and r.lower_bound < 0) or (d == "<" and r.upper_bound > 0):
                against.append(r.id)
        check(f"final {v}: no gapfilled reaction runs against its ModelSEED DB direction", not against and len(gf) > 0,
              f"{len(gf)} gapfilled; against {against[:5]}")
        mu_sim = bm.growth(g, bm.load_media_bounds("MaltExtract_anaerobic") | ({"cpd01170": (-1.0, 1000)} if v == "bio1_ergosterol" else {}), v)
        check(f"final {v}: growth > 0 on the SIMULATION medium MaltExtract_anaerobic", mu_sim > 1e-6, mu_sim)
    bt.write_tsv(rows, os.path.join(RES, "selftest.tsv"))
    n = sum(r["pass"] for r in rows)
    print(f"{n}/{len(rows)} checks passed")
    sys.exit(0 if n == len(rows) else 1)


if __name__ == "__main__":
    main()
