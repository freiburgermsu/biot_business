"""What-if runs for the unanswered collaborator questions (user, 2026-12-23): each answer is assumed true in turn.
Works on COPIES of the final models; no model file is changed. NO KBase access.

  ~/Documents/py_venv/bin/python -I run_hypotheticals.py --pc <Phchr4_2 final.json> --cc-dir <dir with Caecom1 finals> --out results

A  P. chrysosporium thiamine drop-out (Kirk medium, malt extract), HMP rescue
B  C. churrovis in malt extract without O2: growth, products, essential nutrients
C  C. churrovis hemin: supplied / absent, needed / not needed
D  C. churrovis pantothenate: panD link (rxn00346 <- gene_1073) kept / rejected, with the vitamin supply varied
E  C. churrovis spermidine / MTA: labelled gapfill, MTA excretion, spermidine dropped
F  C. churrovis vitamin drop-outs, with the gene-less vitamin steps believed / not believed
G  combinations
H  C. churrovis H2: the measured non-bifurcating NADH-dependent route instead of the inferred bifurcating one
   (Zhang et al. 2026 mBio 17:e0164326, PMID 42560076: H2:NAD+ oxidoreductase activity and NO pyruvate:ferredoxin
   oxidoreductase activity in the organelle fraction of THIS species; [FeFe] Hyd + NuoE/NuoF make H2 from NADH
   without ferredoxin)
I  C. churrovis carbon: the published substrate panel (Henske et al. 2017: growth on glucose, fructose and cellobiose,
   NO growth on maltose or sucrose), against the malt-extract medium, which supplies about 90 % of its sugar carbon as
   maltose and malto-oligosaccharides
J  C. churrovis sulfur: cysteine as the only usable source (Wilken et al. 2021) vs sulfide
Growth = max bio1 flux (h-1); the media caps are assumed, so compare rows, not absolute rates.
"""
import argparse
import csv
import json
import logging
import os

logging.disable(logging.WARNING)
import cobra  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MEDIA = os.path.join(HERE, "..", "..", "media", "out")
HEME, CAP = "cpd00028", 0.02           # CAP: the non-limiting vitamin cap (4 x the 0.0049 mmol/gDW cofactor coefficient)
HOMOSPD = ["rxn01405_c0", "rxn00015_c0", "rxn04786_c0", "rxn07465_c0"]      # gene-less homospermidine route
PRODUCTS = {"H2": "cpd11640", "acetate": "cpd00029", "CO2": "cpd00011", "formate": "cpd00047", "ethanol": "cpd00363",
            "succinate": "cpd00036", "D-lactate": "cpd00221", "MTA": "cpd00147"}
VITAMINS = {"thiamine": "cpd00305", "riboflavin": "cpd00220", "niacin": "cpd00218", "pantothenate": "cpd00644",
            "pyridoxol": "cpd00263", "folate": "cpd00393"}


def medium(name):
    return {c: (v["ex_lb"], v["ex_ub"]) for c, v in json.load(open(os.path.join(MEDIA, f"{name}.json"))).items()}


def apply(m, md, bio):
    for r in m.reactions:
        if r.id.startswith("EX_"):
            r.bounds = (0, 1000)
        elif r.id.startswith(("SK_", "DM_")):
            r.bounds = (0, 0)
        elif r.id.startswith("bio") and r.id != bio:
            r.bounds = (0, 0)
    if "SK_cpd11416_c0" in m.reactions:
        m.reactions.SK_cpd11416_c0.bounds = (0, 1000)
    for c, b in md.items():
        if f"EX_{c}_e0" in m.reactions:
            m.reactions.get_by_id(f"EX_{c}_e0").bounds = b
    m.objective = bio


def grow(m):
    v = m.slim_optimize(error_value=0.0)
    return 0.0 if v != v or v < 1e-9 else round(float(v), 6)


def products(m):
    if grow(m) <= 1e-6:
        return ""
    fl = cobra.flux_analysis.pfba(m).fluxes
    return "; ".join(f"{k} {fl[f'EX_{c}_e0']:.3g}" for k, c in PRODUCTS.items()
                     if f"EX_{c}_e0" in fl and fl[f"EX_{c}_e0"] > 1e-5)


def limiting(m):
    """Medium components at their finite uptake cap whose cap raises growth when relaxed by 10 %."""
    g = grow(m)
    if g <= 1e-6:
        return "no growth"
    out = []
    fl = m.optimize().fluxes
    for r in m.reactions:
        if r.id.startswith("EX_") and -99 < r.lower_bound < 0 and abs(fl[r.id] - r.lower_bound) < 1e-9:
            with m:
                r.lower_bound *= 1.1
                d = grow(m) - g
            if d > 1e-5:
                out.append((d, f"{r.id[3:-3]} {next(iter(r.metabolites)).name}"))
    return "; ".join(x for _, x in sorted(out, reverse=True)[:6])


def close(m, ids):
    for i in ids:
        if i in m.reactions:
            m.reactions.get_by_id(i).bounds = (0, 0)


def add(m, rid, st, bounds):
    r = cobra.Reaction(rid)
    m.add_reactions([r])
    r.add_metabolites({m.metabolites.get_by_id(k): v for k, v in st.items()})
    r.bounds = bounds


def mta_export(m):
    add(m, "HYP_MTAt_c0", {"cpd00147_c0": -1, "cpd00147_e0": 1}, (0, 1000))


def drop_component(m, bio, cpd):
    r = m.reactions.get_by_id(bio)
    x = m.metabolites.get_by_id(f"{cpd}_c0")
    r.add_metabolites({x: -r.metabolites[x]})


def geneless_vitamin_steps(m):
    """Open gene-less gapfilled steps, except the four spermidine steps: the 's8 not believed' set is made vitamin by
    vitamin in F by asking which gene-less steps are essential when that vitamin is not supplied."""
    return [r.id for r in m.reactions if not r.gene_reaction_rule and not r.boundary and r.bounds != (0, 0)
            and len({x.compartment for x in r.metabolites}) == 1 and not r.id.startswith(("bio", "rxn1378"))
            and r.id not in HOMOSPD]


ROWS = []


def rec(block, organism, case, m, note="", prod=True):
    g = grow(m)
    ROWS.append({"block": block, "organism": organism, "case": case, "growth_h-1": g,
                 "products_mmol_gDW_h": products(m) if prod else "", "limited_by": limiting(m), "note": note})
    print(block, organism, case, g, ROWS[-1]["products_mmol_gDW_h"], "|", ROWS[-1]["limited_by"], flush=True)
    return g


def block_a(p):
    for name in ("KirkDefined_aerobic", "MaltExtract_aerobic"):
        md = medium(name)
        kxc = 0.00105892 if name.startswith("Kirk") else 2.09568e-05
        for lab, cap in (("with thiamine", None), ("without thiamine", 0.0), ("with thiamine, old concentration-derived cap", kxc)):
            with p:
                apply(p, dict(md, **({} if cap is None else {"cpd00305": (-cap, 100)})), "bio1")
                rec("A", "Phchr4_2", f"{name}: {lab}", p, prod=False)
    with p:           # HMP rescue: HMP taken up; thiazole half from THI4 (gene_8069; its reaction is not in the template)
        apply(p, dict(medium("KirkDefined_aerobic"), cpd00305=(0, 100)), "bio1")
        add(p, "HYP_HMP_uptake", {"cpd00939_c0": 1}, (0, CAP))
        add(p, "HYP_THI4_HETP", {"cpd02654_c0": 1}, (0, CAP))
        rec("A", "Phchr4_2", "KirkDefined_aerobic: no thiamine, HMP supplied, model as built", p, prod=False,
            note="rxn03108_c0 (HMP-P -> HMP-PP) is open only in the degradation direction")
        p.reactions.rxn03108_c0.bounds = (-1000, 1000)
        rec("A", "Phchr4_2", "KirkDefined_aerobic: no thiamine, HMP supplied, rxn03108_c0 opened", p, prod=False,
            note="thiazole half assumed from THI4 gene_8069")


def cc_rows(cc):
    t, n = "bio1_tetrahymanol_hemin", "bio1_nosterol_noheme"
    base = medium("MaltExtract_anaerobic")
    hem = dict(base, **{HEME: (-1.0, 1000.0)})
    cel = {"glucan_unit": (-10.0, 1000.0)}
    m = cc[t]
    # B
    with m:
        apply(m, hem, t)
        g0 = rec("B", "Caecom1", "malt extract, no O2 (+hemin), recommended model", m)
        ess = []
        for c, (lb, _) in sorted(hem.items()):
            ex = f"EX_{c}_e0"
            if lb < 0 and ex in m.reactions:
                with m:
                    m.reactions.get_by_id(ex).lower_bound = 0
                    g = grow(m)
                if g < 0.5 * g0:
                    ess.append(f"{c} {next(iter(m.reactions.get_by_id(ex).metabolites)).name}={g:g}")
        ROWS.append({"block": "B", "organism": "Caecom1", "case": "single nutrients whose removal more than halves growth",
                     "growth_h-1": "", "note": "; ".join(ess)})
        print(ess)
        aas = ["cpd00023", "cpd00033", "cpd00035", "cpd00039", "cpd00041", "cpd00051", "cpd00053", "cpd00054", "cpd00060",
               "cpd00065", "cpd00066", "cpd00069", "cpd00084", "cpd00107", "cpd00119", "cpd00129", "cpd00132", "cpd00156",
               "cpd00161", "cpd00322"]
        with m:
            for c in aas:
                if f"EX_{c}_e0" in m.reactions:
                    m.reactions.get_by_id(f"EX_{c}_e0").lower_bound = 0
            rec("B", "Caecom1", "malt extract without any amino acid (no peptone)", m)
            need = [x.split()[0] for x in ess if x.split()[0] in aas]
            for c in need:
                m.reactions.get_by_id(f"EX_{c}_e0").lower_bound = hem[c][0]
            rec("B", "Caecom1", f"malt extract with only the {len(need)} essential amino acids", m, note=",".join(need))
    with m:
        apply(m, dict(hem, **cel), t)
        rec("B", "Caecom1", "malt extract, no O2 (+hemin) + cellulose", m)
        m.reactions.EX_cpd00084_e0.lower_bound = -1.0
        rec("B", "Caecom1", "  + cysteine as reducing agent (uptake cap 1)", m)
    # C
    with m:
        apply(m, base, t)
        rec("C", "Caecom1", "heme needed, no hemin in the medium", m)
    with m:
        apply(m, hem, t)
        fl = cobra.flux_analysis.pfba(m).fluxes
        rec("C", "Caecom1", "heme needed, hemin supplied", m, note=f"hemin uptake {-fl[f'EX_{HEME}_e0']:.4g} mmol/gDW/h")
    with m:
        apply(m, base, t)
        drop_component(m, t, HEME)
        rec("C", "Caecom1", "heme not needed (removed from biomass), no hemin", m)
        drop_component(m, t, "cpd00557")
        rec("C", "Caecom1", "heme and siroheme not needed, no hemin", m)
    # D
    pan = "rxn00346_c0"
    for md, lab in ((hem, "malt extract"), (dict(hem, **cel), "malt extract + cellulose")):
        for keep in (True, False):
            with m:
                apply(m, md, t)
                if not keep:
                    close(m, [pan])
                rec("D", "Caecom1", f"{lab}: panD link {'kept' if keep else 'rejected'}, pantothenate capped by concentration", m)
                m.reactions.EX_cpd00644_e0.lower_bound = -CAP
                rec("D", "Caecom1", f"{lab}: panD link {'kept' if keep else 'rejected'}, pantothenate freely available", m)
                if keep:
                    m.reactions.EX_cpd00644_e0.lower_bound = 0
                    rec("D", "Caecom1", f"{lab}: panD link kept, no pantothenate in the medium", m)
                else:
                    m.reactions.EX_cpd00644_e0.lower_bound = 0
                    rec("D", "Caecom1", f"{lab}: panD link rejected, no pantothenate in the medium", m)
                    add(m, "HYP_bAla_uptake", {"cpd00085_c0": 1}, (0, CAP))
                    rec("D", "Caecom1", f"{lab}: panD link rejected, beta-alanine supplied instead", m)
    # E
    for md, lab in ((hem, "malt extract"), (dict(hem, **cel), "malt extract + cellulose")):
        with m:
            apply(m, md, t)
            rec("E", "Caecom1", f"{lab}: gene-less homospermidine route (model as built)", m)
            close(m, HOMOSPD)
            rec("E", "Caecom1", f"{lab}: that route blocked, nothing else changed", m)
            with m:
                mta_export(m)
                rec("E", "Caecom1", f"{lab}: route blocked, MTA excreted", m)
                fl = cobra.flux_analysis.pfba(m).fluxes
                ROWS[-1]["note"] = "genes used: " + "; ".join(f"{r} {fl[r]:.4g} ({m.reactions.get_by_id(r).gene_reaction_rule})"
                                                              for r in ("rxn00470_c0", "rxn00127_c0", "rxn01406_c0") if r in fl)
            with m:
                drop_component(m, t, "cpd00264")
                rec("E", "Caecom1", f"{lab}: route blocked, spermidine removed from biomass", m)
    # F
    gl = geneless_vitamin_steps(m)
    for vit, c in VITAMINS.items():
        ex = f"EX_{c}_e0"
        with m:
            apply(m, hem, t)
            m.reactions.get_by_id(ex).lower_bound = 0
            g = rec("F", "Caecom1", f"no {vit}, gene-less steps believed", m, prod=False)
            # gene-less steps this vitamin's synthesis needs: essential without the vitamin, not essential with it
            m.reactions.get_by_id(ex).lower_bound = 0
            need = []
            for rid in gl:
                with m:
                    close(m, [rid])
                    if grow(m) > 0.01 * g:
                        continue
                    m.reactions.get_by_id(ex).lower_bound = -1.0
                    if grow(m) > 0.5 * g:
                        need.append(rid)
            if need:
                close(m, need)
                rec("F", "Caecom1", f"no {vit}, its gene-less steps not believed", m, prod=False, note=";".join(need))
                m.reactions.get_by_id(ex).lower_bound = -CAP
                rec("F", "Caecom1", f"{vit} supplied freely, its gene-less steps not believed", m, prod=False)
                m.reactions.get_by_id(ex).lower_bound = hem[c][0]
                rec("F", "Caecom1", f"{vit} at its medium cap, its gene-less steps not believed", m, prod=False)
            else:
                ROWS[-1]["note"] = "no gene-less step is specific to this vitamin"
    # G
    for md, lab in ((hem, "malt extract"), (dict(hem, **cel), "malt extract + cellulose")):
        with m:
            apply(m, md, t)
            close(m, HOMOSPD)
            mta_export(m)
            rec("G", "Caecom1", f"{lab}: anaerobic + hemin supplied + MTA excreted + panD kept", m)
            close(m, [pan])
            m.reactions.EX_cpd00644_e0.lower_bound = -CAP
            rec("G", "Caecom1", f"{lab}: same, panD rejected but pantothenate supplied", m)
    if n in cc:
        with cc[n]:
            apply(cc[n], base, n)
            rec("C", "Caecom1", "no-heme variant (nosterol_noheme), no hemin", cc[n])


def block_h(m, t, hem, cel):
    """H: non-bifurcating NADH-dependent hydrogenase (measured) instead of the bifurcating inference, with and without
    PFOR, whose activity was NOT detected. ATP per glucose is the max ATP hydrolysis (rxn00062_c0) per 1 glucose."""
    BIF, PFOR, FDH2 = "rxn16350_m0", "rxn05938_m0", "rxn05759_m0"
    def atp_per_glucose(mm):
        with mm:
            apply(mm, medium("ATP_glc_anaerobic"), t)
            mm.reactions.get_by_id(t).bounds = (0, 0)
            mm.objective = "rxn00062_c0"
            v = mm.slim_optimize(error_value=0.0)
        return 0.0 if v != v else round(float(v), 4)
    for lab, kos, add_nad in (("model as built (bifurcating Hyd + PFOR)", (), False),
                              ("non-bifurcating NADH Hyd added, bifurcating one blocked", (BIF,), True),
                              ("non-bifurcating NADH Hyd, bifurcating blocked, PFOR blocked (as measured)", (BIF, PFOR), True),
                              ("bifurcating blocked, PFOR blocked, no NADH Hyd", (BIF, PFOR), False),
                              ("PFOR blocked only", (PFOR,), False)):
        for md, mlab in ((hem, "malt extract"), (dict(hem, **cel), "malt extract + cellulose")):
            with m:
                if add_nad:      # NADH + H+ -> NAD+ + H2 (Hyd + NuoEF, ferredoxin-independent)
                    add(m, "HYP_HYD_NADH_m0", {"cpd00004_m0": -1, "cpd00067_m0": -1, "cpd00003_m0": 1, "cpd11640_m0": 1}, (0, 1000))
                close(m, kos)
                apply(m, md, t)
                rec("H", "Caecom1", f"{mlab}: {lab}", m, note=f"ATP per glucose {atp_per_glucose(m)}")


def block_i(m, t, hem, cel):
    """I: the published substrate panel. MALT = the malt-extract sugars C. churrovis is reported NOT to grow on."""
    MALT = {"cpd00179": "maltose", "cpd01262": "maltotriose", "cpd01399": "maltotetraose", "cpd15495": "maltopentaose",
            "cpd01329": "maltohexaose", "cpd00076": "sucrose"}
    with m:
        apply(m, hem, t)
        rec("I", "Caecom1", "malt extract as modelled (about 90 % of sugar carbon as maltose/maltodextrins)", m)
        for c in MALT:
            if f"EX_{c}_e0" in m.reactions:
                m.reactions.get_by_id(f"EX_{c}_e0").lower_bound = 0
        rec("I", "Caecom1", "same, but no growth on maltose, maltodextrins or sucrose (Henske 2017)", m,
            note="only glucose and fructose left of the medium sugars")
        with m:
            m.reactions.get_by_id("EX_cpd00158_e0").lower_bound = -5.0 if "EX_cpd00158_e0" in m.reactions else 0
            rec("I", "Caecom1", "  + cellobiose offered (5 mmol/gDW/h), the published growth substrate", m)
    with m:
        apply(m, dict(hem, **cel), t)
        for c in MALT:
            if f"EX_{c}_e0" in m.reactions:
                m.reactions.get_by_id(f"EX_{c}_e0").lower_bound = 0
        rec("I", "Caecom1", "cellulose only, no usable medium sugars", m)


def block_j(m, t, hem, cel):
    """J: sulfur source. The model needs cysteine (no sulfate assimilation) but also carries sulfate in biomass."""
    with m:
        apply(m, hem, t)
        rec("J", "Caecom1", "malt extract as modelled (cysteine and methionine from peptone)", m)
        with m:
            m.reactions.EX_cpd00048_e0.lower_bound = 0
            rec("J", "Caecom1", "no sulfate offered (biomass still contains sulfate)", m)
        with m:
            m.reactions.EX_cpd00239_e0.lower_bound = -1.0
            m.reactions.EX_cpd00084_e0.lower_bound = 0
            m.reactions.EX_cpd00060_e0.lower_bound = 0
            rec("J", "Caecom1", "sulfide supplied, no cysteine or methionine in the medium", m,
                note="tests whether the model can use sulfide: it has cysteine synthase genes but no O-acetylserine reaction")
        with m:
            m.reactions.EX_cpd00084_e0.lower_bound = -1.0
            rec("J", "Caecom1", "cysteine at 1 mmol/gDW/h (1 g/L cysteine-HCl is the standard reductant)", m)
    with m:
        apply(m, dict(hem, **cel), t)
        m.reactions.EX_cpd00084_e0.lower_bound = -1.0
        rec("J", "Caecom1", "cellulose + cysteine at 1 mmol/gDW/h", m,
            note="the 0.88 h-1 of block B is the lysine cap, not a cysteine property")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pc", required=True)
    ap.add_argument("--cc-dir", required=True)
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    a = ap.parse_args()
    p = cobra.io.load_json_model(a.pc)
    assert p.reactions.get_by_id("r__DASH__14__DASH__hm_c0").bounds == (0, 0), "r-14-hm open: not the v4 model"
    cc = {v: cobra.io.load_json_model(os.path.join(a.cc_dir, f"Caecom1_cc_full_final_{v}.json"))
          for v in ("bio1_tetrahymanol_hemin", "bio1_nosterol_noheme")}
    block_a(p)
    cc_rows(cc)
    t = "bio1_tetrahymanol_hemin"
    m = cc[t]
    hem = dict(medium("MaltExtract_anaerobic"), **{HEME: (-1.0, 1000.0)})
    cel = {"glucan_unit": (-10.0, 1000.0)}
    block_h(m, t, hem, cel)
    block_i(m, t, hem, cel)
    block_j(m, t, hem, cel)
    os.makedirs(a.out, exist_ok=True)
    f = ["block", "organism", "case", "growth_h-1", "products_mmol_gDW_h", "limited_by", "note"]
    with open(os.path.join(a.out, "hypotheticals.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, f, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(ROWS)


if __name__ == "__main__":
    main()
