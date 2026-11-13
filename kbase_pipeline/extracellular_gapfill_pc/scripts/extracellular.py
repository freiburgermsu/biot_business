"""Custom extracellular (e0) CAZyme reactions with secretion-gated GPRs.

Entry point
-----------
add_extracellular_reactions(model, gating_table, ds_by_substrate, aa9_mode="oxidative",
                            include_extensions=True) -> list[dict]  (ROUND-1 builder, per-group gating table;
                            default aa9_mode changed from "or" to "oxidative" in round 2: AA9 is never an
                            OR-member of a hydrolysis GPR)
add_mechanism_reactions(model, mech_gprs_tsv, mech_genes_tsv, ds_by_substrate)
                            -> list[dict]  (ROUND 2, pc_chain: one reaction per MECHANISM with the
                            cazyme_gating gpr_recommended strings; see that function)

What is added (all in e0, all irreversible in the hydrolytic direction)
  (a) dextrins   DEXEXO_DP{2..6}_e0   DPn + (n-1) H2O -> n glucose            GPR: secreted GH15/GH31
                 DEXENDO_DP{4,5,6}_e0 DP4 + H2O -> 2 maltose; DP5 + H2O -> maltose + maltotriose;
                                      DP6 + 2 H2O -> 3 maltose                  GPR: secreted GH13
                 (DP2 = maltose and DP3 = maltotriose are flagged extensions: the brief names DP4-6)
  (b) cellulose  pseudo-compound glucan_unit_e0 (anhydroglucose unit, C6H10O5, charge 0)
                 CELLULASE_e0  2 glucan_unit + H2O -> cellobiose     GPR: secreted GH5-cellulase/GH6/GH7/
                                                                         GH12/GH45 (+GH9/GH48 extension)
                                                                         OR AA9 (aa9_mode="or")
                 LPMO_CDH_e0   2 glucan_unit + O2 + cellobiose -> 2 cellobiono-1,5-lactone + H2O
                               (only with aa9_mode="oxidative"; GPR (AA9) and (AA3_1 CDH))
                 BGLU_e0       cellobiose + H2O -> 2 glucose          GPR: secreted GH1/GH3
  (c) cellulose acetate  pseudo-compound ca_unit_<sub>_e0 = anhydroglucose unit carrying DS acetyl
                 groups, formula C(6+2DS) H(10+2DS) O(5+DS), charge 0
                 CADEAC_<sub>_e0  ca_unit + DS H2O -> glucan_unit + DS acetate- + DS H+
                                                                GPR: secreted CE1/CE4/CE5/CE16
  plus EX_ reactions (bounds 0..1000, i.e. no uptake unless a scenario opens it) for glucan_unit,
  every ca_unit, maltopentaose/maltohexaose (no e0 species in the draft) and the lactone.

GPR gating (from cazyme_gating/reaction_group_genes_<org>.tsv): genes with
include_by_family_rule == True AND gate_pass == True (strict dbCAN or JGI evidence AND Phobius SP
AND no TM outside the SP).  If a reaction's family set has no gate_pass gene, the fallback is every
rule-included gene of those families with strict/JGI evidence, and the reaction is flagged
'no_secretion_evidence'; if there is none at all the GPR is empty ('no_gene_evidence').

DS values are a PARAMETER. The defaults in DEFAULT_DS are PLACEHOLDERS (not measured, to be
replaced by the collaborator's values).
"""
import math
import re

import pandas as pd
from cobra import Metabolite, Reaction

from common import balance, db_formula_charge, msdb_compounds

DEFAULT_DS = {"SACA": 2.45, "GFCA": 1.8}   # PLACEHOLDERS - NOT measured values
DS_PLACEHOLDER_NOTE = "PLACEHOLDER DS (not measured; collaborator to provide)"

MALTO = {2: "cpd00179", 3: "cpd01262", 4: "cpd01399", 5: "cpd15495", 6: "cpd01329"}
GLC, H2O, HPLUS, ACE, O2, CELLOBIOSE, LACTONE = ("cpd00027", "cpd00001", "cpd00067", "cpd00029",
                                                  "cpd00007", "cpd00158", "cpd00801")
GLUCAN = "glucan_unit_e0"

# reaction family sets (gating-table group, families, optional subfamily filter)
FAMILY_SETS = {
    "dextrin_exo": ("dextrin_hydrolysis", ["GH15", "GH31"], None),
    "dextrin_endo": ("dextrin_hydrolysis", ["GH13"], None),
    "cellulase": ("cellulose_endo_exo", ["GH5", "GH6", "GH7", "GH12", "GH45"], None),
    "cellulase_ext": ("cellulose_endo_exo", ["GH9", "GH48"], None),
    "lpmo": ("cellulose_endo_exo", ["AA9"], None),
    "bglu": ("beta_glucosidase", ["GH1", "GH3"], None),
    "esterase": ("acetyl_esterase_CA_deacetylation", ["CE1", "CE4", "CE5", "CE16"], None),
    "cdh": ("cellulose_auxiliary_oxidative", ["AA3"], "AA3_1"),
}


def _truthy(x):
    return str(x).strip().lower() in ("true", "1", "y", "yes")


def load_gating_table(gating_table):
    if isinstance(gating_table, pd.DataFrame):
        return gating_table.copy()
    return pd.read_csv(gating_table, sep="\t", comment="#", dtype=str)


def select_genes(gt, key):
    """Return (sorted genes, tier, detail) for one FAMILY_SETS key."""
    group, fams, subfam = FAMILY_SETS[key]
    rows = gt[(gt["group"] == group) & (gt["family"].isin(fams))]
    rows = rows[rows["include_by_family_rule"].map(_truthy)]
    if subfam:
        rows = rows[rows["subfamily"].fillna("").str.contains(subfam, regex=False)
                    | rows["all_families_merged"].fillna("").str.contains(subfam, regex=False)]
    sec = rows[rows["gate_pass"].map(_truthy)]
    per_fam = {f: sorted(set(sec[sec.family == f].gene_id)) for f in fams}
    if len(sec):
        return sorted(set(sec.gene_id)), "gate_pass(secreted)", per_fam
    ev = rows[rows["evidence_tier"].isin(["strict", "jgi"])]
    if len(ev):
        per_fam = {f: sorted(set(ev[ev.family == f].gene_id)) for f in fams}
        return sorted(set(ev.gene_id)), "no_secretion_evidence", per_fam
    return [], "no_gene_evidence", {f: [] for f in fams}


def _gene_sort_key(g):
    try:
        return int(g.split("_")[-1])
    except ValueError:
        return 0


def gpr_or(genes):
    return " or ".join(sorted(set(genes), key=_gene_sort_key))


def _get_met(model, cpd, comp="e0", created=None):
    mid = f"{cpd}_{comp}"
    if mid in model.metabolites:
        return model.metabolites.get_by_id(mid)
    f, q = db_formula_charge(cpd)
    name = msdb_compounds().get(cpd, {}).get("name", cpd)
    m = Metabolite(mid, formula=f, charge=q, name=name, compartment=comp)
    m.annotation["seed.compound"] = cpd
    m.notes["added_by"] = "extracellular.py (formula/charge from ModelSEED DB)"
    model.add_metabolites([m])
    if created is not None:
        created.append(mid)
    return m


def _fmt_num(x):
    return f"{x:.6g}"


def ca_formula(ds):
    """Anhydroglucose unit with DS hydroxyl H replaced by acetyl: C(6+2DS) H(10+2DS) O(5+DS)."""
    return f"C{_fmt_num(6 + 2 * ds)}H{_fmt_num(10 + 2 * ds)}O{_fmt_num(5 + ds)}"


def _add_exchange(model, met, created_rxns):
    rid = f"EX_{met.id}"
    if rid in model.reactions:
        return model.reactions.get_by_id(rid)
    r = Reaction(rid, name=f"Exchange for {met.name}", lower_bound=0.0, upper_bound=1000.0)
    r.add_metabolites({met: -1})
    r.notes["added_by"] = "extracellular.py"
    model.add_reactions([r])
    created_rxns.append(rid)
    return r


def add_extracellular_reactions(model, gating_table, ds_by_substrate=None, aa9_mode="oxidative",
                                include_extensions=True, organism="Phchr4_2"):
    """Add the e0 CAZyme reactions to `model` (in place). Returns a list of report rows
    (reaction, equation, GPR, gene count, evidence tier, mass/charge balance, notes)."""
    if aa9_mode not in ("or", "oxidative"):
        raise ValueError("aa9_mode must be 'or' or 'oxidative'")
    ds_by_substrate = dict(DEFAULT_DS if ds_by_substrate is None else ds_by_substrate)
    gt = load_gating_table(gating_table)
    created_mets, created_rxns, report = [], [], []
    pseudo = {}

    sel = {k: select_genes(gt, k) for k in FAMILY_SETS}

    def M(cpd):
        return _get_met(model, cpd, "e0", created_mets)

    # pseudo-compound: anhydroglucose unit of cellulose
    if GLUCAN not in model.metabolites:
        gm = Metabolite(GLUCAN, formula="C6H10O5", charge=0, compartment="e0",
                        name="cellulose anhydroglucose unit (pseudo-compound, 1 glc-eq)")
        gm.notes["pseudo_compound"] = "1 beta-1,4-linked anhydroglucose unit of cellulose; polymer end groups ignored"
        model.add_metabolites([gm])
        created_mets.append(GLUCAN)
    glucan = model.metabolites.get_by_id(GLUCAN)
    pseudo[GLUCAN] = ("C6H10O5", 0)

    def add(rid, name, stoich, gpr, tier, families, notes, per_fam=None):
        if rid in model.reactions:
            model.remove_reactions([rid])
        r = Reaction(rid, name=name, lower_bound=0.0, upper_bound=1000.0)
        r.add_metabolites(stoich)
        model.add_reactions([r])
        r.gene_reaction_rule = gpr
        r.notes.update({"added_by": "extracellular.py", "gpr_evidence_tier": tier,
                        "families": ";".join(families), "note": notes})
        created_rxns.append(rid)
        el_db, ch_db, unk_db = balance(r, "db", pseudo)
        el_m, _, unk_m = balance(r, "model", pseudo)
        report.append({
            "reaction": rid, "name": name, "equation": r.build_reaction_string(use_metabolite_names=False),
            "equation_names": r.build_reaction_string(use_metabolite_names=True),
            "gpr": gpr, "n_genes": len(r.genes), "gpr_evidence_tier": tier, "families": ";".join(families),
            "genes_by_family": "; ".join(f"{f}:{','.join(g)}" for f, g in (per_fam or {}).items() if g),
            "element_imbalance_dbformulas": str(el_db) if el_db else "balanced",
            "charge_imbalance_dbcharges": ch_db, "unknown_formula": ";".join(unk_db),
            "element_imbalance_modelformulas": str(el_m) if el_m else "balanced",
            "notes": notes})
        return r

    # ---------------- (a) dextrins -------------------------------------------------------
    g_exo, t_exo, pf_exo = sel["dextrin_exo"]
    g_endo, t_endo, pf_endo = sel["dextrin_endo"]
    for n in (2, 3, 4, 5, 6):
        if n in (2, 3) and not include_extensions:
            continue
        ext = n in (2, 3)
        add(f"DEXEXO_DP{n}_e0",
            f"exo-hydrolysis of DP{n} malto-oligosaccharide to glucose (glucoamylase/alpha-glucosidase)",
            {M(MALTO[n]): -1, M(H2O): -(n - 1), M(GLC): n}, gpr_or(g_exo), t_exo, ["GH15", "GH31"],
            ("EXTENSION beyond brief (DP2/DP3); " if ext else "")
            + "lumped exo-acting hydrolysis; secreted GH31 may include ER glucosidase II (ER-resident)",
            pf_exo)
    endo = {4: {MALTO[4]: -1, H2O: -1, MALTO[2]: 2},
            5: {MALTO[5]: -1, H2O: -1, MALTO[2]: 1, MALTO[3]: 1},
            6: {MALTO[6]: -1, H2O: -2, MALTO[2]: 3}}
    for n, st in endo.items():
        add(f"DEXENDO_DP{n}_e0", f"endo-hydrolysis of DP{n} malto-oligosaccharide (alpha-amylase)",
            {M(c): v for c, v in st.items()}, gpr_or(g_endo), t_endo, ["GH13"],
            "GH13 rule excludes GH13_8/9 branching enzymes and GH13_25 GDE", pf_endo)

    # ---------------- (b) cellulose ------------------------------------------------------
    g_cel, t_cel, pf_cel = sel["cellulase"]
    g_ext, t_ext, pf_ext = sel["cellulase_ext"]
    g_lpmo, t_lpmo, pf_lpmo = sel["lpmo"]
    cel_genes = list(g_cel) + (list(g_ext) if include_extensions and t_ext == "gate_pass(secreted)" else [])
    cel_fams = ["GH5(cellulase subfam)", "GH6", "GH7", "GH12", "GH45"] + (["GH9", "GH48"] if include_extensions else [])
    note_cel = ("hydrolytic cellulases; GH5 limited to cellulase subfamilies GH5_1/2/4/5/22/25; "
                "Phchr GH45 gene_4671 rests on JGI CAZ_anno only (possible expansin-like)")
    pf_all = dict(pf_cel)
    if include_extensions:
        pf_all.update(pf_ext)
    if aa9_mode == "or":
        cel_genes += list(g_lpmo)
        cel_fams.append("AA9(OR)")
        pf_all.update(pf_lpmo)
        note_cel += ("; AA9 LPMO genes are OR-ed in as an alternative catalyst. LPMO actually needs O2 and an "
                     "electron donor (CDH AA3_1 / phenolics) and gives C1/C4-oxidised ends; that is NOT represented "
                     "in this mode (use aa9_mode='oxidative')")
    tier_cel = t_cel if t_cel == "gate_pass(secreted)" else t_cel
    add("CELLULASE_e0", "cellulose hydrolysis to cellobiose (endo/exo-glucanases, lumped)",
        {glucan: -2, M(H2O): -1, M(CELLOBIOSE): 1}, gpr_or(cel_genes), tier_cel, cel_fams, note_cel, pf_all)
    if aa9_mode == "oxidative":
        g_cdh, t_cdh, pf_cdh = sel["cdh"]
        gpr = f"({gpr_or(g_lpmo)}) and ({gpr_or(g_cdh)})" if g_lpmo and g_cdh else gpr_or(g_lpmo)
        lac = M(LACTONE)
        add("LPMO_CDH_e0", "LPMO (AA9) oxidative cleavage with CDH (AA3_1) oxidising cellobiose as electron donor",
            {glucan: -2, M(O2): -1, M(CELLOBIOSE): -1, lac: 2, M(H2O): 1}, gpr,
            f"AA9:{t_lpmo};CDH:{t_cdh}", ["AA9", "AA3_1"],
            "lumped: C1-oxidised product represented as cellobiono-1,5-lactone (cpd00801); lactone secreted, "
            "its hydrolysis/uptake not modelled", {**pf_lpmo, **pf_cdh})
        _add_exchange(model, lac, created_rxns)
    g_bg, t_bg, pf_bg = sel["bglu"]
    add("BGLU_e0", "extracellular beta-glucosidase: cellobiose hydrolysis",
        {M(CELLOBIOSE): -1, M(H2O): -1, M(GLC): 2}, gpr_or(g_bg), t_bg, ["GH1", "GH3"],
        "the draft also has gene-linked e0 cellobiose reactions (r0241_e0, r0202_e0, r0448_e0) that produce the "
        "custom-namespace glucose dglc-e_e0/DGLCe_e0, not cpd00027_e0; no cellobiose transporter exists, so no "
        "intracellular GH1 reaction was added", pf_bg)

    # ---------------- (c) cellulose acetate deacetylation --------------------------------
    g_ce, t_ce, pf_ce = sel["esterase"]
    for sub, ds in ds_by_substrate.items():
        if not (ds >= 0 and math.isfinite(ds)):
            raise ValueError(f"bad DS for {sub}: {ds}")
        mid = f"ca_unit_{sub}_e0"
        f = ca_formula(ds)
        if mid in model.metabolites:
            cm = model.metabolites.get_by_id(mid)
            cm.formula = f
        else:
            cm = Metabolite(mid, formula=f, charge=0, compartment="e0",
                            name=f"cellulose acetate anhydroglucose unit, DS={ds:g} ({sub}; {DS_PLACEHOLDER_NOTE})")
            model.add_metabolites([cm])
            created_mets.append(mid)
        cm.notes["DS"] = ds
        cm.notes["DS_status"] = DS_PLACEHOLDER_NOTE
        pseudo[mid] = (f, 0)
        add(f"CADEAC_{sub}_e0", f"cellulose acetate deacetylation ({sub}, DS={ds:g} PLACEHOLDER)",
            {cm: -1, M(H2O): -ds, glucan: 1, M(ACE): ds, M(HPLUS): ds}, gpr_or(g_ce), t_ce,
            ["CE1", "CE4", "CE5", "CE16"],
            f"DS={ds:g} is a {DS_PLACEHOLDER_NOTE}; activity of CE1/CE4/CE16 on cellulose acetate is an "
            "inference; CE5 (cutinase) had no gene in Phchr4_2", pf_ce)
        model.reactions.get_by_id(f"CADEAC_{sub}_e0").notes["DS"] = ds
        _add_exchange(model, cm, created_rxns)

    # exchanges for pseudo-compounds and new malto-oligosaccharide species
    _add_exchange(model, glucan, created_rxns)
    for cpd in (MALTO[5], MALTO[6]):
        _add_exchange(model, model.metabolites.get_by_id(f"{cpd}_e0"), created_rxns)

    # REVIEW FIX: BGLU_e0 links cellobiose to real glucose (cpd00027_e0), which activates a latent
    # carbon-creating draft route (RXN-2043_e0: 1 Cellulose cpd11746 [C6 unit] -> Cellodextrins cpd26683 [C24]).
    closed = close_carbon_creating_polymer_reactions(model)

    model.notes.setdefault("extracellular", {})
    model.notes["extracellular"] = {"ds_by_substrate": ds_by_substrate, "ds_status": DS_PLACEHOLDER_NOTE,
                                    "aa9_mode": aa9_mode, "created_metabolites": created_mets,
                                    "created_reactions": created_rxns, "organism": organism,
                                    "closed_draft_reactions": closed}
    for row in report:
        row["created_metabolites"] = ";".join(created_mets)
    return report


_C_RE = re.compile(r"C(\d*)(?![a-z])")


def _carbon_count(formula):
    """Carbon atoms in a formula, tolerating R groups (e.g. 'C24H40O19R2' -> 24). None if no formula."""
    if not formula:
        return None
    return float(sum(int(n) if n else 1 for n in _C_RE.findall(formula)))


POLYMER_CPDS = ("cpd11746", "cpd26683")   # Cellulose (stored as ONE C6 unit), Cellodextrins (C24)


def close_carbon_creating_polymer_reactions(model, cpds=POLYMER_CPDS, comp="e0"):
    """Close (0, 0) every non-boundary reaction touching the draft's cellulose/cellodextrin species whose
    carbon balance (model formulas, R groups ignored) is non-zero. Reactions with a formula-less
    participant are left untouched. Added by the review: in the draft, RXN-2043_e0 turns ONE cellulose
    unit (C6) into one cellodextrin (C24), so with BGLU_e0 present cpd11746 gave 120 ATP (4x glucose)
    and cellotriose 630 ATP. Returns a change log."""
    log = []
    seen = set()
    for c in cpds:
        mid = f"{c}_{comp}"
        if mid not in model.metabolites:
            continue
        for r in model.metabolites.get_by_id(mid).reactions:
            if r.boundary or r.id in seen:
                continue
            seen.add(r.id)
            dc, unknown = 0.0, False
            for met, coef in r.metabolites.items():
                n = _carbon_count(met.formula)
                if n is None:
                    unknown = True
                    break
                dc += coef * n
            if unknown or abs(dc) < 1e-9 or r.bounds == (0, 0):
                continue
            log.append({"reaction": r.id, "bounds_before": str(tuple(float(b) for b in r.bounds)), "bounds_after": "(0, 0)",
                        "carbon_created_per_unit_flux": dc, "gpr": r.gene_reaction_rule,
                        "equation": r.build_reaction_string(use_metabolite_names=True)[:200],
                        "reason": "draft polymer reaction is carbon-unbalanced (model formulas); closed by review"})
            r.bounds = (0.0, 0.0)
            r.notes["closed_by"] = "extracellular.close_carbon_creating_polymer_reactions (review fix)"
    return log


def gating_summary(gating_table):
    gt = load_gating_table(gating_table)
    rows = []
    for k in FAMILY_SETS:
        g, tier, pf = select_genes(gt, k)
        rows.append({"family_set": k, "group": FAMILY_SETS[k][0], "families": ";".join(FAMILY_SETS[k][1]),
                     "n_genes": len(g), "tier": tier, "genes": gpr_or(g),
                     "genes_by_family": "; ".join(f"{f}:{len(x)}" for f, x in pf.items())})
    return rows



# =========================================================================================
# Round 2 (pc_chain): mechanism-split extracellular reactions
# =========================================================================================
MECH_GPRS_TSV = "reaction_mechanism_gprs_{org}.tsv"
MECH_GENES_TSV = "reaction_mechanism_genes_{org}.tsv"


def _mech_tables(mech_gprs, mech_genes):
    g = mech_gprs if isinstance(mech_gprs, pd.DataFrame) else pd.read_csv(mech_gprs, sep="\t", comment="#", dtype=str)
    n = mech_genes if isinstance(mech_genes, pd.DataFrame) else pd.read_csv(mech_genes, sep="\t", comment="#", dtype=str)
    return g.set_index("mechanism"), n


def _recommended(n, mech, families=None):
    x = n[(n["mechanism"] == mech) & (n["in_gpr_recommended"].map(_truthy))]
    if families is not None:
        x = x[x["family"].isin(families)]
    per = {f: sorted(set(x[x.family == f].gene_id), key=_gene_sort_key) for f in sorted(set(x.family))}
    return sorted(set(x.gene_id), key=_gene_sort_key), per


def add_mechanism_reactions(model, mech_gprs, mech_genes, ds_by_substrate=None, include_extensions=True,
                            organism="Phchr4_2"):
    """One extracellular (e0) reaction per catalytic MECHANISM, GPR = cazyme_gating gpr_recommended (secreted,
    rule-included, exclude flags applied). All irreversible; element/charge balance reported (ModelSEED DB).

      CBH_e0          2 glucan_unit + H2O -> cellobiose          CBH (GH6, GH7; GH48 extension)
      EG_e0           2 glucan_unit + H2O -> cellobiose          EG  (GH5_5, GH12, GH45; GH9 extension)
                      (endo-cleavage lumped to its main soluble product; CBH and EG are separate reactions so
                       expression caps each mechanism by its own genes; same stoichiometry = parallel isozymes)
      BGL_e0          cellobiose + H2O -> 2 glucose                BGL (GH1, GH3)
      LPMO_CDH_e0     2 glucan_unit + O2 + cellobiose -> 2 cellobiono-1,5-lactone + H2O
                      GPR (LPMO AA9) and (CDH AA3_1). LPMO is a copper monooxygenase: one glycosidic bond is
                      cleaved with O2 + 2 e- (+2 H+), giving a C1-oxidised end (aldonolactone). The 2 e- come from
                      cellobiose dehydrogenase, the native extracellular LPMO partner in P. chrysosporium, which
                      oxidises cellobiose to the same lactone; coupling both in one reaction keeps the electron pair
                      balanced without an invented extracellular electron-carrier species (ascorbate is not a fungal
                      secreted reductant). The lactone is exported (no uptake/catabolism modelled), so in FBA this
                      route only costs carbon and O2: its real benefit (chain-end creation / accessibility) is
                      kinetic and belongs in dFBA.
      DEXEXO_DP{2..6}_e0  DPn + (n-1) H2O -> n glucose           dextrin genes of GH15/GH31
      DEXENDO_DP{4,5,6}_e0                                       dextrin genes of GH13
      CADEAC_<sub>_e0  ca_unit + DS H2O -> glucan_unit + DS acetate + DS H+    CE_acetyl_esterase (DS = PARAMETER;
                      defaults are PLACEHOLDERS)
    Mechanisms with applicable == 'N' or no recommended gene are skipped (reported)."""
    ds_by_substrate = dict(DEFAULT_DS if ds_by_substrate is None else ds_by_substrate)
    g, n = _mech_tables(mech_gprs, mech_genes)
    created_mets, created_rxns, report = [], [], []
    pseudo = {}

    def M(cpd):
        return _get_met(model, cpd, "e0", created_mets)

    if GLUCAN not in model.metabolites:
        gm = Metabolite(GLUCAN, formula="C6H10O5", charge=0, compartment="e0",
                        name="cellulose anhydroglucose unit (pseudo-compound, 1 glc-eq)")
        gm.notes["pseudo_compound"] = "1 beta-1,4-linked anhydroglucose unit of cellulose; polymer end groups ignored"
        model.add_metabolites([gm])
        created_mets.append(GLUCAN)
    glucan = model.metabolites.get_by_id(GLUCAN)
    pseudo[GLUCAN] = ("C6H10O5", 0)

    def add(rid, name, stoich, gpr, mech, families, notes, per_fam=None):
        if rid in model.reactions:
            model.remove_reactions([rid])
        r = Reaction(rid, name=name, lower_bound=0.0, upper_bound=1000.0)
        r.add_metabolites(stoich)
        model.add_reactions([r])
        r.gene_reaction_rule = gpr
        r.notes.update({"added_by": "extracellular.add_mechanism_reactions", "mechanism": mech,
                        "gpr_source": "cazyme_gating reaction_mechanism_gprs gpr_recommended",
                        "families": ";".join(families), "note": notes})
        created_rxns.append(rid)
        el_db, ch_db, unk_db = balance(r, "db", pseudo)
        el_m, _, _ = balance(r, "model", pseudo)
        report.append({"reaction": rid, "mechanism": mech, "name": name,
                       "equation": r.build_reaction_string(), "equation_names": r.build_reaction_string(True),
                       "gpr": gpr, "n_genes": len(r.genes), "families": ";".join(families),
                       "genes_by_family": "; ".join(f"{f}:{','.join(x)}" for f, x in (per_fam or {}).items() if x),
                       "element_imbalance_dbformulas": str(el_db) if el_db else "balanced",
                       "charge_imbalance_dbcharges": ch_db, "unknown_formula": ";".join(unk_db),
                       "element_imbalance_modelformulas": str(el_m) if el_m else "balanced", "notes": notes})
        return r

    def mech_ok(mech):
        return mech in g.index and str(g.loc[mech, "applicable"]).upper() == "Y"

    skipped = []
    # cellulose: CBH and EG
    for mech, rid, label in (("CBH", "CBH_e0", "cellobiohydrolase (exo, processive) cellulose -> cellobiose"),
                             ("EG", "EG_e0", "endo-beta-1,4-glucanase cellulose -> soluble cellodextrins (as cellobiose)")):
        genes, per = _recommended(n, mech)
        if not mech_ok(mech) or not genes:
            skipped.append(mech)
            continue
        add(rid, label, {glucan: -2, M(H2O): -1, M(CELLOBIOSE): 1}, gpr_or(genes), mech, sorted(per),
            "family-level CBH/EG call (GH6/GH7 also contain EGs; flagged FAMILY_LEVEL_CBH upstream); chain-end supply "
            "for CBH not modelled (needs EG/LPMO kinetically)", per)
    genes, per = _recommended(n, "BGL")
    if mech_ok("BGL") and genes:
        add("BGL_e0", "extracellular beta-glucosidase: cellobiose hydrolysis",
            {M(CELLOBIOSE): -1, M(H2O): -1, M(GLC): 2}, gpr_or(genes), "BGL", sorted(per),
            "gene_10423 (GH3, JGI 'beta-xylosidase') excluded upstream", per)
    else:
        skipped.append("BGL")
    g_l, per_l = _recommended(n, "LPMO")
    g_c, per_c = _recommended(n, "LPMO_electron_donor_CDH")
    if mech_ok("LPMO") and g_l:
        gpr = f"({gpr_or(g_l)}) and ({gpr_or(g_c)})" if g_c else gpr_or(g_l)
        lac = M(LACTONE)
        add("LPMO_CDH_e0", "LPMO (AA9) oxidative cleavage, electrons from CDH (AA3_1) oxidising cellobiose",
            {glucan: -2, M(O2): -1, M(CELLOBIOSE): -1, lac: 2, M(H2O): 1}, gpr, "LPMO+CDH", sorted(per_l) + sorted(per_c),
            "C1-oxidised product = cellobiono-1,5-lactone (cpd00801), exported; LPMO's accessibility benefit is kinetic",
            {**per_l, **per_c})
        _add_exchange(model, lac, created_rxns)
    else:
        skipped.append("LPMO")
    # dextrins
    g_exo, per_exo = _recommended(n, "dextrin", ["GH15", "GH31"])
    g_endo, per_endo = _recommended(n, "dextrin", ["GH13"])
    for k in (2, 3, 4, 5, 6):
        if k in (2, 3) and not include_extensions:
            continue
        if g_exo:
            add(f"DEXEXO_DP{k}_e0", f"exo-hydrolysis of DP{k} malto-oligosaccharide to glucose (glucoamylase/alpha-glucosidase)",
                {M(MALTO[k]): -1, M(H2O): -(k - 1), M(GLC): k}, gpr_or(g_exo), "dextrin(exo)", sorted(per_exo),
                ("EXTENSION (DP2/DP3); " if k in (2, 3) else "") + "GH31 gene_7072 (CDD GANAB, ER glucosidase II) excluded upstream",
                per_exo)
    endo = {4: {MALTO[4]: -1, H2O: -1, MALTO[2]: 2}, 5: {MALTO[5]: -1, H2O: -1, MALTO[2]: 1, MALTO[3]: 1},
            6: {MALTO[6]: -1, H2O: -2, MALTO[2]: 3}}
    for k, st in endo.items():
        if g_endo:
            add(f"DEXENDO_DP{k}_e0", f"endo-hydrolysis of DP{k} malto-oligosaccharide (alpha-amylase)",
                {M(c): v for c, v in st.items()}, gpr_or(g_endo), "dextrin(endo)", sorted(per_endo),
                "secreted hydrolytic GH13 only (GH13_22 Ags1 excluded upstream)", per_endo)
    # cellulose acetate deacetylation (DS parameter)
    g_ce, per_ce = _recommended(n, "CE_acetyl_esterase")
    for sub, ds in ds_by_substrate.items():
        if not (ds >= 0 and math.isfinite(ds)):
            raise ValueError(f"bad DS for {sub}: {ds}")
        mid = f"ca_unit_{sub}_e0"
        f = ca_formula(ds)
        if mid in model.metabolites:
            cm = model.metabolites.get_by_id(mid)
            cm.formula = f
        else:
            cm = Metabolite(mid, formula=f, charge=0, compartment="e0",
                            name=f"cellulose acetate anhydroglucose unit, DS={ds:g} ({sub}; {DS_PLACEHOLDER_NOTE})")
            model.add_metabolites([cm])
            created_mets.append(mid)
        cm.notes.update({"DS": ds, "DS_status": DS_PLACEHOLDER_NOTE, "formula_exact": f})
        pseudo[mid] = (f, 0)
        if g_ce:
            r = add(f"CADEAC_{sub}_e0", f"cellulose acetate deacetylation ({sub}, DS={ds:g} PLACEHOLDER)",
                    {cm: -1, M(H2O): -ds, glucan: 1, M(ACE): ds, M(HPLUS): ds}, gpr_or(g_ce), "CE_acetyl_esterase",
                    sorted(per_ce), f"DS={ds:g} is a {DS_PLACEHOLDER_NOTE}; CE1/CE16 activity on cellulose acetate is an "
                    "inference (CA_INFERENCE upstream); CE4 (low confidence) and CE5 (no gene) not in the GPR", per_ce)
            r.notes["DS"] = ds
        _add_exchange(model, cm, created_rxns)
    _add_exchange(model, glucan, created_rxns)
    for cpd in (MALTO[5], MALTO[6]):
        _add_exchange(model, model.metabolites.get_by_id(f"{cpd}_e0"), created_rxns)
    closed = close_carbon_creating_polymer_reactions(model)
    model.notes["extracellular"] = {"ds_by_substrate": ds_by_substrate, "ds_status": DS_PLACEHOLDER_NOTE,
                                    "builder": "add_mechanism_reactions", "skipped_mechanisms": skipped,
                                    "created_metabolites": created_mets, "created_reactions": created_rxns,
                                    "organism": organism, "closed_draft_reactions": closed}
    return report
