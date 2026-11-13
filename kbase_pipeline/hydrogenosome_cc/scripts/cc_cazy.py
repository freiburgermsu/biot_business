"""cc_cazy.py - extracellular CAZyme layer for C. churrovis (stage e of cc_chain.py).

GPRs come from the cazyme_gating mechanism split (cazyme_gating/reaction_mechanism_gprs_Caecom1.tsv;
read-only). Reactions (all e0, irreversible, hydrolytic):

  CELLULASE_e0   2 glucan_unit + H2O -> cellobiose
                 GPR (default gpr_mode='cellulosome'): (CBH dockerin genes) and (EG dockerin genes):
                 exo- AND endo-activity are both needed for crystalline cellulose, and in anaerobic
                 fungi both are carried on the cellulosome (dockerin-bearing, secreted). The free
                 secreted alternative (gpr_mode='secreted'): (CBH gpr_recommended) and (EG gpr_recommended).
  BGLU_e0        cellobiose + H2O -> 2 glucose          GPR: BGL gpr_recommended (13 genes, 1 dockerin)
  DEXEXO_DP{2..6}_e0  DPn + (n-1) H2O -> n glucose      GPR: dextrin gpr_recommended (GH13_28 + GH31)
  LPMO / CDH     NOT added: applicable = N (O2-dependent; anaerobe).
  glucan_unit_e0 pseudo-compound C6H10O5 (one anhydroglucose unit = 1 glucose equivalent) + EX_.

The GPRs do not change any FBA number here (no C. churrovis expression data); they matter for gene
KO / expression-constrained runs.
"""
import os
import re
import csv
import sys

from cobra import Metabolite, Reaction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hydrogenosome as hy  # noqa: E402

MECH_TSV = os.path.join(hy.PIPE, "cazyme_gating", "reaction_mechanism_gprs_Caecom1.tsv")
MALTO = {2: "cpd00179", 3: "cpd01262", 4: "cpd01399", 5: "cpd15495", 6: "cpd01329"}
GLC, H2O, CELLOBIOSE = "cpd00027", "cpd00001", "cpd00158"
GLUCAN = "glucan_unit_e0"
POLYMER_CPDS = ("cpd11746", "cpd26683")   # draft 'Cellulose' (stored as one C6 unit), 'Cellodextrins' (C24)


def load_mechanisms(path=MECH_TSV):
    with open(path) as fh:
        rows = list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))
    return {r["mechanism"]: r for r in rows}


def _paren(g):
    return f"({g})" if " or " in g else g


def _c_count(formula):
    if not formula:
        return None
    return float(sum(int(n) if n else 1 for n in re.findall(r"C(\d*)(?![a-z])", formula)))


def close_carbon_unbalanced_polymer_reactions(model, cpds=POLYMER_CPDS, comp="e0"):
    """Close every non-boundary e0 reaction touching the draft's cellulose / cellodextrin species whose
    carbon balance (model formulas, R ignored) is non-zero (extracellular_gapfill_pc review finding:
    RXN-2043 turns one C6 'Cellulose' unit into one C24 'Cellodextrins'). Returns a log."""
    log, seen = [], set()
    for c in cpds:
        mid = f"{c}_{comp}"
        if mid not in model.metabolites:
            continue
        for r in sorted(model.metabolites.get_by_id(mid).reactions, key=lambda x: x.id):
            if r.boundary or r.id in seen or r.bounds == (0, 0):
                continue
            seen.add(r.id)
            dc, unknown = 0.0, False
            for met, coef in r.metabolites.items():
                n = _c_count(met.formula)
                if n is None:
                    unknown = True
                    break
                dc += coef * n
            if unknown or abs(dc) < 1e-9:
                continue
            log.append({"reaction": r.id, "bounds_before": str(r.bounds), "bounds_after": "(0, 0)",
                        "carbon_created_per_unit_flux": dc, "gpr": r.gene_reaction_rule,
                        "equation": r.build_reaction_string(use_metabolite_names=True)[:200],
                        "reason": "draft polymer reaction is carbon-unbalanced with the model's formulas"})
            r.bounds = (0.0, 0.0)
            r.notes["cc_chain"] = (r.notes.get("cc_chain", "") + " | E_scenarios: closed (carbon-unbalanced polymer reaction)").strip(" |")
    return log


def _met(model, cpd, comp="e0"):
    mid = f"{cpd}_{comp}"
    if mid in model.metabolites:
        return model.metabolites.get_by_id(mid)
    return hy._ensure_met(model, cpd, comp)


def _exchange(model, met):
    rid = f"EX_{met.id}"
    if rid not in model.reactions:
        ex = model.add_boundary(met, type="exchange", reaction_id=rid, lb=0, ub=1000)
        ex.notes["added_by"] = "cc_cazy.py"
    return model.reactions.get_by_id(rid)


def add_cazyme_layer(model, gpr_mode="cellulosome", include_dextrin=True, include_cellulose=True):
    mech = load_mechanisms()
    rows = []
    created = []

    def add(rid, name, st, gpr, note):
        if rid in model.reactions:
            model.remove_reactions([rid])
        r = Reaction(rid, name=name, lower_bound=0.0, upper_bound=1000.0)
        r.add_metabolites(st)
        model.add_reactions([r])
        r = model.reactions.get_by_id(rid)
        r.gene_reaction_rule = gpr
        r.notes.update({"added_by": "cc_cazy.py", "gpr_source": "cazyme_gating/reaction_mechanism_gprs_Caecom1.tsv",
                        "note": note})
        mb = {k: v for k, v in r.check_mass_balance().items() if k not in ("charge",) and abs(v) > 1e-9}
        rows.append({"reaction": rid, "name": name, "equation": r.build_reaction_string(use_metabolite_names=True),
                     "gpr_mode": gpr_mode, "n_genes": len(r.genes), "gpr": gpr, "mass_balance": str(mb) if mb else "balanced",
                     "note": note})
        created.append(rid)

    if include_dextrin:
        d = mech["dextrin"]
        gpr = d["gpr_recommended"]
        for n in (2, 3, 4, 5, 6):
            add(f"DEXEXO_DP{n}_e0", f"exo-hydrolysis of DP{n} malto-oligosaccharide to glucose (alpha-glucosidase/amylase, lumped)",
                {_met(model, MALTO[n]): -1, _met(model, H2O): -(n - 1), _met(model, GLC): n}, gpr,
                f"dextrin mechanism gpr_recommended ({d['n_recommended']} genes: {d['secreted_by_family']}); lumped exo action")
        for cpd in (MALTO[5], MALTO[6]):
            _exchange(model, _met(model, cpd))
    if include_cellulose:
        if GLUCAN not in model.metabolites:
            gm = Metabolite(GLUCAN, formula="C6H10O5", charge=0, compartment="e0",
                            name="cellulose anhydroglucose unit (pseudo-compound, 1 glc-eq)")
            model.add_metabolites([gm])
        glucan = model.metabolites.get_by_id(GLUCAN)
        cbh, eg, bgl = mech["CBH"], mech["EG"], mech["BGL"]
        key = "gpr_secreted_dockerin" if gpr_mode == "cellulosome" else "gpr_recommended"
        gpr = f"{_paren(cbh[key])} and {_paren(eg[key])}"
        add("CELLULASE_e0", "cellulose hydrolysis to cellobiose (CBH + EG, lumped; cellulosome)",
            {glucan: -2, _met(model, H2O): -1, _met(model, CELLOBIOSE): 1}, gpr,
            f"gpr_mode={gpr_mode} ({key}): CBH {cbh['n_secreted_dockerin'] if gpr_mode == 'cellulosome' else cbh['n_recommended']} "
            f"genes AND EG {eg['n_secreted_dockerin'] if gpr_mode == 'cellulosome' else eg['n_recommended']} genes; "
            f"free secreted alternative: CBH {cbh['n_recommended']} / EG {eg['n_recommended']} (gpr_recommended); "
            "LPMO/CDH not applicable (O2); scaffoldin/cohesin not searched, so the cellulosome is not modelled as a complex")
        add("BGLU_e0", "extracellular beta-glucosidase: cellobiose hydrolysis",
            {_met(model, CELLOBIOSE): -1, _met(model, H2O): -1, _met(model, GLC): 2}, bgl["gpr_recommended"],
            f"BGL gpr_recommended ({bgl['n_recommended']} genes; {bgl['n_secreted_dockerin']} with dockerin)")
        _exchange(model, glucan)
    closed = close_carbon_unbalanced_polymer_reactions(model)
    return rows, closed, created
