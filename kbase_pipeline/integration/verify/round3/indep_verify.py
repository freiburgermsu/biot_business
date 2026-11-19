#!/usr/bin/env python
"""Independent adversarial verifier, integration round 3 (written by the round-3 verifier; does NOT reuse the chains'
audit code). Only data tables are shared: the pinned ModelSEED DB snapshot, the media JSONs, the KOfam gene table, and
(for COMPARISON ONLY) the chain's DB whitelist and its _orientation_vs_db matcher.

usage: python -I indep_verify.py --model M.json --org Pc|Cc --biomass bio1 --medium MaltExtract_aerobic.json
          [--supp '{"cpd01170": [-1, 1000]}'] --msdb DIR --gene-ko gene_ko_<org>.tsv --out DIR --tag TAG [--bt PATH]
Tests (all deterministic, sorted):
  A energy / redox creation from nothing, every compartment, O2 closed/open x H+ closed/open
  B O2 / H2O2 / O2- creation with O2 closed (simulation medium; and all organic uptakes open), every compartment
  C oxidant chemistry: structural oxidising-equivalent check; net O2 producers at the growth optimum (O2 open);
    max net O2 secretion
  D flux against the ModelSEED DB direction (own matcher: every compartment assignment, H+ ignored, then H2O too)
  E per-exchange ATP per carbon / per electron pair (aerobic and anaerobic)
  F carbon balance at the growth optimum + per-reaction C imbalance carrying flux
  G cysteine / spermidine / vitamin routes: de novo capacity, gene-less steps, KOfam genes for their ECs
  H latent loops (Pc): uniport probes c0<->m0, cyt c oxidoreductase directions, own ATP matrix
  I condensations still run in the hydrolysis direction (F1 completeness)
"""
import argparse, csv, glob, itertools, json, os, re, sys
import cobra
from cobra import Metabolite, Reaction

ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True); ap.add_argument("--org", required=True)
ap.add_argument("--biomass", default="bio1"); ap.add_argument("--medium", required=True)
ap.add_argument("--supp", default="{}"); ap.add_argument("--msdb", required=True)
ap.add_argument("--gene-ko", required=True); ap.add_argument("--out", required=True); ap.add_argument("--tag", required=True)
ap.add_argument("--bt", default="", help="path to atp_harness dir, for the comparison with the chain's matcher/whitelist")
ap.add_argument("--tests", default="ABCDEFGHI")
A = ap.parse_args()
os.makedirs(A.out, exist_ok=True)
TOL = 1e-6
H2O, HP, O2, H2O2, SUPO = "cpd00001", "cpd00067", "cpd00007", "cpd00025", "cpd00532"
INORG = ["cpd00001", "cpd00009", "cpd00011", "cpd00067", "cpd00013", "cpd00048", "cpd10515", "cpd00971", "cpd00205"]

model = cobra.io.load_json_model(A.model)
try:
    model.solver = "gurobi"; model.solver.problem.setParam("Threads", 4); model.solver.problem.setParam("OutputFlag", 0)
except Exception as e:  # noqa
    print("gurobi not set:", e)
BIO = A.biomass
SUMMARY = {"model": A.model, "tag": A.tag, "n_reactions": len(model.reactions), "n_genes": len(model.genes),
           "n_metabolites": len(model.metabolites),
           "n_orphan_metabolites": sum(1 for m in model.metabolites if not m.reactions)}


def base(m):
    return m.id.rsplit("_", 1)[0]


def wtsv(rows, name):
    p = os.path.join(A.out, f"{A.tag}_{name}")
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(p, "w", newline="") as fh:
        w = csv.DictWriter(fh, keys or ["empty"], delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def elements(m):
    f = m.formula or ""
    if not f or "R" in re.sub(r"(Rb|Ru|Rh|Re|Ra|Rn)", "", f):
        return None
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        out[el] = out.get(el, 0) + (int(n) if n else 1)
    return out


def carbons(m):
    e = elements(m)
    return None if e is None else e.get("C", 0)


def electrons(m):
    e = elements(m)
    if e is None:
        return None
    return 4 * e.get("C", 0) + e.get("H", 0) - 2 * e.get("O", 0) - 3 * e.get("N", 0) + 6 * e.get("S", 0) + 5 * e.get("P", 0) - (m.charge or 0)


def medium_bounds():
    d = json.load(open(A.medium))
    md = {c: (v["ex_lb"], v["ex_ub"]) for c, v in d.items()}
    md.update({k: tuple(v) for k, v in json.loads(A.supp).items()})
    return md


def set_exchanges(m, md, default=(0.0, 1000.0)):
    for r in m.reactions:
        if r.id.startswith("EX_"):
            r.bounds = default
    for c, b in md.items():
        rid = f"EX_{c}_e0"
        if rid in m.reactions:
            m.reactions.get_by_id(rid).bounds = b


def close_bio(m, keep=None):
    for r in m.reactions:
        if r.id.startswith("bio") and r.id != keep:
            r.bounds = (0.0, 0.0)


def opt(m):
    v = m.slim_optimize(error_value=float("nan"))
    return 0.0 if v != v else float(v)


def met(m, cpd, comp):
    mid = f"{cpd}_{comp}"
    return m.metabolites.get_by_id(mid) if mid in m.metabolites else None


def add_test(m, rid, stoich):
    r = Reaction(rid); r.bounds = (0, 1000); m.add_reactions([r]); r.add_metabolites(stoich); m.objective = r
    return r


def is_transport(r):
    return len({x.compartment for x in r.metabolites}) > 1


def geneless(r):
    return not r.gene_reaction_rule.strip()


# ---------------- DB ----------------
csv.field_size_limit(10 ** 9)
DB = {}
for f in sorted(glob.glob(os.path.join(A.msdb, "reaction_*.tsv"))):
    if not re.search(r"reaction_\d+\.tsv$", f):
        continue
    with open(f) as fh:
        rd = csv.reader(fh, delimiter="\t"); hdr = next(rd); ix = {h: i for i, h in enumerate(hdr)}
        for row in rd:
            if not row:
                continue
            g = lambda k: row[ix[k]] if ix[k] < len(row) else ""
            st = {}
            for t in g("stoichiometry").split(";"):
                p = t.split(":")
                if len(p) >= 3:
                    try:
                        st[(p[1], p[2])] = st.get((p[1], p[2]), 0) + float(p[0])
                    except ValueError:
                        pass
            DB[row[0]] = {"rev": g("reversibility"), "st": st, "name": g("name"),
                          "ec": sorted(e for e in g("ec_numbers").split("|") if re.match(r"^\d+\.", e))}


def my_db_orientation(r):
    """(+1/-1/0, mode). Try every injective map of DB compartment indices to the reaction's compartments; species sets
    must be equal after dropping H+ (mode 'exact') or H+ and H2O (mode 'h2o'); all shared coefficients same sign."""
    b = r.id.rsplit("_", 1)[0]
    rec = DB.get(b)
    if not rec or not rec["st"]:
        return 0, "not_in_db"
    rs = {}
    for x, c in r.metabolites.items():
        rs[(base(x), x.compartment)] = rs.get((base(x), x.compartment), 0) + c
    comps = sorted({k[1] for k in rs})
    idxs = sorted({k[1] for k in rec["st"]})
    for mode, ign in (("exact", {HP}), ("h2o", {HP, H2O})):
        res = set()
        if len(idxs) > len(comps):
            continue
        for perm in itertools.permutations(comps, len(idxs)):
            mp = dict(zip(idxs, perm))
            dbs = {(c, mp[i]): v for (c, i), v in rec["st"].items() if c not in ign}
            ms = {k: v for k, v in rs.items() if k[0] not in ign and abs(v) > 1e-12}
            if set(dbs) != set(ms) or not dbs:
                continue
            s = {1 if (ms[k] > 0) == (dbs[k] > 0) else -1 for k in dbs}
            if len(s) == 1:
                res.add(s.pop())
        if len(res) == 1:
            return res.pop(), mode
        if len(res) > 1:
            return 0, "ambiguous"
    return 0, "no_match"


def db_dir_model(r):
    b = r.id.rsplit("_", 1)[0]
    rec = DB.get(b)
    if not rec or rec["rev"] not in (">", "<"):
        return (rec or {}).get("rev", ""), ""
    o, mode = my_db_orientation(r)
    if o == 0:
        return "?" + mode, mode
    d = rec["rev"] if o == 1 else {">": "<", "<": ">"}[rec["rev"]]
    return d, mode


# ---------------- KOfam EC -> genes ----------------
EC_GENES = {}
with open(A.gene_ko) as fh:
    for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
        mm = re.search(r"\[EC:([^\]]+)\]", row.get("definition", "") or "")
        if mm:
            for e in mm.group(1).split():
                EC_GENES.setdefault(e, set()).add(row["gene_id"])


def kofam_genes_for(r):
    ecs = DB.get(r.id.rsplit("_", 1)[0], {}).get("ec", [])
    g = sorted({x for e in ecs for x in EC_GENES.get(e, ())})
    return ecs, g


# chain whitelist / matcher, for comparison only
WL, bt = set(), None
if A.bt:
    sys.path.insert(0, A.bt)
    os.environ.setdefault("BIOT_MSDB_DIR", A.msdb)
    import biot_model_tools as bt  # noqa
    WL = set(bt.DB_DIRECTION_WHITELIST)

PAIRS = [("ATP", {"cpd00002": -1, H2O: -1, "cpd00008": 1, "cpd00009": 1, HP: 1}),
         ("GTP", {"cpd00038": -1, H2O: -1, "cpd00031": 1, "cpd00009": 1, HP: 1}),
         ("UTP", {"cpd00062": -1, H2O: -1, "cpd00014": 1, "cpd00009": 1, HP: 1}),
         ("CTP", {"cpd00052": -1, H2O: -1, "cpd00096": 1, "cpd00009": 1, HP: 1}),
         ("PPi", {"cpd00012": -1, H2O: -1, "cpd00009": 2, HP: 1}),
         ("AcCoA", {"cpd00022": -1, H2O: -1, "cpd00010": 1, "cpd00029": 1, HP: 1}),
         ("NADH", {"cpd00004": -1, "cpd00003": 1, HP: 1}), ("NADPH", {"cpd00005": -1, "cpd00006": 1, HP: 1}),
         ("FADH2", {"cpd00982": -1, "cpd00015": 1}), ("FMNH2", {"cpd01270": -1, "cpd00050": 1}),
         ("Q6H2", {"cpd15291": -1, "cpd15290": 1}), ("QH2", {"cpd11665": -1, "cpd11669": 1}),
         ("Q8H2", {"cpd15561": -1, "cpd15560": 1}), ("Q9H2", {"cpd25914": -1, "cpd01351": 1}),
         ("MQ8H2", {"cpd15499": -1, "cpd15500": 1}), ("DMQ8H2", {"cpd15353": -1, "cpd15352": 1}),
         ("cytc_red", {"cpd00110": -1, "cpd00109": 1}), ("Fd_red", {"cpd11620": -1, "cpd11621": 1}),
         ("H2", {"cpd11640": -1}), ("GSH", {"cpd00042": -2, "cpd00111": 1})]
COMPS = sorted(c for c in model.compartments if c != "e0")


def stoich_in(m, d, comp):
    out = {}
    for c, v in d.items():
        x = met(m, c, comp)
        if x is None:
            return None
        out[x] = v
    return out


# ============ A ============
if "A" in A.tests:
    rows = []
    for o2 in ("closed", "open"):
        for hp in ("closed", "open"):
            with model:
                md = {c: (-1000.0, 1000.0) for c in INORG}
                md[HP] = (-1000.0, 1000.0) if hp == "open" else (0.0, 0.0)
                md[O2] = (-1000.0, 1000.0) if o2 == "open" else (0.0, 0.0)
                set_exchanges(model, md); close_bio(model)
                for comp in COMPS:
                    for lab, d in PAIRS:
                        st = stoich_in(model, d, comp)
                        if st is None:
                            continue
                        with model:
                            add_test(model, "TEST_A", st)
                            v = opt(model)
                        rows.append({"O2": o2, "H+": hp, "compartment": comp, "test": lab, "max": round(v, 6),
                                     "pass": v <= TOL})
    wtsv(rows, "A_energy_redox_creation.tsv")
    SUMMARY["A_tests"] = len(rows); SUMMARY["A_fail"] = [f"{r['O2']}/{r['H+']}/{r['compartment']}/{r['test']}={r['max']}" for r in rows if not r["pass"]]

# ============ B ============
if "B" in A.tests:
    rows = []
    md0 = medium_bounds()
    allopen = {}
    for r in model.reactions:
        if r.id.startswith("EX_"):
            allopen[r.id[3:-3]] = (-1000.0, 1000.0)
    for medname, mdb in (("simulation", md0), ("all_uptakes_open", allopen)):
        for hp in ("closed", "open"):
            with model:
                md = dict(mdb)
                for x in (O2, H2O2, SUPO):
                    md[x] = (0.0, 0.0)
                md[HP] = (-1000.0, 1000.0) if hp == "open" else (0.0, 0.0)
                set_exchanges(model, md); close_bio(model)
                for comp in sorted(c for c in model.compartments):
                    for lab, cpd in (("O2", O2), ("H2O2", H2O2), ("O2-", SUPO)):
                        x = met(model, cpd, comp)
                        if x is None:
                            continue
                        with model:
                            add_test(model, "TEST_B", {x: -1})
                            v = opt(model)
                        rows.append({"medium": medname, "H+": hp, "compartment": comp, "oxidant": lab, "max_demand": round(v, 6),
                                     "pass": v <= TOL})
    wtsv(rows, "B_oxidant_creation_O2closed.tsv")
    SUMMARY["B_tests"] = len(rows); SUMMARY["B_fail"] = [f"{r['medium']}/{r['H+']}/{r['compartment']}/{r['oxidant']}={r['max_demand']}" for r in rows if not r["pass"]]

# ============ growth optimum (simulation medium, O2 as in the medium) ============
md_sim = medium_bounds()
if A.org == "Cc":   # Cc: run the O2-open check with the Pc simulation-medium O2 bound (anaerobic medium has none)
    md_sim_o2 = dict(md_sim); md_sim_o2[O2] = (-100.0, 100.0)
else:
    md_sim_o2 = md_sim


def growth_solution(md):
    with model:
        set_exchanges(model, md); close_bio(model, BIO); model.objective = BIO
        g = opt(model)
        if g <= TOL:
            return g, None
        sol = cobra.flux_analysis.pfba(model, fraction_of_optimum=0.999)
        return g, sol.fluxes.to_dict()


g_sim, F_sim = growth_solution(md_sim)
SUMMARY["growth_simulation_medium"] = round(g_sim, 6)


def ox_eq(r):
    by = {}
    for x, c in r.metabolites.items():
        by[base(x)] = by.get(base(x), 0) + c
    return 4 * by.get(O2, 0) + 2 * by.get(H2O2, 0) + 3 * by.get(SUPO, 0), by


def is_cat_sod(by):
    return all(k in (O2, H2O2, SUPO, H2O, HP) for k, v in by.items() if abs(v) > 1e-12)


# ============ C ============
if "C" in A.tests:
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary:
            continue
        eq, by = ox_eq(r)
        no2 = by.get(O2, 0)
        fwd_ok, rev_ok = r.upper_bound > 0, r.lower_bound < 0
        viol = (eq > 1e-9 and fwd_ok) or (eq < -1e-9 and rev_ok)
        o2prod = (no2 > 1e-9 and fwd_ok) or (no2 < -1e-9 and rev_ok)
        if viol or (o2prod and not is_cat_sod(by)):
            rows.append({"reaction": r.id, "bounds": str(r.bounds), "net_ox_eq_fwd": eq, "net_O2_fwd": no2,
                         "oxidant_forming_direction_open": viol, "O2_producing_noncatalase_open": o2prod and not is_cat_sod(by),
                         "gpr": r.gene_reaction_rule[:80], "eq": r.build_reaction_string(True)[:200]})
    wtsv(rows, "C1_structural_oxidant_violations.tsv")
    SUMMARY["C1_structural_violations"] = [r["reaction"] for r in rows]
    # optimum with O2 open
    g_o2, F = growth_solution(md_sim_o2)
    rows2 = []
    cat_o2, ox_h2o2, other_h2o2, h2o2_cons_noncat = 0.0, 0.0, 0.0, 0.0
    if F:
        for r in sorted(model.reactions, key=lambda x: x.id):
            v = F.get(r.id, 0.0)
            if r.boundary or abs(v) < 1e-9:
                continue
            eq, by = ox_eq(r)
            n_o2, n_h = by.get(O2, 0) * v, by.get(H2O2, 0) * v
            if abs(n_o2) < 1e-12 and abs(n_h) < 1e-12 and abs(by.get(SUPO, 0)) < 1e-12:
                continue
            kind = "catalase/SOD" if is_cat_sod(by) else ("O2-consuming" if n_o2 < 0 else ("O2-producing" if n_o2 > 0 else "no O2"))
            if kind == "catalase/SOD":
                cat_o2 += max(n_o2, 0)
            elif n_o2 < 0 and n_h > 0:
                ox_h2o2 += n_h
            elif n_h > 0:
                other_h2o2 += n_h
            if kind != "catalase/SOD" and n_h < 0:
                h2o2_cons_noncat += -n_h
            rows2.append({"reaction": r.id, "flux": round(v, 8), "net_O2": round(n_o2, 8), "net_H2O2": round(n_h, 8),
                          "kind": kind, "name": (r.name or "")[:60], "eq": r.build_reaction_string(True)[:160]})
    wtsv(rows2, "C2_oxidant_fluxes_at_optimum_O2open.tsv")
    with model:
        md = dict(md_sim_o2); set_exchanges(model, md); close_bio(model)
        ex = model.reactions.get_by_id("EX_cpd00007_e0") if "EX_cpd00007_e0" in model.reactions else None
        if ex is not None:
            ex.bounds = (-1000.0, 1000.0); model.objective = ex; maxsec = opt(model)
        else:
            maxsec = 0.0
    SUMMARY["C2"] = {"growth_O2_open": round(g_o2, 6),
                     "noncatalase_O2_producers_at_optimum": [x["reaction"] for x in rows2 if x["kind"] == "O2-producing"],
                     "catalase_SOD_O2_out": round(cat_o2, 8), "H2O2_from_O2_consuming_oxidases": round(ox_h2o2, 8),
                     "H2O2_from_other_sources": round(other_h2o2, 8), "H2O2_consumed_noncatalase": round(h2o2_cons_noncat, 8),
                     "catalase_O2_le_half_oxidase_H2O2": cat_o2 <= 0.5 * ox_h2o2 + 1e-9,
                     "max_net_O2_secretion_O2_uptake_open": round(maxsec, 8)}

# ============ D ============
if "D" in A.tests:
    rows = []
    mism = []
    F = F_sim or {}
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id.startswith("bio") or not r.id.startswith("rxn"):
            continue
        d, mode = db_dir_model(r)
        chain = ""
        if bt is not None:
            try:
                chain = bt.db_direction(r)
            except Exception as e:  # noqa
                chain = "err"
        kind = ""
        if d in (">", "<") and chain in ("", "="):
            kind = "mine_directional_chain_undetermined"
        elif chain in (">", "<") and d not in (">", "<"):
            kind = "chain_directional_mine_undetermined"
        elif chain in (">", "<") and d in (">", "<") and chain != d:
            kind = "opposite"
        if kind and bt is not None:
            mism.append({"reaction": r.id, "kind": kind, "my_db_direction": d, "match_mode": mode, "chain_db_direction": chain,
                         "bounds": str(r.bounds), "gpr": r.gene_reaction_rule[:60], "eq": r.build_reaction_string(True)[:160]})
        if d not in (">", "<"):
            continue
        anti_open = (r.lower_bound < 0) if d == ">" else (r.upper_bound > 0)
        v = F.get(r.id, 0.0)
        anti_flux = (v < -TOL) if d == ">" else (v > TOL)
        if anti_open or anti_flux:
            b = r.id.rsplit("_", 1)[0]
            rows.append({"reaction": r.id, "db_dir_model_orientation": d, "match_mode": mode, "bounds": str(r.bounds),
                         "flux_at_optimum": round(v, 8), "anti_db_flux": anti_flux, "whitelisted": b in WL,
                         "chain_db_direction": chain, "gpr": r.gene_reaction_rule[:60], "name": (r.name or "")[:50],
                         "eq": r.build_reaction_string(True)[:160]})
    wtsv(rows, "D_anti_db.tsv"); wtsv(mism, "D_matcher_disagreements.tsv")
    SUMMARY["D"] = {"open_against_db_nonwhitelisted": [x["reaction"] for x in rows if not x["whitelisted"]],
                    "anti_db_flux_at_optimum": [f"{x['reaction']}({x['flux_at_optimum']},wl={x['whitelisted']})" for x in rows if x["anti_db_flux"]],
                    "matcher_disagreements": [f'{x["reaction"]}:{x["kind"]}:{x["my_db_direction"]}/{x["chain_db_direction"]}' for x in mism]}

# ============ E ============
if "E" in A.tests:
    rows = []
    with model:
        close_bio(model)
        atp = add_test(model, "TEST_ATPM", stoich_in(model, PAIRS[0][1], "c0"))
        exs = sorted((r for r in model.reactions if r.id.startswith("EX_")), key=lambda z: z.id)
        for aer in (True, False):
            for ex in exs:
                x = list(ex.metabolites)[0]
                nc = carbons(x)
                if base(x) in ("cpd00011",) or (nc is not None and nc == 0):
                    continue
                with model:
                    md = {c: (-1000.0, 1000.0) for c in INORG}
                    md[O2] = (-1000.0, 1000.0) if aer else (0.0, 0.0)
                    set_exchanges(model, md)
                    ex.bounds = (-1.0, 0.0)
                    model.objective = atp
                    v = opt(model)
                ne = electrons(x)
                rows.append({"aerobic": aer, "exchange": ex.id, "name": (x.name or "")[:40], "formula": x.formula, "C": nc,
                             "e_pairs": None if ne is None else ne / 2.0, "ATP_max": round(v, 6),
                             "ATP_per_C": None if not nc else round(v / nc, 4),
                             "ATP_per_epair": None if not ne else round(v / (ne / 2.0), 4)})
    for r in rows:
        lim = 3.0 if r["aerobic"] else 0.5
        r["flag"] = bool(r["C"] is None and r["ATP_max"] > TOL) or bool(r["ATP_per_epair"] is not None and r["ATP_per_epair"] > lim + 1e-6) \
            or bool(r["e_pairs"] is not None and r["e_pairs"] <= 0 and r["ATP_max"] > TOL)
    wtsv(rows, "E_atp_per_carbon.tsv")
    SUMMARY["E"] = {"rows": len(rows), "flagged": [f"{'aer' if r['aerobic'] else 'an'}:{r['exchange']}:{r['ATP_max']}:{r['ATP_per_epair']}" for r in rows if r["flag"]]}

# ============ F ============
if "F" in A.tests:
    F = F_sim or {}
    cin = cout = cbio = 0.0
    unknown = []
    bad = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        v = F.get(r.id, 0.0)
        if abs(v) < 1e-12:
            continue
        if r.id.startswith("EX_") or r.id.startswith("SK_"):
            x = list(r.metabolites)[0]
            if base(x) == "cpd11416":
                continue
            c = carbons(x)
            if c is None:
                unknown.append(r.id); continue
            if v < 0:
                cin += -v * c
            else:
                cout += v * c
        elif r.id.startswith("bio"):
            s = 0.0
            for x, co in r.metabolites.items():
                if base(x) == "cpd11416":
                    continue
                c = carbons(x)
                if c is None:
                    unknown.append(f"{r.id}:{x.id}"); continue
                s += -co * c
            cbio += s * v
        else:
            cs = [carbons(x) for x in r.metabolites]
            if any(c is None for c in cs):
                unknown.append(r.id); continue
            imb = sum(co * carbons(x) for x, co in r.metabolites.items())
            if abs(imb * v) > 1e-6:
                bad.append({"reaction": r.id, "C_imbalance_fwd": imb, "flux": round(v, 8), "C_created": round(imb * v, 8),
                            "gpr": r.gene_reaction_rule[:60], "eq": r.build_reaction_string(True)[:160]})
    wtsv(bad, "F_carbon_unbalanced_flux.tsv")
    SUMMARY["F"] = {"C_in": round(cin, 6), "C_out": round(cout, 6), "C_biomass": round(cbio, 6),
                    "residual": round(cin - cout - cbio, 6), "unbalanced_reactions_with_flux": [b["reaction"] for b in bad],
                    "unknown_formula_items_with_flux": sorted(set(unknown))[:40]}

# ============ G ============
TARGETS = {
    "L-cysteine": ("cpd00084", ["cpd00084", "cpd00381", "cpd00042", "cpd00111"]),
    "spermidine": ("cpd00264", ["cpd00264", "cpd00118", "cpd00558"]),
    "THF(folate)": ("cpd00087", ["cpd00393", "cpd00087", "cpd00330", "cpd00345", "cpd00443"]),
    "TPP(thiamine)": ("cpd00056", ["cpd00305", "cpd00056", "cpd00793"]),
    "FAD(riboflavin)": ("cpd00015", ["cpd00220", "cpd00050", "cpd00015"]),
    "CoA(pantothenate)": ("cpd00010", ["cpd00644", "cpd00010", "cpd00655"]),
    "PLP(pyridoxal)": ("cpd00016", ["cpd00215", "cpd00263", "cpd00217", "cpd00016", "cpd00478"]),
    "biotin": ("cpd00104", ["cpd00104"]),
    "NAD(nicotinate)": ("cpd00003", ["cpd00218", "cpd00133", "cpd00003", "cpd00006", "cpd00355"]),
    "L-methionine": ("cpd00060", ["cpd00060"]),
}
if "G" in A.tests:
    rows, steps = [], []
    md0 = medium_bounds()
    for lab, (tgt, closes) in TARGETS.items():
        with model:
            md = dict(md0)
            for c in closes:
                md[c] = (0.0, 1000.0)
            set_exchanges(model, md)
            close_bio(model, BIO); model.objective = BIO
            gro = opt(model)
            close_bio(model)
            x = met(model, tgt, "c0")
            if x is None:
                rows.append({"target": lab, "note": "no c0 metabolite"}); continue
            dm = add_test(model, "TEST_DM", {x: -1})
            mx = opt(model)
            # gene-supported only: block gene-less non-transport internal reactions
            with model:
                blocked = []
                for r in model.reactions:
                    if r.boundary or r.id.startswith(("bio", "TEST_", "SK_", "EX_")) or is_transport(r) or not geneless(r):
                        continue
                    if r.id in ("rxn13782_c0", "rxn13783_c0", "rxn13784_c0"):
                        continue
                    r.bounds = (0.0, 0.0); blocked.append(r.id)
                mx_gene = opt(model)
            route = []
            if mx > TOL:
                with model:
                    dm.bounds = (min(mx, 1.0) * 0.5, min(mx, 1.0) * 0.5)
                    model.objective = {}
                    try:
                        sol = cobra.flux_analysis.pfba(model, objective=dm, fraction_of_optimum=1.0)
                        fl = sol.fluxes
                        for r in sorted(model.reactions, key=lambda z: z.id):
                            v = fl[r.id]
                            if abs(v) > 1e-8 and not r.boundary and not r.id.startswith(("TEST_", "EX_", "SK_")):
                                route.append((r, v))
                    except Exception as e:  # noqa
                        rows.append({"target": lab, "note": f"pfba failed {e}"})
            gl = [(r, v) for r, v in route if geneless(r) and not is_transport(r)]
            for r, v in gl:
                ecs, genes = kofam_genes_for(r)
                steps.append({"target": lab, "reaction": r.id, "flux": round(v, 8), "name": (r.name or "")[:60], "db_ec": ",".join(ecs),
                              "kofam_genes_for_ec": " ".join(genes[:8]), "genes_exist_but_geneless": bool(genes),
                              "eq": r.build_reaction_string(True)[:180]})
            rows.append({"target": lab, "growth_target_uptakes_closed": round(gro, 6), "max_de_novo": round(mx, 6),
                         "max_de_novo_gene_supported_only": round(mx_gene, 6), "route_reactions": len(route),
                         "route_geneless_nontransport": len(gl),
                         "geneless_with_kofam_gene": sum(1 for r, _ in gl if kofam_genes_for(r)[1]),
                         "route_ids": " ".join(r.id for r, _ in route)[:3000]})
    wtsv(rows, "G_routes.tsv"); wtsv(steps, "G_geneless_steps.tsv")
    SUMMARY["G"] = [{k: v for k, v in r.items() if k != "route_ids"} for r in rows]
    SUMMARY["G_geneless_with_genes"] = sorted({f"{s['target']}:{s['reaction']}:{s['db_ec']}:{s['kofam_genes_for_ec']}" for s in steps if s["genes_exist_but_geneless"]})

# ============ H ============
if "H" in A.tests:
    rows = []

    def atp_max(md, extra=None, kos=()):
        with model:
            set_exchanges(model, md); close_bio(model)
            for rid in kos:
                if rid in model.reactions:
                    model.reactions.get_by_id(rid).bounds = (0, 0)
            for rid, st, b in (extra or []):
                rr = Reaction(rid); rr.bounds = b; model.add_reactions([rr]); rr.add_metabolites(st)
            add_test(model, "TEST_ATPM", stoich_in(model, PAIRS[0][1], "c0"))
            return opt(model)

    base_md = {c: (-1000.0, 1000.0) for c in INORG}
    conds = {"glucose_aerobic": ("cpd00027", True), "glucose_anaerobic": ("cpd00027", False), "acetate_aerobic": ("cpd00029", True),
             "acetate_anaerobic": ("cpd00029", False), "nocarbon_aerobic": (None, True)}
    for lab, (c, aer) in conds.items():
        md = dict(base_md); md[O2] = (-1000.0, 1000.0) if aer else (0.0, 0.0)
        if c:
            md[c] = (-1.0, -1.0)
        rows.append({"probe": f"ATP_{lab}", "value": round(atp_max(md), 6)})
    noc = dict(base_md); noc[O2] = (-1000.0, 1000.0)
    probes = ["cpd00020", "cpd00159", "cpd00221", "cpd00130", "cpd00032", "cpd00137", "cpd00024", "cpd00036", "cpd00106",
              "cpd00023", "cpd00041", "cpd00029", "cpd00080", "cpd00095", "cpd00009", "cpd00054", "cpd00033", "cpd00035",
              "cpd00022", "cpd00100"]
    allx = []
    for p in probes:
        a, b = met(model, p, "c0"), met(model, p, "m0")
        if a is None or b is None:
            continue
        st = {a: -1, b: 1}
        allx.append((f"PROBE_{p}", st, (-1000.0, 1000.0)))
        rows.append({"probe": f"nocarbon_aerobic+free_uniport_{p}_c0m0", "value": round(atp_max(noc, [(f"PROBE_{p}", st, (-1000.0, 1000.0))]), 6)})
    rows.append({"probe": "nocarbon_aerobic+ALL_free_uniports", "value": round(atp_max(noc, allx), 6)})
    gmd = dict(base_md); gmd[O2] = (-1000.0, 1000.0); gmd["cpd00027"] = (-1.0, -1.0)
    rows.append({"probe": "glucose_aerobic+ALL_free_uniports", "value": round(atp_max(gmd, allx), 6)})
    # cyt c oxidoreductases (substrate:cyt c, not CIII/CIV): allowed direction must reduce cyt c
    cyt = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        by = {}
        for x, co in r.metabolites.items():
            by[base(x)] = by.get(base(x), 0) + co
        if "cpd00109" in by and abs(by["cpd00109"]) > 1e-12 and not r.boundary:
            red_fwd = by["cpd00109"] < 0   # forward consumes ferricytochrome c = reduces cyt c
            ox_dir_open = (r.lower_bound < 0) if red_fwd else (r.upper_bound > 0)
            cyt.append({"reaction": r.id, "bounds": str(r.bounds), "cytc_oxidising_direction_open": ox_dir_open,
                        "gpr": r.gene_reaction_rule[:60], "eq": r.build_reaction_string(True)[:180]})
    wtsv(cyt, "H_cytc_reactions.tsv")
    # Cyb2 reversibility test (loop identity)
    if "rxn00145_m0" in model.reactions:
        with model:
            model.reactions.rxn00145_m0.bounds = (-1000.0, 1000.0)
            rows.append({"probe": "nocarbon_aerobic+Cyb2_reversible(MPC present)", "value": round(atp_max(noc), 6)})
            rows.append({"probe": "nocarbon_aerobic+Cyb2_reversible+free_pyruvate_uniport", "value": round(atp_max(noc, [allx[0]] if allx and allx[0][0] == "PROBE_cpd00020" else []), 6)})
    wtsv(rows, "H_loop_probes.tsv")
    SUMMARY["H"] = {r["probe"]: r["value"] for r in rows}
    SUMMARY["H_cytc_oxidising_open"] = [c["reaction"] for c in cyt if c["cytc_oxidising_direction_open"]]

# ============ I ============
if "I" in A.tests:
    rows = []
    for r in sorted(model.reactions, key=lambda x: x.id):
        if r.boundary or r.id.startswith("bio") or is_transport(r):
            continue
        by = {}
        for x, co in r.metabolites.items():
            by[base(x)] = by.get(base(x), 0) + co
        w = by.get(H2O, 0)
        if abs(w) < 1e-12:
            continue
        fwd, rev = r.upper_bound > 0, r.lower_bound < 0
        if fwd and rev:
            continue
        h2o_consumed_dir = (w < 0 and fwd) or (w > 0 and rev)
        if not h2o_consumed_dir:
            continue
        b = r.id.rsplit("_", 1)[0]
        ecs = DB.get(b, {}).get("ec", [])
        gene_ecs = sorted({e for g in r.genes for e, gs in EC_GENES.items() if g.id in gs})
        allec = sorted(set(ecs) | set(gene_ecs))
        nm = (r.name or DB.get(b, {}).get("name", ""))
        susp = (allec and not any(e.startswith("3.") for e in allec)) or re.search(r"synth|ligase|lyase", nm, re.I)
        if susp:
            rows.append({"reaction": r.id, "bounds": str(r.bounds), "db_ec": ",".join(ecs), "gene_ec": ",".join(gene_ecs[:6]),
                         "db_rev": DB.get(b, {}).get("rev", ""), "name": nm[:60], "gpr": r.gene_reaction_rule[:60],
                         "eq": r.build_reaction_string(True)[:180]})
    wtsv(rows, "I_h2o_consuming_onedir_nonhydrolase.tsv")
    SUMMARY["I_count"] = len(rows)

with open(os.path.join(A.out, f"{A.tag}_summary.json"), "w") as fh:
    json.dump(SUMMARY, fh, indent=1, sort_keys=True, default=str)
print(json.dumps(SUMMARY, indent=1, sort_keys=True, default=str)[:20000])
