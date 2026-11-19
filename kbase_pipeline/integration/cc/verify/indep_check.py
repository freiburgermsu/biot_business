"""Independent adversarial checks of the cc_full Caecom1 models (own code; no reuse of builder audit functions).
usage: python -I indep_check.py <model.json> [<model.json> ...] --out <dir> [--quick]
Written by the adversarial verification (2026-11-13). Tests (all with own LP set-up): ATP/GTP/CTP/UTP/PPi and reduced-
carrier drains from nothing in every compartment (H+ open/closed x O2 closed/offered, inorganic uptakes only); O2/H2O2/
superoxide demand with their exchanges closed; per-exchange ATP-per-carbon ceilings; DB-forbidden open bounds and DB-
forbidden flux at maximum growth (own H+/H2O-tolerant orientation); carbon balance; GPR genes vs the Caecom1 GFF.
"""
import os, sys, re, json, glob, csv, argparse, logging, warnings, math
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")
import cobra
from cobra import Reaction

ap = argparse.ArgumentParser()
ap.add_argument("models", nargs="+")
ap.add_argument("--out", required=True)
ap.add_argument("--db", default="/home/freiburger/Documents/biot_business/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry")
ap.add_argument("--gff", default="/home/freiburger/Documents/biot_business/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3")
ap.add_argument("--medium", default="/home/freiburger/Documents/biot_business/kbase_pipeline/media/out/MaltExtract_anaerobic.json")
ap.add_argument("--quick", action="store_true")
A = ap.parse_args()
os.makedirs(A.out, exist_ok=True)
TOL = 1e-6

# ---------------- DB ----------------
DB = {}
for f in sorted(glob.glob(os.path.join(A.db, "reaction_*.tsv"))):
    with open(f) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            st = {}
            for t in (row["stoichiometry"] or "").split(";"):
                if not t:
                    continue
                p = t.split(":")
                if len(p) < 3:
                    continue
                st[(p[1], int(p[2]))] = st.get((p[1], int(p[2])), 0) + float(p[0])
            DB[row["id"]] = (row["reversibility"], st, row["name"])

def base(mid):
    return mid.rsplit("_", 1)[0]

def db_orient(r):
    """+1 if model forward == DB forward, -1 if reversed, 0 unknown. Uses compounds other than H+/H2O."""
    b = base(r.id)
    if b not in DB:
        return None, 0
    rev, st, _ = DB[b]
    mcomp = sorted({m.compartment for m in r.metabolites})
    dbidx = sorted({i for (_, i) in st})
    best = 0
    import itertools
    for perm in itertools.permutations(mcomp, len(dbidx)) if len(mcomp) >= len(dbidx) else []:
        mp = dict(zip(dbidx, perm))
        mstoich = {}
        for m, c in r.metabolites.items():
            mstoich[(base(m.id), m.compartment)] = mstoich.get((base(m.id), m.compartment), 0) + c
        sgn = set(); ok = True
        for (cpd, i), c in st.items():
            if cpd in ("cpd00067", "cpd00001"):
                continue
            mc = mstoich.get((cpd, mp[i]))
            if mc is None or abs(mc) < 1e-12:
                ok = False; break
            sgn.add(1 if mc * c > 0 else -1)
        if ok and len(sgn) == 1:
            best = sgn.pop(); break
    return rev, best

def forbidden_sign(r):
    """Return sign of the model-orientation flux the DB forbids (+1 forward forbidden, -1 reverse forbidden), or 0."""
    rev, o = db_orient(r)
    if rev not in (">", "<") or o == 0:
        return 0
    allowed = (1 if rev == ">" else -1) * o
    return -allowed

# ---------------- helpers ----------------
def elem(f):
    if not f:
        return None
    d = {}
    for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        d[e] = d.get(e, 0) + (int(n) if n else 1)
    return d

INORG_OK = {"cpd00001", "cpd00067", "cpd00009", "cpd00048", "cpd00013", "cpd00205", "cpd00971", "cpd00254",
            "cpd00063", "cpd00099", "cpd10515", "cpd10516", "cpd00030", "cpd00034", "cpd00058", "cpd00149",
            "cpd11574", "cpd00011", "cpd00242", "cpd00244", "cpd00305x"}
O2, H2O2, SUPEROX = "cpd00007", "cpd00025", "cpd00532"

def set_env(m, mode, hplus=True, o2=False, extra=None):
    for r in m.boundary:
        if r.id.startswith("EX_"):
            b = base(r.reactants[0].id if r.reactants else r.products[0].id) if r.metabolites else ""
            if mode == "all_open":
                r.bounds = (-1000, 1000)
            elif mode == "inorganic":
                r.bounds = (-1000, 1000) if b in INORG_OK else (0, 1000)
            elif mode == "closed":
                r.bounds = (0, 1000)
        elif r.id.startswith(("SK_", "DM_")):
            r.bounds = (0, 0)  # SK_/DM_ closed (rxn1378x token sinks left as stored)
    for r in m.reactions:
        if r.id.startswith("bio"):
            r.bounds = (0, 0)
    def setex(cpd, bnd):
        rid = f"EX_{cpd}_e0"
        if rid in m.reactions:
            m.reactions.get_by_id(rid).bounds = bnd
    setex("cpd00067", (-1000, 1000) if hplus else (0, 0))
    setex(O2, (-1000, 1000) if o2 else (0, 0))
    if extra:
        for k, v in extra.items():
            setex(k, v)

def add_test(m, name, stoich_ids):
    r = Reaction(name, lower_bound=0, upper_bound=1000)
    mets = {}
    for mid, c in stoich_ids.items():
        if mid not in m.metabolites:
            return None
        mets[m.metabolites.get_by_id(mid)] = c
    r.add_metabolites(mets)
    m.add_reactions([r])
    return r

def route(m, top=12):
    try:
        f = cobra.flux_analysis.pfba(m).fluxes
    except Exception as e:
        return f"pfba_fail {e}"
    return " ".join(f"{k}:{round(v,3)}" for k, v in sorted(f.items(), key=lambda t: -abs(t[1]))[:top] if abs(v) > 1e-7)

def maxobj(m, rxn):
    m.objective = rxn
    v = m.slim_optimize(error_value=float("nan"))
    return 0.0 if v != v else float(v)

ENERGY = {  # name: stoich (base ids, compartment substituted)
    "ATP": {"cpd00002": -1, "cpd00001": -1, "cpd00008": 1, "cpd00009": 1, "cpd00067": 1},
    "GTP": {"cpd00038": -1, "cpd00001": -1, "cpd00031": 1, "cpd00009": 1, "cpd00067": 1},
    "CTP": {"cpd00052": -1, "cpd00001": -1, "cpd00096": 1, "cpd00009": 1, "cpd00067": 1},
    "UTP": {"cpd00062": -1, "cpd00001": -1, "cpd00014": 1, "cpd00009": 1, "cpd00067": 1},
    "PPi": {"cpd00012": -1, "cpd00001": -1, "cpd00009": 2, "cpd00067": 1},
    "NADH": {"cpd00004": -1, "cpd00003": 1, "cpd00067": 1},
    "NADPH": {"cpd00005": -1, "cpd00006": 1, "cpd00067": 1},
    "FADH2": {"cpd00982": -1, "cpd00015": 1, "cpd00067": 2},
    "Fdred": {"cpd11620": -1, "cpd11621": 1},
    "QH2(cpd11665)": {"cpd11665": -1, "cpd11669": 1},
    "UQ9H2": {"cpd25914": -1, "cpd01351": 1},
    "UQ8H2": {"cpd15561": -1, "cpd15560": 1},
    "cytc2+": {"cpd00110": -1, "cpd00109": 1},
    "GSH": {"cpd00042": -2, "cpd00111": 1, "cpd00067": 2},
    "Trx_red": {"cpd11421": -1, "cpd11422": 1},
    "H2": {"cpd11640": -1, "cpd00067": 2},  # H2 -> 2H+ (electron drain)
    "H+_free": {"cpd00067": -1},          # free proton production (with H+ exchange closed)
}

def energy_tests(m, label, rows):
    comps = sorted({x.compartment for x in m.metabolites})
    for envname, kw in (("Hopen_O2closed", dict(hplus=True, o2=False)), ("Hclosed_O2closed", dict(hplus=False, o2=False)),
                        ("Hopen_O2offered", dict(hplus=True, o2=True)), ("Hclosed_O2offered", dict(hplus=False, o2=True))):
        for tname, st in ENERGY.items():
            if tname == "H+_free" and kw["hplus"]:
                continue
            for c in comps:
                ids = {f"{k}_{c}": v for k, v in st.items()}
                with m:
                    set_env(m, "inorganic", **kw)
                    t = add_test(m, f"TEST_{tname}_{c}", ids)
                    if t is None:
                        continue
                    v = maxobj(m, t)
                    rt = ""
                    if v > TOL:
                        t.bounds = (min(v, 1), min(v, 1)); m.objective = m.problem.Objective(0)
                        rt = route(m)
                    rows.append(dict(model=label, test=f"from_nothing_{tname}", env=envname, comp=c, value=round(v, 6),
                                     PASS=v <= TOL, route=rt))

def oxidant_tests(m, label, rows, sim_medium):
    for medname in ("all_uptakes_open", "simulation_medium"):
        for cpd, nm in ((O2, "O2"), (H2O2, "H2O2"), (SUPEROX, "superoxide")):
            for met in sorted([x for x in m.metabolites if base(x.id) == cpd], key=lambda x: x.id):
                for hp in (True, False):
                    with m:
                        if medname == "all_uptakes_open":
                            set_env(m, "all_open", hplus=hp, o2=False)
                        else:
                            set_env(m, "closed", hplus=hp, o2=False)
                            for k, (lb, ub) in sim_medium.items():
                                rid = f"EX_{k}_e0"
                                if rid in m.reactions and k != O2:
                                    m.reactions.get_by_id(rid).bounds = (lb, ub)
                            if not hp and "EX_cpd00067_e0" in m.reactions:
                                m.reactions.get_by_id("EX_cpd00067_e0").bounds = (0, 0)
                        for x in (O2, H2O2, SUPEROX):
                            rid = f"EX_{x}_e0"
                            if rid in m.reactions:
                                m.reactions.get_by_id(rid).bounds = (0, 0)
                        t = add_test(m, f"TEST_DM_{met.id}", {met.id: -1})
                        v = maxobj(m, t)
                        rt = ""
                        if v > TOL:
                            t.bounds = (min(v, 1), min(v, 1)); m.objective = m.problem.Objective(0)
                            rt = route(m)
                        rows.append(dict(model=label, test=f"oxidant_creation_{nm}", env=f"{medname}_H{'open' if hp else 'closed'}",
                                         comp=met.compartment, value=round(v, 6), PASS=v <= TOL, route=rt))

def carbon_of(met):
    e = elem(met.formula)
    return None if e is None else e.get("C", 0)

def atp_per_carbon(m, label, rows):
    exs = [r for r in m.reactions if r.id.startswith("EX_") and len(r.metabolites) == 1]
    for o2 in (False, True):
        for r in sorted(exs, key=lambda x: x.id):
            met = list(r.metabolites)[0]
            nC = carbon_of(met)
            if not nC or base(met.id) in ("cpd00011", "cpd00242"):
                continue
            c = "c0"
            with m:
                set_env(m, "inorganic", hplus=True, o2=o2)
                r.bounds = (-1.0, 1000)
                t = add_test(m, "TEST_ATP_c0", {f"{k}_c0": v for k, v in ENERGY["ATP"].items()})
                v = maxobj(m, t)
            if v > TOL or o2 is False:
                rows.append(dict(model=label, exchange=r.id, name=met.name, C=nC, O2=o2, ATP_per_mol=round(v, 4),
                                 ATP_per_C=round(v / nC, 4)))

def carbon_balance_and_db_flux(m, label, sim_medium, variant, rows_db, rows_cb, rows_imb):
    with m:
        set_env(m, "closed", hplus=True, o2=False)
        for k, (lb, ub) in sim_medium.items():
            rid = f"EX_{k}_e0"
            if rid in m.reactions:
                m.reactions.get_by_id(rid).bounds = (lb, ub)
        sup = {"ergosterol": "cpd01170", "hemin": "cpd00028"}
        for key, cpd in sup.items():
            if key in variant and f"EX_{cpd}_e0" in m.reactions:
                m.reactions.get_by_id(f"EX_{cpd}_e0").bounds = (-1, 1000)
        bio = m.reactions.get_by_id(variant)
        bio.bounds = (0, 1000)
        if "SK_cpd11416_c0" in m.reactions:
            m.reactions.get_by_id("SK_cpd11416_c0").bounds = (0, 1000)
        m.objective = bio
        mu = m.slim_optimize(error_value=0.0)
        f = cobra.flux_analysis.pfba(m).fluxes if mu > 1e-9 else None
        rows_cb.append(dict(model=label, variant=variant, growth=round(mu, 6)))
        if f is None:
            return
        # DB direction at optimum
        for r in m.reactions:
            v = f[r.id]
            if abs(v) < 1e-8 or r.boundary or r.id.startswith("bio"):
                continue
            fs = forbidden_sign(r)
            if fs != 0 and v * fs > 0:
                rev, o = db_orient(r)
                rows_db.append(dict(model=label, reaction=r.id, flux=round(v, 6), db_rev=rev, orient=o,
                                    name=r.name, gpr=r.gene_reaction_rule[:80], eq=r.build_reaction_string(True)[:160]))
        # carbon balance over exchanges + biomass
        cin = cout = 0.0; unknown = []
        for r in m.reactions:
            v = f[r.id]
            if abs(v) < 1e-9:
                continue
            if r.boundary:
                met = list(r.metabolites)[0]; nC = carbon_of(met)
                if nC is None:
                    unknown.append(r.id); continue
                if v < 0: cin += -v * nC
                else: cout += v * nC
        bC = 0.0; bunk = []
        for met, c in bio.metabolites.items():
            nC = carbon_of(met)
            if nC is None:
                bunk.append(met.id); continue
            bC += -c * nC
        bflux = f[bio.id]
        # internal C imbalance (reactions carrying flux)
        imb_total = 0.0
        for r in m.reactions:
            v = f[r.id]
            if abs(v) < 1e-9 or r.boundary or r.id.startswith("bio"):
                continue
            s = 0.0; ok = True
            for met, c in r.metabolites.items():
                nC = carbon_of(met)
                if nC is None:
                    ok = False; break
                s += c * nC
            if not ok:
                rows_imb.append(dict(model=label, reaction=r.id, flux=round(v, 6), C_imbalance="formula_missing",
                                     created_C=""))
                continue
            if abs(s) > 1e-6:
                imb_total += s * v
                rows_imb.append(dict(model=label, reaction=r.id, flux=round(v, 6), C_imbalance=s, created_C=round(s * v, 6)))
        rows_cb[-1].update(C_uptake=round(cin, 4), C_export=round(cout, 4), biomass_C_per_flux=round(bC, 4),
                           biomass_C=round(bC * bflux, 4), residual_in_minus_out_minus_biomass=round(cin - cout - bC * bflux, 4),
                           internal_C_created=round(imb_total, 5), boundary_formula_missing=";".join(unknown),
                           biomass_formula_missing=";".join(bunk))

def gff_genes():
    s = set()
    with open(A.gff) as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) > 8 and p[2] == "gene":
                mm = re.search(r"ID=(gene_\d+)", p[8])
                if mm: s.add(mm.group(1))
    return s

def write(rows, name):
    if not rows:
        open(os.path.join(A.out, name), "w").write("")
        return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(os.path.join(A.out, name), "w") as fh:
        w = csv.DictWriter(fh, keys, delimiter="\t"); w.writeheader(); w.writerows(rows)

def main():
    sim = {k: (v["ex_lb"], v["ex_ub"]) for k, v in json.load(open(A.medium)).items()}
    G = gff_genes()
    E, OX, APC, DBF, CB, IMB, GENE, BND = [], [], [], [], [], [], [], []
    for p in A.models:
        label = os.path.basename(p).replace(".json", "")
        m = cobra.io.load_json_model(p)
        m.solver = "gurobi"
        try:
            m.solver.problem.Params.Threads = 4
        except Exception:
            pass
        print(label, len(m.reactions), flush=True)
        # genes
        bad = [g.id for g in m.genes if not re.fullmatch(r"gene_\d+", g.id)]
        missing = [g.id for g in m.genes if g.id not in G]
        GENE.append(dict(model=label, n_genes=len(m.genes), not_gene_N=";".join(sorted(bad)), not_in_gff=";".join(sorted(missing))))
        # bounds-level DB violations (own orientation)
        for r in m.reactions:
            if r.boundary or r.id.startswith("bio") or r.bounds == (0, 0):
                continue
            fs = forbidden_sign(r)
            if fs == 0:
                continue
            if (fs > 0 and r.upper_bound > 0) or (fs < 0 and r.lower_bound < 0):
                BND.append(dict(model=label, reaction=r.id, bounds=str(r.bounds), db=db_orient(r), name=r.name,
                                gpr=r.gene_reaction_rule[:60], eq=r.build_reaction_string(True)[:160]))
        energy_tests(m, label, E)
        oxidant_tests(m, label, OX, sim)
        variants = [r.id for r in m.reactions if r.id.startswith("bio1_")]
        if not A.quick:
            atp_per_carbon(m, label, APC)
        for v in variants or ["bio1"]:
            if v == "bio1" and variants:
                continue
            # only check the variant matching the file name when present
            if variants and v not in label and "final" in label:
                continue
            carbon_balance_and_db_flux(m, label, sim, v, DBF, CB, IMB)
        write(E, "energy.tsv"); write(OX, "oxidant.tsv"); write(APC, "atp_per_carbon.tsv"); write(DBF, "db_flux_at_opt.tsv")
        write(CB, "carbon_balance.tsv"); write(IMB, "c_imbalanced_flux.tsv"); write(GENE, "genes.tsv"); write(BND, "db_bounds_violations.tsv")

main()
