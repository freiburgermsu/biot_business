import sys, os, logging, warnings, itertools
logging.disable(50); warnings.filterwarnings("ignore")
KP = "/home/freiburger/Documents/biot_business/kbase_pipeline"
os.environ["BIOT_MSDB_DIR"] = KP + "/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry"
sys.path[:0] = [KP + "/integration/cc", KP + "/hydrogenosome_cc/scripts", KP + "/atp_harness", KP + "/extracellular_gapfill_pc/scripts"]
import cobra
import cc_gapfill as cg
import hydrogenosome as hy
rxn_db, _ = hy.load_msdb()
def mine(r):
    b = r.id.rsplit("_", 1)[0]
    rec = rxn_db.get(b)
    if not rec or rec["reversibility"] not in (">", "<"):
        return None
    st = hy.db_stoich(b)
    mcomp = sorted({m.compartment for m in r.metabolites}); idx = sorted({i for _, _, i in st})
    ms = {}
    for m, c in r.metabolites.items():
        k = (m.id.rsplit("_", 1)[0], m.compartment); ms[k] = ms.get(k, 0) + c
    for perm in itertools.permutations(mcomp, len(idx)):
        mp = dict(zip(idx, perm)); sg = set(); ok = True
        for c, cpd, i in st:
            if cpd in ("cpd00067", "cpd00001"): continue
            v = ms.get((cpd, mp[i]))
            if not v: ok = False; break
            sg.add(1 if v * c > 0 else -1)
        if ok and len(sg) == 1:
            o = sg.pop(); d = rec["reversibility"]
            return d if o == 1 else {">": "<", "<": ">"}[d]
    return ""
for p in sys.argv[1:]:
    m = cobra.io.load_json_model(p)
    n = miss = 0; rows = []
    for r in sorted(m.reactions, key=lambda x: x.id):
        if r.boundary or not r.id.startswith("rxn"): continue
        my = mine(r)
        if my is None: continue
        n += 1
        b = cg.db_direction(r)
        if b != my:
            miss += 1
            forb = (my == ">" and r.lower_bound < 0) or (my == "<" and r.upper_bound > 0)
            rows.append((r.id, "builder=" + repr(b), "mine=" + my, str(r.bounds), "OPEN_FORBIDDEN" if forb else "", r.build_reaction_string(True)[:110]))
    print(os.path.basename(p), "DB >/< rxn* reactions:", n, "builder orientation differs/unresolved:", miss)
    for x in rows: print("  ", *x)
