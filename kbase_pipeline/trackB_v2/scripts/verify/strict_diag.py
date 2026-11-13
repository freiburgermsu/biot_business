import json, sys
from collections import Counter
sys.path.insert(0, "/scratch/afreiburger/biot_poplar/code")
import propagate as P
B = "/scratch/afreiburger/biot_poplar"
t = P.load_template(P.TEMPLATES["281"])
for o in ["Scerevisiae", "Ylipolytica"]:
    tr = {}
    for l in list(open(f"{B}/work/trackB_v2/models/blast229/{o}/{o}.bbh_pairs.tsv"))[1:]:
        c, g = l.split(); tr.setdefault(c, []).append(g)
    for r in t["modelreactions"]:
        if r["id"] not in ("frxn35348_m0", "rxn35347_m0", "rxn09273_c0", "rxn00102_m0"): continue
        prots = r["modelReactionProteins"]
        best = None
        for p in prots:
            sus = [s for s in p["modelReactionProteinSubunits"] if s.get("feature_refs")]
            un = [s for s in sus if not any(tr.get(P.fid(f)) for f in s["feature_refs"])]
            if best is None or len(un) < len(best[1]): best = (p, un, len(sus))
        p, un, n = best
        print(o, r["id"], "n_alts", len(prots), "best alt: subunits", n, "unmapped", len(un))
        for s in un[:6]:
            fids = [P.fid(f) for f in s["feature_refs"]]
            print("    unmapped subunit role:", (s.get("role") or "")[:70], "| n_feat", len(fids), "e.g.", fids[:4])
