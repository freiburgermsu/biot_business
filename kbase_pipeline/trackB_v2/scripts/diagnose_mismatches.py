#!/usr/bin/env python3
"""Diagnose per-reaction gene-set mismatches between the emulated 281/1 platform build and
the platform rebuild: for each mismatching (reaction, target gene), list the BLAST HSPs that
link the target gene to the template GPR's CG genes of that reaction, with bits, best_t,
best_c, ratio and Java percent. Writes results/trackB_v2/mismatch_diagnosis.json.

Usage (poplar): diagnose_mismatches.py [engine]   (default blast229)
"""
import json
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import propagate as P  # noqa: E402


def main():
    engine = sys.argv[1] if len(sys.argv) > 1 else "blast229"
    P.RESULTS = os.path.join(P.RESULTS_BASE, engine)
    rep = json.load(open(os.path.join(P.RESULTS, "gate_report.json")))
    tmpl = P.load_template(P.TEMPLATES["281"])
    rx_cg = {r["id"]: {P.fid(fr) for p in r["modelReactionProteins"] for s in p["modelReactionProteinSubunits"]
                       for fr in s.get("feature_refs") or []} for r in tmpl["modelreactions"]}
    out = {}
    for org, ent in rep["organisms"].items():
        mm = ent["builds"]["t281_platform"]["comparison"]["gene_set_mismatches"]
        if not mm:
            continue
        hits_path = os.path.join(P.WORK, "blast", engine, org, f"{org}.{engine}.tsv")
        hits = []
        best_t, best_c = defaultdict(float), defaultdict(float)
        with open(hits_path) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                b = float(p[11])
                hits.append((p[0], p[1], b, p[10], float(p[2]), int(p[3])))
                best_t[p[0]] = max(best_t[p[0]], b)
                best_c[p[1]] = max(best_c[p[1]], b)
        by_t = defaultdict(list)
        for h in hits:
            by_t[h[0]].append(h)
        od = {}
        for rid, d in mm.items():
            for side in ("only_pred", "only_truth"):
                for g in d[side]:
                    rows = []
                    for t, c, b, e, pid, alen in by_t.get(g, []):
                        if c in rx_cg[rid]:
                            m = max(best_t[t], best_c[c])
                            # who holds best_c for this CG gene?
                            top_c = sorted([(hb, ht) for ht, hc, hb, *_ in hits if hc == c], reverse=True)[:3]
                            rows.append({"cg": c, "bits": b, "evalue": e, "pident": pid, "alen": alen,
                                         "best_t": best_t[t], "best_c": best_c[c], "ratio": round(b / m, 5),
                                         "percent": P.java_round(b * 100.0 / m + 1e-6),
                                         "best_c_holders": top_c})
                    rows.sort(key=lambda x: -x["ratio"])
                    od[f"{rid}|{side}|{g}"] = {"best_t_overall": best_t.get(g), "hits_into_gpr": rows[:6],
                                               "n_hits_into_gpr": len(rows)}
        out[org] = od
    path = os.path.join(P.RESULTS, "mismatch_diagnosis.json")
    json.dump(out, open(path, "w"), indent=1)
    for org, od in out.items():
        for k, v in od.items():
            top = v["hits_into_gpr"][:2]
            print(org, k, "best_t", v["best_t_overall"], "n", v["n_hits_into_gpr"],
                  [(h["cg"], h["bits"], h["best_c"], h["ratio"], h["percent"], h["best_c_holders"][:2]) for h in top])


if __name__ == "__main__":
    main()
