"""Reaction-level diff of two cobra JSON models (bounds, presence, GPR), for the verifier-fix report: which reactions
changed orientation between the pre-fix and the post-fix final model. Reads the JSON directly (no solver).
  python -I compare_bounds.py <before.json> <after.json> <out.tsv> [label]
"""
import csv
import json
import sys


def load(p):
    d = json.load(open(p))
    return {r["id"]: r for r in d["reactions"]}


def direction(lb, ub):
    if lb == 0 and ub == 0:
        return "closed"
    if lb >= 0 and ub > 0:
        return ">"
    if lb < 0 and ub <= 0:
        return "<"
    return "="


def main(a, b, out, label=""):
    A, B = load(a), load(b)
    rows = []
    for rid in sorted(set(A) | set(B)):
        x, y = A.get(rid), B.get(rid)
        if x is None or y is None:
            r = x or y
            rows.append({"label": label, "reaction": rid, "change": "removed" if y is None else "added",
                         "before": direction(x["lower_bound"], x["upper_bound"]) if x else "",
                         "after": direction(y["lower_bound"], y["upper_bound"]) if y else "",
                         "gpr_before": (x or {}).get("gene_reaction_rule", ""), "gpr_after": (y or {}).get("gene_reaction_rule", ""),
                         "name": r.get("name", "")})
            continue
        da, db = direction(x["lower_bound"], x["upper_bound"]), direction(y["lower_bound"], y["upper_bound"])
        gch = x.get("gene_reaction_rule", "") != y.get("gene_reaction_rule", "")
        if da != db or gch:
            rows.append({"label": label, "reaction": rid,
                         "change": ("orientation" if da != db else "") + ("+gpr" if gch and da != db else ("gpr" if gch else "")),
                         "before": da, "after": db, "gpr_before": x.get("gene_reaction_rule", ""),
                         "gpr_after": y.get("gene_reaction_rule", ""), "name": x.get("name", "")})
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["label", "reaction", "change", "before", "after", "gpr_before", "gpr_after", "name"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    from collections import Counter
    print(label, dict(Counter(r["change"] for r in rows)))


if __name__ == "__main__":
    main(*sys.argv[1:5])
