"""Round-3 verifier: compare two chain runs. usage: compare_runs.py RESULTS_A RESULTS_B MODELS_A MODELS_B
Tables: byte-identical, else the list of differing columns. Models (JSON): reactions (id, bounds, stoichiometry, GPR),
metabolites, genes, objective compared exactly; notes ignored."""
import csv, json, os, sys
ra, rb, ma, mb = sys.argv[1:5]
csv.field_size_limit(10 ** 9)
same = diff = 0
for f in sorted(os.listdir(ra)):
    pa, pb = os.path.join(ra, f), os.path.join(rb, f)
    if not os.path.isfile(pa) or not f.endswith((".tsv", ".json")):
        continue
    if not os.path.exists(pb):
        print("MISSING_IN_B", f); continue
    if open(pa, "rb").read() == open(pb, "rb").read():
        same += 1; continue
    diff += 1
    if f.endswith(".tsv"):
        A = list(csv.reader(open(pa), delimiter="\t")); B = list(csv.reader(open(pb), delimiter="\t"))
        if len(A) != len(B):
            print("DIFF_ROWS", f, len(A), len(B)); continue
        h = A[0]; cols = set()
        for x, y in zip(A, B):
            for i, (u, v) in enumerate(zip(x, y)):
                if u != v:
                    cols.add(h[i] if i < len(h) else str(i))
        print("DIFF_COLS", f, sorted(cols))
    else:
        print("DIFF_JSON", f)
print(f"tables: {same} identical, {diff} differ")


def key(p):
    d = json.load(open(p))
    rx = {r["id"]: (r.get("lower_bound"), r.get("upper_bound"), tuple(sorted(r["metabolites"].items())), r.get("gene_reaction_rule", ""),
                    r.get("objective_coefficient", 0)) for r in d["reactions"]}
    return rx, sorted(m["id"] for m in d["metabolites"]), sorted(g["id"] for g in d["genes"])


for f in sorted(os.listdir(ma)):
    if not f.endswith(".json"):
        continue
    pb = os.path.join(mb, f)
    if not os.path.exists(pb):
        print("MODEL_MISSING_IN_B", f); continue
    a, b = key(os.path.join(ma, f)), key(pb)
    if a == b:
        print("MODEL_SAME", f); continue
    ka, kb = a[0], b[0]
    only_a, only_b = sorted(set(ka) - set(kb)), sorted(set(kb) - set(ka))
    ch = sorted(r for r in set(ka) & set(kb) if ka[r] != kb[r])
    print("MODEL_DIFF", f, "only_A", only_a[:10], "only_B", only_b[:10], "changed", len(ch), ch[:15],
          "mets_same", a[1] == b[1], "genes_same", a[2] == b[2])
