"""Replay the platform ProteomeComparison 276551/12/2 through propagate.translate_platform (unchanged) on the
V5 template 276551/2/1 and compare with the platform draft 276551/13/2 and Phchr4_2_CFCMMv5_core 276551/18/1.
Usage (local): ~/Documents/py_venv/bin/python -I platform_v5_replay.py <dir from fetch_platform_v5.py>
Result 2026-11-13: 202/202 reactions, 377 genes, every per-reaction gene set identical; non-empty
alternative/subunit structure identical in all 202 reactions (the platform object also keeps unmapped
alternatives and some empty subunits, which carry no genes)."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import propagate as P  # noqa: E402
d = sys.argv[1]
tr = json.load(open(os.path.join(d, "platform_translate_v5.json")))
md, log = P.translate_platform(P.load_template(os.path.join(d, "template_276551_2_1.json")), tr, "276551/7/1")
def ne(r):
    return sorted((p.get("complex_ref", "").split("/")[-1], sorted((s.get("role"), tuple(sorted(P.fid(f) for f in s["feature_refs"])))
                   for s in p["modelReactionProteinSubunits"] if s.get("feature_refs")))
                  for p in r.get("modelReactionProteins", []) if any(s.get("feature_refs") for s in p["modelReactionProteinSubunits"]))
E = {r["id"]: r for r in md["modelreactions"]}
for fn in ("draft_276551_13_2.json", "v5_276551_18_1.json"):
    X = {r["id"]: r for r in json.load(open(os.path.join(d, fn)))["data"]["modelreactions"]}
    print(fn, "reactions", len(X), "emulated", len(E), "same set", set(X) == set(E),
          "genes", len(set(g for r in X.values() for g in P.rxn_genes({"modelreactions": [r]})[r["id"]])),
          "gene-set diffs", sum(P.rxn_genes({"modelreactions": [X[k]]})[k] != P.rxn_genes({"modelreactions": [E[k]]})[k] for k in X if k in E),
          "structure diffs", sum(ne(X[k]) != ne(E[k]) for k in X if k in E))
print("removed", log["removed_gpr_reactions"])
