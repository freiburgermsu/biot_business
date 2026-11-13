import json, os, glob, hashlib
from collections import defaultdict
B = "/scratch/afreiburger/biot_poplar"
def fasta(p):
    d, cur = {}, None
    for l in open(p):
        l = l.rstrip()
        if l.startswith(">"): cur = l[1:].split()[0]; d[cur] = []
        elif cur: d[cur].append(l)
    return {k: "".join(v).rstrip("*") for k, v in d.items()}
cg = fasta(B + "/inputs/cg/CG_169876_257_2.faa")
bys = defaultdict(set)
for k, s in cg.items(): bys[s].add(k)
out = {}
for d in sorted(glob.glob(B + "/work/trackB_v2/models/blast229/*/")):
    o = os.path.basename(d.rstrip("/"))
    faa = B + f"/inputs/benchmark/{o}.faa"
    if not os.path.exists(faa): faa = B + f"/inputs/extended/{o}.faa"
    if not os.path.exists(faa): continue
    q = fasta(faa)
    n_ident_seq = sum(1 for s in q.values() if s in bys)
    n_same_id = sum(1 for k in q if k in cg and cg[k] == q[k])
    pairs = [l.rstrip().split("\t") for l in list(open(d + f"{o}.bbh_pairs.tsv"))[1:]]
    tg = defaultdict(set)
    for c, t in pairs: tg[t].add(c)
    n_mapped = len(tg)
    n_mapped_to_identical = sum(1 for t, cs in tg.items() if any(cg[c] == q[t] for c in cs))
    n_mapped_only_to_identical_or_cfx = None
    # CI-reaction CG partners that are identical copies vs not
    out[o] = {"n_query": len(q), "frac_query_seq_in_CG": round(n_ident_seq / len(q), 4),
              "frac_query_same_id_and_seq_in_CG": round(n_same_id / len(q), 4),
              "n_targets_mapped": n_mapped, "frac_mapped_via_identical_CG_seq": round(n_mapped_to_identical / max(1, n_mapped), 4)}
    print(o, out[o])
json.dump(out, open(B + "/verify/selfmatch.json", "w"), indent=1)
