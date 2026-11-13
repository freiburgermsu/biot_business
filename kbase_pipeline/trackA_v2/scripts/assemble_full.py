"""Assemble per-query hits files for the full-proteome and Caecom1-KBase-translation builds, and check the
cross-run controls (100 queries BLASTed in both runs must give identical outfmt-6 lines).

  Phchr4_2_full  = for each gene_N (12,256, extractProteome order of 276551/7/1 locations):
                     KBase-identical sequence (11,935) -> lines from the gate run Phchr4_2_kbase,
                     missing (317) or differing (4) KBase translation -> lines from Phchr4_2_extra (JGI sequence)
  Caecom1_kbase  = what the platform would BLAST for 276551/10/1 (14,132 KBase translations):
                     identical (14,126) -> lines from Caecom1_full, differing (6) -> Caecom1_kbextra
Usage: python -I assemble_full.py <trackA_root>"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import trackA as A  # noqa: E402

R = sys.argv[1]
inp, B = os.path.join(R, "inputs"), os.path.join(R, "work", "blast", "blast229")
meta = json.load(open(os.path.join(inp, "stage_queries.json")))
hits = lambda L: os.path.join(B, L, f"{L}.blast229.tsv")  # noqa: E731


def lines_by_query(path, ids):
    out = {i: [] for i in ids}
    for ln in open(path):
        q = ln.split("\t", 1)[0]
        if q in out:
            out[q].append(ln)
    return out


rep = {}
for lab, a, b in (("Phchr4_2", "Phchr4_2_kbase", "Phchr4_2_extra"), ("Caecom1", "Caecom1_full", "Caecom1_kbextra")):
    ctrl = meta[lab]["control_ids"]
    x, y = lines_by_query(hits(a), ctrl), lines_by_query(hits(b), ctrl)
    diff = [q for q in ctrl if x[q] != y[q]]
    rep[f"{lab}_control"] = {"n_control_queries": len(ctrl), "n_lines_run_a": sum(len(v) for v in x.values()),
                             "n_lines_run_b": sum(len(v) for v in y.values()), "n_queries_differing": len(diff),
                             "queries_differing": diff, "runs": [a, b]}
wd = os.path.join(R, "work", "assembled")
os.makedirs(wd, exist_ok=True)
# Phchr4_2_full
order = json.load(open(os.path.join(inp, "Phchr4_2_full_query_order.json")))
extra = set(meta["Phchr4_2"]["differs"]) | {i for i in order if i not in set(
    l[1:].strip() for l in open(os.path.join(inp, "Phchr4_2_kbase.faa")) if l.startswith(">"))}
src_a = [i for i in order if i not in extra]
src_b = [i for i in order if i in extra]
out = os.path.join(wd, "Phchr4_2_full.blast229.tsv")
n = A.assemble_hits(out, order, [(hits("Phchr4_2_kbase"), src_a), (hits("Phchr4_2_extra"), src_b)])
rep["Phchr4_2_full"] = {"n_queries": len(order), "from_gate_run": len(src_a), "from_extra_run": len(src_b),
                        "n_lines": n, "sha256": A.P.sha256(out)}
# Caecom1_kbase (KBase-translated genes only, in 276551/10/1 extractProteome order)
kq = [l[1:].strip() for l in open(os.path.join(inp, "Caecom1_full.faa")) if l.startswith(">")]
corder = json.load(open(os.path.join(inp, "Caecom1_full_query_order.json")))
assert kq == corder
gen = json.load(open(os.path.join(inp, "ref", "genome_276551_10_1_loc.json")))["data"]["features"]
kbt = {f["id"] for f in gen if (f.get("protein_translation") or "").strip()}
korder = [i for i in corder if i in kbt]
dif = set(meta["Caecom1"]["differs"])
out = os.path.join(wd, "Caecom1_kbase.blast229.tsv")
n = A.assemble_hits(out, korder, [(hits("Caecom1_full"), [i for i in korder if i not in dif]),
                                  (hits("Caecom1_kbextra"), [i for i in korder if i in dif])])
rep["Caecom1_kbase"] = {"n_queries": len(korder), "from_full_run": len(korder) - len(dif), "from_kbextra_run": len(dif),
                        "n_lines": n, "sha256": A.P.sha256(out)}
A.jdump(rep, os.path.join(R, "results", "assemble_full.json"))
print(json.dumps(rep, indent=1))
