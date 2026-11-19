"""Compose integration/RESULTS_FULL.md from the prose template and the generated tables.
  ~/Documents/py_venv/bin/python -I summarize_full.py > results_tables.md.part
  ~/Documents/py_venv/bin/python -I compose_results.py
Template lines '{{TABLE: <header prefix>}}' are replaced by the generated section whose '#### ' header starts with the
prefix; '{{CMP: <compare tsv>}}' by a status count + the non-identical files of that comparison with their cause."""
import collections
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
INT = os.path.dirname(os.path.dirname(HERE))
csv.field_size_limit(10 ** 9)

secs, cur = {}, None
for ln in open(os.path.join(HERE, "results_tables.md.part")):
    if ln.startswith("#### "):
        cur = ln[5:].strip()
        secs[cur] = []
    elif cur is not None:
        secs[cur].append(ln.rstrip("\n"))

CAUSES = [
    (r"/notes/source_file", "Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); "
                            "the reference stored the absolute verify6 path"),
    (r"curated_input_md5", "md5 of the Pc export input, which changed only by the `source_file` note (fix 1)"),
    (r"payload_md5", "payload md5 of Phchr4_2_pc_full_final, follows from the `curated_input_md5` in its meta (fix 1)"),
    (r"exported_fbamodel_genes", "stale reference: the export round built staging/ (13:49, 814 genes) before its final "
                                 "`gpr_layout='as_curated'` export (13:56, 818 genes); the rerun builds them in order"),
    (r"seconds|build_s|runtime_s|/started", "wall-clock timing"),
    (r"msdb", "absolute path of the run directory in the run metadata"),
]


def cause(detail, status, f):
    if status == "ONLY_A":
        if "verifier" in f:
            return "verifier table in the reference, not a chain output"
        if f.endswith("run.log"):
            return "pulled log in the reference, not a chain output"
        if "superseded" in f:
            return "superseded round-2 copy kept in the reference"
        if f.startswith("cc/models/Caecom1_s"):
            return "stage model; the run keeps it in cc/results/models (copied to cc/models from the final script on)"
    hits = [c for pat, c in CAUSES if re.search(pat, detail)]
    return "; ".join(dict.fromkeys(hits)) or "UNEXPLAINED"


def cmp_block(path):
    rows = list(csv.DictReader(open(os.path.join(HERE, path)), delimiter="\t"))
    cnt = collections.Counter(r["status"] for r in rows)
    out = [f"`{path}`: " + ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())) + f" (of {len(rows)} files).", ""]
    bad = [r for r in rows if r["status"] not in ("IDENTICAL", "BBH_SAME", "NUMERIC_EQUAL")]
    if bad:
        out += ["| file | status | cause |", "|---|---|---|"]
        for r in bad:
            out.append(f"| {r['file']} | {r['status']} | {cause(r['detail'], r['status'], r['file'])} |")
    bbh = [r for r in rows if r["file"].endswith("crc1_rbh_evidence.tsv")]
    if bbh:
        ev = [r for r in csv.DictReader((ln for ln in open(os.path.join(INT, "pc", "inputs", "crc1_rbh_evidence.tsv"))
                                        if not ln.startswith("#")), delimiter="\t") if r["query"].startswith("Y")]
        pairs = "; ".join(f"{r['blast_table'].split('_vs_')[0]} {r['query']} -> {r['best_pc_gene']} "
                          f"(RBH: {r['rbh_gene'] or 'no'}, {r['bits']} vs next {r['second_bits']} bits)" for r in ev)
        out += ["", f"BLAST-dependent step (P4 CRC1 RBH): BBH pairs {bbh[0]['status']}: {pairs}."]
    return "\n".join(out)


out = []
for ln in open(os.path.join(HERE, "RESULTS_FULL.template.md")):
    m = re.match(r"\{\{TABLE: (.+)\}\}\s*$", ln)
    c = re.match(r"\{\{CMP: (.+)\}\}\s*$", ln)
    if m:
        key = [k for k in secs if k.startswith(m.group(1))]
        assert len(key) == 1, (m.group(1), key)
        out.append(f"**{key[0]}**\n" + "\n".join(secs[key[0]]).strip("\n") + "\n")
    elif c:
        out.append(cmp_block(c.group(1).strip()) + "\n")
    else:
        out.append(ln)
with open(os.path.join(INT, "RESULTS_FULL.md"), "w") as fh:
    fh.write("".join(out))
print("wrote", os.path.join(INT, "RESULTS_FULL.md"))
