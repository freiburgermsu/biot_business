"""Compare two run_full.sh output trees (or a run against the backup reference).

  python -I compare_full.py <A integration dir> <B integration dir> <out.tsv>

Files compared: every file under the run_full.sh output paths (pc/inputs/{crc1_rbh_evidence,kegg_modules_2026-11-13}.tsv,
pc/results_round3, pc/models, cc/results, cc/models, export/{inputs,out,media,staging,results,payloads}).
Status per file:
  IDENTICAL       byte-identical
  BBH_SAME        crc1_rbh_evidence.tsv (BLAST-derived): same (table, query) -> best gene / RBH gene / back hit pairs
  NUMERIC_EQUAL   same table/JSON shape, every differing cell numeric with |a-b| <= 1e-6 (max |diff| reported)
  DIFF            anything else: differing columns (TSV) or key paths (JSON) with first examples
  ONLY_A / ONLY_B file present on one side only
Volatile fields are NOT masked; the 'volatile_hint' column names timing/path-looking fields so causes can be read off.
"""
import csv
import gzip
import hashlib
import json
import math
import os
import re
import sys

csv.field_size_limit(10 ** 9)
TOL = 1e-6
PATHS = ["pc/inputs/crc1_rbh_evidence.tsv", "pc/inputs/kegg_modules_2026-11-13.tsv", "pc/results_round3", "pc/models",
         "cc/results", "cc/models", "export/inputs", "export/out", "export/media", "export/staging", "export/results",
         "export/payloads"]
VOLATILE = re.compile(r"(time|second|elapsed|wall|_s$|duration|started|finished|date|timestamp|runtime|path|file|dir)",
                      re.I)


def files(root):
    out = set()
    for p in PATHS:
        full = os.path.join(root, p)
        if os.path.isfile(full):
            out.add(p)
        elif os.path.isdir(full):
            for d, _, fs in os.walk(full):
                for f in fs:
                    if "__pycache__" in d:
                        continue
                    out.add(os.path.relpath(os.path.join(d, f), root))
    return out


def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if not math.isnan(v) else None


def same_val(a, b):
    if a == b:
        return True, 0.0
    x, y = num(a), num(b)
    if x is not None and y is not None:
        d = abs(x - y)
        return d <= TOL, d
    return False, None


def read_table(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        return list(csv.reader(fh, delimiter="," if path.endswith(".csv") else "\t"))


def cmp_table(pa, pb):
    A, B = read_table(pa), read_table(pb)
    if len(A) != len(B) or (A and B and A[0] != B[0]):
        ka = {tuple(r) for r in A}
        kb = {tuple(r) for r in B}
        return "DIFF", f"rows {len(A)} vs {len(B)}; header_same={bool(A and B and A[0] == B[0])}; " \
                       f"rows only A {len(ka - kb)}, only B {len(kb - ka)}; e.g. A:{sorted(ka - kb)[:2]} B:{sorted(kb - ka)[:2]}", ""
    h = A[0] if A else []
    cols, maxd, ex = {}, 0.0, []
    for ri, (x, y) in enumerate(zip(A, B)):
        if len(x) != len(y):
            return "DIFF", f"row {ri} length {len(x)} vs {len(y)}", ""
        for i, (u, v) in enumerate(zip(x, y)):
            ok, d = same_val(u, v)
            name = h[i] if i < len(h) else str(i)
            if d is not None:
                maxd = max(maxd, d)
            if not ok:
                cols[name] = cols.get(name, 0) + 1
                if len(ex) < 4:
                    ex.append(f"r{ri}:{name}:{u[:60]!r}->{v[:60]!r}")
    vol = ";".join(sorted(c for c in cols if VOLATILE.search(c)))
    if not cols:
        return "NUMERIC_EQUAL", f"max|diff|={maxd:.3g}", ""
    return "DIFF", "cols " + json.dumps(cols, sort_keys=True) + f"; max numeric |diff| {maxd:.3g}; " + " | ".join(ex), vol


def walk(a, b, path, diffs, st):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            if k not in a or k not in b:
                diffs.append((path + "/" + str(k), "missing A" if k not in a else "missing B"))
                continue
            walk(a[k], b[k], path + "/" + str(k), diffs, st)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append((path, f"len {len(a)} vs {len(b)}"))
            return
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", diffs, st)
    else:
        if isinstance(a, bool) or isinstance(b, bool) or not isinstance(a, (int, float)) or not isinstance(b, (int, float)):
            if a != b:
                if isinstance(a, str) and isinstance(b, str):
                    # numbers stored as strings (e.g. model notes) still get the tolerance
                    ok, d = same_val(a, b)
                    if ok:
                        st["max"] = max(st["max"], d)
                        return
                diffs.append((path, f"{str(a)[:80]!r} -> {str(b)[:80]!r}"))
            return
        d = abs(float(a) - float(b))
        st["max"] = max(st["max"], d)
        if d > TOL:
            diffs.append((path, f"{a} -> {b}"))


def model_index(d):
    """cobra JSON model: index lists by id so a reordering is not reported as a value change."""
    if isinstance(d, dict) and isinstance(d.get("reactions"), list) and isinstance(d.get("metabolites"), list):
        d = dict(d)
        for k in ("reactions", "metabolites", "genes"):
            if isinstance(d.get(k), list) and all(isinstance(x, dict) and "id" in x for x in d[k]):
                d[k] = {x["id"]: x for x in d[k]}
    return d


def cmp_json(pa, pb):
    op = gzip.open if pa.endswith(".gz") else open
    with op(pa, "rt") as fa, op(pb, "rt") as fb:
        A, B = json.load(fa), json.load(fb)
    A, B = model_index(A), model_index(B)
    diffs, st = [], {"max": 0.0}
    walk(A, B, "", diffs, st)
    if not diffs:
        return "NUMERIC_EQUAL", f"max|diff|={st['max']:.3g}", ""
    keys = sorted({re.sub(r"\[\d+\]", "[]", p) for p, _ in diffs})
    vol = ";".join(k for k in keys if VOLATILE.search(k.split("/")[-1]))
    return "DIFF", f"{len(diffs)} values differ at {len(keys)} key paths: {keys[:8]}; e.g. {diffs[:3]}", vol


def cmp_bbh(pa, pb):
    def pairs(p):
        with open(p) as fh:
            return {(r["blast_table"], r["query"]): (r["best_pc_gene"], r["rbh_gene"], r["best_s288c_hit_of_that_gene"],
                                                     r["second_pc_gene"])
                    for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")}
    a, b = pairs(pa), pairs(pb)
    if a == b:
        return "BBH_SAME", f"{len(a)} (table, query) pairs; RBH genes " + \
               ",".join(sorted({v[1] for v in a.values() if v[1]})), ""
    return "DIFF", "BBH pairs differ: " + str(sorted(set(a.items()) ^ set(b.items()))[:6]), ""


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def main():
    ra, rb, out = sys.argv[1:4]
    fa, fb = files(ra), files(rb)
    rows = []
    for f in sorted(fa | fb):
        pa, pb = os.path.join(ra, f), os.path.join(rb, f)
        if f not in fb:
            rows.append((f, "ONLY_A", "", ""))
            continue
        if f not in fa:
            rows.append((f, "ONLY_B", "", ""))
            continue
        if md5(pa) == md5(pb):
            st = ("IDENTICAL", "", "")
            if f.endswith("crc1_rbh_evidence.tsv"):
                st = ("IDENTICAL", cmp_bbh(pa, pb)[1], "")
            rows.append((f,) + st)
            continue
        try:
            if f.endswith("crc1_rbh_evidence.tsv"):
                st = cmp_bbh(pa, pb)
            elif f.endswith((".json", ".json.gz")):
                st = cmp_json(pa, pb)
            elif f.endswith((".tsv", ".csv", ".tsv.gz")):
                st = cmp_table(pa, pb)
            else:
                st = ("DIFF", "bytes differ (not a table/JSON)", "")
        except Exception as e:  # unreadable / malformed -> byte diff
            st = ("DIFF", f"bytes differ; parse error {type(e).__name__}: {e}"[:300], "")
        rows.append((f,) + st)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "status", "detail", "volatile_hint"])
        w.writerows(rows)
    cnt = {}
    for r in rows:
        cnt[r[1]] = cnt.get(r[1], 0) + 1
    print(json.dumps(cnt, sort_keys=True))
    for r in rows:
        if r[1] not in ("IDENTICAL", "BBH_SAME"):
            print("\t".join(r)[:600])


if __name__ == "__main__":
    main()
