"""Caecom1 v2 (C-4a / C-5): KEGG module tables for the cc_full s4 module pass. Offline and deterministic.
Inputs (read-only snapshots in inputs/; md5s in inputs/README_kegg_snapshot.txt):
  kegg_modules_2026-11-13.tsv              vitamin + bio1-precursor modules (copy of ../pc/inputs, git-tracked version)
  kegg_modules_aa_2026-11-20.tsv           amino-acid modules used by the Pc v2 pass (copy of ../pc/inputs, 15:34 version)
  kegg_module_reactions_aa_2026-11-20.tsv  their REACTION lines (biosynthetic direction)
  kegg_raw/ , kegg_raw_aa/                 the KEGG flat files behind those tables (copies)
  kegg_raw_terpenoid/                      M00095, M00849, M00367 fetched 2026-11-20 from rest.kegg.jp/get/<module>
Outputs:
  inputs/kegg_modules_terpenoid_2026-11-20.tsv   ORTHOLOGY rows of M00095 / M00849 / M00367 (same columns as the vitamin table)
  inputs/kegg_module_reactions_cc_2026-11-20.tsv REACTION rows (module, rn, substrates, products) of every module used
                                                 (vitamin/precursor raw files + terpenoid raw files; the amino-acid rows are
                                                 copied from kegg_module_reactions_aa_2026-11-20.tsv)
python -I make_kegg_tables_cc.py"""
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.join(HERE, "inputs")
TERP = {"M00095": ("terpenoid_backbone", "tetrahymanol_precursor"),
        "M00849": ("terpenoid_backbone", "tetrahymanol_precursor"),
        "M00367": ("terpenoid_backbone", "tetrahymanol_precursor")}


def parse(path):
    txt = open(path).read().splitlines()
    name = next(l[12:].strip() for l in txt if l.startswith("NAME"))
    orth, rxn, sec = [], [], None
    for l in txt:
        if l[:12].strip():
            sec = l[:12].strip()
        body = l[12:].rstrip()
        if sec == "ORTHOLOGY":
            mm = re.match(r"(\S+)\s+(.*)$", body)
            if mm:
                orth.append((mm.group(1).split(","), mm.group(2)))
        elif sec == "REACTION":
            mm = re.match(r"(\S+)\s+(.*?)\s*(->|<->)\s*(.*)$", body)
            if mm:
                rxn.append((" ".join(re.findall(r"R\d{5}", mm.group(1))), mm.group(2), mm.group(4), mm.group(3)))
    return name, orth, rxn


def read_tsv(p):
    with open(p) as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))


def main():
    rows = []
    for mod in sorted(TERP):
        name, orth, _ = parse(os.path.join(INP, "kegg_raw_terpenoid", f"{mod}.txt"))
        for kos, desc in orth:
            ec = re.search(r"\[EC:([^\]]+)\]", desc)
            rn = re.search(r"\[RN:([^\]]+)\]", desc)
            for ko in kos:
                if re.match(r"^K\d{5}$", ko):
                    rows.append({"module": mod, "module_name": name, "group": TERP[mod][0], "role": TERP[mod][1], "ko": ko,
                                 "definition": re.sub(r"\s*\[(EC|RN):[^\]]+\]", "", desc).strip(),
                                 "ec": " ".join(ec.group(1).split()) if ec else "", "rn": " ".join(rn.group(1).split()) if rn else ""})
    p = os.path.join(INP, "kegg_modules_terpenoid_2026-11-20.tsv")
    with open(p, "w", newline="") as fh:
        fh.write("# KEGG modules fetched 2026-11-20 (rest.kegg.jp/get/<module>), ORTHOLOGY lines; parsed by make_kegg_tables_cc.py\n")
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "rows ->", p)
    # REACTION lines of every module the Cc pass uses
    used_vit = sorted({r["module"] for r in read_tsv(os.path.join(INP, "kegg_modules_2026-11-13.tsv"))})
    rr = []
    for mod in used_vit:
        f = os.path.join(INP, "kegg_raw", f"{mod}.txt")
        if not os.path.exists(f):        # map-based EXTRA rows (map00790_pABA, map00760_NADK) have no flat file
            continue
        _, _, rx = parse(f)
        for i, (rn, s, pr, arrow) in enumerate(rx, 1):
            rr.append({"module": mod, "order": i, "rn": rn, "substrates": s.strip(), "products": pr.strip(),
                       "reversible_in_module": arrow == "<->", "source": "kegg_raw (2026-11-13)"})
    for mod in sorted(TERP):
        _, _, rx = parse(os.path.join(INP, "kegg_raw_terpenoid", f"{mod}.txt"))
        for i, (rn, s, pr, arrow) in enumerate(rx, 1):
            rr.append({"module": mod, "order": i, "rn": rn, "substrates": s.strip(), "products": pr.strip(),
                       "reversible_in_module": arrow == "<->", "source": "kegg_raw_terpenoid (2026-11-20)"})
    for x in read_tsv(os.path.join(INP, "kegg_module_reactions_aa_2026-11-20.tsv")):
        rr.append({"module": x["module"], "order": x["order"], "rn": x["rn"], "substrates": x["substrates"],
                   "products": x["products"], "reversible_in_module": False,
                   "source": "kegg_module_reactions_aa_2026-11-20.tsv (Pc snapshot)"})
    p = os.path.join(INP, "kegg_module_reactions_cc_2026-11-20.tsv")
    with open(p, "w", newline="") as fh:
        fh.write("# KEGG module REACTION lines (main substrates -> main products = module direction); parsed by make_kegg_tables_cc.py\n")
        w = csv.DictWriter(fh, fieldnames=list(rr[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rr)
    print(len(rr), "rows ->", p)


if __name__ == "__main__":
    main()
