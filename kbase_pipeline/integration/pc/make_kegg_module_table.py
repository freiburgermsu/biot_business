"""Parse the KEGG module flat files in inputs/kegg_raw/ (fetched 2026-11-13) into inputs/kegg_modules_2026-11-13.tsv:
one row per (module, KO) with the KEGG EC and RN of the ORTHOLOGY line and the route group the integration chains use.
Offline, deterministic. python -I make_kegg_module_table.py"""
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "inputs", "kegg_raw")
OUT = os.path.join(HERE, "inputs", "kegg_modules_2026-11-13.tsv")
GROUP = {  # module -> (route group, role)
    "M00126": ("folate", "vitamin"), "M00840": ("folate", "vitamin"), "M00841": ("folate", "vitamin"),
    "M00125": ("riboflavin", "vitamin"), "M00911": ("riboflavin", "vitamin"),
    "M00119": ("pantothenate_CoA", "vitamin"), "M00913": ("pantothenate_CoA", "vitamin"),
    "M00120": ("pantothenate_CoA", "vitamin"),
    "M00127": ("thiamine", "vitamin"), "M00895": ("thiamine", "vitamin"), "M00896": ("thiamine", "vitamin"),
    "M00897": ("thiamine", "vitamin"), "M00898": ("thiamine", "vitamin"), "M00899": ("thiamine", "vitamin"),
    "M00124": ("pyridoxal", "vitamin"), "M00916": ("pyridoxal", "vitamin"),
    "M00123": ("biotin", "vitamin"), "M00573": ("biotin", "vitamin"), "M00577": ("biotin", "vitamin"),
    "M00950": ("biotin", "vitamin"),
    "M00912": ("nicotinate_NAD", "vitamin"), "M00115": ("nicotinate_NAD", "vitamin"),
    # bio1 precursor modules (not vitamins; labelled as such in every table)
    "M00133": ("polyamine_spermidine", "bio1_precursor"), "M00134": ("polyamine_spermidine", "bio1_precursor"),
    "M00048": ("purine_IMP_GTP", "bio1_precursor"), "M00050": ("purine_IMP_GTP", "bio1_precursor"),
    "M00034": ("polyamine_spermidine", "bio1_precursor"),     # methionine salvage: consumes the MTA of spermidine synthase
}
# KEGG pathway-map steps that no module covers (manual, from the map ORTHOLOGY/REACTION lists, 2026-11-13)
EXTRA = [
    ("map00790_pABA", "Folate biosynthesis map00790: chorismate -> 4-aminobenzoate (no KEGG module)", "folate", "vitamin",
     [("K13950", "para-aminobenzoate synthetase (fungal ABZ1)", "2.6.1.85", "R01716"),
      ("K01665", "para-aminobenzoate synthetase component I", "2.6.1.85", "R01716"),
      ("K01664", "para-aminobenzoate synthetase component II", "2.6.1.85", "R01716"),
      ("K03342", "para-aminobenzoate synthetase / 4-amino-4-deoxychorismate lyase", "2.6.1.85 4.1.3.38", "R01716 R05553"),
      ("K02619", "4-amino-4-deoxychorismate lyase", "4.1.3.38", "R05553"),
      ("K18482", "4-amino-4-deoxychorismate lyase (fungal ABZ2)", "4.1.3.38", "R05553")]),
    ("map00760_NADK", "Nicotinate and nicotinamide metabolism map00760: NAD+ -> NADP+ (no KEGG module)", "nicotinate_NAD",
     "vitamin", [("K00858", "NAD+ kinase", "2.7.1.23", "R00104"), ("K19386", "NADH kinase", "2.7.1.86", "R00105")]),
]


def main():
    rows = []
    for mod in sorted(GROUP):
        txt = open(os.path.join(RAW, f"{mod}.txt")).read().splitlines()
        name = next(l[12:].strip() for l in txt if l.startswith("NAME"))
        sec = None
        for l in txt:
            if l[:12].strip():
                sec = l[:12].strip()
            if sec != "ORTHOLOGY":
                continue
            body = l[12:]
            mm = re.match(r"(\S+)\s+(.*)$", body)
            if not mm:
                continue
            kos, desc = mm.group(1).split(","), mm.group(2)
            ec = re.search(r"\[EC:([^\]]+)\]", desc)
            rn = re.search(r"\[RN:([^\]]+)\]", desc)
            for ko in kos:
                if not re.match(r"^K\d{5}$", ko):
                    continue
                rows.append({"module": mod, "module_name": name, "group": GROUP[mod][0], "role": GROUP[mod][1],
                             "ko": ko, "definition": re.sub(r"\s*\[(EC|RN):[^\]]+\]", "", desc).strip(),
                             "ec": " ".join(ec.group(1).split()) if ec else "", "rn": " ".join(rn.group(1).split()) if rn else ""})
    for mod, name, grp, role, lines in EXTRA:
        for ko, desc, ec, rn in lines:
            rows.append({"module": mod, "module_name": name, "group": grp, "role": role, "ko": ko, "definition": desc,
                         "ec": ec, "rn": rn})
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        fh.write("# KEGG modules fetched 2026-11-13 (rest.kegg.jp/get/<module>); parsed by make_kegg_module_table.py\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "rows ->", OUT)


if __name__ == "__main__":
    main()
