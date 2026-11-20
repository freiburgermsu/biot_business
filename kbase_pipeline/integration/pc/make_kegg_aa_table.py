"""v2 amino-acid pass (A1): parse the KEGG module flat files in inputs/kegg_raw_aa/ (fetched 2026-11-20) into
  inputs/kegg_modules_aa_2026-11-20.tsv            one row per (module, ORTHOLOGY line, KO) with EC and RN, the step index
                                                   and the route group (amino acid) used by aa_pass.py
  inputs/kegg_module_reactions_aa_2026-11-20.tsv   one row per (module, REACTION line): RN ids, main substrates -> main
                                                   products (KEGG C ids), i.e. the biosynthetic direction of the step
Offline and deterministic; the vitamin snapshot (make_kegg_module_table.py, 2026-11-13) is not touched.
python -I make_kegg_aa_table.py"""
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "inputs", "kegg_raw_aa")
OUT = os.path.join(HERE, "inputs", "kegg_modules_aa_2026-11-20.tsv")
OUT_RX = os.path.join(HERE, "inputs", "kegg_module_reactions_aa_2026-11-20.tsv")
GROUP = {  # module -> route group (the amino acid whose de novo route it is)
    "M00015": "aa_Pro",
    "M00030": "aa_Lys", "M00433": "aa_Lys",
    "M00570": "aa_Ile",
    "M00022": "aa_chorismate",          # shared precursor of Phe, Tyr, Trp (and pABA / folate)
    "M00024": "aa_Phe", "M00025": "aa_Tyr", "M00023": "aa_Trp",
    "M00028": "aa_Arg", "M00844": "aa_Arg", "M00845": "aa_Arg",
    "M00026": "aa_His",
    "M00010": "aa_Glu",                 # cytosolic 2-oxoglutarate: the carbon skeleton of Glu/Gln/Pro/Arg/Lys
}
# pathway-map steps that no used module covers (manual, from the KEGG map00220 / map00240 ORTHOLOGY and REACTION lists)
EXTRA = [
    ("map00220_CPSA", "Arginine biosynthesis map00220: carbamoyl-phosphate synthase, arginine-specific (fungal CPA1/CPA2; "
     "no fungal module)", "aa_Arg",
     [("K01956", "carbamoyl-phosphate synthase small subunit (CPA1)", "6.3.5.5", "R00575 R10948 R10949"),
      ("K01955", "carbamoyl-phosphate synthase large subunit (CPA2)", "6.3.5.5", "R00575 R10948 R10949")],
     [("R00575", "C00064 + C00288 + C00002", "C00169 + C00025")]),
    ("map00250_GDH", "Alanine, aspartate and glutamate metabolism map00250: glutamate dehydrogenase (ammonium "
     "assimilation into 2-oxoglutarate; no module)", "aa_Glu",
     [("K00262", "glutamate dehydrogenase (NADP+)", "1.4.1.4", "R00248"),
      ("K00261", "glutamate dehydrogenase (NAD(P)+)", "1.4.1.3", "R00243 R00248"),
      ("K15371", "glutamate dehydrogenase", "1.4.1.2", "R00243")],
     [("R00248 R00243", "C00026 + C00014", "C00025")]),
    ("map00670_MTHFR", "One carbon pool by folate map00670: methylenetetrahydrofolate reductase, the only source of the "
     "5-methyl-THF that methionine synthase (MET6) consumes (no module; KEGG M00017 is the bacterial/plant route and is "
     "not used)", "aa_Met",
     [("K00297", "methylenetetrahydrofolate reductase (NADH) (fungal MET12/MET13)", "1.5.1.54 1.5.1.20", "R07168")],
     [("R07168", "C00143 + C00004", "C00440 + C00003")]),
]


def parse(mod):
    txt = open(os.path.join(RAW, f"{mod}.txt")).read().splitlines()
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
            mm = re.match(r"(\S+)\s+(.*?)\s*->\s*(.*)$", body)
            if mm:   # 'R01325+R01900,R01324': consecutive (+) and alternative (,) RN ids of one step
                rxn.append((" ".join(re.findall(r"R\d{5}", mm.group(1))), mm.group(2), mm.group(3)))
    return name, orth, rxn


def main():
    rows, rrows = [], []
    for mod in sorted(GROUP):
        name, orth, rxn = parse(mod)
        for step, (kos, desc) in enumerate(orth, 1):
            ec = re.search(r"\[EC:([^\]]+)\]", desc)
            rn = re.search(r"\[RN:([^\]]+)\]", desc)
            for ko in kos:
                if not re.match(r"^K\d{5}$", ko):
                    continue
                rows.append({"module": mod, "module_name": name, "group": GROUP[mod], "role": "amino_acid", "step": step,
                             "ko": ko, "definition": re.sub(r"\s*\[(EC|RN):[^\]]+\]", "", desc).strip(),
                             "ec": " ".join(ec.group(1).split()) if ec else "", "rn": " ".join(rn.group(1).split()) if rn else ""})
        for i, (rn, s, p) in enumerate(rxn, 1):
            rrows.append({"module": mod, "group": GROUP[mod], "order": i, "rn": rn, "substrates": s.strip(), "products": p.strip()})
    for mod, name, grp, lines, rx in EXTRA:
        for step, (ko, desc, ec, rn) in enumerate(lines, 1):
            rows.append({"module": mod, "module_name": name, "group": grp, "role": "amino_acid", "step": 1, "ko": ko,
                         "definition": desc, "ec": ec, "rn": rn})
        for i, (rn, s, p) in enumerate(rx, 1):
            rrows.append({"module": mod, "group": grp, "order": i, "rn": rn, "substrates": s, "products": p})
    for path, rr, head in ((OUT, rows, "ORTHOLOGY"), (OUT_RX, rrows, "REACTION")):
        with open(path, "w", newline="") as fh:
            fh.write(f"# KEGG modules fetched 2026-11-20 (rest.kegg.jp/get/<module>), {head} lines; parsed by make_kegg_aa_table.py\n")
            w = csv.DictWriter(fh, fieldnames=list(rr[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rr)
        print(len(rr), "rows ->", path)


if __name__ == "__main__":
    main()
