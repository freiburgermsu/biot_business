"""Convert the CFCMM S11 table (KBase FBAModel Excel export) into a ModelSEEDpy
MSTemplate-format dict, then load it with MSTemplateBuilder.from_dict(...).build().

This conversion is constructed by us from S11; the figshare deposit itself provides
no template JSON. Roles/complexes are left empty because S11 GPRs are organism gene
locus lists (S. cerevisiae, A. terreus, ...), not RAST functional roles.

usage: python -I cfcmm_to_mstemplate.py <S11.xlsx> <ModelSEEDDatabase/Biochemistry> <out.json>
"""
import sys, re, json, glob, collections
import openpyxl

s11, biochem_dir, out = sys.argv[1], sys.argv[2], sys.argv[3]

# ---- ModelSEED compound properties (formula/charge) by cpd id -------------
db = {}
for fn in sorted(glob.glob(biochem_dir + "/compound_*.tsv")):
    with open(fn) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(hdr, line.rstrip("\n").split("\t")))
            db[row["id"]] = row

wb = openpyxl.load_workbook(s11, data_only=True)
R = list(wb["ModelReactions"].iter_rows(values_only=True)); h = R[0]
R = [dict(zip(h, r)) for r in R[1:] if any(r)]
C = list(wb["ModelCompounds"].iter_rows(values_only=True)); ch = C[0]
C = [dict(zip(ch, r)) for r in C[1:] if any(r)]
s11cpd = {}
for c in C:
    base = re.sub(r"_[a-z]\d+$", "", c["id"])
    s11cpd.setdefault(base, c)

TERM = re.compile(r"\(([\d.]+)\)\s*([A-Za-z0-9_]+?)\[([a-z])(\d+)\]")


def parse(eq):
    if "<->" in eq: arrow = "<->"
    elif "->" in eq: arrow = "->"
    elif "<-" in eq: arrow = "<-"
    else: raise ValueError(eq)
    lhs, rhs = eq.split(arrow)
    st = collections.defaultdict(float)
    for side, sign in ((lhs, -1), (rhs, 1)):
        for coef, cpd, cmp, idx in TERM.findall(side):
            cpd = re.sub(r"_[a-z]\d+$", "", cpd)  # cpd28715_m0 -> cpd28715
            st[(cpd, cmp)] += sign * float(coef)
    direction = {"<->": "=", "->": ">", "<-": "<"}[arrow]
    return dict(st), direction


compartments = {
    "c": ("Cytosol", 3), "e": ("Extracellular", 0), "m": ("Mitochondria", 4),
    "x": ("Peroxisome", 4), "g": ("Golgi", 4), "n": ("Nucleus", 4),
}
used_cmp, compounds, compcompounds, reactions, biomasses = set(), {}, {}, [], []
problems = []


def ensure_cpd(cpd, cmp):
    used_cmp.add(cmp)
    if cpd not in compounds:
        d = db.get(cpd)
        s = s11cpd.get(cpd, {})
        if d:
            formula, charge, name = d["formula"], float(d["charge"] or 0), d["name"]
        else:
            problems.append(f"compound {cpd} not in ModelSEEDDatabase; using S11 row")
            formula, charge, name = (s.get("formula") or "R"), 0.0, (s.get("name") or cpd)
        if formula in (None, "", "null"): formula = "R"
        compounds[cpd] = {"id": cpd, "name": name, "abbreviation": cpd, "aliases": [],
                          "defaultCharge": charge, "formula": formula, "mass": 0,
                          "deltaG": 10000000, "deltaGErr": 10000000, "isCofactor": 0}
    ccid = f"{cpd}_{cmp}"
    if ccid not in compcompounds:
        compcompounds[ccid] = {"id": ccid, "charge": compounds[cpd]["defaultCharge"], "maxuptake": 0,
                               "templatecompartment_ref": f"~/compartments/id/{cmp}",
                               "templatecompound_ref": f"~/compounds/id/{cpd}"}
    return ccid


seen = set()
for r in R:
    rid = r["id"]
    st, direction = parse(r["equation"])
    if rid in ("bio1", "bio2"):
        comps = []
        for (cpd, cmp), coef in st.items():
            ccid = ensure_cpd(cpd, cmp)
            comps.append({"templatecompcompound_ref": f"~/compcompounds/id/{ccid}", "class": "other",
                          "coefficient": coef, "coefficient_type": "EXACT",
                          "linked_compound_refs": [], "link_coefficients": []})
        biomasses.append({"id": rid, "name": "EnergyProduction" if rid == "bio1" else "CoreBiomass",
                          "type": "energy" if rid == "bio1" else "growth", "other": 1,
                          "dna": 0, "rna": 0, "protein": 0, "lipid": 0, "cellwall": 0,
                          "cofactor": 0, "energy": 0, "templateBiomassComponents": comps})
        continue
    if rid in ("bio1_m0", "bio2_m0"):
        problems.append(f"skipped reaction row {rid} (biomass duplicate as ModelReaction)")
        continue
    tid = re.sub(r"\d+$", "", rid)  # rxn00248_m0 -> rxn00248_m
    if tid in seen:
        problems.append(f"duplicate template id {tid}")
        continue
    seen.add(tid)
    reagents = [{"coefficient": coef,
                 "templatecompcompound_ref": f"~/compcompounds/id/{ensure_cpd(cpd, cmp)}"}
                for (cpd, cmp), coef in st.items() if coef != 0]
    msid = r["ms id"] or rid.split("_")[0]
    rcmp = tid.rsplit("_", 1)[1]
    eq_cmps = {cmp for (cpd, cmp) in st}
    if rcmp not in eq_cmps:
        problems.append(f"{rid}: id compartment '{rcmp}' not among equation compartments {sorted(eq_cmps)}")
    reactions.append({"id": tid, "name": r["name"] or tid, "reaction_ref": f"~/reactions/id/{msid}",
                      "direction": direction, "GapfillDirection": direction,
                      "templatecompartment_ref": f"~/compartments/id/{rcmp}",
                      "templateReactionReagents": reagents, "templatecomplex_refs": [],
                      "type": "conditional", "base_cost": 1, "forward_penalty": 0,
                      "reverse_penalty": 0, "status": "OK", "maxforflux": 1000, "maxrevflux": -1000,
                      "deltaG": 10000000, "deltaGErr": 10000000})

tpl = {"id": "CFCMM_from_S11", "name": "CFCMM_from_S11", "domain": "Eukaryota", "type": "Core",
       "__VERSION__": 1, "biochemistry_ref": "kbase/default",
       "compartments": [{"id": k, "name": compartments[k][0], "hierarchy": compartments[k][1],
                         "index": str(i), "pH": 7, "aliases": []}
                        for i, k in enumerate(sorted(used_cmp))],
       "compounds": list(compounds.values()), "compcompounds": list(compcompounds.values()),
       "reactions": reactions, "biomasses": biomasses, "roles": [], "complexes": [],
       "pathways": [], "subsystems": []}
json.dump(tpl, open(out, "w"), indent=1)
print("reactions", len(reactions), "compounds", len(compounds), "compcompounds", len(compcompounds),
      "biomasses", [b["id"] for b in biomasses], "compartments", sorted(used_cmp))
print("problems:")
for p in problems: print("  ", p)
