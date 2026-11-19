"""List non-boundary reactions with complete formulas (no R) whose CARBON is unbalanced, with bounds and C created in each
allowed direction (round-3 verifier). usage: c_unbalanced_scan.py model.json"""
import re, sys, cobra
m = cobra.io.load_json_model(sys.argv[1])
def C(x):
    f = x.formula or ""
    if not f or re.search(r"R(?![bnhue])", f):
        return None
    mm = re.findall(r"C(?![a-z])(\d*)", f)
    return sum(int(n) if n else 1 for n in mm)
for r in sorted(m.reactions, key=lambda z: z.id):
    if r.boundary or r.id.startswith("bio") or r.bounds == (0, 0):
        continue
    cs = [C(x) for x in r.metabolites]
    if any(c is None for c in cs):
        continue
    imb = sum(co * C(x) for x, co in r.metabolites.items())
    if abs(imb) > 1e-9:
        cre = [d for d, ok in (("fwd", r.upper_bound > 0 and imb > 0), ("rev", r.lower_bound < 0 and imb < 0)) if ok]
        print(f"{r.id}\t{r.bounds}\tC_imb_fwd={imb:g}\tC-creating_dir_open={','.join(cre) or '-'}\tgpr={r.gene_reaction_rule[:30]}\t{r.build_reaction_string(True)[:120]}")
