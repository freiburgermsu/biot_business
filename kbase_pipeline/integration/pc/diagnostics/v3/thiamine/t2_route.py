"""T2 (v3, 2026-11-24): thiamine / TPP route in the Phchr4_2 v2 final model (276551/42/2), report only.
usage: python -I t2_route.py <model.json> <out_dir>
Writes: t2_growth.tsv, t2_tpp_reactions.tsv (every reaction touching a thiamine-family species, with flux/FVA),
t2_tpp_producers_trace.tsv (back-walk from TPP at the optimum), t2_ko_check.tsv, t2_pfam_check.tsv, t2_ec_genes.tsv."""
import csv, glob, gzip, json, os, re, sys
import cobra

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
MODEL, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
MSDB = os.path.join(PIPE, "atp_harness", "cache", "ModelSEEDDatabase_5389554a", "Biochemistry")
PFK = os.path.join(PIPE, "full_annotation", "pfam_kofam")
MEDIA = os.path.join(PIPE, "media", "out")
csv.field_size_limit(10 ** 9)


def wtsv(rows, name):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(os.path.join(OUT, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, keys or ["empty"], delimiter="\t", lineterminator="\n")
        w.writeheader(); w.writerows(rows)


def rd(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


DB = {}
for f in sorted(glob.glob(os.path.join(MSDB, "reaction_*.tsv"))):
    if re.search(r"reaction_\d+\.tsv$", f):
        for row in csv.DictReader(open(f), delimiter="\t"):
            DB[row["id"]] = row
# ---- KOfam tables
KOL = {r["knum"]: r for r in rd(os.path.join(PFK, "intermediate", "ko_list_2025-11-03.tsv"))}
KO_EC = {k: sorted(re.search(r"\[EC:([^\]]+)\]", v["definition"]).group(1).split()) if "[EC:" in v["definition"] else []
         for k, v in KOL.items()}
ASSIGNED = rd(os.path.join(PFK, "results", "gene_ko_Phchr4_2.tsv"))
HITS = rd(os.path.join(PFK, "results", "kofam_hits_Phchr4_2.tsv.gz"))
EC_ASSIGNED = {}
for r in ASSIGNED:
    for e in KO_EC.get(r["ko"], []):
        EC_ASSIGNED.setdefault(e, []).append(f'{r["gene_id"]}:{r["ko"]}@{float(r["score_over_threshold"]):.3f}(r{r["rank_in_gene"]})')
BEST_SUB = {}      # EC -> best sub-threshold (gene, ko, ratio)
BEST_KO = {}       # KO -> best hit (gene, ratio, assigned)
for r in HITS:
    try:
        thr = float(r["threshold"]); sc = float(r["used_score"])
    except ValueError:
        continue
    ratio = sc / thr if thr > 0 else 0.0
    k = r["ko"]
    if k not in BEST_KO or ratio > BEST_KO[k][1]:
        BEST_KO[k] = (r["gene_id"], ratio, r["assigned"], r["evalue"])
    if r["assigned"] == "1":
        continue
    for e in KO_EC.get(k, []):
        if e not in BEST_SUB or ratio > BEST_SUB[e][2]:
            BEST_SUB[e] = (r["gene_id"], k, ratio)


def ec_genes(ecs):
    a = sorted({x for e in ecs for x in EC_ASSIGNED.get(e, [])})
    s = [f"{e}:{BEST_SUB[e][0]}:{BEST_SUB[e][1]}@{BEST_SUB[e][2]:.3f}" for e in ecs if e in BEST_SUB]
    return " ".join(a), " ".join(s)


# ---- model and media
m = cobra.io.load_json_model(MODEL)
m.solver = "gurobi"; m.solver.problem.setParam("Threads", 8)


def set_medium(name, closed=()):
    md = json.load(open(os.path.join(MEDIA, f"{name}.json")))
    for r in m.reactions:
        if r.id.startswith("EX_"):
            r.bounds = (0.0, 1000.0)
    for c, v in md.items():
        rid = f"EX_{c}_e0"
        if rid in m.reactions:
            m.reactions.get_by_id(rid).bounds = (v["ex_lb"], v["ex_ub"])
    for c in closed:
        rid = f"EX_{c}_e0"
        if rid in m.reactions:
            m.reactions.get_by_id(rid).lower_bound = 0.0
    for r in m.reactions:
        if r.id.startswith("bio") and r.id != "bio1":
            r.bounds = (0, 0)
    m.objective = "bio1"


THI = {"cpd00056": "TPP", "cpd00305": "thiamine", "cpd00793": "TMP", "cpd02654": "THZ-P", "cpd02775": "HMP-P",
       "cpd02894": "HMP-PP"}
# add other thiamine-family species by name
for x in m.metabolites:
    b = x.id.rsplit("_", 1)[0]
    nm = (x.name or "").lower()
    if any(k in nm for k in ("thiam", "toxopyrimidine", "hydroxyethyl-thiazole", "thiazole", "hydroxymethylpyrimidine",
                             "aminoimidazole ribotide", "hmp", "adenosine diphospho-5-")):
        THI.setdefault(b, x.name)
THI_CLOSE = [c for c in THI if f"EX_{c}_e0" in m.reactions]
rows_g = []
for med in ("KirkDefined_aerobic", "MaltExtract_aerobic"):
    for lab, closed in (("as_medium", ()), ("thiamine_family_uptake_closed", THI_CLOSE)):
        with m:
            set_medium(med, closed)
            g = m.slim_optimize(error_value=float("nan"))
        rows_g.append({"medium": med, "condition": lab, "closed": ";".join(closed) if closed else "", "growth": round(g, 6)})
wtsv(rows_g, "t2_growth.tsv")
print(rows_g)

with m:
    set_medium("KirkDefined_aerobic", THI_CLOSE)
    g = m.slim_optimize()
    sol = cobra.flux_analysis.pfba(m)
    fl = sol.fluxes
    thi_rx = sorted({r for x in m.metabolites if x.id.rsplit("_", 1)[0] in THI for r in x.reactions}, key=lambda r: r.id)
    fva = cobra.flux_analysis.flux_variability_analysis(m, thi_rx, fraction_of_optimum=1.0)
    fva0 = cobra.flux_analysis.flux_variability_analysis(m, thi_rx, fraction_of_optimum=0.0)


def origin(r):
    n = r.notes or {}
    if "gapfilled" in n:
        return f"gapfill {n['gapfilled']}"
    if "kbase_id" in n:
        return "Track A draft"
    return str(n.get("added_by", "other"))[:80]


def bal(r):
    try:
        b = {k: v for k, v in r.check_mass_balance().items() if k != "charge" and abs(v) > 1e-9}
    except Exception:
        b = "?"
    return json.dumps(b) if b else "balanced"


rows = []
for r in thi_rx:
    b = r.id.rsplit("_", 1)[0]
    db = DB.get(b, {})
    ecs = [e for e in (db.get("ec_numbers") or "").split("|") if re.match(r"^\d+\.\d+\.\d+\.\d+$", e)]
    a, s = ec_genes(ecs)
    rows.append({"reaction": r.id, "flux_pFBA_KirkDefined_thiamine_closed": round(float(fl[r.id]), 10),
                 "FVA_min(opt)": round(float(fva.loc[r.id, "minimum"]), 10), "FVA_max(opt)": round(float(fva.loc[r.id, "maximum"]), 10),
                 "FVA_min(any)": round(float(fva0.loc[r.id, "minimum"]), 6), "FVA_max(any)": round(float(fva0.loc[r.id, "maximum"]), 6),
                 "bounds": str(r.bounds), "gpr": r.gene_reaction_rule, "origin": origin(r), "name": (r.name or "")[:70],
                 "db_name": db.get("name", "")[:70], "db_ec": db.get("ec_numbers", ""), "db_rev": db.get("reversibility", ""),
                 "kegg_map00730": "rn00730" in (db.get("pathways") or ""), "element_balance(model formulas)": bal(r),
                 "kofam_assigned_genes_for_ec": a, "best_subthreshold_for_ec": s,
                 "equation": r.build_reaction_string(True)[:240], "equation_ids": r.reaction[:240]})
wtsv(rows, "t2_tpp_reactions.tsv")

# ---- back-walk from TPP_c0: producers carrying flux (positive production direction), recursively over thiamine species
trace, seen = [], set()
front = [("cpd00056_c0", 0)]
while front:
    mid, depth = front.pop(0)
    if mid in seen or mid not in m.metabolites:
        continue
    seen.add(mid)
    x = m.metabolites.get_by_id(mid)
    for r in sorted(x.reactions, key=lambda z: z.id):
        v = float(fl[r.id])
        if abs(v) < 1e-12 or r.id.startswith("bio"):
            continue
        prod = r.metabolites[x] * v
        if prod <= 0:
            continue
        subs = [y for y, c in r.metabolites.items() if c * v < 0]
        trace.append({"depth": depth, "metabolite": f"{mid} ({x.name})", "producer": r.id, "flux": round(v, 10),
                      "made_mmol": round(prod, 10), "gpr": r.gene_reaction_rule, "origin": origin(r),
                      "substrates": "; ".join(f"{y.id}({y.name})" for y in subs),
                      "element_balance": bal(r), "equation_dir": r.build_reaction_string(True)[:200]})
        for y in subs:
            if y.id.rsplit("_", 1)[0] in THI or depth < 1:
                front.append((y.id, depth + 1))
wtsv(trace, "t2_tpp_producers_trace.tsv")
for t in trace:
    print(t["depth"], t["metabolite"][:40], t["producer"], t["flux"], t["gpr"][:30], t["origin"][:30], t["element_balance"][:60])

# ---- KO check
KOS = [("THI4", "fungal thiazole synthase", "K03146"), ("THI5/NMT1", "fungal HMP-P synthase", "K18278"),
       ("THI6", "fungal TMP synthase/HET kinase", "K14153"), ("THI20/21 (TenA)", "HMP-P kinase / thiaminase II", "K00877"),
       ("THI20/21 (ThiD)", "HMP kinase / HMP-P kinase", "K00941"), ("THI80", "thiamine pyrophosphokinase", "K00949"),
       ("ThiC", "bacterial HMP-P synthase", "K03147"), ("ThiG", "bacterial thiazole synthase", "K03149"),
       ("ThiH", "bacterial tyrosine lyase", "K03150"), ("ThiF", "bacterial ThiS adenylyltransferase", "K03148"),
       ("ThiS", "sulfur carrier", "K03154"), ("ThiO", "glycine oxidase", "K03153"), ("ThiI", "tRNA sulfurtransferase", "K03151"),
       ("ThiE", "bacterial TMP synthase", "K00788"), ("ThiL", "bacterial TMP kinase", "K00946"),
       ("ThiM", "bacterial HET kinase", "K00878"), ("TenA", "thiaminase II (K20896)", "K20896"),
       ("ThiN/TPK", "thiamine pyrophosphokinase (bacterial)", "K00949"), ("NMT1 paralog K22699?", "", "K22699"),
       ("THI7/THI10", "thiamine transporter", "K22283")]
ko_rows = []
for gene, role, ko in KOS:
    asg = [r for r in ASSIGNED if r["ko"] == ko]
    b = BEST_KO.get(ko)
    ko_rows.append({"yeast/bacterial gene": gene, "role": role, "KO": ko, "KO_definition": KOL.get(ko, {}).get("definition", "absent from ko_list")[:80],
                    "threshold": KOL.get(ko, {}).get("threshold", ""), "score_type": KOL.get(ko, {}).get("score_type", ""),
                    "assigned_genes": " ".join(f'{r["gene_id"]}@{float(r["score_over_threshold"]):.3f}(r{r["rank_in_gene"]})' for r in asg),
                    "best_hit_any": f"{b[0]}@{b[1]:.3f}(assigned={b[2]},E={b[3]})" if b else "no hit (E<=0.01)"})
wtsv(ko_rows, "t2_ko_check.tsv")
for r in ko_rows:
    print(r["yeast/bacterial gene"], r["KO"], r["assigned_genes"] or "-", "|", r["best_hit_any"])

# ---- Pfam check
PF = {"PF01946": "Thi4", "PF09084": "NMT1 (THI5)", "PF01964": "ThiC_Rad_SAM", "PF02581": "TMP-TENI (ThiE/THI6)",
      "PF08543": "Phos_pyr_kin (ThiD/THI20)", "PF02110": "HK (ThiM/THI6)", "PF04263": "TPK_catalytic (THI80)",
      "PF04265": "TPK_B1_binding (THI80)", "PF03070": "TENA_THI-4 (TenA/THI20)", "PF05690": "ThiG",
      "PF00899": "ThiF", "PF02597": "ThiS", "PF13667": "ThiC-associated", "PF10120": "ThiP?", "PF09992": "NAD-binding_9"}
dom = rd(os.path.join(PFK, "results", "pfam_domains_Phchr4_2.tsv.gz"))
pf_rows = []
acc_key = next(k for k in dom[0] if "acc" in k.lower() or k.lower().startswith("pfam"))
for acc, nm in PF.items():
    hits = sorted({(d["gene_id"]) for d in dom if d[acc_key].split(".")[0] == acc})
    pf_rows.append({"pfam": acc, "name": nm, "n_genes": len(hits), "genes": " ".join(hits)})
wtsv(pf_rows, "t2_pfam_check.tsv")
print(pf_rows)
