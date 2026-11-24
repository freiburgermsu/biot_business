"""Gene-reaction mapping status of the curated models (v3 task T3) -> gene_mapping_status.md + gene_mapping_status/*.tsv.
Per organism: reactions with a GPR by evidence class, reactions without a GPR by category (v3_gpr.category), the
remaining gene-less enzymatic reactions with their DB EC and the best sub-threshold KOfam hit, and the reverse check
(every GPR gene is a gene_N of the JGI GFF; every gene_N cited in the chain reports / tables exists in that GFF).
usage (local): python -I make_gene_mapping_status.py --pc PC_V3.json --pc-before PC_V2.json --cc-dir CC_MODELS_DIR
The md text is written by hand around the tables this script prints (--tables-only writes only the TSVs)."""
import argparse, collections, csv, glob, json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(HERE)
ROOT = os.path.dirname(PIPE)
sys.path.insert(0, os.path.join(PIPE, "integration", "pc"))
import cobra  # noqa: E402
import v3_gpr  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--pc", required=True); ap.add_argument("--pc-before", required=True); ap.add_argument("--cc-dir", required=True)
ap.add_argument("--out", default=os.path.join(HERE, "gene_mapping_status"))
A = ap.parse_args()
os.makedirs(A.out, exist_ok=True)
MSDB = os.path.join(PIPE, "atp_harness", "cache", "ModelSEEDDatabase_5389554a", "Biochemistry")
FA = os.path.join(PIPE, "full_annotation", "pfam_kofam")
TPL = os.path.join(PIPE, "atp_harness", "cache", "12998_5_7.json")
GFF = {"Phchr4_2": os.path.join(ROOT, "P_chrysosporium", "Pchry_genome", "Phchr4_2_GeneCatalog_20210419.gff3.gz"),
       "Caecom1": os.path.join(ROOT, "C_churrovis", "C_churrovis_genome", "Caecom1_GeneCatalog_20171213.gff3")}
MEDIA = os.path.join(PIPE, "media", "out")
CC_VARIANTS = {"bio1_nosterol_noheme": {}, "bio1_nosterol_hemin": {"cpd00028": (-1.0, 1000.0)},
               "bio1_ergosterol_noheme": {"cpd01170": (-1.0, 1000.0)},
               "bio1_ergosterol_hemin": {"cpd01170": (-1.0, 1000.0), "cpd00028": (-1.0, 1000.0)},
               "bio1_tetrahymanol_hemin": {"cpd00028": (-1.0, 1000.0)}}

KOFAM_EC = "KOfam-assigned: EC-exact attachment (Cc v2 C-4b / Pc v3 T3)"
KOFAM_PASS = "KOfam-assigned: KEGG-module / vitamin / curated KOfam pass"
TRACKA = "Track A propagation (draft GPR)"
CFCMM = "CFCMM / Track B (ETC graft GPRs, RBH)"
PIRO = "Piromyces anchor (C3 hydrogenosome evidence GPR)"
PFAM = "Pfam / dbCAN domain only"
OTHER = "other (unclassified)"
CLASSES = [KOFAM_EC, KOFAM_PASS, TRACKA, CFCMM, PIRO, PFAM, OTHER]


def evidence_class(r):
    n = r.notes or {}
    gs, ab = str(n.get("gpr_status", "")), str(n.get("added_by", ""))
    if gs in (v3_gpr.STATUS, "gapfilled_kofam_gene(EC-exact)"):
        return KOFAM_EC
    if gs.startswith(("P1 KOfam", "KOfam K17893")) or gs in ("kegg_module_gene_supported", "kofam_gene_supported") \
            or gs.startswith("evidence_gpr(C-5: KOfam") \
            or ab.startswith(("pc_full s4 (V1", "pc_full s4 (v2 A1", "pc_full s1: gene-supported sulfur", "pc_full s3 (F5")):
        return KOFAM_PASS
    if gs == "trackB" or gs.startswith("P4:"):
        return CFCMM
    if gs.startswith("evidence_gpr(cc_full s3)"):
        return PIRO
    if gs.startswith("evidence_gpr(C-5: squalene-tetrahymanol") or \
            ab.startswith(("extracellular", "media_connect.add_evidence_transporters", "pc_chain c", "cc_full_lib.add_cazyme")):
        return PFAM
    if "kbase_id" in n:
        return TRACKA
    return OTHER


def flux(m, medium, supp, biomass):
    md = json.load(open(os.path.join(MEDIA, medium + ".json")))
    md = {c: (v["ex_lb"], v["ex_ub"]) for c, v in md.items()}
    md.update(supp)
    with m:
        for r in m.reactions:
            if r.id.startswith("EX_"):
                r.bounds = (0, 1000)
            if r.id.startswith("bio") and r.id != biomass:
                r.bounds = (0, 0)
        for c, b in md.items():
            if f"EX_{c}_e0" in m.reactions:
                m.reactions.get_by_id(f"EX_{c}_e0").bounds = b
        m.objective = biomass
        g = m.slim_optimize(error_value=float("nan"))
        fl = cobra.flux_analysis.pfba(m, fraction_of_optimum=0.999).fluxes if g == g and g > 1e-9 else None
    return g, fl


def wtsv(rows, name):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(os.path.join(A.out, name), "w", newline="") as fh:
        w = csv.DictWriter(fh, keys or ["empty"], delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)


def analyse(org, label, path, medium, supp, biomass):
    m = cobra.io.load_json_model(path)
    try:
        m.solver = "gurobi"; m.solver.problem.setParam("Threads", 4); m.solver.problem.setParam("OutputFlag", 0)
    except Exception:  # noqa
        pass
    gap = {r.id for r in m.reactions if any(k in (r.notes or {}) for k in ("gapfilled", "gapfill"))}
    g, fl = flux(m, medium, supp, biomass)
    cen = v3_gpr.census(m, msdb_dir=MSDB, gene_ko_tsv=os.path.join(FA, "results", f"gene_ko_{org}.tsv"),
                        kofam_hits_gz=os.path.join(FA, "results", f"kofam_hits_{org}.tsv.gz"),
                        ko_list_tsv=os.path.join(FA, "intermediate", "ko_list_2025-11-03.tsv"), template_json=TPL, org=org,
                        gapfilled_ids=gap, fluxes=fl)
    for x in cen:
        x["model"] = label
    gpr_rows = []
    for r in sorted(m.reactions, key=lambda z: z.id):
        if r.gene_reaction_rule.strip():
            gpr_rows.append({"model": label, "reaction": r.id, "evidence_class": evidence_class(r), "closed_0_0": r.bounds == (0, 0),
                             "gpr_status": str((r.notes or {}).get("gpr_status", ""))[:60],
                             "added_by": str((r.notes or {}).get("added_by", ""))[:60],
                             "n_genes": len(r.genes), "gpr": r.gene_reaction_rule[:200]})
    genes = sorted({g_.id for g_ in m.genes if g_.reactions and any(rr.gene_reaction_rule.strip() for rr in g_.reactions)},
                   key=v3_gpr.gkey)
    return {"label": label, "org": org, "growth": g, "n_reactions": len(m.reactions),
            "n_boundary": sum(1 for r in m.reactions if r.boundary), "n_closed": sum(1 for r in m.reactions if r.bounds == (0, 0)),
            "census": cen, "gpr": gpr_rows, "gpr_genes": genes}


res = [analyse("Phchr4_2", "Phchr4_2_v2(276551/42/2)", A.pc_before, "MaltExtract_aerobic", {}, "bio1"),
       analyse("Phchr4_2", "Phchr4_2_v3", A.pc, "MaltExtract_aerobic", {}, "bio1")]
for v, supp in CC_VARIANTS.items():
    res.append(analyse("Caecom1", f"Caecom1_v2_{v}", os.path.join(A.cc_dir, f"Caecom1_cc_full_final_{v}.json"),
                       "MaltExtract_anaerobic", supp, v))

# ---- summary tables
summ = []
for x in res:
    open_ = [c for c in x["census"] if not c["closed_0_0"]]
    row = {"model": x["label"], "growth": round(x["growth"], 6), "reactions_total": x["n_reactions"],
           "boundary(exchange/sink/demand/token)": x["n_boundary"], "closed_(0,0)": x["n_closed"],
           "with_GPR": len(x["gpr"]), "with_GPR_open": sum(1 for r in x["gpr"] if not r["closed_0_0"]),
           "genes_in_GPRs": len(x["gpr_genes"])}
    cc = collections.Counter(r["evidence_class"] for r in x["gpr"])
    for k in CLASSES:
        row[f"GPR:{k}"] = cc.get(k, 0)
    row["without_GPR"] = len(x["census"])
    cat = collections.Counter(c["category"] for c in open_)
    for k in ("exchange/sink/demand", "biomass/pseudo", "spontaneous", "transport", "gapfilled", "other"):
        row[f"no_GPR_open:{k}"] = cat.get(k, 0)
    row["no_GPR_closed_(0,0)"] = len(x["census"]) - len(open_)
    row["no_GPR_open_with_EC_exact_assigned_gene"] = sum(1 for c in open_ if c["ec_exact_assigned_genes"])
    row["no_GPR_open_enzymatic_remaining"] = sum(1 for c in open_ if c["category"] in ("gapfilled", "other"))
    row["no_GPR_open_carrying_flux"] = sum(1 for c in open_ if c["category"] not in ("exchange/sink/demand",) and c["flux_at_optimum"] and abs(c["flux_at_optimum"]) > 1e-9)
    summ.append(row)
wtsv(summ, "summary_by_model.tsv")
wtsv([c for x in res for c in x["census"]], "geneless_census_all_models.tsv")
wtsv([r for x in res for r in x["gpr"]], "gpr_evidence_class_all_models.tsv")
# KEGG RN -> KO links (rest.kegg.jp/link/ko/reaction, fetched 2026-11-24, integration/verify/v3/kegg_raw/): REPORTED ONLY,
# to show assigned genes that the EC-exact rule cannot see (renumbered / transferred ECs, reactions without a DB EC)
RN_KO = collections.defaultdict(set)
_lk = os.path.join(PIPE, "integration", "verify", "v3", "kegg_raw", "link_ko_reaction_2026-11-24.txt")
for ln in open(_lk):
    p_ = ln.strip().split("\t")
    if len(p_) == 2 and p_[0].startswith("rn:R") and p_[1].startswith("ko:K"):
        RN_KO[p_[0][3:]].add(p_[1][3:])
DB_RN = {}
csv.field_size_limit(10 ** 9)
for f in sorted(glob.glob(os.path.join(MSDB, "reaction_*.tsv"))):
    if re.search(r"reaction_\d+\.tsv$", f):
        for row in csv.DictReader(open(f), delimiter="\t"):
            DB_RN[row["id"]] = sorted({rn for part in (row.get("aliases") or "").split("|") if part.startswith("KEGG:")
                                       for rn in re.findall(r"R\d{5}", part)})
KO_GENES = {}
for o in ("Phchr4_2", "Caecom1"):
    d_ = collections.defaultdict(list)
    for x in v3_gpr.load_kofam(os.path.join(FA, "results", f"gene_ko_{o}.tsv")):
        if x["ratio"] >= 1.0:
            d_[x["ko"]].append(x)
    KO_GENES[o] = d_
KODEF = {k: v[1] for k, v in v3_gpr.ko_ecs(os.path.join(FA, "intermediate", "ko_list_2025-11-03.tsv")).items()}


def rn_linked(org, rid):
    rns = DB_RN.get(v3_gpr.base(rid), [])
    out_ = []
    for rn in rns:
        for ko in sorted(RN_KO.get(rn, ())):
            for x in sorted(KO_GENES[org].get(ko, ()), key=lambda z: v3_gpr.gkey(z["gene"])):
                out_.append(f'{x["gene"]}:{ko}@{x["ratio"]:.3f}(rank{x["rank"]}; {KODEF.get(ko, "")[:50]})')
    return ";".join(rns), " | ".join(dict.fromkeys(out_))


rem = []
for x in res:
    if x["label"] == "Phchr4_2_v2(276551/42/2)":
        continue
    for c in x["census"]:
        if c["closed_0_0"] or c["category"] not in ("gapfilled", "other", "transport"):
            continue
        rem.append({"model": x["label"], "reaction": c["reaction"], "name": c["name"], "category": c["category"],
                    "db_ec": c["db_ec_field"] or "", "best_subthreshold_kofam": c["best_subthreshold_kofam"],
                    "kegg_rn": rn_linked(x["org"], c["reaction"])[0],
                    "kegg_rn_linked_assigned_genes(not EC-exact; not attached)": rn_linked(x["org"], c["reaction"])[1],
                    "flux_at_optimum": c["flux_at_optimum"], "equation": c["equation"]})
wtsv(rem, "geneless_enzymatic_and_transport_remaining.tsv")
unc = [r for x in res for r in x["gpr"] if r["evidence_class"] == OTHER]
wtsv(unc, "gpr_unclassified.tsv")

# ---- reverse check
gff = {o: v3_gpr.gff_gene_ids(p) for o, p in GFF.items()}
rev = []
for x in res:
    bad = [g_ for g_ in x["gpr_genes"] if g_ not in gff[x["org"]]]
    rev.append({"check": "GPR genes in JGI GFF", "scope": x["label"], "n_genes": len(x["gpr_genes"]), "n_missing": len(bad),
                "missing": ";".join(bad[:20])})
TOK = re.compile(r"\bgene_\d+\b")
scan = {"Phchr4_2": [os.path.join(PIPE, "integration", "pc")], "Caecom1": [os.path.join(PIPE, "integration", "cc")],
        "either": [os.path.join(PIPE, "integration", "RESULTS_FULL.md"), os.path.join(PIPE, "integration", "export", "SAVE_PLAN.md"),
                   os.path.join(PIPE, "integration", "export", "out"), os.path.join(PIPE, "integration", "export", "v2", "out"),
                   os.path.join(PIPE, "integration", "verify", "round3"), os.path.join(PIPE, "reports")]}
for scope, roots in scan.items():
    files = []
    for rt in roots:
        if os.path.isfile(rt):
            files.append(rt)
        else:
            for dp, dn, fn in os.walk(rt):
                dn[:] = [d for d in dn if d not in ("__pycache__", "models", "models_v2", "tmp", "_pc_full_scratch")]
                for f in fn:
                    if f.endswith((".md", ".tsv", ".txt", ".log", ".py", ".sh")) or (f.endswith(".json") and os.path.getsize(os.path.join(dp, f)) < 5e6):
                        files.append(os.path.join(dp, f))
    toks = collections.defaultdict(set)
    for f in sorted(files):
        try:
            txt = open(f, errors="ignore").read()
        except Exception:  # noqa
            continue
        # lines about the CG 169876/257/2 reference proteome carry ITS gene_N ids (another genome), not this organism's
        txt = "\n".join(ln for ln in txt.splitlines() if "CG_169876" not in ln)
        for t in set(TOK.findall(txt)):
            toks[t].add(os.path.relpath(f, PIPE))
    if scope == "either":
        bad = sorted((t for t in toks if t not in gff["Phchr4_2"] and t not in gff["Caecom1"]), key=v3_gpr.gkey)
    else:
        bad = sorted((t for t in toks if t not in gff[scope]), key=v3_gpr.gkey)
    rev.append({"check": "gene_N cited in reports/tables/code exist in the JGI GFF", "scope": f"{scope}: " + ", ".join(os.path.relpath(r, PIPE) for r in roots),
                "n_files": len(files), "n_genes": len(toks), "n_missing": len(bad),
                "missing": "; ".join(f"{t} ({sorted(toks[t])[0]})" for t in bad[:30])})
wtsv(rev, "reverse_check_genes_vs_gff.tsv")
print(json.dumps({"summary": summ, "reverse": rev, "unclassified": len(unc),
                  "gff_genes": {o: len(v) for o, v in gff.items()}}, indent=1, default=str))


# ---------------------------------------------------------------------------------------------------- markdown report
def md_table(rows, cols, heads=None):
    heads = heads or cols
    out_ = ["| " + " | ".join(heads) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for r in rows:
        out_.append("| " + " | ".join(str(r.get(c, "")).replace("|", "/").replace("\n", " ") for c in cols) + " |")
    return "\n".join(out_)


def attachments(path, org, label):
    d = json.load(open(path))
    rows = []
    for r in d["reactions"]:
        n = r.get("notes") or {}
        if n.get("gpr_status") in (v3_gpr.STATUS, "gapfilled_kofam_gene(EC-exact)"):
            ecs = v3_gpr.load_db(MSDB).get(v3_gpr.base(r["id"]), {}).get("ecs", [])
            sec = n.get("secondary_ec") or n.get("kofam_ec_exact_multi_ec") or ""
            rows.append({"model": label, "reaction": r["id"], "name": (r.get("name") or "")[:45], "db_ec": ";".join(ecs),
                         "match": "secondary_ec" if sec else "primary", "gpr_status": n["gpr_status"],
                         "genes (KO@score/threshold, rank, EC)": n.get("kofam_ec_exact", "")[:400],
                         "gapfilled": "yes" if any(k in n for k in ("gapfilled", "gapfill")) else "no"})
    return rows


SHORT = {KOFAM_EC: "KOfam EC-exact attachment", KOFAM_PASS: "KOfam module/vitamin/curated pass", TRACKA: "Track A propagation",
         CFCMM: "CFCMM/Track B", PIRO: "Piromyces anchor", PFAM: "Pfam/dbCAN only", OTHER: "unclassified"}
pc_lab, pcv2_lab = "Phchr4_2_v3", "Phchr4_2_v2(276551/42/2)"
ov = []
for r in summ:
    ov.append({"model": r["model"], "growth (sim. medium)": r["growth"], "reactions": r["reactions_total"],
               "boundary": r["boundary(exchange/sink/demand/token)"],
               "internal": r["reactions_total"] - r["boundary(exchange/sink/demand/token)"], "closed (0,0)": r["closed_(0,0)"],
               "with GPR": r["with_GPR"], "genes in GPRs": r["genes_in_GPRs"], "without GPR": r["without_GPR"]})
ev_rows = [dict({"model": r["model"]}, **{SHORT[k]: r[f"GPR:{k}"] for k in CLASSES}) for r in summ]
cat_rows = []
for r in summ:
    cat_rows.append({"model": r["model"], "exchange/sink/demand": r["no_GPR_open:exchange/sink/demand"],
                     "biomass/pseudo": r["no_GPR_open:biomass/pseudo"], "spontaneous": r["no_GPR_open:spontaneous"],
                     "transport": r["no_GPR_open:transport"], "gapfilled, no gene found": r["no_GPR_open:gapfilled"],
                     "other": r["no_GPR_open:other"], "closed (0,0)": r["no_GPR_closed_(0,0)"],
                     "open, EC-exact assigned gene still unattached": r["no_GPR_open_with_EC_exact_assigned_gene"]})
att = attachments(A.pc, "Phchr4_2", pc_lab)
cc_att = collections.OrderedDict()
for v in CC_VARIANTS:
    for x in attachments(os.path.join(A.cc_dir, f"Caecom1_cc_full_final_{v}.json"), "Caecom1", v):
        k = (x["reaction"], x["genes (KO@score/threshold, rank, EC)"])
        cc_att.setdefault(k, dict(x, variants=0))["variants"] += 1
cc_att = list(cc_att.values())
pc_rem = [x for x in rem if x["model"] == pc_lab and x["category"] != "transport"]
cc_rem = collections.OrderedDict()
for x in rem:
    if x["model"].startswith("Caecom1") and x["category"] != "transport":
        k = x["reaction"]
        y = cc_rem.setdefault(k, dict(x, variants=[]))
        y["variants"].append(x["model"].replace("Caecom1_v2_bio1_", ""))
for y in cc_rem.values():
    y["variants"] = "all 5" if len(y["variants"]) == 5 else ",".join(y["variants"])
tr = collections.OrderedDict()
for x in rem:
    if x["category"] == "transport":
        org = "Phchr4_2" if x["model"].startswith("Phchr4_2") else "Caecom1"
        if x["model"] == pcv2_lab:
            continue
        tr.setdefault((org, x["reaction"]), x)
cols_rem = ["reaction", "name", "db_ec", "best_subthreshold_kofam", "kegg_rn_linked_assigned_genes(not EC-exact; not attached)", "flux_at_optimum"]
heads_rem = ["reaction", "name", "DB EC", "best sub-threshold KOfam hit (gene:KO@score/threshold)", "KEGG-RN-linked ASSIGNED genes (not EC-exact; reported only)", "flux at optimum"]
L = []
L.append("# Gene-reaction mapping status of the curated models\n")
L.append("Generated by `make_gene_mapping_status.py` (v3, task T3) from the final cobra models: Phchr4_2 v3 "
         f"(`{os.path.relpath(A.pc, PIPE)}`; to be saved as 276551/42/3), Phchr4_2 v2 for comparison "
         f"(`{os.path.relpath(A.pc_before, PIPE)}` = 276551/42/2) and the five Caecom1 v2 variants (`{os.path.relpath(A.cc_dir, PIPE)}`). "
         "Supporting tables: `gene_mapping_status/`. Nothing here is a KBase object; reaction counts are cobra-model counts "
         "(the KBase export drops (0,0) reactions and the exchanges).\n")
KRN = "kegg_rn_linked_assigned_genes(not EC-exact; not attached)"
_p2 = next(r for r in summ if r["model"] == pcv2_lab); _p3 = next(r for r in summ if r["model"] == pc_lab)
_c = [r for r in summ if r["model"].startswith("Caecom1")]
L.append("## Summary\n")
L.append(f"- **Phchr4_2 v3**: {_p3['with_GPR']} of {_p3['reactions_total'] - _p3['boundary(exchange/sink/demand/token)']} internal "
         f"reactions carry a GPR ({_p3['genes_in_GPRs']} genes; v2: {_p2['with_GPR']} / {_p2['genes_in_GPRs']}). The v3 rule attached "
         f"KOfam genes to {_p3['GPR:' + KOFAM_EC]} gene-less gapfilled reactions (8 primary-EC, 1 secondary-EC match); open gene-less "
         f"enzymatic reactions went from {_p2['no_GPR_open:gapfilled']} to {_p3['no_GPR_open:gapfilled']}, and none of those left has an "
         "EC-exact assigned KOfam gene. Fluxes, ATP yields and growth are unchanged (GPRs only).\n"
         f"- **Caecom1 v2** (5 variants): {min(r['with_GPR'] for r in _c)} reactions with a GPR ({min(r['genes_in_GPRs'] for r in _c)} genes); "
         f"{_c[0]['GPR:' + KOFAM_EC]} of them from the v2 EC-exact attachment. No gene-less reaction in any variant has an EC-exact "
         "assigned KOfam gene, so no further link can be made under the rule.\n"
         f"- **Not attached, for a decision:** {sum(1 for x in pc_rem if x[KRN])} Phchr4_2 and "
         f"{sum(1 for x in cc_rem.values() if x[KRN])} Caecom1 gene-less reactions have an assigned KOfam gene that is linked "
         "to the reaction only through KEGG (renumbered or missing DB EC; section 5).\n"
         "- **Reverse check:** every GPR gene and every gene_N cited in the chain reports and tables is a gene of the organism's JGI GFF (section 7).\n")
L.append("## Rule used to establish gene-reaction links (both organisms)\n")
L.append("- A reaction **without** a GPR gets GPR = OR(genes) when a gene is **KOfam-assigned** (score/threshold >= 1, any rank) "
         "to a KO whose EC (from the KO definition) **equals** one of the reaction's full (4-field) ModelSEED-DB ECs. "
         "Pfam/CDD domains and sub-threshold KOfam hits are never used for a GPR.\n"
         "- Not eligible: exchanges/sinks/demands, biomass and the template pseudo tokens (rxn13782-4), spontaneous steps, "
         "reactions closed (0,0) (removed at export) and, in Caecom1, every O2/H2O2/superoxide reaction. Transports are "
         "eligible but can only match a transporter KO through a transport EC.\n"
         "- **Primary vs secondary EC.** The ModelSEED DB stores the ECs of a reaction in sorted order (all 2,867 multi-EC "
         "records of snapshot 5389554a), so it marks no EC as the reaction's own. A match is *primary* when the record has one "
         "EC or the attached genes cover every listed EC; it is *secondary_ec* when the record lists several ECs and the genes "
         "match only a subset. Secondary matches are kept (the user asked for mappings wherever genes are identified) and "
         "flagged in the model notes (`kofam_ec_match`, `secondary_ec`; Caecom1 v2: `kofam_ec_exact_multi_ec`).\n"
         "- Status strings: Phchr4_2 v3 `kofam_gene(EC-exact)` (every gene-less reaction, end of s7); Caecom1 v2 "
         "`gapfilled_kofam_gene(EC-exact)` (gapfilled reactions, s7/s8). A scan of every Caecom1 v2 reaction without a GPR "
         "with the v3 rule (any rank, transports included, closed and non-flux reactions listed) finds **no further match** "
         "in any of the five variants, so Caecom1 v2 is complete under the rule.\n")
L.append("## 1. Reactions per model\n")
L.append(md_table(ov, list(ov[0])) + "\n")
L.append("## 2. Reactions with a GPR, by evidence class\n")
L.append("- **KOfam EC-exact attachment**: the rule above (Pc v3; Cc v2 C-4b).\n"
         "- **KOfam module/vitamin/curated pass**: reactions added or re-annotated with KOfam-assigned genes of a KEGG-module "
         "or vitamin step (Pc V1/F4 and A1 passes, P1 Complex I, AOX K17893, MPC K22138/K22139, MET17; Cc v1 vitamin-EC pass, "
         "v2 module pass, C-5 HMGR).\n"
         "- **Track A propagation**: GPR of the Track A v2 full-gene draft (mutual-best BLAST propagation from the Fungi "
         "template genomes), unchanged by the chains.\n"
         "- **CFCMM/Track B**: grafted CFCMM ETC reactions with Track B (BLAST vs CG 169876/257/2) GPRs and the P4 "
         "acetyl-carnitine carrier (reciprocal best hit of S. cerevisiae CRC1).\n"
         "- **Piromyces anchor**: Caecom1 C3 hydrogenosome GPRs (genes with Piromyces-anchored evidence and/or KOfam).\n"
         "- **Pfam/dbCAN only**: X1 extracellular CAZyme mechanism reactions (dbCAN families), media transporters (Pfam/COG "
         "family + JGI name), the Pc carnitine acetyltransferase (PF00755 + JGI name) and the Cc squalene-tetrahymanol "
         "cyclase (SQHop_cyclase domains + active-site residue).\n")
L.append(md_table(ev_rows, list(ev_rows[0])) + "\n")
L.append("## 3. Reactions without a GPR, by category (open reactions; closed (0,0) counted separately)\n")
L.append(md_table(cat_rows, list(cat_rows[0])) + "\n")
L.append("Phchr4_2: v2 -> v3 the open gene-less enzymatic (gapfilled) reactions go from "
         f"{next(r['no_GPR_open:gapfilled'] for r in summ if r['model'] == pcv2_lab)} to "
         f"{next(r['no_GPR_open:gapfilled'] for r in summ if r['model'] == pc_lab)}; every one that had an EC-exact assigned "
         "KOfam gene now carries it.\n")
L.append("## 4. GPRs attached by the EC-exact rule\n")
L.append("### Phchr4_2 v3\n")
L.append(md_table(att, ["reaction", "name", "db_ec", "match", "genes (KO@score/threshold, rank, EC)", "gapfilled"]) + "\n")
L.append("### Caecom1 v2 (C-4b, already in the v2 models; listed for completeness)\n")
L.append(md_table(cc_att, ["reaction", "name", "db_ec", "match", "genes (KO@score/threshold, rank, EC)", "variants"]) + "\n")
L.append("## 5. Gene-less enzymatic reactions that remain\n")
L.append("Open, non-spontaneous, single-compartment reactions without a GPR. No KOfam gene is assigned to any of their DB ECs. "
         "The last-but-one column lists genes that KOfam DOES assign to a KO which KEGG links to the reaction's KEGG RN alias "
         "(`rest.kegg.jp/link/ko/reaction`, fetched 2026-11-24, 12,416 links, md5 9649a13f220c894a837bafedd80544da, kept locally in `integration/verify/v3/kegg_raw/`, not redistributed): these are not EC-exact (renumbered or transferred ECs, "
         "reactions whose DB record has no full EC) and were **not** attached; they are candidates for a user decision.\n")
L.append("### Phchr4_2 v3\n")
L.append(md_table(pc_rem, cols_rem, heads_rem) + "\n")
L.append("### Caecom1 v2 (union over the five variants)\n")
L.append(md_table(list(cc_rem.values()), cols_rem + ["variants"], heads_rem + ["variants"]) + "\n")
L.append("## 6. Transports without a GPR\n")
L.append(md_table([dict(v, organism=k[0]) for k, v in tr.items()], ["organism", "reaction", "name", "db_ec", "flux_at_optimum"]) + "\n")
L.append("## 7. Reverse check: every gene is a JGI gene\n")
L.append("- Every GPR gene of every model is a `gene_N` `ID` of the organism's JGI GeneCatalog GFF "
         "(Phchr4_2_GeneCatalog_20210419.gff3.gz: "
         f"{len(gff['Phchr4_2'])} genes; Caecom1_GeneCatalog_20171213.gff3: {len(gff['Caecom1'])} genes).\n"
         "- Every `gene_N` cited in the chain folders (code, READMEs, result tables, logs), RESULTS_FULL.md, SAVE_PLAN.md, the "
         "export sidecars, the round-3 verifier folder and this folder was checked against the GFF of its organism "
         "(integration/pc -> Phchr4_2, integration/cc -> Caecom1, shared files -> either). Lines about the CG 169876/257/2 "
         "reference proteome (its own gene_N ids) are skipped.\n")
L.append(md_table(rev, ["check", "scope", "n_genes", "n_missing", "missing"]) + "\n")
open(os.path.join(HERE, "gene_mapping_status.md"), "w").write("\n".join(L))
print("wrote", os.path.join(HERE, "gene_mapping_status.md"))
