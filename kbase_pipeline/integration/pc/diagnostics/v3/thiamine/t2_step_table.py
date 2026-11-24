"""T2 step table: each step of the fungal (M00898) / bacterial thiamine route, the model reaction (or the DB reaction
that is absent from the model), GPR, origin, flux at the KirkDefined_aerobic optimum with thiamine closed, KOfam genes
(assigned, score/threshold, rank) or the best sub-threshold hit, and the yeast control (targeted KOfam search).
usage: t2_step_table.py model results_dir"""
import csv, gzip, json, os, sys
import cobra
PIPE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "..", ".."))
PFK = os.path.join(PIPE, "full_annotation", "pfam_kofam", "results")
m = cobra.io.load_json_model(sys.argv[1]); RES = sys.argv[2]
tpl = json.load(open(os.path.join(PIPE, "atp_harness", "cache", "12998_5_7.json"))); tpl = tpl.get("data", tpl)
TPL = {r["id"] for r in tpl["reactions"]}
flux = {r["reaction"]: r for r in csv.DictReader(open(os.path.join(RES, "t2_tpp_reactions.tsv")), delimiter="\t")}
ass = {}
for r in csv.DictReader((l for l in open(os.path.join(PFK, "gene_ko_Phchr4_2.tsv")) if not l.startswith("#")), delimiter="\t"):
    ass.setdefault(r["ko"], []).append(f'{r["gene_id"]}@{float(r["score_over_threshold"]):.3f}(r{r["rank_in_gene"]})')
best = {}
with gzip.open(os.path.join(PFK, "kofam_hits_Phchr4_2.tsv.gz"), "rt") as fh:
    for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"):
        try:
            q = float(r["used_score"]) / float(r["threshold"])
        except ValueError:
            continue
        if r["ko"] not in best or q > best[r["ko"]][1]:
            best[r["ko"]] = (r["gene_id"], q)
yeast_names = {"YGR144W": "THI4", "YFL058W": "THI5", "YJR156C": "THI11", "YNL332W": "THI12", "YDL244W": "THI13",
               "YPL214C": "THI6", "YOL055C": "THI20", "YPL258C": "THI21", "YPR121W": "THI22", "YOR143C": "THI80"}
yeast = {}
for r in csv.DictReader(open(os.path.join(RES, "t2_kofam_targets_cg_pc.tsv")), delimiter="\t"):
    if r["proteome"].startswith("CG") and r["target"] in yeast_names:
        yeast.setdefault(r["ko"], []).append(f'{yeast_names[r["target"]]}@{r["ratio"]}{"(assigned)" if r["assigned"] == "1" else ""}')
STEPS = [
    ("1 pyrimidine: His + PLP -> HMP-P (THI5/NMT1)", "rxn40428_c0", ["K18278"]),
    ("1b pyrimidine: AIR + SAM -> HMP-P (bacterial ThiC)", "rxn20643_c0", ["K03147"]),
    ("2 thiazole: NAD + Gly + Cys(THI4) -> ADP-thiazole (THI4)", "rxn47854_c0", ["K03146", "K22699"]),
    ("2b thiazole: DXP + iminoglycine + ThiS -> thiazole-P (bacterial ThiG/ThiH/ThiS/ThiF)", "rxn27289_c0", ["K03149", "K03150", "K03154", "K03148"]),
    ("3 HMP -> HMP-P (THI20/21 kinase; salvage)", "rxn02484_c0", ["K00877", "K00941"]),
    ("4 HMP-P -> HMP-PP (THI20/21)", "rxn03108_c0", ["K00877", "K00941"]),
    ("5 HET -> HET-P (THI6 kinase domain; salvage)", "rxn03075_c0", ["K14154", "K00878"]),
    ("6 HMP-PP + HET-P -> TMP (THI6 / ThiE)", "rxn02305_c0", ["K14154", "K00788", "K14153"]),
    ("7 TMP -> thiamine (phosphatase)", "rxn01539_c0", ["K01078", "K14394"]),
    ("7b TMP -> TPP (bacterial ThiL)", "rxn00438_c0", ["K00946"]),
    ("8 thiamine -> TPP (THI80)", "rxn00440_c0", ["K00949"]),
    ("9 thiamine uptake (NCS1 family)", "rxn09657_c0", []),
    ("10 thiamine -> HMP + HET (thiaminase II, TenA; salvage)", "rxn01537_c0", ["K00877", "K20896"]),
    ("X stand-in: dTDP + H2O + Trx(ox) -> 'TPP' + Trx(red) (draft RNR custom r-14-hm, reverse)", "r__DASH__14__DASH__hm_c0", ["K10808", "K10807"]),
    ("X' dTMP -> dTDP (feeds X)", "rxn01513_c0", []),
]
rows = []
for step, rid, kos in STEPS:
    b, cmp_ = rid.rsplit("_", 1)
    inm = rid in m.reactions
    r = m.reactions.get_by_id(rid) if inm else None
    n = (r.notes or {}) if r is not None else {}
    org = ("gapfill " + n["gapfilled"]) if "gapfilled" in n else ("Track A draft" if "kbase_id" in n else str(n.get("added_by", ""))[:60]) if inm else "absent from model"
    f = flux.get(rid, {})
    rows.append({"step": step, "reaction": rid, "in_model": inm, "in_Fungi_template_12998/5/7": f"{b}_{cmp_[0]}" in TPL,
                 "bounds": str(r.bounds) if inm else "", "gpr": r.gene_reaction_rule if inm else "", "origin": org,
                 "flux_KirkDefined_thiamine_closed": f.get("flux_pFBA_KirkDefined_thiamine_closed", "") if inm else "",
                 "equation": r.build_reaction_string(True)[:150] if inm else "",
                 "KOs": " ".join(kos),
                 "Pc_KOfam_assigned": "; ".join(f"{k}:{','.join(ass[k])}" for k in kos if k in ass),
                 "Pc_best_hit_if_unassigned": "; ".join(f"{k}:{best[k][0]}@{best[k][1]:.3f}" if k in best else f"{k}:no hit(E<=0.01)" for k in kos if k not in ass),
                 "S.cerevisiae_control": "; ".join(f"{k}:{' '.join(yeast.get(k, ['-']))}" for k in kos)})
with open(os.path.join(RES, "t2_step_table.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
for r in rows:
    print(r["step"][:60], "|", r["reaction"], r["in_model"], r["in_Fungi_template_12998/5/7"], r["bounds"], r["gpr"][:40], "|", r["origin"][:28], "|", r["flux_KirkDefined_thiamine_closed"], "|", r["Pc_KOfam_assigned"][:70], "|", r["Pc_best_hit_if_unassigned"][:60], "|", r["S.cerevisiae_control"][:90])
