"""v2 D3: WHY the Track A draft / the v1 chain did not capture the amino-acid steps that the A1 pass adds (run on poplar,
read-only, after the chain). One row per step that is not covered in c0 of the v1 final model, plus the namespace and
explicit cases, with evidence for each candidate cause:
  (a) Track A keeps only strict mutual-best BLAST pairs (percentOfBestScore == 100) against FungalTemplate.genome 104/6:
      for every Phchr4_2 KOfam gene of the step and every template gene of the reaction: bits, percent, and which
      protein out-scored the pair (BLAST+ 2.2.29 table of the Track A full build)
  (b) template gene untranslatable: in the template's genome 25992/104/5 but not in 104/6 (907 such genes)
  (c) custom template reaction / species ids splitting the route (namespace)
  (d) a direction layer of s1 closed the biosynthetic direction (c0 coverage in v1 s0 but not in v1 s1)
  (e) the gapfill media carry free amino acids (uptake ceilings vs the gapfill target), so gapfill never had to add
      biosynthesis (checked: no amino-acid step among the v1 s6/s7 gapfilled reactions)
  (f) the F4 V1 module table (inputs/kegg_modules_2026-11-13.tsv) has no amino-acid module
  (g) the master-template reaction is gene-less, so keep_nogene_rxn = 0 drops it
  (h) the master template has the reaction (with genes) only outside the cytosol / the draft keeps it only there
usage (poplar): BIOT_MSDB_DIR=... python -I aa_why.py --ta <trackA_v2 dir> --v1 <v1 models dir> --out <dir>"""
import argparse
import collections
import csv
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts"))
sys.path.insert(0, HERE)
import cobra  # noqa: E402
from common import load_media_json, msdb_compounds, msdb_reactions, write_tsv  # noqa: E402
import atp_safe_gapfill as asg  # noqa: E402
import aa_pass as aa  # noqa: E402
import evidence as ev  # noqa: E402
import v2_fixes as v2  # noqa: E402


def fid(ref):
    return ref.split("/")[-1]


def java_round(x):
    import math
    return int(math.floor(x + 0.5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ta", required=True)
    ap.add_argument("--v1", required=True, help="dir with the v1 chain models pc_full_s0.json, pc_full_s1.json, Phchr4_2_pc_full_final.json")
    ap.add_argument("--v1-results", required=True, help="the v1 results dir (s1_direction_log.tsv, s1_direction_layers.tsv, s6/s7_gapfilled_reactions.tsv)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    R = os.path.join(a.ta, "inputs", "ref")
    tmpl = json.load(open(os.path.join(R, "master_fungal_template_fix_25992_245_2.json")))["data"]
    g5 = {f["id"] for f in json.load(open(os.path.join(R, "FungalTemplate_genome_25992_104_5_prot.json")))["data"]["features"]}
    g6 = {f["id"] for f in json.load(open(os.path.join(R, "FungalTemplate_genome_25992_104_6_prot.json")))["data"]["features"]}
    tgenes = collections.defaultdict(list)          # master-template reaction id -> [[subunit features] per alternative]
    for r in tmpl["modelreactions"]:
        tgenes[r["id"]] = [[fid(f) for s in p.get("modelReactionProteinSubunits", []) for f in s.get("feature_refs") or []]
                           for p in r.get("modelReactionProteins", [])]
    by_base = collections.defaultdict(list)
    prot_rxns = collections.defaultdict(set)        # template protein -> master-template reactions whose GPR has it
    for rid in tgenes:
        by_base[rid.rsplit("_", 1)[0]].append(rid)
        for alt in tgenes[rid]:
            for g in alt:
                prot_rxns[g].add(rid)
    # BLAST+ 2.2.29 table of the Track A full build (query = Phchr4_2 gene, subject = template protein)
    hits = collections.defaultdict(float)
    best_q, best_s = collections.defaultdict(float), collections.defaultdict(float)
    top_q, top_s = {}, {}
    with open(os.path.join(a.ta, "work", "assembled", "Phchr4_2_full.blast229.tsv")) as fh:
        for ln in fh:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            q, s, b = p[0], p[1], float(p[11])
            hits[(q, s)] = max(hits[(q, s)], b)
            if b > best_q[q]:
                best_q[q], top_q[q] = b, s
            if b > best_s[s]:
                best_s[s], top_s[s] = b, q
    bbh = set()
    with open(os.path.join(a.ta, "results", "full", "Phchr4_2_full.bbh_pairs.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            bbh.add((r["template_gene"], r["target_gene"]))
    db, cpds = msdb_reactions(), msdb_compounds()
    _, td = asg.load_fungi_template()
    tpl_ids = [r["id"] for r in td["reactions"]]
    m_fin = cobra.io.load_json_model(os.path.join(a.v1, "Phchr4_2_pc_full_final.json"))
    m_s0 = cobra.io.load_json_model(os.path.join(a.v1, "pc_full_s0.json"))
    m_s1 = cobra.io.load_json_model(os.path.join(a.v1, "pc_full_s1.json"))
    cand = aa.candidates(m_fin, db, cpds, tpl_ids)
    st = aa.steps()
    kc = aa.kegg_cpd_index(cpds)
    cov0, cov1 = aa.coverage(m_s0, st, kc, cpds), aa.coverage(m_s1, st, kc, cpds)
    pot0 = aa.coverage(m_s0, st, kc, cpds, ignore_bounds=True)
    rlog = {r["reaction"]: r for r in csv.DictReader(open(os.path.join(a.v1_results, "s1_direction_log.tsv")), delimiter="\t")}
    lay = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(a.v1_results, "s1_direction_layers.tsv")), delimiter="\t"):
        if r.get("bounds_before") != r.get("bounds_after"):
            lay[r["reaction"]].append(f'{r.get("layer")}:{str(r.get("action", ""))[:40]}')
    gapfilled = []
    for t in ("s6", "s7"):
        p = os.path.join(a.v1_results, f"{t}_gapfilled_reactions.tsv")
        if os.path.exists(p):
            gapfilled += [r["reaction"] for r in csv.DictReader(open(p), delimiter="\t")]
    # (e) amino-acid import ceilings on the gapfill media (uptake cap / bio1 coefficient)
    bio = m_fin.reactions.bio1
    eceil = {}
    for med in ("MaltExtract_aerobic_gapfill", "MaltExtract_aerobic"):
        md = load_media_json(med)
        for cpd in aa.AA20:
            x = f"{cpd}_c0"
            coef = -bio.metabolites.get(m_fin.metabolites.get_by_id(x), 0.0) if x in m_fin.metabolites else 0.0
            if cpd in md and coef > 0:
                eceil[(med, cpd)] = round(-md[cpd]["ex_lb"] / coef, 4)
    f4_groups = sorted({r["group"] for r in ev.module_lines()})
    rows = []
    gf_base = set(gapfilled)
    for c in cand:     # steps that v1 covers in c0 ONLY by gene-less gapfilled reactions (e.g. MTHFR for methionine)
        cov_c0 = {x.split("(")[0].split("[")[0] for x in c["coverage"].split("c0:")[1].split(";")[0].split(",")} \
            if "c0:" in c["coverage"] else set()
        if c["decision"] == "covered" and cov_c0 and cov_c0 <= gf_base \
                and all(not m_fin.reactions.get_by_id(r).gene_reaction_rule for r in cov_c0 if r in m_fin.reactions):
            c["decision"] = "covered_only_by_geneless_gapfill(" + ",".join(sorted(cov_c0)) + ")"
    todo = [c for c in cand if c["decision"] != "covered"]
    for c in todo:
        s = next(x for x in st if x["module"] == c["module"] and x["order"] == int(c["order"]))
        ms_ids = [x for x in c["modelseed_rxns"].split(";") if x]
        steps_genes = [g for g in c["genes"].split(" or ") if g]
        trx = sorted({t for b in ms_ids for t in by_base.get(b, [])})
        tg = sorted({g for t in trx for alt in tgenes[t] for g in alt})
        geneless_tpl = [t for t in trx if not any(alt for alt in tgenes[t])]
        untrans = [g for g in tg if g in g5 and g not in g6]
        transl = [g for g in tg if g in g6]
        pairs = []
        for G in steps_genes:
            for T in transl:
                b = hits.get((G, T))
                if not b:
                    continue
                pct = java_round(b * 100.0 / max(best_q[G], best_s[T]) + 1e-6)
                why = []
                if best_s[T] > b:
                    why.append(f"{T}'s best target is {top_s.get(T)} ({best_s[T]:g} bits)")
                if best_q[G] > b:
                    why.append(f"{G}'s best template protein is {top_q.get(G)} ({best_q[G]:g} bits)")
                pairs.append({"G": G, "T": T, "bits": b, "pct": pct, "bbh": (T, G) in bbh, "why": "; ".join(why)})
        pairs.sort(key=lambda x: (-x["bits"], x["G"], x["T"]))
        # each KOfam gene's own best template protein: is it a BBH pair, and which master-template reactions carry it?
        tops = []
        for G in steps_genes:
            T = top_q.get(G)
            if not T:
                tops.append(f"{G}: no BLAST hit")
                continue
            rx = sorted(prot_rxns.get(T, set()))
            tops.append(f"{G}: best {T} ({best_q[G]:g} bits; {'BBH' if (T, G) in bbh else 'not BBH: ' + str(top_s.get(T)) + ' ' + format(best_s[T], 'g') + ' bits'}; "
                        f"in 104/6: {T in g6}; master-template reactions with {T}: {len(rx)}"
                        + (f" e.g. {','.join(rx[:6])}" if rx else " (none: the BBH partner is linked to no reaction)") + ")")
        bbh_any = [p for p in pairs if p["bbh"]]
        # compartments of the master template copies that carry genes
        comp_genes = sorted({t.rsplit("_", 1)[1] for t in trx if any(alt for alt in tgenes[t])})
        k = (c["module"], int(c["order"]))
        # (d): a single-step c0 reaction of this step (lumped/reversed catabolic reactions excluded) that s1 closed
        single0 = sorted({x.split("(")[0] for x in pot0.get(k, {}).get("c0", []) if "[lump]" not in x})
        single1 = {x.split("(")[0] for x in cov1.get(k, {}).get("c0", []) if "[lump]" not in x}
        d_flag = bool(single0) and not single1
        d_detail = ""
        if d_flag:
            ids = single0
            d_detail = "; ".join(f"{rid}: s0 {list(m_s0.reactions.get_by_id(rid).bounds) if rid in m_s0.reactions else '-'} -> "
                                 f"s1 {list(m_s1.reactions.get_by_id(rid).bounds) if rid in m_s1.reactions else '-'} "
                                 f"rule={rlog.get(rid, {}).get('rule', '')} layers={lay.get(rid, [])}" for rid in ids)[:600]
        causes = []
        if not trx:
            causes.append("not_in_master_template")
        if trx and len(geneless_tpl) == len(trx):
            causes.append("g:template_reaction_geneless(keep_nogene_rxn=0)")
        if tg and len(untrans) == len(tg):
            causes.append("b:all_template_genes_untranslatable(104/5_not_104/6)")
        elif untrans:
            causes.append(f"b(partial):{len(untrans)}/{len(tg)}_template_genes_untranslatable")
        if transl and steps_genes and not bbh_any:
            causes.append("a:no_mutual_best_pair(percent<100)" if pairs else "a:no_BLAST_hit_of_the_KOfam_gene(s)_to_the_template_genes(e<=1e-10)")
            if any(top_q.get(G) and top_q[G] not in tg for G in steps_genes):
                causes.append("a1:the_gene's_best_template_protein_is_not_in_this_reaction's_template_GPR")
        if bbh_any and "c0" not in [x for x in comp_genes]:
            causes.append(f"h:propagated_only_in_{','.join(comp_genes)}")
        elif comp_genes and "c0" not in comp_genes:
            causes.append(f"h:template_genes_only_in_{','.join(comp_genes)}")
        if c["decision"].startswith("covered_outside") or c["decision"] == "ADD_localisation_duplicate":
            causes.append("h:draft_has_the_step_only_outside_c0(" + c["coverage"][:80] + ")")
        if d_flag:
            causes.append("d:s1_direction_rule_closed_the_c0_biosynthetic_direction")
        if c["decision"].startswith("covered_only_by_geneless_gapfill"):
            causes.append("gapfill_added_a_geneless_copy_although_a_KOfam_gene_exists")
        elif not any(r.rsplit("_", 1)[0] in ms_ids for r in gapfilled):
            causes.append("e:gapfill_media_supply_the_amino_acid(no_step_gapfilled)")
        if s["group"] not in f4_groups:
            causes.append("f:no_amino_acid_module_in_F4")
        rows.append({"group": c["group"], "module": c["module"], "order": c["order"], "rn": c["rn"], "step": c["step"][:60],
                     "kos": c["kos"], "kofam_genes": c["gene_kos"], "v1_decision": c["decision"],
                     "v1_coverage": c["coverage"][:120], "modelseed_rxns": c["modelseed_rxns"],
                     "master_template_copies": ";".join(f"{t}[{sum(len(alt) for alt in tgenes[t])} genes]" for t in trx),
                     "template_genes": len(tg), "template_genes_untranslatable": ";".join(untrans)[:200],
                     "best_pairs(gene,template,bits,percent,BBH,outscored_by)": " | ".join(
                         f"{p['G']},{p['T']},{p['bits']:g},{p['pct']},{'BBH' if p['bbh'] else 'no'},{p['why']}" for p in pairs[:4])[:900],
                     "kofam_gene_best_template_protein": " | ".join(tops)[:900],
                     "s0_to_s1_direction_detail": d_detail, "causes": ";".join(causes)})
    # namespace / explicit cases (not visible as uncovered steps in the v1 c0 table)
    for rid, old, new, why in v2.AA_NAMESPACE:
        r = m_s0.reactions.get_by_id(rid) if rid in m_s0.reactions else None
        rows.append({"group": "aa_Lys", "module": "M00030", "order": "6-8", "rn": "R03098 R04863 R04390",
                     "step": "L-2-aminoadipate reductase (lumped custom template reaction)", "kos": "K00143",
                     "kofam_genes": r.gene_reaction_rule if r else "", "v1_decision": "species split",
                     "master_template_copies": rid, "causes": f"c:custom_species_{old}_instead_of_{new}",
                     "s0_to_s1_direction_detail": "", "best_pairs(gene,template,bits,percent,BBH,outscored_by)": why[:300]})
    for t, (grp, gpr, why) in aa.EXTRA_ADDITIONS.items():
        b = t.rsplit("_", 1)[0]
        trx = sorted(by_base.get(b, []))
        rows.append({"group": grp, "module": "M00010", "order": "2", "rn": "R01325 R01900 R01324", "step": "aconitase (cytosol)",
                     "kos": "K01681;K27802;K01682", "kofam_genes": "none assigned (K01681 best: gene_12314 1056/1382; gene_6059 827/1382)",
                     "v1_decision": "covered_outside_c0_only", "master_template_copies": ";".join(
                         f"{x}[{sum(len(alt) for alt in tgenes[x])} genes]" for x in trx),
                     "causes": "h:draft_aconitase_only_in_m0;KOfam_K01681_unassigned;e;f", "s0_to_s1_direction_detail": "",
                     "best_pairs(gene,template,bits,percent,BBH,outscored_by)": why[:300]})
    write_tsv(rows, os.path.join(a.out, "A1_why_not_captured.tsv"))
    summ = {"n_rows": len(rows), "cause_counts": dict(collections.Counter(x.split("(")[0].split(":")[0] for r in rows for x in r["causes"].split(";") if x)),
            "e_amino_acid_import_ceilings_h-1": {f"{k[0]}|{k[1]}": v for k, v in sorted(eceil.items())},
            "e_min_ceiling": {med: min((v, cp) for (md_, cp), v in eceil.items() if md_ == med) for med in ("MaltExtract_aerobic_gapfill", "MaltExtract_aerobic")},
            "e_gapfill_min_growth": 0.1, "f_F4_module_groups": f4_groups,
            "template_genes_104_5": len(g5), "template_genes_104_6": len(g6),
            "v1_gapfilled_reactions": sorted(gapfilled)}
    json.dump(summ, open(os.path.join(a.out, "A1_why_not_captured_summary.json"), "w"), indent=1, sort_keys=True, default=str)
    print(json.dumps(summ["cause_counts"]), len(rows))


if __name__ == "__main__":
    main()
