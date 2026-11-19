"""Verifier fix F1 evidence: what the round-2 restore_directions hydrolysis rules did to the two full-gene Track A v2
drafts, and what the guarded rule (biot_model_tools._hydrolysis_guard, integration round) does instead.

For each organism the draft is loaded exactly as its chain loads it (sort=True) and restore_directions is run twice on
copies with the chain's own arguments (CFCMM 251530/2/2 + Fungi template 12998/5/7; Caecom1 through
cc_curation.restore_directions_cc with its gut-fungal exclusions):
  round2 : hydrolysis_guard=False, etc_redox_o2_consuming=False   (round-2 behaviour)
  fixed  : hydrolysis_guard=True (DB / annotation EC, else KOfam gene EC), etc_redox_o2_consuming=True (O2-coupled
           reactions O2-consuming; substrate:cyt c oxidoreductases cyt-c-reducing)
Writes results/hydrolysis_rule_audit_<org>.tsv: every reaction that either run assigned with a hydrolysis rule, or
whose bounds differ between the runs, with the EC / template / DB evidence and an automatic verdict.
No solver is used. READ-ONLY (cached public objects; local fbamodel JSON drafts).

  BIOT_MSDB_DIR=atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry python -I hydrolysis_rule_audit.py
"""
import collections
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(PIPE, "hydrogenosome_cc", "scripts"))
import biot_model_tools as bt  # noqa: E402

FA = os.path.join(PIPE, "full_annotation", "pfam_kofam", "results")
ORGS = {"Phchr4_2": os.path.join(PIPE, "trackA_v2", "results", "full", "Phchr4_2_full.fbamodel.json"),
        "Caecom1": os.path.join(PIPE, "trackA_v2", "results", "full", "Caecom1_full.fbamodel.json")}


def run(org, m, guard, gene_ec):
    cf = bt.cfcmm_directions(bt.load_kbase_model("251530/2/2", sort=True))
    tpl = bt.load_template_directions()
    kw = dict(cfcmm=cf, template=tpl, hydrolysis_guard=guard, etc_redox_o2_consuming=guard,
              gene_ec=gene_ec if guard else None)
    if org == "Caecom1":
        import cc_curation as cc
        rlog, _d, _e = cc.restore_directions_cc(m, **kw)
    else:
        rlog = bt.restore_directions(m, **kw)
    return {x["reaction"]: x for x in rlog}


def main():
    out_dir = os.path.join(HERE, "results")
    db = bt.load_modelseed_reactions()
    tpl = bt.load_template_directions()
    summary = {}
    for org, path in ORGS.items():
        gene_ec = bt.load_kofam_gene_ec(os.path.join(FA, f"gene_ko_{org}.tsv"))
        base = bt.load_fbamodel_file(path, f"trackA_v2_full/{org}_full/1", name=f"{org}_full", sort=True)
        m_old, m_new = base.copy(), base.copy()
        old = run(org, m_old, False, gene_ec)
        new = run(org, m_new, True, gene_ec)
        rows = []
        for r in sorted(base.reactions, key=lambda x: x.id):
            o, n = old.get(r.id, {}), new.get(r.id, {})
            ro, rn = m_old.reactions.get_by_id(r.id), m_new.reactions.get_by_id(r.id)
            hyd = str(o.get("rule", "")).startswith("hydrolysis_rule") or str(n.get("rule", "")).startswith("hydrolysis_rule")
            changed = tuple(ro.bounds) != tuple(rn.bounds)
            if not (hyd or changed):
                continue
            b = r.id.rsplit("_", 1)[0]
            ecs, src = bt.reaction_ec_evidence(r, db, None)
            gecs = sorted({e for g in r.genes for e in gene_ec.get(g.id, ())})
            dbrev, dbo = (db[b]["rev"], bt._orientation_vs_db(r, db[b]["stoich"])) if b in db else ("", 0)
            tid = b + "_" + r.id.rsplit("_", 1)[-1][0]
            tdir = ""
            if tid in tpl:
                to = bt._orientation_vs_template(r, tpl[tid][1])
                tdir = f"{tpl[tid][0]}(orient {to})"
            old_rule, new_rule = str(o.get("rule", "")), str(n.get("rule", ""))
            if old_rule.startswith("hydrolysis_rule") and not new_rule.startswith("hydrolysis_rule"):
                eff = "released_by_guard"
            elif changed and (old_rule.startswith("etc_redox") or new_rule.startswith("etc_redox")):
                eff = ("etc_redox_O2_consuming" if any(bt.base_id(x) == "cpd00007" for x in r.metabolites)
                       else "etc_redox_cytc_reducing")
            elif changed:
                eff = "other(" + old_rule.split(":")[0] + "->" + new_rule.split(":")[0] + ")"
            else:
                eff = "unchanged(hydrolysis rule kept)"
            all_ec = ecs or gecs
            if eff == "released_by_guard":
                verdict = ("round-2 direction WRONG: condensation catalysed by a non-hydrolase (EC " + ",".join(all_ec) + ")"
                           if all_ec else "round-2 direction contradicted by template/DB evidence (no EC)")
            elif eff.startswith("unchanged"):
                verdict = ("hydrolase (EC class 3): hydrolysis direction kept" if any(e.startswith("3.") for e in all_ec)
                           else "no EC evidence: hydrolysis direction kept (manual review)")
            else:
                verdict = ""
            rows.append({"organism": org, "reaction": r.id, "kbase_id": r.notes.get("kbase_id", r.id), "name": r.name,
                         "effect": eff, "verdict_auto": verdict,
                         "round2_rule": old_rule, "round2_bounds": str(ro.bounds), "fixed_rule": new_rule,
                         "fixed_bounds": str(rn.bounds), "orientation_changed": changed,
                         "guard_evidence": n.get("hydrolysis_guard", ""),
                         "ec_reaction": ",".join(ecs), "ec_source": src, "ec_kofam_genes": ",".join(gecs),
                         "db_reversibility": dbrev, "db_orientation": dbo, "template": tdir,
                         "gpr": r.gene_reaction_rule, "equation": r.build_reaction_string(use_metabolite_names=True)[:250]})
        bt.write_tsv(rows, os.path.join(out_dir, f"hydrolysis_rule_audit_{org}.tsv"))
        summary[org] = {"rows": len(rows),
                        "effect": dict(sorted(collections.Counter(x["effect"] for x in rows).items())),
                        "round2_hydrolysis_rule_reactions": sum(1 for x in rows if x["round2_rule"].startswith("hydrolysis_rule")),
                        "orientation_changed": sorted(x["reaction"] for x in rows if x["orientation_changed"])}
    with open(os.path.join(out_dir, "hydrolysis_rule_audit_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "orientation_changed"} for k, v in summary.items()},
                     indent=1))


if __name__ == "__main__":
    main()
