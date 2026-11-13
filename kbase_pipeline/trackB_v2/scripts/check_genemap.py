"""Smoke test (local): results/etc_gpr_map_Phchr4_2.tsv as gene_map for
atp_harness/biot_model_tools.graft_cfcmm_etc on the Phchr4_2 draft fixture.
Usage (from kbase_pipeline/atp_harness, cached fixtures):
  ~/Documents/py_venv/bin/python -I ../trackB_v2/scripts/check_genemap.py 255060/31/1 251530/2/2
Prints, per column (gpr, gpr_ko_supported), how many grafted reactions received a Track B GPR
and whether the GPR round-trips."""
import csv, sys
sys.path.insert(0, "/home/freiburger/Documents/biot_business/kbase_pipeline/atp_harness")
import biot_model_tools as bt
FIX, CF = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open("/home/freiburger/Documents/biot_business/kbase_pipeline/trackB_v2/results/etc_gpr_map_Phchr4_2.tsv"), delimiter="\t"))
for col in ("gpr", "gpr_ko_supported"):
    gm = {r["reaction"]: r[col] for r in rows if r[col]}
    m = bt.load_kbase_model(FIX, sort=True)
    cf = bt.load_kbase_model(CF, sort=True)
    draft_genes = {g.id for g in m.genes}
    g = bt.graft_cfcmm_etc(m, cf, gene_map=gm, add_aox=False)
    ok = all(m.reactions.get_by_id(k).gene_reaction_rule.replace("(", "").replace(")", "").split() and
             {x.id for x in m.reactions.get_by_id(k).genes} == set(gm[k].replace("(", " ").replace(")", " ").replace(" and ", " ").replace(" or ", " ").split())
             for k in gm if k in m.reactions)
    mapgenes = {x for k in gm for x in gm[k].replace("(", " ").replace(")", " ").replace(" and ", " ").replace(" or ", " ").split()}
    print(col, "n_rxn_in_map", len(gm), "grafted_with_trackB", sum(1 for x in g["added"] if x.get("gpr_status") == "trackB"),
          "gpr_roundtrip_ok", ok, "map_genes", len(mapgenes), "of_which_in_draft", len(mapgenes & draft_genes),
          "status", {x["reaction"]: x.get("gpr_status") for x in g["added"]})
