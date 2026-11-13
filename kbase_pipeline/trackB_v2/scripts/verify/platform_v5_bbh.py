"""Verify the BLAST 2.2.29 + BBH port against a real KBase platform ProteomeComparison of OUR genome.

Platform run (read-only fetch, scripts/verify/fetch_platform_v5.py): kb_fungalmodeling build_fungal_model,
Custom = CoreFungalModelTemplate_V5 (276551/2/1, copy of 251530/2/2), genome1 = Phchr4_2 276551/7/1
(KBase translations, 11,939 proteins), genome2 = FungalTemplateGenome 276551/3/1 (copy of 251530/17/2,
44,697 proteins). ProteomeComparison 276551/12/2 holds the platform BBH result.

This script (poplar) runs propagate.run_blast (BLAST+ 2.2.29, -evalue 1e-10, same chunking) on the
same two proteomes in an isolated root, then propagate.bbh_map, and compares the percent==100 map
with the platform's data2. propagate.py is imported unchanged; only its path globals are redirected.
Usage: python -I platform_v5_bbh.py <vroot> <threads>
  <vroot>/in/kbase_target_276551_7_1.faa, <vroot>/in/v5_template_genome_276551_3_1.faa,
  <vroot>/in/platform_translate_v5.json  (CG id -> [targets] with percent==100 from 276551/12/2)
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(HERE)))
import propagate as P  # noqa: E402

vroot, threads = sys.argv[1], int(sys.argv[2])
P.CG_FAA = os.path.join(vroot, "in", "v5_template_genome_276551_3_1.faa")
P.WORK = os.path.join(vroot, "work")
args = argparse.Namespace(label="Phchr4_2_kbase", engine="blast229", threads=threads, chunk=100,
                          query=os.path.join(vroot, "in", "kbase_target_276551_7_1.faa"))
hits = os.path.join(P.WORK, "blast", "blast229", args.label, f"{args.label}.blast229.tsv")
if not os.path.exists(hits):
    P.run_blast(args)
tr, stats, near = P.bbh_map(hits)
plat = json.load(open(os.path.join(vroot, "in", "platform_translate_v5.json")))
pa = {(c, t) for c, ts in tr.items() for t in ts}
pb = {(c, t) for c, ts in plat.items() for t in ts}
order_diff = [c for c in set(tr) & set(plat) if tr[c] != plat[c] and set(tr[c]) == set(plat[c])]
near_idx = {(n["cg"], n["target"]): n for n in near}
out = {"emulated_bbh_stats": stats, "n_pairs_emulated": len(pa), "n_pairs_platform": len(pb),
       "n_pairs_identical": len(pa & pb), "pairs_only_emulated": sorted(pa - pb), "pairs_only_platform": sorted(pb - pa),
       "near_tie_info_for_differing_pairs": {f"{c}|{t}": near_idx.get((c, t)) for c, t in sorted(pa ^ pb)},
       "n_cg_with_different_target_order": len(order_diff), "hits": hits,
       "blast_manifest": json.load(open(hits + ".json"))}
json.dump(out, open(os.path.join(vroot, "platform_v5_bbh_compare.json"), "w"), indent=1)
print(json.dumps({k: v for k, v in out.items() if k.startswith("n_")}, indent=1))
print("only_emulated", sorted(pa - pb)[:20])
print("only_platform", sorted(pb - pa)[:20])
