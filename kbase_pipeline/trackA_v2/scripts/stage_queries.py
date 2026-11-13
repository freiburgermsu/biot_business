"""Build the Track A BLAST query sets (all in GenomeProteomeComparison extractProteome order:
stable sort by (contig, start, stop) of the genome feature's location[0]).

  Phchr4_2_kbase  : KBase protein translations of 276551/7/1 (11,939) = exactly what the platform BLASTed (gate)
  Phchr4_2_extra  : JGI sequences of gene_N whose KBase translation is missing or differs, plus a
                    100-sequence control (the first 100 gate queries) to check cross-run identity
  Caecom1_full    : all 15,009 JGI gene_N proteins (ordered by 276551/10/1 locations)
  Caecom1_kbextra : KBase translations of 276551/10/1 that differ from the JGI sequence, plus the same kind
                    of control (first 100 KBase queries whose sequence equals JGI)
Full-proteome hits are later assembled per query (BLAST results are per-query independent: the e-value uses the
query length and the DB size only), see trackA.py assemble_hits.
Usage: python -I stage_queries.py <ta_dir> <out_dir>"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "trackB_v2"))
import propagate as P  # noqa: E402

ta, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
meta = {}
for lab, ref in (("Phchr4_2", "276551_7_1"), ("Caecom1", "276551_10_1")):
    feats = json.load(open(os.path.join(ta, f"genome_{ref}_loc.json")))["data"]["features"]
    order = []
    for f in feats:
        c, st, strand, ln = f["location"][0]
        order.append((c, st if strand == "+" else st - ln, st + ln if strand == "+" else st, f["id"]))
    order.sort(key=lambda x: (x[0], x[1], x[2]))
    ids_all = [x[3] for x in order]
    kb = {f["id"]: (f.get("protein_translation") or "").strip() for f in feats}
    jgi = P.read_fasta(os.path.join(ta, "jgi", f"{lab}.gene_N.faa"))
    assert set(jgi) <= set(kb), "JGI gene_N ids missing from the KBase genome"
    missing = [i for i in ids_all if i in jgi and not kb[i]]
    differ = [i for i in ids_all if i in jgi and kb[i] and kb[i] != jgi[i]]
    same = [i for i in ids_all if i in jgi and kb[i] and kb[i] == jgi[i]]
    kb_only = [i for i in ids_all if kb[i] and i not in jgi]
    full_order = [i for i in ids_all if i in jgi]
    json.dump(full_order, open(os.path.join(out, f"{lab}_full_query_order.json"), "w"))
    meta[lab] = {"genome": ref.replace("_", "/"), "n_features": len(feats), "n_kbase_translated": sum(1 for v in kb.values() if v),
                 "n_jgi": len(jgi), "jgi_ids_all_features_of_genome": set(jgi) <= set(kb),
                 "n_kbase_missing_translation": len(missing), "n_kbase_differs": len(differ), "differs": differ,
                 "n_identical": len(same), "n_kbase_only": len(kb_only)}

    def write(name, ids, seqs):
        with open(os.path.join(out, f"{name}.faa"), "w") as fh:
            for i in ids:
                fh.write(f">{i}\n{seqs[i]}\n")
        meta[lab][name] = len(ids)
    kbase_q = [i for i in ids_all if kb[i]]
    ctrl = [i for i in kbase_q if i in same][:100]
    if lab == "Phchr4_2":
        write("Phchr4_2_kbase", kbase_q, kb)
        ex = [i for i in full_order if i in set(missing) | set(differ)]
        write("Phchr4_2_extra", ex + [i for i in ctrl if i not in ex], {**kb, **{i: jgi[i] for i in ex}})
        meta[lab]["control_ids"] = ctrl
    else:
        write("Caecom1_full", full_order, jgi)
        write("Caecom1_kbextra", differ + [i for i in ctrl if i not in differ], kb)
        meta[lab]["control_ids"] = ctrl
json.dump(meta, open(os.path.join(out, "stage_queries.json"), "w"), indent=1)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("control_ids",)} for k, v in meta.items()}, indent=1))
