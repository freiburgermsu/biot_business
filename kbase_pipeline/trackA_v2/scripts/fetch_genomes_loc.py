"""Read-only fetch of genome 276551/7/1 (Phchr4_2) and 276551/10/1 (Caecom1) features: id, type, location,
protein_translation. Writes <out>/genome_<ref>_loc.json and the query FASTA in GenomeProteomeComparison
extractProteome order (features with non-empty trimmed protein_translation, stable-sorted by
(contig, start, stop) of location[0], start/stop as BlastProteomes.java L212-218).
Usage: ~/Documents/py_venv/bin/python -I fetch_genomes_loc.py <out_dir>"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbws import ws_call  # noqa: E402

out = sys.argv[1]
for ref, lab in (("276551/7/1", "Phchr4_2"), ("276551/10/1", "Caecom1")):
    p = os.path.join(out, f"genome_{ref.replace('/', '_')}_loc.json")
    if not os.path.exists(p):
        d = ws_call("get_objects2", {"objects": [{"ref": ref, "included": [
            "/id", "/scientific_name", "/features/[*]/id", "/features/[*]/type", "/features/[*]/location",
            "/features/[*]/protein_translation"]}]})["data"][0]
        json.dump(d, open(p, "w"))
    feats = json.load(open(p))["data"]["features"]
    rows = []
    for f in feats:
        s = (f.get("protein_translation") or "").strip()
        if not s:
            continue
        c, st, strand, ln = f["location"][0]
        rows.append((c, st if strand == "+" else st - ln, st + ln if strand == "+" else st, f["id"], s))
    rows.sort(key=lambda x: (x[0], x[1], x[2]))  # Python sort is stable, like Collections.sort
    with open(os.path.join(out, f"kbase_query_{lab}_{ref.replace('/', '_')}.faa"), "w") as fh:
        seen = set()
        for c, a, b, i, s in rows:
            if i in seen:
                raise SystemExit(f"duplicate id {i}")
            seen.add(i)
            fh.write(f">{i}\n{s}\n")
    print(lab, ref, "features", len(feats), "with protein", len(rows))
