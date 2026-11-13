"""Public (no auth) fetch of FungalTemplate.genome 25992/104/6 (genome2 of the release default_temp
proteome comparison, read from ProteomeComparison 276551/12/1 genome2ref): id, location, protein_translation.
Writes the BLAST DB FASTA exactly as BlastProteomes/BlastStarter build it: features with non-empty trimmed
protein_translation, stable-sorted by (contig, start, stop), then a LinkedHashMap keyed by feature id
(a repeated id keeps its FIRST position and the LAST sequence; all 6,002 repeated ids carry identical sequences).
Usage: ~/Documents/py_venv/bin/python -I fetch_template_genome_db.py <out_dir>"""
import json
import os
import sys
from collections import OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbws import ws_call  # noqa: E402

out = sys.argv[1]
p = os.path.join(out, "FungalTemplate_genome_25992_104_6_loc.json")
if not os.path.exists(p):
    d = ws_call("get_objects2", {"objects": [{"ref": "25992/104/6", "included": [
        "/id", "/features/[*]/id", "/features/[*]/location", "/features/[*]/protein_translation"]}]}, auth=False)["data"][0]
    json.dump(d, open(p, "w"))
feats = json.load(open(p))["data"]["features"]
rows = []
for f in feats:
    s = (f.get("protein_translation") or "").strip()
    if not s:
        continue
    c, st, strand, ln = f["location"][0]
    rows.append((c, st if strand == "+" else st - ln, st + ln if strand == "+" else st, f["id"], s))
rows.sort(key=lambda x: (x[0], x[1], x[2]))
m = OrderedDict()
for c, a, b, i, s in rows:
    m[i] = s  # LinkedHashMap.put: position of first insertion, value of last
with open(os.path.join(out, "FungalTemplate_25992_104_6.db.faa"), "w") as fh:
    for i, s in m.items():
        fh.write(f">{i}\n{s}\n")
print("features", len(feats), "with protein", len(rows), "unique ids", len(m))
