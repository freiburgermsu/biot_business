"""Read-only fetch of the KBase platform Track B build of Phchr4_2 with CFCMM V5 (no writes, no jobs).

Objects (ws 276551, readable with ~/.kbase/token; the token is never printed):
  18/1 Phchr4_2_CFCMMv5_core   FBAModel (edit_metabolic_model of 13/2, no edits)
  13/2 Phchr4_2_draftModel     FBAModel (fba_tools propagate_model_to_new_genome, translate_only, keep_nogene_rxn=1)
  12/2 proteinCompPhchr4_2     ProteomeComparison (kb_fungalmodeling build_fungal_model; genome1 276551/7/1,
                               genome2 276551/3/1)
   2/1 CoreFungalModelTemplate_V5  FBAModel, copy of 251530/2/2 (the Custom template)
   3/1 FungalTemplateGenome    Genome, copy of 251530/17/2 (id, functions, protein_translation only)
   7/1 Phchr4_2                Genome (id, functions, protein_translation only)
Writes <out>/{v5_276551_18_1,draft_276551_13_2,proteinComp_276551_12_2,template_276551_2_1,
tgenome_276551_3_1_ids,genome_276551_7_1_feat}.json plus FASTA of both proteomes (features with a
non-empty trimmed protein_translation, Genome feature order = extractProteome) and
platform_translate_v5.json (CG id -> targets with percentOfBestScore == 100, data2 order).
Usage: ~/Documents/py_venv/bin/python -I fetch_platform_v5.py <out_dir>
"""
import json
import os
import sys
import urllib.request

WS = "https://kbase.us/services/ws"
FEAT = ["/features/[*]/id", "/features/[*]/functions", "/features/[*]/function", "/features/[*]/protein_translation"]
OBJS = [("276551/18/1", "v5_276551_18_1.json", None), ("276551/13/2", "draft_276551_13_2.json", None),
        ("276551/12/2", "proteinComp_276551_12_2.json", None), ("276551/2/1", "template_276551_2_1.json", None),
        ("276551/3/1", "tgenome_276551_3_1_ids.json", FEAT + ["/id", "/scientific_name"]),
        ("276551/7/1", "genome_276551_7_1_feat.json", FEAT)]


def ws_call(method, params):
    token = open(os.path.expanduser("~/.kbase/token")).read().strip()
    req = urllib.request.Request(WS, data=json.dumps({"method": f"Workspace.{method}", "version": "1.1", "id": "1",
                                                      "params": [params]}).encode(), headers={"Authorization": token})
    r = json.load(urllib.request.urlopen(req, timeout=1800))
    if "error" in r:
        raise RuntimeError(r["error"]["message"][:500])
    return r["result"][0]


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for ref, fn, inc in OBJS:
        p = os.path.join(out, fn)
        if os.path.exists(p):
            continue
        o = {"ref": ref}
        if inc:
            o["included"] = inc
        json.dump(ws_call("get_objects2", {"objects": [o]})["data"][0], open(p, "w"))
    for fn, faa in (("genome_276551_7_1_feat.json", "kbase_target_276551_7_1.faa"),
                    ("tgenome_276551_3_1_ids.json", "v5_template_genome_276551_3_1.faa")):
        feats = json.load(open(os.path.join(out, fn)))["data"]["features"]
        with open(os.path.join(out, faa), "w") as fh:
            for f in feats:
                s = (f.get("protein_translation") or "").strip()
                if s:
                    fh.write(f">{f['id']}\n{s}\n")
    pc = json.load(open(os.path.join(out, "proteinComp_276551_12_2.json")))["data"]
    n1, n2 = pc["proteome1names"], pc["proteome2names"]
    tr = {}
    for j, lst in enumerate(pc["data2"]):
        ts = [n1[i] for i, _sc, pct in lst if pct == 100]
        if ts:
            tr[n2[j]] = ts
    json.dump(tr, open(os.path.join(out, "platform_translate_v5.json"), "w"))
    print(f"{len(tr)} CG features with a percent==100 hit; {sum(map(len, tr.values()))} pairs")


if __name__ == "__main__":
    main()
