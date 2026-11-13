"""Fetch the remaining reference data that trackA.py reads (public; no auth; read-only), with sha256 sums:
  FungalTemplate_genome_25992_104_5_prot.json : 25992/104/5 feature ids (the template model's genome_ref;
                                                feature refs resolve here) + protein_translation
  Fungi_template.json                         : NewKBaseModelTemplates/Fungi (latest = 12998/5/7), the model's
                                                template_ref, used by edit_metabolic_model re-adds
  biochem_kbase_default_latest.json           : kbase/default latest (= 489/6/15), selected fields; KBaseStore.pm
                                                L344-347 redirects 489/6/<n> to it
  fba_tools_b083384_Compounds.json            : fba_tools b083384 data/Compounds.json (git blob; lazy
                                                inchikey/smiles builders), from raw.githubusercontent.com
  ModelSEEDDatabase_v1.0_reactions.tsv        : KEGG pathway annotation for reports only (not used by the emulator)
Usage: ~/Documents/py_venv/bin/python -I fetch_refdata.py <out_dir>"""
import hashlib
import json
import os
import sys
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kbws import ws_call  # noqa: E402

out = sys.argv[1]
os.makedirs(out, exist_ok=True)


def ws(ref, fn, inc=None):
    p = os.path.join(out, fn)
    if not os.path.exists(p):
        o = {"ref": ref}
        if inc:
            o["included"] = inc
        json.dump(ws_call("get_objects2", {"objects": [o]}, auth=False)["data"][0], open(p, "w"))
    return p


def url(u, fn):
    p = os.path.join(out, fn)
    if not os.path.exists(p):
        urllib.request.urlretrieve(u, p)
    return p


files = [
    ws("25992/104/5", "FungalTemplate_genome_25992_104_5_prot.json",
       ["/id", "/features/[*]/id", "/features/[*]/protein_translation"]),
    ws("NewKBaseModelTemplates/Fungi", "Fungi_template.json"),
    ws("kbase/default", "biochem_kbase_default_latest.json",
       ["/reactions/[*]/id", "/reactions/[*]/name", "/reactions/[*]/direction", "/reactions/[*]/reagents",
        "/compounds/[*]/id", "/compounds/[*]/name", "/compounds/[*]/formula", "/compounds/[*]/defaultCharge",
        "/compartments"]),
    url("https://raw.githubusercontent.com/kbaseapps/fba_tools/b083384ac00d4f9d7cb796a664ee3ffd017cf248/data/Compounds.json",
        "fba_tools_b083384_Compounds.json"),
    url("https://raw.githubusercontent.com/ModelSEED/ModelSEEDDatabase/v1.0/Biochemistry/reactions.tsv",
        "ModelSEEDDatabase_v1.0_reactions.tsv"),
]
for p in files:
    info = ""
    if p.endswith(".json") and not p.endswith("Compounds.json"):
        i = json.load(open(p)).get("info")
        info = f" ws {i[6]}/{i[0]}/{i[4]} {i[1]}" if i else ""
    print(hashlib.sha256(open(p, "rb").read()).hexdigest(), os.path.basename(p) + info)
