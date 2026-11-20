import json, sys, re
for path in sys.argv[1:]:
    m=json.load(open(path))
    print("=====",path.split("/")[-1], "nrxn",len(m["reactions"]))
    genes_of_interest={"gene_7790","gene_12122","gene_1025","gene_1643","gene_106","gene_4933","gene_8190","gene_2484","gene_1463","gene_5850","456585"}
    for r in m["reactions"]:
        rid=r["id"]; base=rid.split("_")[0]
        gpr=r.get("gene_reaction_rule","")
        hit_gene=[g for g in genes_of_interest if re.search(r"\b"+g+r"\b",gpr)]
        if base in {"rxn02064","rxn02065","rxn04147","rxn02062","rxn28880","rxn02063","rxn05070","rxn05071","rxn09646","rxn00003","rxn01450","rxn02175","rxn01373"} or hit_gene:
            print(rid, "|", r.get("name",""), "|", r["lower_bound"], r["upper_bound"], "| GPR:", gpr[:120])
    mets={mm["id"] for mm in m["metabolites"]}
    print("cpd00559 squalene in model:", [x for x in mets if x.startswith("cpd00559")], "| cpd03625:", [x for x in mets if x.startswith("cpd03625")], "| cpd00350 FPP:", [x for x in mets if x.startswith("cpd00350")])
