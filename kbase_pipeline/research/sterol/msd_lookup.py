import csv, glob, re, sys
csv.field_size_limit(10**9)
B="/home/freiburger/Documents/biot_business/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry/"
cpds={}
for f in sorted(glob.glob(B+"compound_[0-9][0-9].tsv")):
    with open(f) as fh:
        rd=csv.reader(fh,delimiter="\t")
        hdr=next(rd)
        for row in rd:
            row=row+[""]*(len(hdr)-len(row))
            d=dict(zip(hdr,row)); cpds[d["id"]]=d
print("n cpds",len(cpds))
pat=re.compile(sys.argv[1],re.I)
hits=[]
for c,d in cpds.items():
    blob=" ".join([d["name"],d["abbreviation"],d["aliases"]])
    if pat.search(blob):
        hits.append(c)
for c in hits:
    d=cpds[c]
    kegg=re.findall(r"KEGG: ([^|]*)",d["aliases"]); chebi=re.findall(r"ChEBI: ([^|]*)",d["aliases"]); mc=re.findall(r"MetaCyc: ([^|]*)",d["aliases"]); bigg=re.findall(r"BiGG: ([^|]*)",d["aliases"])
    print(c,"|",d["name"],"|",d["formula"],"| charge",d["charge"],"| mass",d["mass"],"| obsolete",d["is_obsolete"],"| core",d["is_core"],"| KEGG",kegg,"| MetaCyc",mc[:1],"| BiGG",bigg[:1],"| inchikey",d["inchikey"])
