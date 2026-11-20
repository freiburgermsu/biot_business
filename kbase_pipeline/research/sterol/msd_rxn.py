import csv, glob, sys, re
csv.field_size_limit(10**9)
B="/home/freiburger/Documents/biot_business/kbase_pipeline/atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry/"
targets=set(sys.argv[1].split(","))
for f in sorted(glob.glob(B+"reaction_[0-9][0-9].tsv")):
    with open(f) as fh:
        rd=csv.reader(fh,delimiter="\t"); hdr=next(rd)
        for row in rd:
            row=row+[""]*(len(hdr)-len(row)); d=dict(zip(hdr,row))
            ids=set(d["compound_ids"].split(";"))
            if targets & ids:
                kegg=re.findall(r"KEGG: ([^|]*)",d["aliases"]); mc=re.findall(r"MetaCyc: ([^|]*)",d["aliases"]); rhea=re.findall(r"Rhea: ([^|]*)",d["aliases"])
                print(d["id"],"| status",d["status"],"| obs",d["is_obsolete"],"| transport",d["is_transport"],"| rev",d["reversibility"],"| EC",d["ec_numbers"],"| KEGG",kegg,"| MetaCyc",mc,"| Rhea",rhea[:1])
                print("   ",d["definition"]); print("   ",d["equation"]); print("    name:",d["name"])
