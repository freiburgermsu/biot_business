import gzip, csv, sys
R = "/home/freiburger/Documents/biot_business/kbase_pipeline/full_annotation/pfam_kofam/results/"
KOS = {
 "K06045":"squalene-hopene cyclase (SHC)",
 "K00511":"ERG1 squalene monooxygenase",
 "K01853":"ERG7 lanosterol synthase",
 "K05917":"ERG11 CYP51",
 "K07750":"ERG25 C4-methylsterol oxidase",
 "K07748":"ERG26 sterol-4a-carboxylate 3-dehydrogenase",
 "K09827":"ERG27 3-keto sterol reductase",
 "K00227":"ERG3 C5 desaturase",
 "K09832":"ERG5 C22 desaturase",
 "K00559":"ERG6 C24 methyltransferase",
 "K09829":"ERG2 C8 isomerase",
 "K00223":"ERG4 C24(28) reductase",
 "K00222":"ERG24 C14 reductase",
 "K00801":"ERG9 squalene synthase",
 "K00021":"HMGR",
 "K01641":"HMGCS",
 "K00869":"MVK",
 "K00938":"PMVK",
 "K01597":"MVD",
 "K01823":"IDI",
 "K00787":"FPPS",
 "K00626":"ACAT thiolase",
 "K01852":"lanosterol synthase alt?",
 "K15813":"squalene-hopene? (check)",
 "K06045":"squalene-hopene cyclase",
 "K23295":"?",
}
PF = {"PF13243":"SQHop_cyclase_C","PF13249":"SQHop_cyclase_N","PF00432":"Prenyltrans",
      "PF00494":"SQS_PSY","PF01266":"DAO","PF08491":"SE (squalene epoxidase)","PF00067":"p450",
      "PF04116":"FA_hydroxylase (ERG3/ERG25)","PF08241":"Methyltransf_11","PF08498":"Sterol_MT_C",
      "PF04622":"ERG2_Sigma1R","PF01222":"ERG4_ERG24","PF00368":"HMG-CoA_red","PF02458":"?"}
def ko_hits(org):
    out=[]
    with gzip.open(R+f"kofam_hits_{org}.tsv.gz","rt") as f:
        f.readline()
        rd=csv.DictReader(f,delimiter="\t")
        for r in rd:
            if r["ko"] in KOS:
                out.append(r)
    return out
for org in ["Caecom1","Phchr4_2"]:
    print("=====",org,"KOfam")
    hits=ko_hits(org)
    by={}
    for r in hits: by.setdefault(r["ko"],[]).append(r)
    for ko in KOS:
        rs=sorted(by.get(ko,[]),key=lambda r:-float(r["used_score"])/max(float(r["threshold"] or 1),1e-9))
        if not rs: print(ko,KOS[ko],"NO HIT"); continue
        for r in rs[:4]:
            ratio=float(r["used_score"])/float(r["threshold"]) if r["threshold"] else float('nan')
            print(ko,KOS[ko],r["gene_id"],"score",r["used_score"],"thr",r["threshold"],r["score_type"],"ratio %.3f"%ratio,"E",r["evalue"],"assigned",r["assigned"])
    print("=====",org,"Pfam domains")
    with gzip.open(R+f"pfam_domains_{org}.tsv.gz","rt") as f:
        f.readline()
        rd=csv.DictReader(f,delimiter="\t")
        for r in rd:
            if r["pfam_acc"] in PF:
                print(r["pfam_acc"],r["pfam_name"],r["gene_id"],"seq",r["seq_score"],"dom",r["dom_score"],"iE",r["i_evalue"],r["env_from"],r["env_to"],"cov",r["hmm_cov"])
