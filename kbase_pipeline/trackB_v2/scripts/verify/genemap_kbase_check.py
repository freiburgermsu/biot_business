# Independent gene_N check: GFF gene/mRNA proteinId -> JGI protein vs the staged poplar gene_N.faa (argv[1] = copy of poplar inputs/targets)
# and vs the KBase Genome translations 276551/7/1, 276551/10/1 (full_annotation/dbcan/cache).
import gzip, json, re, sys, collections, hashlib
R="/home/freiburger/Documents/biot_business"
O={"Phchr4_2":(R+"/P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_proteins_20210419.aa.fasta.gz",R+"/P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz","276551_7_1"),
   "Caecom1":(R+"/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_proteins_20171213.aa.fasta.gz",R+"/C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3","276551_10_1")}
op=lambda p: gzip.open(p,"rt") if p.endswith(".gz") else open(p)
def rf(p):
    s={};h=None
    for l in op(p):
        if l.startswith(">"): h=l[1:].strip(); s[h]=[]
        else: s[h].append(l.strip())
    return {k:"".join(v) for k,v in s.items()}
out={}
for org,(faa,gff,kref) in O.items():
    # independent: gene ID -> proteinId from gene rows; also mRNA Parent->proteinId cross-check
    g2p={}; m2p={}; types=collections.Counter()
    for l in op(gff):
        if l.startswith("#"): continue
        f=l.rstrip("\n").split("\t")
        if len(f)<9: continue
        types[f[2]]+=1
        a={}
        for kv in f[8].split(";"):
            if "=" in kv: k,v=kv.split("=",1); a[k.strip()]=v.strip()
        if f[2]=="gene": g2p[a["ID"]]=a.get("proteinId")
        if f[2]=="mRNA": m2p.setdefault(a.get("Parent"),set()).add(a.get("proteinId"))
    mism=[g for g in g2p if g in m2p and m2p[g]!={g2p[g]}]
    jgi=rf(faa); jgi={h.split("|")[2]:s.rstrip("*") for h,s in jgi.items()}
    mine={g:jgi[p] for g,p in g2p.items() if p in jgi}
    pop={h.split()[0]:s for h,s in rf(sys.argv[1]+"/%s.gene_N.faa"%org).items()}
    diff=[g for g in set(mine)|set(pop) if mine.get(g)!=pop.get(g)]
    kb=json.load(open(R+"/kbase_pipeline/full_annotation/dbcan/cache/kbase_translations_%s.json"%kref))["translations"]
    same=sum(1 for g,s in kb.items() if pop.get(g)==s.rstrip("*"))
    kdiff=[g for g,s in kb.items() if pop.get(g)!=s.rstrip("*")]
    # do differing ones match another gene's sequence (= id shift)?
    seq2g=collections.defaultdict(list)
    for g,s in pop.items(): seq2g[s].append(g)
    shifted=[(g,seq2g.get(kb[g].rstrip("*"))) for g in kdiff if seq2g.get(kb[g].rstrip("*"))]
    out[org]={"gff_types":dict(types),"n_gene_rows":len(g2p),"gene_vs_mRNA_proteinId_mismatch":len(mism),
      "n_poplar":len(pop),"n_independent":len(mine),"n_seq_diff_independent_vs_poplar":len(diff),
      "n_kbase_translations":len(kb),"n_kbase_identical":same,"kbase_diff":kdiff[:20],"n_kbase_diff":len(kdiff),"kbase_diff_matching_other_gene":shifted}
print(json.dumps(out,indent=1))
