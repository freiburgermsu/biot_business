"""Stage (read-only copies) the annotation inputs needed by core_models_pc_cc.py on poplar.

1. CG feature -> source genome table for every protein of CG 169876/257/2:
   - CFX features: Janaka's deliverables/cg_added_features.tsv (cfx_feature_id, source_genome,
     source_gene, hog_id, orthogroup).
   - SpadesAssembly_Colletotrichum_sublineola_* ids: assigned by id prefix (that assembly is not
     among the 46 recon proteomes).
   - all other features: exact (id, sequence) match against the 46 recon proteomes
     (fungi_biochemistry_recon/data/external/protein_family_genomes/proteomes/*.faa); if the id
     occurs in several proteomes, the one with the identical sequence wins; id-only matches are
     flagged.
2. CFCMM reaction pathway annotations: core-model-project/site/data/reactions.json (ModelSEED
   KEGG-map + MetaCyc pathway lists per CFCMM reaction).

Janaka's files are opened read-only; nothing is written under his tree.
Usage (poplar): python -I stage_cg_sources.py
"""
import csv
import glob
import hashlib
import json
import os
import shutil
import sys
from datetime import datetime, timezone

ROOT = "/scratch/afreiburger/biot_poplar"
J = "/scratch/fliu/hub_home/janakae/claude_projects"
CFX_TSV = f"{J}/core-model-project/deliverables/cg_added_features.tsv"
RXN_JSON = f"{J}/core-model-project/site/data/reactions.json"
PROT_DIR = f"{J}/fungi_biochemistry_recon/data/external/protein_family_genomes/proteomes"
CG_FAA = f"{ROOT}/inputs/cg/CG_169876_257_2.faa"
OUT = f"{ROOT}/inputs/annotation"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_fasta(path):
    seqs, cur, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf)
    return seqs


def clean(s):
    return s.rstrip("*").upper()


def main():
    os.makedirs(OUT, exist_ok=True)
    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    prov = []
    # copies (read-only source -> our tree)
    for src, dst in ((CFX_TSV, "cg_added_features.tsv"), (RXN_JSON, "cfcmm_site_reactions.json")):
        d = os.path.join(OUT, dst)
        shutil.copyfile(src, d)
        os.chmod(d, 0o444)
        prov.append(f"{dst} <- {src} (copied {now}; read-only source; J. Edirisinghe authorised) sha256 {sha256(d)}")
    cfx = {}
    with open(CFX_TSV) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cfx[row["cfx_feature_id"]] = row
    cg = read_fasta(CG_FAA)
    prots = {}
    for f in sorted(glob.glob(os.path.join(PROT_DIR, "*.faa"))):
        g = os.path.basename(f)[:-4]
        prots[g] = {k: clean(v) for k, v in read_fasta(f).items()}
    id2g = {}
    for g, d in prots.items():
        for k in d:
            id2g.setdefault(k, []).append(g)
    rows, counts = [], {}
    for cid, seq in cg.items():
        seq = clean(seq)
        if cid in cfx:
            r = cfx[cid]
            src, method, sgene = r["source_genome"], "cg_added_features.tsv", r["source_gene"]
            extra = f"{r['hog_id']}|{r['orthogroup']}"
        else:
            cands = id2g.get(cid, [])
            exact = [g for g in cands if prots[g][cid] == seq]
            if len(exact) == 1:
                src, method = exact[0], "id+sequence"
            elif len(exact) > 1:
                src, method = ";".join(exact), "id+sequence(multiple)"
            elif cands:
                src, method = ";".join(cands), "id_only(sequence_differs)"
            elif cid.startswith("SpadesAssembly_Colletotrichum_sublineola_"):
                # not among the 46 recon proteomes; the id itself names the assembly
                src, method = "SpadesAssembly_Colletotrichum_sublineola", "id_prefix"
            else:
                src, method = "unresolved", "none"
            sgene, extra = cid, ""
        counts[method] = counts.get(method, 0) + 1
        rows.append((cid, src, sgene, method, extra))
    outp = os.path.join(OUT, "CG_257_2_feature_sources.tsv")
    with open(outp, "w") as fh:
        fh.write("cg_id\tsource_genome\tsource_gene\tmethod\thog|orthogroup\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    by_src = {}
    for r in rows:
        by_src[r[1]] = by_src.get(r[1], 0) + 1
    summ = {"generated": now, "n_cg_proteins": len(cg), "method_counts": counts,
            "n_per_source_genome": dict(sorted(by_src.items(), key=lambda x: -x[1])),
            "proteome_dir": PROT_DIR, "n_proteomes": len(prots),
            "laccaria_in_cfx": sum(1 for r in cfx.values() if "Laccaria" in r["source_genome"]),
            "piromyces_in_cfx": sum(1 for r in cfx.values() if "Piromyces" in r["source_genome"]),
            "output": outp, "output_sha256": sha256(outp)}
    json.dump(summ, open(os.path.join(OUT, "CG_257_2_feature_sources.summary.json"), "w"), indent=1)
    with open(os.path.join(OUT, "PROVENANCE.txt"), "a") as fh:
        fh.write("\n".join(prov) + "\n")
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    sys.exit(main())
