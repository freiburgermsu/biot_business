"""Stage sequences for the hydrogenosome evidence searches (read-only on Janaka's files).

Writes into --work:
  caecom1.faa           Caecom1 gene_N proteins (from inputs/targets/Caecom1.gene_N.faa; '*' stripped / internal -> X)
  piromyces.faa         Piromyces finnis proteome (Janaka's orthofinder_input copy; ids as in the DB, NNNNNN_gene)
  combined46.faa        the 46 orthofinder_input proteomes, ids '<genome_id>|<gene_id>'
  role_refs.faa         every gene of db_role_genes.tsv (any evidence), ids '<genome_id>|<gene_id>'
  prep_seqs.json        counts, sha256 of every input file, id-consistency checks against the DB gene ids
"""
import argparse, csv, glob, hashlib, json, os
R = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/external/protein_family_genomes"
OF = R + "/orthofinder_input"   # symlinks into /home/janakae (not readable); resolved by basename below
SRC_DIRS = [R + "/proteomes", R + "/proteomes_extra"]

def resolve(link):
    b = os.path.basename(link)
    for d in SRC_DIRS:
        if os.path.isfile(os.path.join(d, b)):
            return os.path.join(d, b)
    raise SystemExit(f"no proteome for {b}")

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def read_faa(p):
    seqs, cur = {}, None
    order = []
    with open(p) as f:
        for line in f:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                if cur in seqs:
                    raise SystemExit(f"duplicate id {cur} in {p}")
                seqs[cur] = []
                order.append(cur)
            elif cur is not None:
                seqs[cur].append(line.strip())
    out = {}
    for k in order:
        s = "".join(seqs[k]).rstrip("*").replace("*", "X")
        out[k] = s
    return out

def write(p, items):
    with open(p, "w") as f:
        for k, s in items:
            f.write(f">{k}\n")
            for i in range(0, len(s), 60):
                f.write(s[i:i + 60] + "\n")

ap = argparse.ArgumentParser()
ap.add_argument("--work", required=True)
ap.add_argument("--caecom1", required=True)
ap.add_argument("--role_genes", required=True)
a = ap.parse_args()
os.makedirs(a.work, exist_ok=True)
meta = {"inputs": {}, "genomes": {}}
cc = read_faa(a.caecom1)
meta["inputs"][a.caecom1] = sha(a.caecom1)
write(os.path.join(a.work, "caecom1.faa"), sorted(cc.items(), key=lambda kv: int(kv[0].split("_")[1])))
meta["caecom1_n"] = len(cc)

role = {}
with open(a.role_genes) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        role.setdefault(r["genome"], set()).add(r["gene_id"])
meta["inputs"][a.role_genes] = sha(a.role_genes)

combined, refs = [], []
for lnk in sorted(glob.glob(OF + "/*.faa")):
    g = os.path.basename(lnk)[:-4]
    p = resolve(lnk)
    s = read_faa(p)
    meta["inputs"][p] = sha(p)
    missing = sorted(role.get(g, set()) - set(s))
    meta["genomes"][g] = dict(n=len(s), role_genes=len(role.get(g, ())), role_genes_missing_in_faa=len(missing))
    for k in s:
        if "|" in k:
            raise SystemExit(f"'|' in id {k} of {g}")
    combined += [(f"{g}|{k}", v) for k, v in s.items()]
    refs += [(f"{g}|{k}", s[k]) for k in sorted(role.get(g, ())) if k in s]
    if g == "Piromyces_finnis":
        write(os.path.join(a.work, "piromyces.faa"), list(s.items()))
        meta["piromyces_n"] = len(s)
write(os.path.join(a.work, "combined46.faa"), combined)
write(os.path.join(a.work, "role_refs.faa"), refs)
meta.update(combined46_n=len(combined), role_refs_n=len(refs), n_genomes=len(meta["genomes"]),
            role_genomes_without_faa=sorted(set(role) - set(meta["genomes"])))
json.dump(meta, open(os.path.join(a.work, "prep_seqs.json"), "w"), indent=1, sort_keys=True)
print({k: v for k, v in meta.items() if k not in ("inputs", "genomes")})
print({g: d for g, d in meta["genomes"].items() if d["role_genes_missing_in_faa"]})
