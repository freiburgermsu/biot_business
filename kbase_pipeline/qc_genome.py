"""Step-2 QC: compare a KBase Genome object against the JGI GFF + protein FASTA.

usage: qc_genome.py <ws_ref> <gff(.gz)> <proteins.aa.fasta.gz> [old_ws_ref]
Checks: metadata (genetic code, domain, sci name, taxonomy), gene_N feature IDs,
protein translations vs JGI (via GFF gene_N -> proteinId), and optionally vs an old genome.
"""
import gzip, json, os, re, sys, urllib.request
from collections import Counter

TOKEN = open(os.path.expanduser("~/.kbase/token")).read().strip()
WS = "https://kbase.us/services/ws"


def ws_call(method, params):
    req = urllib.request.Request(
        WS, data=json.dumps({"method": f"Workspace.{method}", "version": "1.1", "id": "1", "params": [params]}).encode(),
        headers={"Authorization": TOKEN})
    r = json.load(urllib.request.urlopen(req, timeout=600))
    if "error" in r:
        raise RuntimeError(r["error"]["message"][:500])
    return r["result"][0]


def fetch_genome(ref):
    inc = ["/id", "/scientific_name", "/genetic_code", "/domain", "/taxonomy", "/taxon_ref", "/source", "/release",
           "/warnings", "/genome_type", "/features/[*]/id", "/features/[*]/protein_translation", "/features/[*]/type",
           "/cdss/[*]/id", "/cdss/[*]/parent_gene", "/cdss/[*]/protein_translation", "/cdss/[*]/warnings",
           "/mrnas/[*]/id", "/non_coding_features/[*]/id"]
    d = ws_call("get_objects2", {"objects": [{"ref": ref, "included": inc}]})["data"][0]
    return d["info"], d["data"]


def open_any(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def gff_gene_to_protein(path):
    m = {}
    for line in open_any(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) == 9 and f[2] == "gene":
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            m[a["ID"]] = a.get("proteinId")
    return m


def read_fasta(path):
    seqs, cur = {}, None
    for line in open_any(path):
        if line.startswith(">"):
            cur = line[1:].split("|")[2]  # jgi|Org|proteinId|name
            seqs[cur] = []
        else:
            seqs[cur].append(line.strip())
    return {k: "".join(v).rstrip("*") for k, v in seqs.items()}


def translations(g):
    tr = {}
    for c in g.get("cdss", []):
        if c.get("protein_translation"):
            tr[c["parent_gene"]] = c["protein_translation"].rstrip("*")
    for f in g.get("features", []):
        if f.get("protein_translation") and f["id"] not in tr:
            tr[f["id"]] = f["protein_translation"].rstrip("*")
    return tr


def main():
    ref, gff, faa = sys.argv[1:4]
    old = sys.argv[4] if len(sys.argv) > 4 else None
    info, g = fetch_genome(ref)
    report = {"ref": f"{info[6]}/{info[0]}/{info[4]}", "name": info[1],
              "scientific_name": g.get("scientific_name"), "genetic_code": g.get("genetic_code"),
              "domain": g.get("domain"), "taxonomy": g.get("taxonomy"), "source": g.get("source"),
              "release": g.get("release"), "genome_type": g.get("genome_type"),
              "n_features": len(g.get("features", [])), "n_cdss": len(g.get("cdss", [])),
              "n_mrnas": len(g.get("mrnas", [])), "n_noncoding": len(g.get("non_coding_features", [])),
              "genome_warnings": (g.get("warnings") or [])[:10]}
    g2p = gff_gene_to_protein(gff)
    jgi = read_fasta(faa)
    fids = {f["id"] for f in g.get("features", [])}
    report["gff_genes"] = len(g2p)
    report["feature_ids_gene_N"] = sum(1 for f in fids if re.fullmatch(r"gene_\d+", f))
    report["gff_genes_missing_in_kbase"] = sorted(set(g2p) - fids)[:20]
    report["n_gff_genes_missing_in_kbase"] = len(set(g2p) - fids)
    report["kbase_features_not_in_gff"] = len(fids - set(g2p))
    tr = translations(g)
    cmp = Counter()
    mism = []
    for gid, pid in g2p.items():
        a, b = tr.get(gid), jgi.get(pid)
        if a is None:
            cmp["no_kbase_translation"] += 1
        elif b is None:
            cmp["no_jgi_protein"] += 1
        elif a == b:
            cmp["identical"] += 1
        elif a[1:] == b[1:]:
            cmp["differ_first_residue_only"] += 1
        else:
            cmp["different"] += 1
            if len(mism) < 5:
                mism.append({"gene": gid, "protein": pid, "kbase_len": len(a), "jgi_len": len(b),
                             "kbase_head": a[:30], "jgi_head": b[:30]})
    report["translation_vs_jgi"] = dict(cmp)
    report["translation_mismatch_examples"] = mism
    cds_warn = Counter(w for c in g.get("cdss", []) for w in (c.get("warnings") or []))
    report["top_cds_warnings"] = [[w[:120], n] for w, n in cds_warn.most_common(5)]
    if old:
        oinfo, og = fetch_genome(old)
        otr = translations(og)
        oc = Counter()
        for gid, s in tr.items():
            o = otr.get(gid)
            oc["absent_in_old" if o is None else ("identical" if o == s else "different")] += 1
        report["vs_old_genome"] = {"old_ref": f"{oinfo[6]}/{oinfo[0]}/{oinfo[4]}", **dict(oc),
                                   "old_genetic_code": og.get("genetic_code"), "old_domain": og.get("domain")}
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    main()
