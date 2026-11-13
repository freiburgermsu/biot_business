"""Read-only scan of Janaka's fungi_recon.sqlite for the hydrogenosome roles (roles.py).

Outputs (to --out):
  db_role_genes.tsv          every gene in the 46 genomes that matches a role by KO / EC / Pfam / description
  db_role_presence.tsv       role x genome gene counts (KO-or-EC evidence, the 'strict' count) + any-evidence counts
  db_control_presence.tsv    housekeeping KO presence per genome (proteome completeness control)
  db_family_assoc.tsv        family_reaction_assoc rows for the role reactions -> members in the early-diverging genomes
  db_scan_meta.json          counts, DB path, sqlite open mode
The DB is opened read-only and immutable (the file is static since 2026-09-02).
"""
import argparse, collections, csv, json, os, re, sqlite3, sys, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from roles import ROLES, CONTROL_KOS, ANAEROBIC, CHYTRID_EARLY

R = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon"
DB = R + "/data/derived/fungi_recon.sqlite"
PROT = R + "/data/external/protein_family_genomes/proteomes"

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
con = sqlite3.connect(f"file:{DB}?mode=ro&immutable=1", uri=True)

def split(s):
    return [x.strip() for x in re.split(r"[;,]", s or "") if x.strip()]

rows = con.execute("select genome_id, gene_id, source, ko, ec, description, pfam, score, evalue, confident "
                   "from independent_annotations order by genome_id, gene_id, source, pk").fetchall()
genomes = sorted({r[0] for r in rows})
ko_to_desc = {}
hits = collections.defaultdict(lambda: collections.defaultdict(list))  # (role) -> (genome,gene) -> evidence list
strict = collections.defaultdict(set)   # (role, genome) -> genes with KO or EC evidence
anyev = collections.defaultdict(set)
control = collections.defaultdict(set)
ctrl_ko = {v: k for k, v in CONTROL_KOS.items()}
for g, gene, src, ko, ec, desc, pfam, score, ev, conf in rows:
    kos = [k.replace("ko:", "") for k in split(ko)]
    ecs = split(ec)
    pfs = split(pfam)
    for k in kos:
        if k in ctrl_ko:
            control[(ctrl_ko[k], g)].add(gene)
    for role in ROLES:
        why = []
        kk = [k for k in kos if k in role["kos"]]
        if kk:
            tag = "kofam" if src == "kofam" else "eggnog"
            star = "*" if (src == "kofam" and conf == 1) else ""
            why.append(f"{tag}_KO:{'/'.join(kk)}{star}")
        ee = [e for e in ecs if e in role["ecs"]]
        if ee:
            why.append(f"{src}_EC:{'/'.join(ee)}")
        pp = [p for p in pfs if p in role["pfams"]]
        if pp:
            why.append(f"{src}_Pfam:{'/'.join(pp)}")
        if desc and re.search(role["desc"], desc, re.I):
            why.append(f"{src}_desc")
        if why:
            hits[role["role"]][(g, gene)].append(dict(source=src, why=why, ko=";".join(kos), ec=";".join(ecs),
                                                      pfam=";".join(pfs), desc=desc or "", score=score, evalue=ev,
                                                      confident=conf))
            anyev[(role["role"], g)].add(gene)
            if kk or ee:
                strict[(role["role"], g)].add(gene)

# sanity: Piromyces ids exist in the proteome FASTA headers
pf_ids = set()
with open(os.path.join(PROT, "Piromyces_finnis.faa")) as h:
    for line in h:
        if line.startswith(">"):
            pf_ids.add(line[1:].split()[0])
pf_db = {r[1] for r in rows if r[0] == "Piromyces_finnis"}
meta = dict(db=DB, open_mode="mode=ro&immutable=1", n_annotation_rows=len(rows), n_genomes=len(genomes),
            piromyces_faa_n=len(pf_ids), piromyces_db_genes=len(pf_db),
            piromyces_db_genes_not_in_faa=len(pf_db - pf_ids))

with open(os.path.join(a.out, "db_role_genes.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["role", "genome", "gene_id", "strict_KO_or_EC", "evidence", "kos", "ecs", "pfams", "descriptions"])
    for role in ROLES:
        for (g, gene), evs in sorted(hits[role["role"]].items()):
            why = sorted({x for e in evs for x in e["why"]})
            st = any(("_KO:" in x or "_EC:" in x) for x in why)
            w.writerow([role["role"], g, gene, int(st), ";".join(why),
                        ";".join(sorted({e["ko"] for e in evs if e["ko"]})),
                        ";".join(sorted({e["ec"] for e in evs if e["ec"]})),
                        ";".join(sorted({e["pfam"] for e in evs if e["pfam"]})),
                        " | ".join(sorted({e["desc"] for e in evs if e["desc"]}))[:400]])

with open(os.path.join(a.out, "db_role_presence.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["role", "n_genomes_strict", "n_genomes_any"] + [f"{g}" for g in genomes])
    for role in ROLES:
        r = role["role"]
        w.writerow([r, sum(1 for g in genomes if strict[(r, g)]), sum(1 for g in genomes if anyev[(r, g)])] +
                   [f"{len(strict[(r, g)])}/{len(anyev[(r, g)])}" for g in genomes])

with open(os.path.join(a.out, "db_control_presence.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["control", "ko", "n_genomes"] + genomes)
    for name, ko in CONTROL_KOS.items():
        w.writerow([name, ko, sum(1 for g in genomes if control[(name, g)])] + [len(control[(name, g)]) for g in genomes])

# family_reaction_assoc route
early = set(ANAEROBIC + CHYTRID_EARLY)
rxns = sorted({x.split()[0] for role in ROLES for x in role["rxns"]})
meta["fra_rows_iNlan20"] = con.execute("select count(*) from family_reaction_assoc where source_model='iNlan20'").fetchone()[0]
meta["fra_rows_by_rxn"] = {}
with open(os.path.join(a.out, "db_family_assoc.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["rxn", "protein_family_id", "hog_id", "source_models", "source_genes", "mapping_tiers", "max_mapping_confidence",
                "recon_confidence", "recon_support_class", "recon_consistency", "member_genome", "member_gene", "member_hog",
                "same_hog_as_source"])
    for rx in rxns:
        fr = con.execute("select protein_family_id, hog_id, source_model, source_gene_id, mapping_tier, mapping_confidence "
                         "from family_reaction_assoc where modelseed_rxn_id=? order by pk", (rx,)).fetchall()
        meta["fra_rows_by_rxn"][rx] = len(fr)
        fams = collections.OrderedDict()
        for fam, hog, sm, sg, tier, mc in fr:
            d = fams.setdefault(fam, dict(hogs=set(), sms=set(), sgs=set(), tiers=set(), mc=0.0))
            d["hogs"].add(hog); d["sms"].add(sm); d["sgs"].add(sg); d["tiers"].add(tier); d["mc"] = max(d["mc"], mc or 0)
        for fam, d in fams.items():
            rc = con.execute("select confidence, support_class, consistency_class from reaction_reconciliation_confidence "
                             "where protein_family_id=? and modelseed_rxn_id=?", (fam, rx)).fetchall()
            rc = rc[0] if rc else ("", "", "")
            mem = con.execute("select genome_id, gene_id, hog_id from protein_family_members where protein_family_id=? "
                              "order by genome_id, gene_id", (fam,)).fetchall()
            mem_e = [m for m in mem if m[0] in early]
            if not mem_e:
                w.writerow([rx, fam, ";".join(sorted(map(str, d["hogs"]))), ";".join(sorted(d["sms"])),
                            ";".join(sorted(d["sgs"]))[:300], ";".join(sorted(d["tiers"])), d["mc"], *rc, "", "", "", ""])
            for gm, gene, hog in mem_e:
                w.writerow([rx, fam, ";".join(sorted(map(str, d["hogs"]))), ";".join(sorted(d["sms"])),
                            ";".join(sorted(d["sgs"]))[:300], ";".join(sorted(d["tiers"])), d["mc"], *rc, gm, gene, hog,
                            int(hog in d["hogs"])])
json.dump(meta, open(os.path.join(a.out, "db_scan_meta.json"), "w"), indent=1, sort_keys=True)
print(json.dumps(meta, indent=1, sort_keys=True))
