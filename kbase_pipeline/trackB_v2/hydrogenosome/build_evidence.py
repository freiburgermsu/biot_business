"""Piromyces-anchored gene evidence for the C. churrovis (Caecom1) hydrogenosome module.

Inputs (all produced by query_db.py / prep_seqs.py / run_search.sh, plus local_inputs/ copied from the repo):
  --db_dir   results/trackB_v2/hydrogenosome   (db_role_genes.tsv, db_family_assoc.tsv, db_role_presence.tsv, db_control_presence.tsv)
  --work     work/trackB_v2/hydrogenosome      (out/*.tsv search results)
  --local    code/hydrogenosome/local_inputs   (current_gprs_Caecom1_cc_final.tsv, gene_evidence_Caecom1.tsv,
                                                energy_markers_Caecom1.tsv, domain_Caecom1_compact.tsv)
Outputs (--out):
  hydrogenosome_gpr_evidence_Caecom1.tsv          one row per (model reaction, Caecom1 gene)
  hydrogenosome_gpr_evidence_Caecom1_summary.tsv  one row per model reaction: agreement with the current GPR
  hydrogenosome_pk_pepck_Caecom1.tsv              pyruvate kinase / PEPCK nucleotide type / PPDK evidence lines
  hydrogenosome_piromyces_anchors.tsv             the Piromyces reference genes per role and their tier
Definitions:
  anchor tier  KO/EC     the gene carries a role KO or EC in independent_annotations (kofam or eggNOG)
               Pfam      no role KO/EC, but a role-specific Pfam architecture (eggNOG pfam column; rules in PFAM_RULE)
               FRA       Piromyces only: family_reaction_assoc member, recon confidence high/medium, AND same HOG as a source gene
                         (members of other HOGs of the family are listed in the summary but not used)
  weak_support  1 = not an RBH with any anchor and the gene's own best 46-genome hit is not a role anchor
  best hit     max bitscore over HSPs of the pair; ties (equal bitscore) all count; evalue cut 1e-10 for anchoring
  RBH          g's best hit in genome G is r AND r's best hit in Caecom1 is g
  coverage     union of HSP intervals / sequence length, on each side
"""
import argparse, collections, csv, functools, json, os, re, sqlite3
DBPATH = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/derived/fungi_recon.sqlite"
_con = sqlite3.connect(f"file:{DBPATH}?mode=ro&immutable=1", uri=True)

@functools.lru_cache(maxsize=None)
def db_anno(genome, gene):
    """Short KO/EC/Pfam/description string from independent_annotations (kofam '*' = confident)."""
    kos, ecs, pfs, desc = set(), set(), set(), ""
    for src, ko, ec, pf, de, conf in _con.execute("select source, ko, ec, pfam, description, confident from independent_annotations "
                                                  "where genome_id=? and gene_id=? order by source, pk", (genome, gene)):
        for k in (ko or "").split(";"):
            if k: kos.add(k + ("*" if src == "kofam" and conf == 1 else ""))
        ecs |= {e for e in (ec or "").split(";") if e}
        pfs |= {x for x in (pf or "").split(";") if x}
        if src == "kofam" and de and not desc: desc = de
        if src == "eggnog" and de and not desc: desc = de
    if not (kos or ecs or pfs or desc):
        return "no annotation"
    return f"KO={','.join(sorted(kos)) or '-'};EC={','.join(sorted(ecs)) or '-'};Pfam={','.join(sorted(pfs)) or '-'};{desc[:80]}"

ROLE_RXNS = {  # role -> model reactions of hydrogenosome_cc (final model ids)
    "PFOR": ["rxn05938_m0"], "PFL": ["rxn00157_m0", "rxn00157_c0"], "PFL_AE": ["rxn00157_m0", "rxn00157_c0"],
    "HYD_FeFe": ["rxn05759_m0", "rxn16350_m0"], "HYD_BIFURC": ["rxn16350_m0"], "ASCT": ["rxn25164_m0"],
    "SCS": ["rxn00285_m0"], "ME": ["rxn00159_m0", "rxn00161_m0"], "PEPCK_GTP": ["rxn00305_c0"],
    "PEPCK_ATP": ["rxn00247_c0"], "MDH": ["rxn00248_c0", "rxn00248_m0"], "ADHE": ["rxn00171_c0", "rxn00543_c0"],
    "ADH_other": ["rxn00543_c0"], "DLDH_NAD": ["rxn00500_c0"], "FUM": ["rxn30674_m0", "rxn30674_c0"],
    "FRD": ["rxn00284_m0"], "PPDK": ["rxn00151_c0"], "PPS": ["rxn00147_c0", "rxn00147_m0"], "PK": ["rxn00148_c0"],
}
RXN_NOTE = {"rxn30674_m0": "fumarase; = rxn00799 chemistry (model id rxn30674)", "rxn30674_c0": "fumarase; = rxn00799 chemistry",
            "rxn00151_c0": "PPDK; not in the model (--ppdk option)", "rxn00148_c0": "pyruvate kinase; not in the model",
            "rxn00284_m0": "fumarate reductase PLACEHOLDER (NADH)",
            "rxn00159_m0": "NAD-malic enzyme; the ME anchors are K00029 / EC 1.1.1.40 (NADP-ME): homology does not resolve the cofactor", "rxn00247_c0": "ATP-PEPCK; blocked (0,0) in the final model"}

def PFAM_RULE(role, pf):
    pf = set(pf)
    return {
        "PFOR": {"POR_N", "POR"} <= pf and "NIR_SIR" not in pf,   # POR_N/POR also occur in fungal sulfite-reductase (NIR_SIR) proteins
        "PFL": "PFL-like" in pf,
        "HYD_FeFe": "Fe_hyd_lg_C" in pf and bool(pf & {"NADH-G_4Fe-4S_3", "Fer2_4"}),  # long form; NAR1 lacks NuoG-like modules
        "HYD_BIFURC": bool(pf & {"Complex1_51K", "2Fe-2S_thioredx"}),
        "ASCT": "AcetylCoA_hydro" in pf,
        "SCS": "Ligase_CoA" in pf and bool(pf & {"CoA_binding", "ATP-grasp_2"}),
        "ME": "Malic_M" in pf,
        "PEPCK_GTP": bool(pf & {"PEPCK_N", "PEPCK_GTP"}) and "PEPCK_ATP" not in pf,
        "PEPCK_ATP": "PEPCK_ATP" in pf,
        "ADHE": "Aldedh" in pf and "Fe-ADH" in pf,
        "FUM": bool(pf & {"FumaraseC_C", "Fumerase", "Fumerase_C"}),
        "PK": bool(pf & {"PK", "PK_C"}),
    }.get(role, False)

ap = argparse.ArgumentParser()
ap.add_argument("--db_dir", required=True); ap.add_argument("--work", required=True)
ap.add_argument("--local", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--evalue", type=float, default=1e-10)
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
EV = a.evalue
PF = "Piromyces_finnis"

def tsv(p, comment=True):
    with open(p) as f:
        lines = [l for l in f if not (comment and l.startswith("#"))]
    return list(csv.DictReader(lines, delimiter="\t"))

# ---------- references (anchors) ----------
refs = collections.defaultdict(dict)   # role -> (genome, gene) -> info
for r in tsv(os.path.join(a.db_dir, "db_role_genes.tsv")):
    pf = [x for x in re.split(r"[;]", r["pfams"]) if x]
    kofam = r["strict_KO_or_EC"] == "1" and ("kofam_KO:" in r["evidence"] or "kofam_EC:" in r["evidence"])
    if kofam:
        tier = "KO/EC(kofam)"
    elif PFAM_RULE(r["role"], pf):
        tier = "Pfam"                       # (may also carry an eggNOG KO/EC; see evidence)
    elif r["strict_KO_or_EC"] == "1":
        tier = "KO/EC(eggNOG only)"
    else:
        tier = ""
    r["tier"] = tier
    refs[r["role"]][(r["genome"], r["gene_id"])] = r
anchor = {role: {k: v for k, v in d.items() if v["tier"]} for role, d in refs.items()}
anno = {}  # (genome,gene) -> short annotation (first role hit row)
for role, d in refs.items():
    for k, v in d.items():
        anno.setdefault(k, f"KO={v['kos'] or '-'};EC={v['ecs'] or '-'};Pfam={v['pfams'] or '-'}")

fam = collections.defaultdict(list)  # (genome, gene) -> family_reaction_assoc lines
for r in tsv(os.path.join(a.db_dir, "db_family_assoc.tsv")):
    if r["member_genome"]:
        fam[(r["member_genome"], r["member_gene"])].append(
            f"{r['rxn']}:{r['protein_family_id']}(tier={r['mapping_tiers']};recon={r['recon_confidence'] or '-'};"
            f"sameHOG={r['same_hog_as_source']};src={r['source_models']})")

# family_reaction_assoc anchors (Piromyces only; the all-vs-all BLAST covers every Piromyces gene): a Piromyces member of an
# OrthoFinder family that family_reaction_assoc maps to the role reaction with reaction_reconciliation_confidence high or medium.
RXN_ROLE = {"rxn05938": "PFOR", "rxn00157": "PFL", "rxn05759": "HYD_FeFe", "rxn16350": "HYD_BIFURC", "rxn25164": "ASCT",
            "rxn00285": "SCS", "rxn00159": "ME", "rxn00161": "ME", "rxn00305": "PEPCK_GTP", "rxn00247": "PEPCK_ATP",
            "rxn00248": "MDH", "rxn00171": "ADHE", "rxn00543": "ADH_other", "rxn00500": "DLDH_NAD", "rxn00799": "FUM",
            "rxn30674": "FUM", "rxn00284": "FRD", "rxn00151": "PPDK", "rxn00147": "PPS", "rxn00148": "PK"}
fra_low = collections.defaultdict(set)
fra_otherhog = collections.defaultdict(set)   # high/medium families, but the Piromyces gene is in none of the source HOGs
for r in tsv(os.path.join(a.db_dir, "db_family_assoc.tsv")):
    role = RXN_ROLE.get(r["rxn"])
    if not role or r["member_genome"] != PF:
        continue
    k = (PF, r["member_gene"])
    if r["recon_confidence"] in ("high", "medium") and r["same_hog_as_source"] != "1":
        # Family membership alone is not a reaction-specific association (OG0000036 spans 5 HOGs): only members of a HOG
        # that carries the reaction in a source model are used as anchors.
        fra_otherhog[role].add(r["member_gene"])
    elif r["recon_confidence"] in ("high", "medium"):
        if k not in anchor.setdefault(role, {}):
            anchor[role][k] = dict(tier=f"family_reaction_assoc({r['recon_confidence']})", evidence=f"FRA:{r['protein_family_id']}",
                                   kos="", ecs="", pfams="")
    else:
        fra_low[role].add(r["member_gene"])

# ---------- search results ----------
def load_pairs(p, qmap=lambda x: x, smap=lambda x: x):
    best = {}
    iv = collections.defaultdict(lambda: ([], []))
    with open(p) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            q, s = qmap(t[0]), smap(t[1])
            pid, ln = float(t[2]), int(t[3])
            qs, qe, ss, se = map(int, t[6:10])
            ev, bs, ql, sl = float(t[10]), float(t[11]), int(t[12]), int(t[13])
            k = (q, s)
            iv[k][0].append((min(qs, qe), max(qs, qe))); iv[k][1].append((min(ss, se), max(ss, se)))
            if k not in best or (bs, -ev) > (best[k]["bits"], -best[k]["evalue"]):
                best[k] = dict(pident=pid, length=ln, evalue=ev, bits=bs, qlen=ql, slen=sl)
    for k, d in best.items():
        d["qcov"] = round(union(iv[k][0]) / d["qlen"], 3); d["scov"] = round(union(iv[k][1]) / d["slen"], 3)
    return best

def union(ivs):
    tot, cur = 0, None
    for s, e in sorted(ivs):
        if cur is None or s > cur[1] + 1:
            if cur: tot += cur[1] - cur[0] + 1
            cur = [s, e]
        else:
            cur[1] = max(cur[1], e)
    return tot + (cur[1] - cur[0] + 1 if cur else 0)

def best_sets(pairs, key=lambda q, s: None):
    """q -> (group) -> set of s with the max bitscore (group None = overall)."""
    mx = {}
    for (q, s), d in pairs.items():
        if d["evalue"] > EV: continue
        g = key(q, s)
        k = (q, g)
        if k not in mx or d["bits"] > mx[k][0]:
            mx[k] = (d["bits"], {s})
        elif d["bits"] == mx[k][0]:
            mx[k][1].add(s)
    return {k: v[1] for k, v in mx.items()}

def link_ok(d):
    """Alignment must cover >= 50% of the anchor (reference) protein, or the Caecom1 protein must be a near-identical
    fragment of it (>= 90% of the Caecom1 protein aligned at >= 60% identity). Removes domain-only matches to fused genes."""
    return d is not None and d["evalue"] <= EV and (d["scov"] >= 0.5 or (d["qcov"] >= 0.9 and d["pident"] >= 60.0))
TIERS_46 = {"KO/EC(kofam)", "Pfam"}   # eggNOG-only KO/EC anchors of the other 45 genomes include mis-annotations

O = os.path.join(a.work, "out")
cc2pf = load_pairs(os.path.join(O, "caecom1_vs_piromyces.blast229.tsv"))
pf2cc = load_pairs(os.path.join(O, "piromyces_vs_caecom1.blast229.tsv"))
splitg = lambda x: tuple(x.split("|", 1))
fw46 = load_pairs(os.path.join(O, "caecom1_candidates_vs_combined46.dmnd.tsv"), smap=splitg)
rv46 = load_pairs(os.path.join(O, "role_refs_vs_caecom1.dmnd.tsv"), qmap=splitg)
rvpf = load_pairs(os.path.join(O, "role_refs_vs_piromyces.dmnd.tsv"), qmap=splitg)
b_cc2pf = best_sets(cc2pf); b_pf2cc = best_sets(pf2cc)
b_fw_g = best_sets(fw46, key=lambda q, s: s[0])     # per genome
b_fw_all = best_sets(fw46)                            # overall
b_rv = best_sets(rv46)
b_rvpf = best_sets(rvpf)

# ---------- local Caecom1 evidence ----------
cur = {}
for r in tsv(os.path.join(a.local, "current_gprs_Caecom1_cc_final.tsv")):
    cur[r["reaction"]] = (r["gpr"], r["lower_bound"], r["upper_bound"])
cur_genes = {k: set(re.findall(r"gene_\d+", v[0])) for k, v in cur.items()}
markers = collections.defaultdict(list)
for r in tsv(os.path.join(a.local, "energy_markers_Caecom1.tsv")):
    if r["is_positive"] == "True":
        markers[r["gene_id"]].append(f"{r['marker']}[{r['classification']}]")
ge_role = collections.defaultdict(list)
for r in tsv(os.path.join(a.local, "gene_evidence_Caecom1.tsv")):
    for g in r["genes"].split(";"):
        if g: ge_role[g].append(r["role"])
doms = {r["gene_id"]: r["domains_best_bits"] for r in tsv(os.path.join(a.local, "domain_Caecom1_compact.tsv"))}
topdom = lambda g, n=5: ";".join(doms.get(g, "").split(";")[:n])

def fmt(d):
    return (f"{d['pident']:.1f}", f"{d['qcov']:.2f}", f"{d['scov']:.2f}", f"{d['evalue']:.1e}", f"{d['bits']:.1f}") if d else ("",) * 5

# ---------- candidates ----------
def role_candidates(role):
    A = anchor.get(role, {})
    Apf = {k[1] for k in A if k[0] == PF}
    cand = {}
    # (1) Piromyces anchored: one-way best hit of the Caecom1 gene is an anchor
    for (g, _), ss in b_cc2pf.items():
        for p in sorted(ss & Apf):
            if not link_ok(cc2pf[(g, p)]):
                continue
            rbh = g in b_pf2cc.get((p, None), set())
            cand.setdefault(g, {}).setdefault("pf", []).append((p, rbh, "Caecom1->Pf best hit"))
    # (1b) the anchor's best Caecom1 hit, when the Caecom1 gene's own best Piromyces hit is something else
    for p in sorted(Apf):
        for g in sorted(b_pf2cc.get((p, None), set())):
            r_ = pf2cc[(p, g)]   # Piromyces query: its qcov is the anchor side
            if not link_ok(dict(r_, qcov=r_["scov"], scov=r_["qcov"])):
                continue
            if not any(x[0] == p for x in cand.get(g, {}).get("pf", [])):
                cand.setdefault(g, {}).setdefault("pf", []).append((p, False, "Pf anchor->Caecom1 best hit only"))
    # (2) any of the 46 genomes
    A46 = {k for k, v in A.items() if v["tier"] in TIERS_46 or k[0] == PF}
    for (g, gn), ss in b_fw_g.items():
        hit = sorted(r for r in ss & A46 if link_ok(fw46[(g, r)]))
        if hit:
            d = cand.setdefault(g, {}); d.setdefault("g46", set()).update(hit)
            d.setdefault("rbh46", set()).update(r for r in hit if g in b_rv.get((r, None), set()))
    for (g, _), ss in b_fw_all.items():
        ok = sorted(r for r in ss & A46 if link_ok(fw46[(g, r)]))
        if ok:
            cand.setdefault(g, {})["best46_ref"] = ok
    return A, Apf, cand

def make_row(rx, role, g, d, A, cg):
    pfh = d.get("pf", []); g46 = d.get("g46", set()); rbh46 = d.get("rbh46", set()); best46 = d.get("best46_ref", [])
    if pfh:
        p, rbh, how = sorted(pfh, key=lambda x: (not x[1], -(cc2pf.get((g, x[0])) or pf2cc.get((x[0], g)))["bits"], x[0]))[0]
        pd = cc2pf.get((g, p))
        if pd is None:   # reverse-only link: take the Piromyces->Caecom1 pair and swap sides
            r = pf2cc[(p, g)]; pd = dict(r, qcov=r["scov"], scov=r["qcov"], qlen=r["slen"], slen=r["qlen"])
        ptier = A[(PF, p)]["tier"]; pev = db_anno(PF, p)
    else:
        bp = sorted(b_cc2pf.get((g, None), set()))
        p = bp[0] if bp else ""
        rbh = bool(p) and g in b_pf2cc.get((p, None), set())
        how = "Caecom1->Pf best hit (not an anchor of this role)" if p else "no Piromyces hit <= %g" % EV
        pd = cc2pf.get((g, p)) if p else None; ptier = ""; pev = db_anno(PF, p) if p else ""
    pid, qc, sc, ev, bs = fmt(pd)
    rbh46_gen = sorted({r[0] for r in rbh46}); g46_gen = sorted({r[0] for r in g46})
    links = sorted(rbh46 or g46 or set(best46), key=lambda r: (-fw46[(g, r)]["bits"], r))
    top46 = links[0] if links else None
    if pfh and rbh: cls = "piromyces_RBH"
    elif pfh and how.startswith("Caecom1"): cls = "piromyces_best_hit"
    elif pfh: cls = "piromyces_reverse_best_only"
    elif rbh46: cls = "46genome_RBH_only"
    elif g46 or best46: cls = "46genome_best_hit_only"
    else: cls = "no_homology_support"
    if cls == "no_homology_support": agree = "current_gpr_unsupported"
    elif rx not in cur: agree = "reaction_not_in_model"
    else: agree = "confirmed" if g in cg else "new_candidate"
    weak = cls not in ("no_homology_support", "piromyces_RBH") and not rbh46 and bool(b_fw_all.get((g, None))) and not best46
    if weak and agree in ("confirmed", "new_candidate"):
        agree += "_weak"   # verification fix: a weak_support=1 row must not be counted as plain 'confirmed'
    fw_best = sorted(b_fw_all.get((g, None), set()))
    fwd = fw46.get((g, fw_best[0])) if fw_best else None
    return dict(
        reaction=rx, ms_reaction=rx.rsplit("_", 1)[0], role=role, reaction_note=RXN_NOTE.get(rx, ""),
        caecom1_gene=g, in_current_gpr=int(g in cg), agreement=agree, support_class=cls,
        piromyces_partner=p, piromyces_partner_tier=ptier, piromyces_partner_annotation=pev,
        piromyces_rbh=int(bool(p) and bool(rbh)), piromyces_link=how,
        pident=pid, qcov=qc, scov=sc, evalue=ev, bitscore=bs,
        piromyces_family_reaction_assoc=" | ".join(fam.get((PF, p), []))[:500] if p else "",
        n_genomes_rbh_role_anchor=len(rbh46_gen), rbh_genomes=";".join(rbh46_gen)[:600],
        n_genomes_besthit_role_anchor=len(g46_gen),
        top_46genome_anchor_link=("|".join(top46) + f" [{A[top46]['tier']}] pident {fw46[(g, top46)]['pident']:.1f} qcov {fw46[(g, top46)]['qcov']:.2f} "
                                  f"scov {fw46[(g, top46)]['scov']:.2f} evalue {fw46[(g, top46)]['evalue']:.1e}") if top46 else "",
        best46_hit="|".join(fw_best[0]) if fw_best else "", best46_is_role_anchor=int(bool(best46)),
        best46_annotation=db_anno(*fw_best[0]) if fw_best else "",
        best46_pident=f"{fwd['pident']:.1f}" if fwd else "", best46_evalue=f"{fwd['evalue']:.1e}" if fwd else "",
        weak_support=int(weak),
        caveat=caveat_text(cls, pfh, pd, best46, fw_best, role, rbh46),
        caecom1_energy_markers=";".join(markers.get(g, [])), caecom1_pfam_gpr_roles=";".join(ge_role.get(g, [])),
        caecom1_top_domains=topdom(g))

def caveat_text(cls, pfh, pd, best46, fw_best, role="", rbh46=()):
    out = []
    if cls not in ("no_homology_support", "piromyces_RBH") and not rbh46 and fw_best and not best46:
        out.append("WEAK: no RBH with any anchor and the gene's own best 46-genome hit is not an anchor of this role; "
                   "the link is a one-way/per-genome best hit only")
    if role == "HYD_BIFURC":
        out.append("anchors are Complex I NuoE/NuoF (K00334/K00335) orthologs of aerobic fungi; orthology cannot tell a "
                   "bifurcating-hydrogenase partner from a Complex I subunit")
    if cls == "no_homology_support":
        out.append("no anchor of this reaction's roles is linked; piromyces_* columns give the plain best Piromyces hit")
    elif not best46 and fw_best:
        out.append("best 46-genome hit is not an anchor of this role: " + db_anno(*fw_best[0])[:120])
    if pfh and pd and pd["scov"] < 0.5:
        out.append("Caecom1 protein is a near-identical fragment of the anchor (anchor coverage < 0.5)")
    if pfh and pd and pd["qcov"] < 0.3 and pd["scov"] >= 0.9:
        out.append(f"anchor covers < 30% of the Caecom1 protein (Piromyces anchor is a short gene model, {pd['slen']} aa)")
    return "; ".join(out)

RC = {role: role_candidates(role) for role in ROLE_RXNS}
rows, summary, anchor_rows = [], [], []
for role, (A, Apf, cand) in RC.items():
    for (gnm, gene), v in sorted(A.items()):
        if gnm == PF:
            anchor_rows.append([role, gene, v["tier"], v["evidence"], v["kos"], v["ecs"], v["pfams"],
                                " | ".join(fam.get((PF, gene), []))[:600], ";".join(sorted(b_pf2cc.get((gene, None), set())))])
gnum = lambda x: int(x.split("_")[1])
reactions = []
for role, rxs in ROLE_RXNS.items():
    for rx in rxs:
        if rx not in reactions: reactions.append(rx)
for rx in reactions:
    cg = cur_genes.get(rx, set())
    roles = [r for r in ROLE_RXNS if rx in ROLE_RXNS[r]]
    supported = set()
    for role in roles:
        A, Apf, cand = RC[role]
        rr = [make_row(rx, role, g, cand[g], A, cg) for g in sorted(cand, key=gnum)]
        rr = [r for r in rr if r["support_class"] != "no_homology_support"]
        rows += rr
        supported |= {r["caecom1_gene"] for r in rr}
        summary.append(dict(reaction=rx, role=role, note=RXN_NOTE.get(rx, ""), in_model=int(rx in cur),
                            current_bounds=f"({cur[rx][1]}, {cur[rx][2]})" if rx in cur else "",
                            current_gpr=(cur[rx][0] if rx in cur else "")[:400],
                            piromyces_anchors=";".join(f"{p}[{A[(PF, p)]['tier']}]" for p in sorted(Apf)) or "none",
                            piromyces_family_assoc_low_conf_not_used=";".join(sorted(fra_low.get(role, ())))[:300],
                            piromyces_family_assoc_other_hog_not_used=";".join(
                                sorted(g_ for g_ in fra_otherhog.get(role, ()) if (PF, g_) not in A))[:300],
                            n_weak_support=sum(1 for r in rr if r["weak_support"] == 1),
                            n_genomes_with_role_anchor=len({k[0] for k in A}),
                            n_candidates=len(rr),
                            n_piromyces_RBH=sum(1 for r in rr if r["support_class"] == "piromyces_RBH"),
                            n_piromyces_best_hit=sum(1 for r in rr if r["support_class"] == "piromyces_best_hit"),
                            n_46genome_only=sum(1 for r in rr if r["support_class"].startswith("46genome")),
                            current_confirmed=";".join(sorted(cg & {r["caecom1_gene"] for r in rr if r["weak_support"] == 0}, key=gnum)),
                            current_confirmed_weak=";".join(sorted(cg & {r["caecom1_gene"] for r in rr if r["weak_support"] == 1}, key=gnum)),
                            new_candidates=";".join(sorted({r["caecom1_gene"] for r in rr if r["weak_support"] == 0} - cg, key=gnum)),
                            new_candidates_weak=";".join(sorted({r["caecom1_gene"] for r in rr if r["weak_support"] == 1} - cg, key=gnum))))
    for g in sorted(cg - supported, key=gnum):
        rows.append(make_row(rx, "+".join(roles), g, {}, {}, cg))
    for s_ in summary:
        if s_["reaction"] == rx:
            s_["current_unsupported_by_any_role"] = ";".join(sorted(cg - supported, key=gnum))

cols = list(rows[0].keys())
with open(os.path.join(a.out, "hydrogenosome_gpr_evidence_Caecom1.tsv"), "w", newline="") as f:
    f.write(f"# Piromyces-anchored evidence for the Caecom1 hydrogenosome GPRs. Anchors: Piromyces finnis (and 45 other) genes with role KO/EC "
            f"(fungi_recon.sqlite independent_annotations) or a role-specific Pfam architecture, or Piromyces family_reaction_assoc members (recon high/medium) that sit in a source HOG of the reaction "
            f"(other-HOG family members are not used: family membership is not reaction-specific). weak_support=1: no RBH with any anchor and the gene's "
            f"own best 46-genome hit is not an anchor of this role (agreement gets the suffix _weak). Caecom1<->Piromyces: BLAST+ 2.2.29 both "
            f"directions; Caecom1<->46 genomes: DIAMOND 2.2.8 --ultra-sensitive. Anchoring e-value <= {EV:g}. qcov = Caecom1 side.\n")
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
with open(os.path.join(a.out, "hydrogenosome_gpr_evidence_Caecom1_summary.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(summary)
with open(os.path.join(a.out, "hydrogenosome_piromyces_anchors.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["role", "piromyces_gene", "tier", "evidence", "kos", "ecs", "pfams", "family_reaction_assoc", "best_caecom1_hit_blast229"])
    w.writerows(anchor_rows)

# ---------- PK / PEPCK / PPDK lines ----------
pres = {r["role"]: r for r in tsv(os.path.join(a.db_dir, "db_role_presence.tsv"))}
ctrl = tsv(os.path.join(a.db_dir, "db_control_presence.tsv"))
pk_rows = []
def homolog_line(role, target, best, pairs):
    A = anchor.get(role, {})
    others = [k for k in A if k[0] != PF and A[k]["tier"] in TIERS_46]
    hits = []
    for k in others:
        for t in sorted(best.get((k, None), set())):
            d = pairs[(k, t)]
            if link_ok(dict(d, qcov=d["scov"], scov=d["qcov"])):   # reference is the query here
                hits.append((d["bits"], k, t, d))
    hits.sort(key=lambda x: (-x[0], x[1], x[2]))
    n_hit = len({h[1] for h in hits})
    top = hits[0] if hits else None
    tgt = sorted({h[2] for h in hits})
    return dict(n_refs=len(others), n_refs_with_hit=n_hit, targets=";".join(tgt[:12]),
                top=(f"{'|'.join(top[1])} -> {top[2]} pident {top[3]['pident']:.1f} evalue {top[3]['evalue']:.1e} bits {top[3]['bits']:.1f} "
                     f"qcov {top[3]['qcov']:.2f} scov {top[3]['scov']:.2f}") if top else "none")
for role in ["PK", "PEPCK_GTP", "PEPCK_ATP", "PPDK", "PPS"]:
    p = pres[role]
    hc = homolog_line(role, "Caecom1", b_rv, rv46)
    hp = homolog_line(role, PF, b_rvpf, rvpf)
    pk_rows.append(dict(
        role=role, ms_reaction=";".join(ROLE_RXNS[role]),
        genomes_with_KO_or_EC_of_46=p["n_genomes_strict"],
        piromyces_KO_or_EC_genes=p[PF].split("/")[0],
        piromyces_anchor_genes=";".join(f"{k[1]}[{v['tier']}]" for k, v in sorted(anchor.get(role, {}).items()) if k[0] == PF) or "none",
        n_anchor_refs_other_45_kofam_or_pfam=hc["n_refs"],
        refs_with_piromyces_hit_passing_link_rule=hp["n_refs_with_hit"], piromyces_hit_genes=hp["targets"],
        piromyces_hit_annotations=";".join(sorted({t + ':' + db_anno(PF, t) for t in hp['targets'].split(';') if t}))[:400],
        refs_with_caecom1_hit_passing_link_rule=hc["n_refs_with_hit"], caecom1_hit_genes=hc["targets"],
        caecom1_hit_domains=" | ".join(f"{t}:{topdom(t,3)}" for t in hc["targets"].split(";") if t)[:600],
        top_ref_to_caecom1=hc["top"], top_ref_to_piromyces=hp["top"]))
ctrl_h = {}
cr = os.path.join(a.work, "control_refs.tsv")
if os.path.exists(cr):
    cname = dict(l.rstrip("\n").split("\t") for l in open(cr))
    for tgt, fn in (("piromyces", "control_refs_vs_piromyces.dmnd.tsv"), ("caecom1", "control_refs_vs_caecom1.dmnd.tsv")):
        pr = load_pairs(os.path.join(O, fn))
        for name in sorted(set(cname.values())):
            qs = [q for q, n in cname.items() if n == name]
            best = max((d["pident"] for (q, t), d in pr.items() if q in qs and d["evalue"] <= EV and d["qcov"] >= 0.5), default=None)  # control ref is the query: ref coverage = qcov
            ctrl_h.setdefault(name, {})[tgt] = "absent" if best is None else f"{best:.0f}%id"
ctrl_txt = "; ".join(f"{c['control']}({c['ko']}): KO genes Pf={c[PF]} [KO in {c['n_genomes']}/46 genomes]"
                     + (f", homology Pf={ctrl_h[c['control']]['piromyces']} Caecom1={ctrl_h[c['control']]['caecom1']}" if c['control'] in ctrl_h else "")
                     for c in ctrl)
with open(os.path.join(a.out, "hydrogenosome_pk_pepck_Caecom1.tsv"), "w", newline="") as f:
    f.write("# PK / PEPCK / PPDK / PPS evidence. Proteome completeness control (housekeeping KO genes; homology = best hit of "
            "S. cerevisiae/Spizellomyces/Gonapodya kofam-confident genes, e<=1e-10, ref coverage>=0.5): " + ctrl_txt + "\n")
    w = csv.DictWriter(f, fieldnames=list(pk_rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(pk_rows)
meta = dict(control_homology=ctrl_h, n_rows=len(rows), evalue=EV, n_cc2pf_pairs=len(cc2pf), n_pf2cc_pairs=len(pf2cc), n_fw46_pairs=len(fw46),
            n_rv46_pairs=len(rv46), n_rvpf_pairs=len(rvpf),
            n_caecom1_with_pf_besthit=len({q for (q, _), s in b_cc2pf.items()}),
            n_rbh_caecom1_piromyces=sum(1 for (q, _), ss in b_cc2pf.items() for s in ss if q in b_pf2cc.get((s, None), set())))
json.dump(meta, open(os.path.join(a.out, "build_evidence_meta.json"), "w"), indent=1, sort_keys=True)
print(json.dumps(meta, indent=1))
