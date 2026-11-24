"""Version 3 (2026-11-24): gene-reaction mapping wherever KOfam identifies a gene (user, T3: "if there are identified
genes for reactions, then the mapping relationship between the reactions and genes should be established").

One rule, shared by the Phchr4_2 chain (pc_full.py, end of s7, after the s6/s7 gapfills and the s7 audits) and by the
model scans of both organisms (../verify/v3/geneless_ec_scan.py):
  a reaction WITHOUT a GPR gets GPR = OR(genes) when a gene is KOfam-ASSIGNED (score/threshold >= 1, any rank) to a KO
  whose EC (4-field, from the KO definition '[EC:...]') equals one of the reaction's full ModelSEED-DB ECs
  (ec_numbers field). This is the Caecom1 v2 C-4b rule (cc_full_lib.attach_kofam_gprs_to_gapfilled), applied to every
  gene-less reaction, not only to gapfilled ones.
  - not eligible: exchanges / sinks / demands, biomass, the template pseudo tokens rxn13782-4, spontaneous reactions
    (Fungi-template type 'spontaneous', 'spontaneous' in the DB name or the model notes, SPONTANEOUS_EXTRA), reactions
    closed (0, 0) (they are removed at export), and in Caecom1 every O2 / H2O2 / superoxide reaction;
  - transports are eligible, but only a transporter KO can match (a DB EC of the transport reaction must equal the KO's
    EC), so a transport without a transporter KO stays gene-less;
  - gpr_status = 'kofam_gene(EC-exact)'; notes 'kofam_ec_exact' (gene:KO@ratio(rank, EC)), 'kofam_ec_match' =
    'primary' | 'secondary_ec', and 'secondary_ec' (text) when the match is through a secondary EC.
  PRIMARY / SECONDARY EC: the ModelSEED DB lists its ECs sorted (all 2,867 multi-EC records of snapshot 5389554a are in
  sorted order), so the DB marks no EC as the reaction's own. A match is 'primary' when the DB record has one EC, or the
  attached genes' KOs cover every listed EC; it is 'secondary_ec' when the record lists several ECs and the genes match
  only a subset (the same condition as the Caecom1 v2 'kofam_ec_exact_multi_ec' flag). The matched EC(s) and the full
  list are recorded.
  Pfam / CDD domains and sub-threshold KOfam hits are never used for a GPR; the best sub-threshold hit is reported.
Nothing here touches KBase.
"""
import csv
import glob
import gzip
import json
import os
import re

EC_FULL = re.compile(r"^\d+\.\d+\.\d+\.\d+$")
STATUS = "kofam_gene(EC-exact)"
PSEUDO_TOKENS = {"rxn13782": "protein token", "rxn13783": "DNA token", "rxn13784": "RNA token"}
OXIDANTS = {"cpd00007", "cpd00025", "cpd00532"}
# non-enzymatic steps that the Fungi template does not type 'spontaneous' (KEGG lists no enzyme)
SPONTANEOUS_EXTRA = {"rxn02989": "2-amino-3-carboxymuconate semialdehyde -> quinolinate (KEGG R04293, non-enzymatic "
                                 "cyclisation; NAD-from-Trp route)"}


def gkey(g):
    m = re.match(r"^gene_(\d+)$", g)
    return (0, int(m.group(1)), g) if m else (1, 0, g)


def base(rid):
    return rid.rsplit("_", 1)[0]


def _rows(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", newline="") as fh:
        return list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))


_CACHE = {}


def load_db(msdb_dir):
    """{rxn: {'ecs': [full 4-field ECs, DB order], 'ec_field': raw, 'name'}} from the pinned ModelSEED snapshot."""
    k = ("db", msdb_dir)
    if k not in _CACHE:
        csv.field_size_limit(10 ** 9)
        out = {}
        for f in sorted(glob.glob(os.path.join(msdb_dir, "reaction_*.tsv"))):
            if not re.search(r"reaction_\d+\.tsv$", f):
                continue
            with open(f, newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    raw = row.get("ec_numbers") or ""
                    out[row["id"]] = {"ecs": [e for e in raw.split("|") if EC_FULL.match(e)], "ec_field": raw,
                                      "name": row.get("name") or ""}
        _CACHE[k] = out
    return _CACHE[k]


def load_kofam(gene_ko_tsv):
    """Assigned KOfam rows (gene_ko_<org>.tsv: KofamScan adaptive threshold): gene, ko, rank, ratio, ecs, definition."""
    k = ("ko", gene_ko_tsv)
    if k not in _CACHE:
        rows = []
        for r in _rows(gene_ko_tsv):
            m = re.search(r"\[EC:([^\]]+)\]", r.get("definition") or "")
            rows.append({"gene": r["gene_id"], "ko": r["ko"], "rank": int(r["rank_in_gene"]),
                         "ratio": float(r["score_over_threshold"]), "definition": r.get("definition") or "",
                         "ecs": sorted({e for e in (m.group(1).split() if m else []) if EC_FULL.match(e)})})
        _CACHE[k] = rows
    return _CACHE[k]


def ec_index(gene_ko_tsv):
    """{EC: [assigned row with ratio >= 1, ...]}"""
    by = {}
    for x in load_kofam(gene_ko_tsv):
        if x["ratio"] < 1.0:
            continue
        for e in x["ecs"]:
            by.setdefault(e, []).append(x)
    return by


def ko_ecs(ko_list_tsv):
    k = ("kolist", ko_list_tsv)
    if k not in _CACHE:
        out = {}
        for r in _rows(ko_list_tsv):
            m = re.search(r"\[EC:([^\]]+)\]", r.get("definition") or "")
            out[r["knum"]] = ({e for e in (m.group(1).split() if m else []) if EC_FULL.match(e)}, r.get("definition") or "")
        _CACHE[k] = out
    return _CACHE[k]


def best_subthreshold(kofam_hits_gz, ko_list_tsv):
    """{EC: (gene, KO, ratio)} = the best NOT-assigned hit (used_score / threshold) of any KO with that EC."""
    k = ("sub", kofam_hits_gz)
    if k not in _CACHE:
        kec = ko_ecs(ko_list_tsv)
        best = {}
        for r in _rows(kofam_hits_gz):
            if r.get("assigned") == "1":
                continue
            try:
                ratio = float(r["used_score"]) / float(r["threshold"])
            except (ValueError, ZeroDivisionError, TypeError):
                continue
            for e in kec.get(r["ko"], (set(), ""))[0]:
                if e not in best or ratio > best[e][2] or (ratio == best[e][2] and gkey(r["gene_id"]) < gkey(best[e][0])):
                    best[e] = (r["gene_id"], r["ko"], round(ratio, 3))
        _CACHE[k] = best
    return _CACHE[k]


def template_types(template_json):
    """{'rxn00001_c': type} from the cached Fungi template 12998/5/7."""
    k = ("tpl", template_json)
    if k not in _CACHE:
        d = json.load(open(template_json))
        d = d.get("data", d)
        _CACHE[k] = {r["id"]: r.get("type", "") for r in d["reactions"]}
    return _CACHE[k]


def _notes_text(r):
    try:
        return json.dumps(r.notes, sort_keys=True, default=str).lower()
    except Exception:  # pragma: no cover
        return str(r.notes).lower()


def is_spontaneous(r, db, tpl_types):
    b = base(r.id)
    cmp_ = r.id.rsplit("_", 1)[1][:1] if "_" in r.id else ""
    if b in SPONTANEOUS_EXTRA:
        return True, SPONTANEOUS_EXTRA[b]
    if tpl_types.get(f"{b}_{cmp_}") == "spontaneous":
        return True, "Fungi template type 'spontaneous'"
    if "spontaneous" in (db.get(b, {}).get("name") or "").lower():
        return True, "ModelSEED DB name"
    if "spontaneous" in _notes_text(r):
        return True, "model notes"
    return False, ""


def category(r, db, tpl_types, gapfilled_ids=()):
    """gene-less reaction category for the census: exchange/biomass/pseudo, spontaneous, transport, gapfilled, other."""
    b = base(r.id)
    if r.id.startswith("bio") or b in PSEUDO_TOKENS:          # before the boundary test: the tokens are ' --> cpd17041'
        return "biomass/pseudo"
    if r.boundary or r.id.startswith(("EX_", "SK_", "DM_")):
        return "exchange/sink/demand"
    sp, _ = is_spontaneous(r, db, tpl_types)
    if sp:
        return "spontaneous"
    if len({x.compartment for x in r.metabolites}) > 1:
        return "transport"
    if r.id in gapfilled_ids:
        return "gapfilled"
    return "other"


def is_oxidant_reaction(r):
    return any(base(x.id) in OXIDANTS for x in r.metabolites)


def _match(r, db, by_ec):
    ecs = db.get(base(r.id), {}).get("ecs", [])
    hits = [x for e in ecs for x in by_ec.get(e, ())]
    if not hits:
        return ecs, {}, [], ""
    best = {}
    for x in hits:
        if x["gene"] not in best or x["ratio"] > best[x["gene"]]["ratio"]:
            best[x["gene"]] = x
    genes = sorted(best, key=gkey)
    matched = sorted({e for g in genes for e in best[g]["ecs"]} & set(ecs))
    cls = "secondary_ec" if (len(ecs) > 1 and set(matched) != set(ecs)) else "primary"
    return ecs, best, matched, cls


def evidence_string(best, ecs):
    return ";".join(f"{g}:{best[g]['ko']}@{best[g]['ratio']:.3f}(rank{best[g]['rank']},EC "
                    f"{','.join(sorted(set(best[g]['ecs']) & set(ecs)))})" for g in sorted(best, key=gkey))


def attach_kofam_gprs(model, *, msdb_dir, gene_ko_tsv, template_json, stage, org, gapfilled_ids=(), note_fn=None):
    """Attach EC-exact assigned KOfam genes to every eligible open gene-less reaction (rule in the module docstring).
    Returns one row per gene-less reaction examined (attached or why not)."""
    db = load_db(msdb_dir)
    by_ec = ec_index(gene_ko_tsv)
    tpl = template_types(template_json)
    out = []
    for r in sorted(model.reactions, key=lambda z: z.id):
        if r.gene_reaction_rule.strip():
            continue
        cat = category(r, db, tpl, gapfilled_ids)
        row = {"organism": org, "stage": stage, "reaction": r.id, "name": (r.name or "")[:60], "category": cat,
               "bounds": str(r.bounds), "db_ec": ";".join(db.get(base(r.id), {}).get("ecs", []))}
        if cat in ("exchange/sink/demand", "biomass/pseudo", "spontaneous"):
            out.append(dict(row, action=f"not_eligible({cat})"))
            continue
        if r.bounds == (0, 0):
            out.append(dict(row, action="not_eligible(closed (0,0); removed at export)"))
            continue
        if org == "Caecom1" and is_oxidant_reaction(r):
            out.append(dict(row, action="not_eligible(O2/H2O2/O2- reaction in the anaerobe)"))
            continue
        ecs, best, matched, cls = _match(r, db, by_ec)
        if not best:
            out.append(dict(row, action="no_EC_exact_assigned_KOfam_gene" if ecs else "no_full_DB_EC"))
            continue
        genes = sorted(best, key=gkey)
        ev = evidence_string(best, ecs)
        r.gene_reaction_rule = " or ".join(genes)
        r.notes["gpr_status"] = STATUS
        r.notes["kofam_ec_exact"] = ev
        r.notes["kofam_ec_match"] = cls
        sec = ""
        if cls == "secondary_ec":
            sec = (f"multi-EC DB record: matched {','.join(matched)} of {';'.join(ecs)} (the gene's KO is defined for the "
                   "matched EC; activity on this reaction's substrate is an inference)")
            r.notes["secondary_ec"] = sec
        if note_fn is not None:
            note_fn(r, f"{stage}: GPR attached from EC-exact KOfam-assigned genes ({ev[:160]})")
        out.append(dict(row, action="GPR_attached", gpr_after=r.gene_reaction_rule, ec_match=cls,
                        matched_ec=",".join(matched), evidence=ev, secondary_ec=sec, n_genes=len(genes),
                        n_rank1_genes=sum(1 for g in genes if best[g]["rank"] == 1)))
    return out


def census(model, *, msdb_dir, gene_ko_tsv, kofam_hits_gz, ko_list_tsv, template_json, org, gapfilled_ids=(),
           fluxes=None):
    """Every reaction WITHOUT a GPR: category, open/closed, DB EC, EC-exact assigned genes (primary / secondary), the
    best sub-threshold KOfam hit for its ECs, flux at the given optimum. No change to the model."""
    db = load_db(msdb_dir)
    by_ec = ec_index(gene_ko_tsv)
    sub = best_subthreshold(kofam_hits_gz, ko_list_tsv)
    tpl = template_types(template_json)
    rows = []
    for r in sorted(model.reactions, key=lambda z: z.id):
        if r.gene_reaction_rule.strip():
            continue
        cat = category(r, db, tpl, gapfilled_ids)
        ecs, best, matched, cls = _match(r, db, by_ec)
        bs = [(e,) + sub[e] for e in ecs if e in sub]
        bs.sort(key=lambda t: -t[3])
        sp = is_spontaneous(r, db, tpl)[1] if cat == "spontaneous" else ""
        rows.append({"organism": org, "reaction": r.id, "name": (r.name or db.get(base(r.id), {}).get("name", ""))[:60],
                     "category": cat, "spontaneous_basis": sp, "closed_0_0": r.bounds == (0, 0),
                     "oxidant_reaction": is_oxidant_reaction(r), "db_ec": ";".join(ecs),
                     "db_ec_field": db.get(base(r.id), {}).get("ec_field", ""),
                     "ec_exact_assigned_genes": evidence_string(best, ecs) if best else "",
                     "ec_match": cls if best else "", "matched_ec": ",".join(matched),
                     "best_subthreshold_kofam": "; ".join(f"{g}:{k}@{q}(EC {e})" for e, g, k, q in bs[:3]),
                     "flux_at_optimum": None if fluxes is None else round(float(fluxes.get(r.id, 0.0)), 8),
                     "equation": r.build_reaction_string(use_metabolite_names=True)[:180]})
    return rows


def gff_gene_ids(gff_path):
    op = gzip.open if gff_path.endswith(".gz") else open
    ids = set()
    with op(gff_path, "rt") as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            p = ln.rstrip("\n").split("\t")
            if len(p) > 8 and p[2] == "gene":
                m = re.search(r"(?:^|;)ID=(gene_\d+)(?:;|$)", p[8])
                if m:
                    ids.add(m.group(1))
    return ids
