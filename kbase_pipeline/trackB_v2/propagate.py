#!/usr/bin/env python3
"""Track B v2 emulator: KBase Build Fungal Model (Custom CFCMM template, translate_only).

Reproduces, locally on poplar, what kb_fungalmodeling beta b8d56ce does with a custom
CFCMM template (see PROPAGATION_RULE.md):

  1. BBH  -- GenomeProteomeComparison.BlastProteomes (f96f629): ONE blastp,
     query = target proteome, db = CG 169876/257/2 proteome, `-outfmt 6 -evalue 1e-10`,
     everything else BLAST+ default. Per-HSP percentOfBestScore =
     Math.round(bits*100/max(best_query, best_subject) + 1e-6); BBH iff == 100.
  2. Translate -- fba_tools FBAModel.pm::translate_model (68247fe == b083384):
     each subunit's features -> union of target genes BBH-mapped from its CG genes;
     an alternative is dropped only if all its subunits are empty; a gene-bearing
     reaction is kept iff any alternative survives (single-subunit sufficiency);
     gene-less reactions are kept (keep_nogene_rxn = 1); *_z0 removed (none).
  3. FBA -- Janaka's kb_to_cobra.to_cobra + run_fba.ensure_glucose_transporter +
     apply_media (vendored, unmodified), objective bio1 (ATP hydrolysis, c0), media
     169876/91/1 (aerobic), 169876/100/5 (anaerobic), aerobic with glucose lb=0 (no-carbon),
     glpk; cross-check with atp_harness.biot_model_tools.run_atp_matrix.

Propagation rules reported:
  platform  : (a) exactly fba_tools translate_model (gated rule).
  janaka    : (b) Janaka's "corrected prediction rule" (predicted_rebuild_fba.py /
              cohort_predicted_fba.py): take a platform-rule model built on a template
              that still carries the artifact complexes (258/2) and drop target genes that
              sit only in a removed (DROPPED) protein alternative; a reaction is retained
              iff >=1 target gene lies in a kept alternative. Applied to 281/1 or 393/1
              templates (which have no DROPPED complexes) it is the identity of (a).
  strict    : (c) informational sensitivity only (NOT app behaviour): an alternative
              survives only if every subunit that has template features gets >=1 gene.

Subcommands
  blast  --query FAA --label L [--engine blast229|blast217|diamond] [--threads 64]
  build  --label L --query FAA [--templates 281,393,258] [--rules platform,janaka,strict]
  gate   (compare the 5 benchmark builds with the platform-rebuild ground truth)

Gene ids: target ids are kept verbatim (gene_N for JGI targets). Query (target) and
subject (CG) namespaces are never mixed: CG ids only appear as keys of the BBH map and
never in an output model.
"""
import argparse
import copy
import csv
import datetime
import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
from collections import defaultdict, OrderedDict
from concurrent.futures import ThreadPoolExecutor

ROOT = os.environ.get("BIOT_POPLAR", "/scratch/afreiburger/biot_poplar")
BIN = "/scratch/afreiburger/bin"
# BLAST+ binaries per engine. blast229 = the version installed in the GenomeProteomeComparison
# app image (official NCBI x64-linux tarball, unpacked under /scratch/afreiburger/opt); it is the
# default. blast217 = the BLAST+ build already on poplar (sensitivity). diamond = recorded fallback.
BLAST_BIN = {"blast229": "/scratch/afreiburger/opt/blast-2.2.29/ncbi-blast-2.2.29+/bin",
             "blast217": BIN}
CG_FAA = os.path.join(ROOT, "inputs", "cg", "CG_169876_257_2.faa")
TEMPLATES = {
    "281": os.path.join(ROOT, "inputs", "cfcmm", "CFCMM_169876_281_1.json"),
    "393": os.path.join(ROOT, "inputs", "cfcmm", "CFCMM_169876_393_1_payload.json"),
    "258": os.path.join(ROOT, "inputs", "cfcmm", "CFCMM_169876_258_2.json"),
}
TEMPLATE_REF = {"281": "169876/281/1", "393": "169876/393/1", "258": "169876/258/2"}
VENDOR = os.path.join(ROOT, "vendor_janaka")
WORK = os.path.join(ROOT, "work", "trackB_v2")
RESULTS_BASE = os.path.join(ROOT, "results", "trackB_v2")
RESULTS = os.path.join(RESULTS_BASE, "blast229")  # reset per --engine in main()
CI = "frxn13726_m0"
ETC = ["frxn13726_m0", "frxn35348_m0", "rxn35347_m0", "rxn09523_m0", "rxn09524_m0", "frxn16346_m0"]
EVALUE = "1e-10"
BENCH = ["Klactis", "Egossypii", "Kphaffii", "Ylipolytica", "Scerevisiae"]


# ----------------------------------------------------------------------------- utils
def sha256(path, block=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(block)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def read_fasta(path):
    """OrderedDict id -> sequence (id = first token of the header)."""
    seqs = OrderedDict()
    cur = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                cur = line[1:].split()[0]
                if cur in seqs:
                    raise ValueError(f"duplicate id {cur} in {path}")
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip())
    return OrderedDict((k, "".join(v)) for k, v in seqs.items())


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def tool_version(exe):
    try:
        out = subprocess.run([exe, "-version"], capture_output=True, text=True).stdout
        return out.strip().splitlines()[0] if out else "?"
    except Exception as e:  # pragma: no cover
        return f"unavailable: {e}"


# ----------------------------------------------------------------------------- 1. BLAST
def ensure_blastdb(engine):
    dbdir = os.path.join(WORK, "blastdb", engine)
    os.makedirs(dbdir, exist_ok=True)
    if engine in BLAST_BIN:
        # BlastStarter: `makeblastdb -dbtype prot -in <db fasta>` (no -parse_seqids)
        db = os.path.join(dbdir, "CG_169876_257_2.faa")
        if not os.path.exists(db + ".pin") and not os.path.exists(db + ".00.pin") and not os.path.exists(db + ".pdb"):
            shutil.copyfile(CG_FAA, db)
            subprocess.run([os.path.join(BLAST_BIN[engine], "makeblastdb"), "-dbtype", "prot", "-in", db],
                           check=True, capture_output=True)
        return db
    db = os.path.join(dbdir, "CG_169876_257_2.dmnd")
    if not os.path.exists(db):
        subprocess.run([os.path.join(BIN, "diamond"), "makedb", "--in", CG_FAA, "--db", db, "--threads", "8"],
                       check=True, capture_output=True)
    return db


def run_blast(args):
    """Chunked single-thread blastp (per-query results are chunk-independent: e-values use
    the query length and the CG database size only). At most --threads processes."""
    label, engine = args.label, args.engine
    q = read_fasta(args.query)
    outdir = os.path.join(WORK, "blast", engine, label)
    os.makedirs(outdir, exist_ok=True)
    final = os.path.join(outdir, f"{label}.{engine}.tsv")
    manifest = final + ".json"
    db = ensure_blastdb(engine)
    if engine in BLAST_BIN:
        cmd_tpl = [os.path.join(BLAST_BIN[engine], "blastp"), "-query", "{q}", "-db", db, "-out", "{o}",
                   "-outfmt", "6", "-evalue", EVALUE]
    else:
        # recorded fallback only; not the app's engine
        cmd_tpl = [os.path.join(BIN, "diamond"), "blastp", "--ultra-sensitive", "-q", "{q}", "-d", db,
                   "-o", "{o}", "--outfmt", "6", "--evalue", EVALUE, "--max-target-seqs", "500",
                   "--threads", "1"]
    ids = list(q)
    n = args.chunk
    chunks = [ids[i:i + n] for i in range(0, len(ids), n)]
    jobs = []
    for k, chunk in enumerate(chunks):
        qf = os.path.join(outdir, f"chunk_{k:04d}.faa")
        of = os.path.join(outdir, f"chunk_{k:04d}.tsv")
        if not os.path.exists(qf):
            with open(qf, "w") as fh:
                for i in chunk:
                    fh.write(f">{i}\n{q[i]}\n")
        jobs.append((k, qf, of))

    def work(job):
        k, qf, of = job
        done = of + ".done"
        if os.path.exists(done):
            return k, 0, ""
        cmd = ["nice", "-n", "10"] + [c.format(q=qf, o=of + ".part") for c in cmd_tpl]
        p = subprocess.run(cmd, capture_output=True, text=True)
        if p.returncode == 0:
            os.replace(of + ".part", of)
            open(done, "w").write(now())
        return k, p.returncode, p.stderr[-2000:]

    t0 = now()
    errors = []
    with ThreadPoolExecutor(max_workers=min(args.threads, 64)) as ex:
        for k, rc, err in ex.map(work, jobs):
            if rc != 0:
                errors.append({"chunk": k, "rc": rc, "stderr": err})
    if errors:
        json.dump({"errors": errors}, open(manifest + ".errors", "w"), indent=1)
        sys.exit(f"{len(errors)} chunk(s) failed; see {manifest}.errors")
    # concatenate in query order and validate ids
    qset, cgset = set(ids), set(read_fasta(CG_FAA))
    nline, bad_q, bad_s = 0, set(), set()
    with open(final + ".part", "w") as out:
        for k, qf, of in jobs:
            with open(of) as fh:
                for line in fh:
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 12:
                        raise ValueError(f"truncated line in {of}: {line!r}")
                    if p[0] not in qset:
                        bad_q.add(p[0])
                    if p[1] not in cgset:
                        bad_s.add(p[1])
                    out.write(line)
                    nline += 1
    if bad_q or bad_s:
        sys.exit(f"id integrity failure: {len(bad_q)} unknown qseqid, {len(bad_s)} unknown sseqid "
                 f"(e.g. {sorted(bad_q)[:3]} {sorted(bad_s)[:3]})")
    os.replace(final + ".part", final)
    exe = os.path.join(BLAST_BIN[engine], "blastp") if engine in BLAST_BIN else os.path.join(BIN, "diamond")
    man = {
        "label": label, "engine": engine,
        "engine_version": tool_version(exe) if engine in BLAST_BIN else
        subprocess.run([exe, "version"], capture_output=True, text=True).stdout.strip(),
        "command_template": " ".join(cmd_tpl),
        "app_command": "blastp -query <target> -db <CG> -out <f> -outfmt 6 -evalue 1e-10 (BLAST+ 2.2.29 in the app image)",
        "query": args.query, "query_sha256": sha256(args.query), "n_query": len(ids),
        "db_fasta": CG_FAA, "db_sha256": sha256(CG_FAA), "n_db": len(cgset),
        "n_chunks": len(jobs), "chunk_size": n, "max_parallel": min(args.threads, 64),
        "n_hsp_lines": nline, "n_query_with_hit": len({l.split("\t")[0] for l in open(final)}),
        "started": t0, "finished": now(), "hits": final, "hits_sha256": sha256(final),
    }
    json.dump(man, open(manifest, "w"), indent=1)
    print(json.dumps(man, indent=1))


# ----------------------------------------------------------------------------- 2. BBH
def java_round(x):
    """java.lang.Math.round(double) = floor(x + 0.5)"""
    return int(math.floor(x + 0.5))


def bbh_map(hits_path):
    """Emulate BlastProteomes.run on an outfmt-6 file. Returns
    translate: CG id -> [target ids with percentOfBestScore == 100, in data2 order],
    and diagnostics (near-tie pairs)."""
    hits = []
    with open(hits_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            hits.append((p[0], p[1], float(p[11]), p[10]))  # Double.parseDouble(bitscore text)
    best_t, best_c = defaultdict(float), defaultdict(float)
    for t, c, b, _ in hits:
        if b > best_t[t]:
            best_t[t] = b
        if b > best_c[c]:
            best_c[c] = b
    data2 = defaultdict(list)  # CG id -> [(score, percent, t, evalue)] in hit order
    near = []
    for t, c, b, e in hits:
        m = max(best_t[t], best_c[c])
        pct = java_round(b * 100.0 / m + 1e-6)
        data2[c].append((b, pct, t, e))
        r = b / m
        if 0.98 <= r < 1.0:
            near.append({"target": t, "cg": c, "bits": b, "best_target": best_t[t], "best_cg": best_c[c],
                         "ratio": round(r, 5), "percent": pct})
    translate = {}
    for c, lst in data2.items():
        # Java: stable sort by score desc, then percentOfBestScore desc
        lst.sort(key=lambda x: (-x[0], -x[1]))
        ts = [t for (b, pct, t, e) in lst if pct == 100]
        if ts:
            translate[c] = ts
    stats = {"n_hsp": len(hits), "n_targets_with_hit": len(best_t), "n_cg_with_hit": len(best_c),
             "n_cg_mapped": len(translate),
             "n_bbh_pairs": len({(c, t) for c, ts in translate.items() for t in ts}),
             "n_targets_mapped": len({t for ts in translate.values() for t in ts}),
             "n_near_tie_hsp_0.98_1.0": len(near)}
    return translate, stats, near


# ----------------------------------------------------------------------------- 3. translate
def load_template(path):
    d = json.load(open(path))
    if "modelreactions" not in d:
        d = d["data"]
    # loaders must ignore the non-schema '_' keys (and __VERSION__) of the 393/1 payload
    return {k: v for k, v in d.items() if not k.startswith("_")}


def fid(ref):
    return ref.split("/")[-1]


def translate_platform(template, translate, target_genome_ref, keep_nogene_rxn=1):
    """fba_tools FBAModel.pm::translate_model (L2372-2412), returning (model dict, log)."""
    md = copy.deepcopy(template)
    kept, removed, log = [], [], {}
    for rxn in md["modelreactions"]:
        rxnftrs = 0
        keeprxn = 0
        new_prots = []
        for prot in rxn.get("modelReactionProteins", []):
            keep = 0
            for su in prot.get("modelReactionProteinSubunits", []):
                newftrs = []
                for ref in su.get("feature_refs") or []:
                    rxnftrs = 1
                    for g in translate.get(fid(ref), []):
                        newftrs.append("~/genome/features/id/" + g)
                if newftrs:
                    keep = 1
                    keeprxn = 1
                su["feature_refs"] = newftrs  # unmapped subunit -> [] but kept
            if keep:
                new_prots.append(prot)
        rxn["modelReactionProteins"] = new_prots
        if len(new_prots) == 0 or keeprxn == 0:
            if rxnftrs == 1 or keep_nogene_rxn == 0:
                removed.append(rxn["id"])
                continue
        kept.append(rxn)
        log[rxn["id"]] = "geneless" if rxnftrs == 0 else "kept"
    # Custom post-processing: remove *_z0 reactions (none in the CFCMM)
    z0 = [r["id"] for r in kept if r["id"].endswith("_z0")]
    kept = [r for r in kept if not r["id"].endswith("_z0")]
    md["modelreactions"] = kept
    md["genome_ref"] = target_genome_ref
    return md, {"removed_gpr_reactions": removed, "removed_z0": z0}


def apply_janaka_rule(platform_md, dropped):
    """predicted_rebuild_fba.py / cohort_predicted_fba.py rule on a platform-built model:
    for every reaction carrying DROPPED complexes, retain iff >=1 target gene lies in a kept
    alternative (then restrict to kept alternatives), else drop the reaction."""
    md = copy.deepcopy(platform_md)
    out, changes = [], {}
    for r in md["modelreactions"]:
        cxs = [(p.get("complex_ref") or "").split("/")[-1] for p in r.get("modelReactionProteins", [])]
        if not any(cx in dropped for cx in cxs):
            out.append(r)
            continue
        in_kept, in_drop = set(), set()
        for p, cx in zip(r["modelReactionProteins"], cxs):
            feats = {fid(fr) for s in p["modelReactionProteinSubunits"] for fr in s.get("feature_refs", [])}
            (in_drop if cx in dropped else in_kept).update(feats)
        if in_kept:
            r["modelReactionProteins"] = [p for p, cx in zip(r["modelReactionProteins"], cxs) if cx not in dropped]
            out.append(r)
            changes[r["id"]] = {"retained": True, "genes_in_genuine": sorted(in_kept),
                                "genes_artifact_only": sorted(in_drop - in_kept)}
        else:
            changes[r["id"]] = {"retained": False, "genes_in_genuine": [],
                                "genes_artifact_only": sorted(in_drop)}
    md["modelreactions"] = out
    return md, changes


def translate_strict(template, translate, target_genome_ref):
    """Informational sensitivity (NOT the app): an alternative survives only if every subunit
    that has template features receives >=1 target gene; gene-less reactions kept."""
    md = copy.deepcopy(template)
    kept, removed = [], []
    for rxn in md["modelreactions"]:
        rxnftrs, new_prots = 0, []
        for prot in rxn.get("modelReactionProteins", []):
            ok, any_feat = True, False
            for su in prot.get("modelReactionProteinSubunits", []):
                refs = su.get("feature_refs") or []
                newftrs = []
                for ref in refs:
                    rxnftrs = 1
                    newftrs += ["~/genome/features/id/" + g for g in translate.get(fid(ref), [])]
                if refs:
                    any_feat = True
                    if not newftrs:
                        ok = False
                su["feature_refs"] = newftrs
            if ok and any_feat:
                new_prots.append(prot)
        rxn["modelReactionProteins"] = new_prots
        if rxnftrs == 1 and not new_prots:
            removed.append(rxn["id"])
            continue
        kept.append(rxn)
    md["modelreactions"] = kept
    md["genome_ref"] = target_genome_ref
    return md, {"removed_gpr_reactions": removed}


def rxn_genes(md):
    """reaction id -> sorted unique target genes"""
    out = {}
    for r in md["modelreactions"]:
        g = {fid(fr) for p in r.get("modelReactionProteins", []) for s in p.get("modelReactionProteinSubunits", [])
             for fr in s.get("feature_refs") or []}
        out[r["id"]] = sorted(g)
    return out


def gpr_string(r):
    """OR of alternatives; alternative = AND of non-empty subunits; subunit = OR of genes."""
    alts = []
    seen = set()
    for p in r.get("modelReactionProteins", []):
        sus = []
        for s in p.get("modelReactionProteinSubunits", []):
            gs = tuple(sorted({fid(fr) for fr in s.get("feature_refs") or []}))
            if gs:
                sus.append(gs)
        key = frozenset(sus)
        if not sus or key in seen:
            continue
        seen.add(key)
        sus = sorted(set(sus))
        parts = [("(" + " or ".join(g) + ")") if len(g) > 1 else g[0] for g in sus]
        alts.append(parts)
    if not alts:
        return ""
    strs = [(" and ".join(a) if len(a) == 1 else "(" + " and ".join(a) + ")") for a in alts]
    strs = sorted(set(strs))
    return " or ".join(strs)


# ----------------------------------------------------------------------------- 4. FBA
def _vendor():
    sys.path.insert(0, VENDOR)
    import kb_to_cobra  # noqa
    import run_fba  # noqa  (creates an empty <ROOT>/fba dir on import; harmless)
    return kb_to_cobra, run_fba


def fba_triplet(md, solver="glpk"):
    """validate_rebuilt.py::fba, verbatim logic: aerobic, anaerobic, aerobic no-carbon."""
    import cobra
    kb, rf = _vendor()
    cobra.Configuration().solver = solver
    media = {k: kb.load_model_json(os.path.join(VENDOR, "media", fn)) for k, (ref, fn) in rf.MEDIA.items()}
    M = kb.to_cobra(md, model_id="emul")
    trans = rf.ensure_glucose_transporter(M)

    def fba(media_data, nocarbon=False):
        MM = M.copy()
        kb.apply_media(MM, media_data)
        if nocarbon and rf.GLC_EX in [r.id for r in MM.reactions]:
            MM.reactions.get_by_id(rf.GLC_EX).lower_bound = 0.0
        MM.objective = "bio1"
        MM.objective_direction = "max"
        sol = MM.optimize()
        val = round(float(sol.objective_value), 4) if sol.status == "optimal" else None
        fx = {}
        if sol.status == "optimal":
            for rid in ETC + [rf.GLC_EX, rf.O2_EX]:
                if rid in sol.fluxes.index:
                    fx[rid] = round(float(sol.fluxes[rid]), 4)
        return {"status": sol.status, "bio1": val, "ci_flux": fx.get(CI), "fluxes": fx}

    out = {"solver": solver, "cobra": cobra.__version__, "glucose_transporter": trans["present"],
           "aerobic": fba(media["aerobic"]), "anaerobic": fba(media["anaerobic"]),
           "nocarbon": fba(media["aerobic"], nocarbon=True),
           "media_refs": {k: ref for k, (ref, fn) in rf.MEDIA.items()}}
    return out, M


def harness_matrix(M):
    """Cross-check with kbase_pipeline/atp_harness/biot_model_tools.run_atp_matrix."""
    sys.path.insert(0, os.path.join(ROOT, "code", "atp_harness_vendor"))
    import biot_model_tools as bmt
    import cobra
    cobra.Configuration().solver = "glpk"
    MM = M.copy()
    MM.solver = "glpk"
    rows, _ = bmt.run_atp_matrix(MM, label=M.id)
    return [{k: r[k] for k in ("condition", "ATP_per_carbon", "status", "flag", "C_in_minus_out")} for r in rows]


def to_cobra_with_gpr(md, model_id):
    """Cobra model for deliverables: Janaka's to_cobra (biochemistry verbatim) with the GPR
    replaced by the semantically correct OR/AND form."""
    kb, rf = _vendor()
    M = kb.to_cobra(md, model_id=model_id)
    for r in md["modelreactions"]:
        M.reactions.get_by_id(r["id"]).gene_reaction_rule = gpr_string(r)
    # drop genes left over from the vendored and-joined rule
    import cobra
    used = {g.id for r in M.reactions for g in r.genes}
    cobra.manipulation.remove_genes(M, [g for g in M.genes if g.id not in used], remove_reactions=False)
    return M


# ----------------------------------------------------------------------------- build
def build(args):
    import cobra
    label = args.label
    hits = os.path.join(WORK, "blast", args.engine, label, f"{label}.{args.engine}.tsv")
    blast_man = json.load(open(hits + ".json"))
    translate, bstats, near = bbh_map(hits)
    outdir = os.path.join(WORK, "models", args.engine, label)
    resdir = os.path.join(RESULTS, label)
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(resdir, exist_ok=True)
    with open(os.path.join(outdir, f"{label}.bbh_pairs.tsv"), "w") as fh:
        fh.write("cg_gene\ttarget_gene\n")
        for c in sorted(translate):
            for t in sorted(set(translate[c])):
                fh.write(f"{c}\t{t}\n")
    json.dump(near, open(os.path.join(outdir, f"{label}.near_ties.json"), "w"))
    dropped = set(json.load(open(os.path.join(VENDOR, "cfcmm_fix_before_after.json")))["removed_complexes"])
    target_ref = f"emulated_protcomp;{label}"
    summary = {"label": label, "engine": args.engine, "blast": {k: blast_man[k] for k in
               ("engine_version", "command_template", "n_query", "n_db", "n_hsp_lines", "hits_sha256")},
               "bbh": bstats, "builds": {}, "generated": now()}
    templates = {}
    for tk in args.templates.split(","):
        templates[tk] = load_template(TEMPLATES[tk])
    for tk, tmpl in templates.items():
        for rule in args.rules.split(","):
            if rule == "platform":
                md, tlog = translate_platform(tmpl, translate, target_ref)
            elif rule == "janaka":
                base, tlog = translate_platform(tmpl, translate, target_ref)
                md, ch = apply_janaka_rule(base, dropped)
                tlog = dict(tlog, janaka_changes=ch,
                            identical_to_platform=(rxn_genes(md) == rxn_genes(base)))
            elif rule == "strict":
                md, tlog = translate_strict(tmpl, translate, target_ref)
            else:
                raise ValueError(rule)
            key = f"t{tk}_{rule}"
            md["id"] = f"{label}_{key}"
            md["name"] = f"{label} CFCMM {TEMPLATE_REF[tk]} {rule}-rule emulated build"
            md["template_ref"] = TEMPLATE_REF[tk]
            rg = rxn_genes(md)
            fba, M = fba_triplet(md, solver="glpk")
            try:
                fba_g, _ = fba_triplet(md, solver="gurobi")
                fba["gurobi_bio1"] = {k: fba_g[k]["bio1"] for k in ("aerobic", "anaerobic", "nocarbon")}
            except Exception as e:  # pragma: no cover
                fba["gurobi_bio1"] = f"unavailable: {e}"
            try:
                harness = harness_matrix(M)
            except Exception as e:
                harness = f"failed: {e!r}"
            genes = sorted({g for v in rg.values() for g in v})
            b = {
                "template": TEMPLATE_REF[tk], "rule": rule,
                "n_reactions": len(md["modelreactions"]),
                "n_gpr_reactions": sum(1 for v in rg.values() if v),
                "n_geneless_kept": sum(1 for v in rg.values() if not v),
                "n_genes": len(genes),
                "ci_present": CI in rg, "ci_genes": rg.get(CI, []),
                "removed_gpr_reactions": tlog.get("removed_gpr_reactions"),
                "fba": fba, "atp_harness": harness,
            }
            if rule == "janaka":
                b["janaka_changes"] = tlog["janaka_changes"]
                b["janaka_identical_to_platform_same_template"] = tlog["identical_to_platform"]
            summary["builds"][key] = b
            # per-reaction table (small) -> results; model JSONs -> work (poplar only)
            with open(os.path.join(resdir, f"{label}_{key}_reactions.tsv"), "w") as fh:
                fh.write("reaction\tn_genes\tgenes\n")
                for rid in sorted(rg):
                    fh.write(f"{rid}\t{len(rg[rid])}\t{','.join(rg[rid])}\n")
            mpath = os.path.join(outdir, f"{label}_{key}.fbamodel.json")
            json.dump(md, open(mpath, "w"))
            Mc = to_cobra_with_gpr(md, f"{label}_{key}")
            cpath = os.path.join(outdir, f"{label}_{key}.cobra.json")
            cobra.io.save_json_model(Mc, cpath, sort=True)
            b["files"] = {"fbamodel_json": mpath, "cobra_json": cpath,
                          "cobra_json_bytes": os.path.getsize(cpath)}
            a = fba
            print(f"{label:12} {key:14} rxns={b['n_reactions']:3} gpr={b['n_gpr_reactions']:3} "
                  f"genes={b['n_genes']:4} CI={str(b['ci_present']):5} nCI={len(b['ci_genes']):3} "
                  f"bio1 aer={a['aerobic']['bio1']} ana={a['anaerobic']['bio1']} noC={a['nocarbon']['bio1']} "
                  f"CIflux={a['aerobic']['ci_flux']}", flush=True)
    json.dump(summary, open(os.path.join(resdir, f"{label}_summary.json"), "w"), indent=1)


# ----------------------------------------------------------------------------- gate
def read_truth():
    path = os.path.join(ROOT, "results", "ground_truth_reactions.tsv")
    truth = defaultdict(dict)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            truth[(row["organism"], row["template"])][row["reaction"]] = sorted(row["genes"].split(",")) if row["genes"] else []
    # 393/1 SBML exports lack bio1_m0 / bio2_m0 (removed by remove_extra_biomass.py)
    for (o, t), d in truth.items():
        if t == "393/1":
            d.setdefault("bio1_m0", [])
            d.setdefault("bio2_m0", [])
    return truth


def compare(pred, truth):
    ps, ts = set(pred), set(truth)
    both = ps & ts
    gmis = {r: {"only_pred": sorted(set(pred[r]) - set(truth[r])), "only_truth": sorted(set(truth[r]) - set(pred[r]))}
            for r in sorted(both) if set(pred[r]) != set(truth[r])}
    gp = {g for v in pred.values() for g in v}
    gt = {g for v in truth.values() for g in v}
    return {"n_pred": len(ps), "n_truth": len(ts), "reaction_set_equal": ps == ts,
            "only_pred": sorted(ps - ts), "only_truth": sorted(ts - ps),
            "n_reactions_gene_set_exact": len(both) - len(gmis), "n_reactions_compared": len(both),
            "gene_set_mismatches": gmis,
            "n_genes_pred": len(gp), "n_genes_truth": len(gt), "genes_jaccard": round(len(gp & gt) / max(1, len(gp | gt)), 4)}


def load_table(path):
    d = {}
    with open(path) as fh:
        next(fh)
        for line in fh:
            rid, n, g = line.rstrip("\n").split("\t")
            d[rid] = g.split(",") if g else []
    return d


def gate(args):
    truth = read_truth()
    gt5 = json.load(open(os.path.join(ROOT, "results", "ground_truth_5org.json")))
    rep = {"generated": now(), "organisms": {}, "gate": {}}
    pass_all = True
    for o in BENCH:
        s = json.load(open(os.path.join(RESULTS, o, f"{o}_summary.json")))
        ent = {"bbh": s["bbh"], "blast": s["blast"], "builds": {}}
        for key, b in s["builds"].items():
            tk = b["template"].split("/")[1] + "/" + b["template"].split("/")[2]  # e.g. 281/1
            pred = load_table(os.path.join(RESULTS, o, f"{o}_{key}_reactions.tsv"))
            cmpt = None
            if (o, tk) in truth:
                cmpt = compare(pred, truth[(o, tk)])
            elif tk == "258/2":
                # Janaka rule on 258/2 is a prediction of the 281/1 rebuild
                cmpt = compare(pred, truth[(o, "281/1")])
                cmpt["compared_against"] = "281/1 rebuild"
            g = gt5[o]["t281" if tk in ("281/1", "258/2") else "t393"]
            exp = {"ci": g["complexI_reported"], "aerobic": g["aerobic_bio1"],
                   "anaerobic": g["anaerobic_bio1"], "nocarbon": g["nocarbon_bio1"]}
            got = {"ci": b["ci_present"], "aerobic": b["fba"]["aerobic"]["bio1"],
                   "anaerobic": b["fba"]["anaerobic"]["bio1"], "nocarbon": b["fba"]["nocarbon"]["bio1"]}
            ok = (exp["ci"] == got["ci"] and all(got[k] is not None and abs(got[k] - exp[k]) < 1e-6
                                                  for k in ("aerobic", "anaerobic", "nocarbon")))
            ent["builds"][key] = {"expected": exp, "got": got, "outcome_match": ok,
                                  "ci_flux_aerobic": b["fba"]["aerobic"]["ci_flux"],
                                  "ci_genes": b["ci_genes"], "n_reactions": b["n_reactions"],
                                  "gurobi_bio1": b["fba"].get("gurobi_bio1"),
                                  "atp_harness": b["atp_harness"], "comparison": cmpt,
                                  "janaka_identical_to_platform_same_template": b.get("janaka_identical_to_platform_same_template")}
            if key == "t281_platform":
                rep["gate"][o] = ok
                pass_all = pass_all and ok
        rep["organisms"][o] = ent
    rep["gate_rule"] = ("PASS iff, under the platform rule with template 281/1, all 5 CI verdicts and "
                        "bio1 aerobic/anaerobic/no-carbon equal the platform-rebuild ground truth")
    rep["passed"] = pass_all
    out = os.path.join(RESULTS, "gate_report.json")
    json.dump(rep, open(out, "w"), indent=1)
    # flat TSV
    with open(os.path.join(RESULTS, "gate_summary.tsv"), "w") as fh:
        cols = ["organism", "build", "CI_exp", "CI_got", "aer_exp", "aer_got", "ana_got", "noC_got",
                "CI_flux", "n_CI_genes", "outcome_match", "n_rxn_pred", "n_rxn_truth", "rxn_set_equal",
                "only_pred", "only_truth", "rxn_gene_exact", "n_compared", "genes_pred", "genes_truth",
                "genes_jaccard", "harness_glc_aer", "harness_glc_ana", "harness_noC", "harness_ace_aer"]
        fh.write("\t".join(cols) + "\n")
        for o, ent in rep["organisms"].items():
            for key, b in ent["builds"].items():
                c = b["comparison"] or {}
                h = {r["condition"]: r["ATP_per_carbon"] for r in b["atp_harness"]} if isinstance(b["atp_harness"], list) else {}
                row = [o, key, b["expected"]["ci"], b["got"]["ci"], b["expected"]["aerobic"], b["got"]["aerobic"],
                       b["got"]["anaerobic"], b["got"]["nocarbon"], b["ci_flux_aerobic"], len(b["ci_genes"]),
                       b["outcome_match"], c.get("n_pred"), c.get("n_truth"), c.get("reaction_set_equal"),
                       ",".join(c.get("only_pred", [])), ",".join(c.get("only_truth", [])),
                       c.get("n_reactions_gene_set_exact"), c.get("n_reactions_compared"), c.get("n_genes_pred"),
                       c.get("n_genes_truth"), c.get("genes_jaccard"), h.get("glucose_aerobic"),
                       h.get("glucose_anaerobic"), h.get("no_carbon_aerobic"), h.get("acetate_aerobic")]
                fh.write("\t".join(str(x) for x in row) + "\n")
    print(open(os.path.join(RESULTS, "gate_summary.tsv")).read())
    print("GATE PASSED" if pass_all else "GATE FAILED", rep["gate"])


def cohort(args):
    """Out-of-gate check: every organism Janaka rebuilt with 393/1 (guarantee_v3_results.json,
    remaining_v3_results.json) vs our 393/1 platform-rule emulation: reaction count, CI verdict,
    bio1 triple, CI flux. The rebuild n_reactions in those reports includes bio1_m0/bio2_m0."""
    rd = os.path.join(ROOT, "inputs", "janaka_reports")
    truth = {}
    for f in ("guarantee_v3_results.json", "remaining_v3_results.json"):
        for k, v in json.load(open(os.path.join(rd, f)))["results"].items():
            truth[k] = v
    rows = []
    for org, v in sorted(truth.items()):
        sp = os.path.join(RESULTS, org, f"{org}_summary.json")
        if not os.path.exists(sp):
            rows.append({"organism": org, "status": "not_run", "rebuild_ref": v.get("ref")})
            continue
        s = json.load(open(sp))
        b = s["builds"]["t393_platform"]
        got = {"n_reactions": b["n_reactions"], "ci": b["ci_present"], "aerobic": b["fba"]["aerobic"]["bio1"],
               "anaerobic": b["fba"]["anaerobic"]["bio1"], "nocarbon": b["fba"]["nocarbon"]["bio1"],
               "ci_flux": b["fba"]["aerobic"]["ci_flux"], "n_ci_genes": len(b["ci_genes"])}
        exp = {"n_reactions": v.get("n_reactions"), "ci": v.get("ci_present"), "aerobic": v.get("aerobic_bio1"),
               "anaerobic": v.get("anaerobic_bio1"), "nocarbon": v.get("nocarbon_bio1"), "ci_flux": v.get("ci_flux")}
        rows.append({"organism": org, "status": "run", "rebuild_ref": v.get("ref"), "rebuild_genome": v.get("genome"),
                     "expected": exp, "got": got,
                     "n_reactions_match": exp["n_reactions"] == got["n_reactions"],
                     "n_reactions_diff": (got["n_reactions"] - exp["n_reactions"]) if exp["n_reactions"] else None,
                     "ci_match": exp["ci"] == got["ci"],
                     "bio1_match": all(got[k] is not None and abs(got[k] - exp[k]) < 1e-6
                                       for k in ("aerobic", "anaerobic", "nocarbon")),
                     "n_query": s["blast"]["n_query"], "bbh": s["bbh"]})
    run = [r for r in rows if r["status"] == "run"]
    summ = {"n_rebuilds_in_reports": len(truth), "n_emulated": len(run),
            "n_reaction_count_exact": sum(r["n_reactions_match"] for r in run),
            "n_ci_verdict_match": sum(r["ci_match"] for r in run),
            "n_bio1_triple_match": sum(r["bio1_match"] for r in run),
            "not_run": [r["organism"] for r in rows if r["status"] != "run"]}
    json.dump({"generated": now(), "summary": summ, "rows": rows},
              open(os.path.join(RESULTS, "cohort393_report.json"), "w"), indent=1)
    with open(os.path.join(RESULTS, "cohort393_summary.tsv"), "w") as fh:
        cols = ["organism", "rebuild_ref", "n_rxn_rebuild", "n_rxn_emul", "diff", "CI_rebuild", "CI_emul",
                "n_CI_genes_emul", "aer_rebuild", "aer_emul", "ana_emul", "noC_emul", "CIflux_emul"]
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            if r["status"] != "run":
                fh.write(f"{r['organism']}\t{r['rebuild_ref']}\tnot_run\n")
                continue
            e, g = r["expected"], r["got"]
            fh.write("\t".join(str(x) for x in [r["organism"], r["rebuild_ref"], e["n_reactions"], g["n_reactions"],
                                                 r["n_reactions_diff"], e["ci"], g["ci"], g["n_ci_genes"], e["aerobic"],
                                                 g["aerobic"], g["anaerobic"], g["nocarbon"], g["ci_flux"]]) + "\n")
    print(open(os.path.join(RESULTS, "cohort393_summary.tsv")).read())
    print(json.dumps(summ, indent=1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    a = sp.add_parser("blast")
    a.add_argument("--query", required=True)
    a.add_argument("--label", required=True)
    a.add_argument("--engine", default="blast229", choices=["blast229", "blast217", "diamond"])
    a.add_argument("--threads", type=int, default=64)
    a.add_argument("--chunk", type=int, default=100)
    b = sp.add_parser("build")
    b.add_argument("--label", required=True)
    b.add_argument("--engine", default="blast229", choices=["blast229", "blast217", "diamond"])
    b.add_argument("--templates", default="281,393,258")
    b.add_argument("--rules", default="platform,janaka,strict")
    for name in ("gate", "cohort"):
        g = sp.add_parser(name)
        g.add_argument("--engine", default="blast229", choices=["blast229", "blast217", "diamond"])
    args = ap.parse_args()
    global RESULTS
    RESULTS = os.path.join(RESULTS_BASE, args.engine)
    {"blast": run_blast, "build": build, "gate": gate, "cohort": cohort}[args.cmd](args)


if __name__ == "__main__":
    main()
