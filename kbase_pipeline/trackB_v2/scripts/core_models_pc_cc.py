"""core_models_pc_cc: report the CFCMM 393/1 + CG 257/2 emulated builds of Phchr4_2 and Caecom1.

Runs on poplar after `scripts/run_targets.sh` (propagate.py blast+build, plus the replicate BLAST
in rep_targets/). Reads only our own files (inputs/ copies, work/, results/) and opens Janaka's
fungi_recon.sqlite read-only (mode=ro, immutable) for the KO of CG partner genes.

Outputs (results/trackB_v2/blast229/core_models/):
  core_models_summary.json             all reported numbers
  core_gpr_<Org>.tsv                   every template reaction x builds (status, GPR, pathway)
  gene_bbh_<Org>.tsv                   reaction / target gene / CG BBH partner / source genome / HSP
  ci_detail_<Org>.json                 Complex I genes, partners, alternative coverage, per build
  lost_by_pathway_<Org>.tsv            removed reactions grouped by category (first KEGG map, else rules)
  atp_matrix_<Org>.tsv                 run_atp_matrix rows (variants), glpk + gurobi
  bbh_replicate_<Org>.json             main vs replicate BLAST environment comparison
  etc_gpr_map_Phchr4_2.tsv             gene_map for biot_model_tools.graft_cfcmm_etc
Usage: BIOT_POPLAR=/scratch/afreiburger/biot_poplar python -I core_models_pc_cc.py [Org ...]
"""
import csv
import json
import os
import sqlite3
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import propagate as P  # noqa: E402

ENGINE = "blast229"
P.RESULTS = os.path.join(P.RESULTS_BASE, ENGINE)
OUT = os.path.join(P.RESULTS, "core_models")
ANN = os.path.join(P.ROOT, "inputs", "annotation")
REP_ROOT = os.path.join(P.ROOT, "rep_targets")
SQLITE = ("file:/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/derived/"
          "fungi_recon.sqlite?mode=ro&immutable=1")
BUILDS = ["t393_platform", "t393_janaka", "t393_strict", "t281_platform", "t258_platform", "t258_janaka"]
PRIMARY = "t393_platform"           # gate rule on the canonical template
RULE_B = "t258_janaka"              # Janaka's corrected prediction rule (pre-fix template + removal)
CI = "frxn13726_m0"
CIII = "frxn35348_m0"
AOX = "frxn16346_m0"
ETC_MAP = ["frxn13726_m0", "frxn35348_m0", "rxn35347_m0", "rxn08173_m0", "rxn09780_c0", "rxn09523_m0",
           "rxn09524_m0", "rxn09417_m0", "rxn09121_c0", "frxn16346_m0"]
ETC_ROLE = {
    "frxn13726_m0": "Complex I", "frxn35348_m0": "Complex III", "rxn35347_m0": "Complex IV",
    "rxn08173_m0": "F1Fo ATP synthase", "rxn09780_c0": "ADP/ATP carrier (H+-coupled)",
    "rxn09523_m0": "internal NADH dehydrogenase (NDI1)", "rxn09524_m0": "external NADH dehydrogenase (NDE)",
    "rxn09417_m0": "succinate dehydrogenase (Complex II)", "rxn09121_c0": "Pi transport c0<->m0",
    "frxn16346_m0": "alternative oxidase (AOX)"}
CI_KO = None  # filled from ci_family_purge_v3.json (canonical CI KO list)
AOX_KO = "K17893"
# KO sets used ONLY as a QC annotation of the emulated ETC GPRs (gpr_ko_supported column); they never
# change the emulated build. Derived from KOfam ko_list 2025-11-03 definitions: F-type ATPase subunits
# ("F-type H+(/Na+)-transporting ATPase subunit", K01549); "ubiquinol-cytochrome c reductase" core
# subunits K00410-K00420 (assembly factors excluded); "cytochrome c oxidase subunit" (assembly
# proteins excluded); "succinate dehydrogenase" subunits (assembly factors excluded); NDH-2
# "NADH:quinone reductase (non-electrogenic)"; ANT "adenine nucleotide translocator". Cytochrome c
# (K08738) is accepted for CIII/CIV because the curated CFCMM GPRs carry it. CI: Janaka's canonical
# CI KO list (ci_family_purge_v3.json) minus K03885 (NDH-2).
_r = lambda a, b: {f"K{i:05d}" for i in range(a, b + 1)}  # noqa: E731
ETC_SUPPORT_KO = {
    "frxn35348_m0": _r(410, 420) | {"K08738"},
    "rxn35347_m0": {"K02256", "K15408", "K27109", "K08738"} | _r(2261, 2277),
    "rxn08173_m0": {"K01549"} | _r(2108, 2115) | _r(2125, 2143),
    "rxn09417_m0": _r(233, 237) | _r(239, 242) | _r(244, 247) | {"K18859", "K18860", "K25801", "K25995", "K25996"},
    "rxn09523_m0": {"K03885", "K23948"}, "rxn09524_m0": {"K03885", "K23948"},
    "rxn09780_c0": {"K05863"},
}
TARGET_GENOMES = {"Phchr4_2": "Phanerochaete chrysosporium RP-78 v2.2 (JGI Phchr4_2)",
                  "Caecom1": "Caecomyces churrovis (JGI Caecom1)"}


def tsv_write(path, rows, cols):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")


def load_sources():
    src = {}
    with open(os.path.join(ANN, "CG_257_2_feature_sources.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            src[r["cg_id"]] = r
    return src


def load_pathways():
    d = json.load(open(os.path.join(ANN, "cfcmm_site_reactions.json")))
    out = {}
    for r in d:
        pw = r.get("pathways") or []
        kegg = [p for p in pw if " " in p]          # KEGG map names carry spaces; MetaCyc ids do not
        meta = [p for p in pw if " " not in p]
        out[r["id"]] = {"kegg": kegg, "meta": meta,
                        "metacyc_first": meta[0] if meta else "",
                        "all": pw, "name": r.get("name", "")}
    return out


# Fallback functional category for the 110/220 CFCMM reactions whose site-table pathway list is
# empty (our own rule set, applied in this order; reported in column category_source):
#   site_kegg  first KEGG map name of the site table (reactions.json)
#   rule_etc   the CFCMM respiratory chain / OXPHOS reactions
#   rule_fusel fusel-alcohol / acetate-ester (aroma) reactions of the CFCMM
#   rule_transport  reaction spans >1 compartment (incl. exchange-side transport)
#   site_metacyc    first MetaCyc class of the site table
#   rule_biomass / manual / unassigned
ETC_CAT = {"frxn13726_m0", "frxn35348_m0", "rxn35347_m0", "rxn08173_m0", "rxn09780_c0", "rxn09523_m0",
           "rxn09524_m0", "rxn09417_m0", "rxn09522_m0", "rxn09525_m0", "rxn00014_m0", "frxn16346_m0"}
FUSEL = {"rxn13215_c0", "rxn13216_c0", "rxn13217_c0", "rxn13222_m0", "rxn13223_c0", "rxn13224_m0", "rxn13225_c0",
         "rxn13367_c0", "rxn13368_c0", "rxn13369_c0", "rxn13370_c0", "rxn13371_c0", "rxn28352_m0", "rxn03956_c0"}
MANUAL = {"rxn05745_m0": "Propanoate metabolism (methylcitrate cycle; manual)",
          "rxn28987_c0": "Porphyrin metabolism (siroheme; manual)",
          "rxn13218_c0": "trans-aconitate methylation (manual)",
          "rxn30206_m0": "Lysine biosynthesis (homocitrate; manual)", "HACNHm_m0": "Lysine biosynthesis (manual)",
          "rxn30674_m0": "Citrate cycle (TCA cycle) (manual)", "rxn30674_c0": "Citrate cycle (TCA cycle) (manual)",
          "rxn00973_c0": "Citrate cycle (TCA cycle) (manual)", "rxn00973_m0": "Citrate cycle (TCA cycle) (manual)",
          "rxn01241_m0": "Citrate cycle (TCA cycle) (manual)", "rxn01243_m0": "Citrate cycle (TCA cycle) (manual)",
          "rxn30341_m0": "Citrate cycle (TCA cycle) (manual)",
          "rxn00545_c0": "Glycolysis / Gluconeogenesis (manual)", "rxn00558_c0": "Glycolysis / Gluconeogenesis (manual)",
          "rxn35242_c0": "Glycolysis / Gluconeogenesis (manual)", "rxn00604_c0": "Pentose phosphate pathway (manual)",
          "rxn34273_c0": "Pentose phosphate pathway (manual)"}


def reaction_compartments(tr):
    return sorted({(x.get("modelcompound_ref") or "").rsplit("_", 1)[-1] for x in tr.get("modelReactionReagents", [])})


def categorize(rid, tr, pwi):
    if pwi and pwi.get("kegg"):
        return pwi["kegg"][0], "site_kegg"
    if rid in ETC_CAT:
        return "Oxidative phosphorylation / respiratory chain", "rule_etc"
    if rid in FUSEL:
        return "Fusel alcohol / acetate ester metabolism", "rule_fusel"
    if rid in MANUAL:
        return MANUAL[rid], "manual"
    if rid.startswith("bio"):
        return "Biomass / ATP maintenance", "rule_biomass"
    if tr is not None and len(reaction_compartments(tr)) > 1:
        return "Transport", "rule_transport"
    if pwi and pwi.get("meta"):
        return "MetaCyc:" + pwi["meta"][0], "site_metacyc"
    return "(unassigned)", "unassigned"


def load_target_ko(label):
    ko = defaultdict(list)
    with open(os.path.join(ANN, f"gene_ko_{label}.tsv")) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] == "gene_id":
                continue
            ko[p[0]].append((int(p[3]), p[1], p[2]))
    return {g: [k for _, k, _ in sorted(v)] for g, v in ko.items()}, \
           {g: sorted(v)[0][2] for g, v in ko.items()}


class CGKO:
    """KO of CG features from fungi_recon.sqlite (read-only)."""

    def __init__(self, sources):
        self.c = sqlite3.connect(SQLITE, uri=True)
        self.src = sources
        self.cache = {}

    def get(self, cg):
        if cg in self.cache:
            return self.cache[cg]
        s = self.src.get(cg)
        kos, desc = set(), ""
        if s and s["method"] != "id_prefix":
            genomes = s["source_genome"].split(";")
            gene = s["source_gene"]
            for g in genomes:
                for gid in (gene, gene + "_gene"):
                    rows = self.c.execute("select source, ko, description from independent_annotations "
                                          "where genome_id=? and gene_id=?", (g, gid)).fetchall()
                    if rows:
                        for _, k, d in rows:
                            kos |= {x for x in (k or "").replace(",", ";").split(";") if x}
                        # longest description; ties broken by text (a set's order varies with the
                        # string hash seed, which python -I does not fix)
                        descs = sorted({(d or "")[:70] for _, _, d in rows if d}, key=lambda s: (len(s), s))
                        desc = descs[-1] if descs else ""
                        break
                if kos or desc:
                    break
        self.cache[cg] = (sorted(kos), desc)
        return self.cache[cg]


def best_hsp(hits_path):
    """(target, cg) -> best HSP (max bits) fields; target -> top hits list."""
    best, per_t = {}, defaultdict(list)
    with open(hits_path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            key = (p[0], p[1])
            b = float(p[11])
            if key not in best or b > best[key]["bits"]:
                best[key] = {"bits": b, "pident": float(p[2]), "alen": int(p[3]), "qstart": int(p[6]),
                             "qend": int(p[7]), "sstart": int(p[8]), "send": int(p[9]), "evalue": p[10]}
    for (t, c), h in best.items():
        per_t[t].append((h["bits"], c))
    for t in per_t:
        per_t[t].sort(key=lambda x: (-x[0], x[1]))
    return best, per_t


def template_features(r):
    return sorted({P.fid(fr) for p in r.get("modelReactionProteins", []) for s in p.get("modelReactionProteinSubunits", [])
                   for fr in s.get("feature_refs") or []})


def alt_coverage(tmpl_rxn, translate):
    """Per template alternative: gene-bearing subunits and how many receive >=1 target gene."""
    out = []
    for p in tmpl_rxn.get("modelReactionProteins", []):
        cx = (p.get("complex_ref") or "").split("/")[-1]
        nsub, nmap, roles_mapped = 0, 0, []
        for s in p.get("modelReactionProteinSubunits", []):
            refs = [P.fid(fr) for fr in s.get("feature_refs") or []]
            if not refs:
                continue
            nsub += 1
            tg = sorted({t for f in refs for t in translate.get(f, [])})
            if tg:
                nmap += 1
                roles_mapped.append({"role": s.get("role"), "targets": tg})
        out.append({"complex": cx, "n_gene_bearing_subunits": nsub, "n_mapped_subunits": nmap,
                    "complete": nsub > 0 and nmap == nsub, "mapped": roles_mapped})
    return out


def model_genes(md):
    return P.rxn_genes(md)


def run_matrix(md, label, aox_supported):
    """run_atp_matrix on the FBA-ready cobra model (Janaka's to_cobra + glucose transporter),
    variants as atp_harness/run_atp_tests.etc_variants; AOX = frxn16346_m0 stoichiometry of
    251530/107/1 (O2 + 2 Q6H2 -> 2 H2O + 2 Q6), made irreversible as in the harness."""
    import cobra
    sys.path.insert(0, os.path.join(P.ROOT, "code", "atp_harness_vendor"))
    import biot_model_tools as bmt
    rows_all = []
    for solver in ("glpk", "gurobi"):
        try:
            cobra.Configuration().solver = solver
            _, M = P.fba_triplet(md, solver=solver)
            M.solver = solver
        except Exception as e:  # pragma: no cover
            rows_all.append({"model": label, "solver": solver, "error": repr(e)})
            continue
        aox = cobra.Reaction(AOX, name="Alternative oxidase (ubiquinol-6), irreversible [251530/107/1]",
                             lower_bound=0, upper_bound=1000)
        aox.add_metabolites({M.metabolites.get_by_id(k): v for k, v in
                             {"cpd00007_m0": -1, "cpd15291_m0": -2, "cpd00001_m0": 2, "cpd15290_m0": 2}.items()})
        has_ci = CI in M.reactions
        has_ciii = CIII in M.reactions
        variants = {"as_built": {"kos": []}}
        if has_ci:
            variants["noCI"] = {"kos": [CI]}
        if has_ciii:
            variants["AOX_CIIIko"] = {"kos": [CIII], "add": [aox]}
            variants["noCI_AOX_CIIIko"] = {"kos": ([CI] if has_ci else []) + [CIII], "add": [aox]}
        variants["AOX_added"] = {"kos": [], "add": [aox]}
        rows, _ = bmt.run_atp_matrix(M, label=label, variants=variants)
        for r in rows:
            v = r["variant"]
            r = {k: r[k] for k in ("model", "variant", "condition", "aerobic", "ATP_per_carbon", "status", "flag",
                                   "C_in_minus_out")}
            r["solver"] = solver
            r["aox_basis"] = ("n/a" if "AOX" not in v else
                              ("KOfam K17893 gene present (not propagated: frxn16346_m0 absent from 393/1)"
                               if aox_supported else "HYPOTHETICAL: no AOX gene (no K17893)"))
            rows_all.append(r)
    return rows_all


def main():
    global CI_KO
    labels = sys.argv[1:] or ["Phchr4_2", "Caecom1"]
    os.makedirs(OUT, exist_ok=True)
    # Janaka's canonical CI KO list includes K03885, which KEGG defines as NDH-2 ("NADH:quinone
    # reductase (non-electrogenic)"), not a Complex I subunit; it is excluded here.
    CI_KO = set(json.load(open(os.path.join(P.VENDOR, "ci_family_purge_v3.json")))["canonical_ci_ko"]) - {"K03885"}
    sources = load_sources()
    pw = load_pathways()
    cgko = CGKO(sources)
    tmpl = {k: P.load_template(P.TEMPLATES[k]) for k in ("393", "281", "258")}
    T393 = {r["id"]: r for r in tmpl["393"]["modelreactions"]}
    T258 = {r["id"]: r for r in tmpl["258"]["modelreactions"]}
    summary = {"engine": ENGINE, "template_primary": "169876/393/1 (CFCMM_expanded_v1_CIcorrected_v3)",
               "cg": "169876/257/2", "n_template_reactions": len(T393), "organisms": {},
               "notes": {
                   "aox_in_template_393": AOX in T393,
                   "aox_in_template_258": AOX in T258,
                   "ci_ko_set": "ci_family_purge_v3.json canonical_ci_ko minus K03885 (NDH-2)",
                   "laccaria_cfx_features_in_cg": json.load(open(os.path.join(
                       ANN, "CG_257_2_feature_sources.summary.json")))["laccaria_in_cfx"],
                   "piromyces_cfx_features_in_cg": json.load(open(os.path.join(
                       ANN, "CG_257_2_feature_sources.summary.json")))["piromyces_in_cfx"],
               }}
    # source-genome composition of the template ETC GPRs (393/1)
    comp = {}
    for rid in ETC_MAP:
        if rid in T393:
            fs = template_features(T393[rid])
            c = defaultdict(int)
            for f in fs:
                c[sources[f]["source_genome"] if f in sources else "NOT_IN_CG"] += 1
            comp[rid] = {"n_features": len(fs), "by_source": dict(sorted(c.items(), key=lambda x: -x[1]))}
    summary["template393_etc_gpr_sources"] = comp
    combined_rows = []
    for label in labels:
        print(f"== {label}", flush=True)
        o = {"genome": TARGET_GENOMES.get(label, label)}
        mdir = os.path.join(P.WORK, "models", ENGINE, label)
        hits = os.path.join(P.WORK, "blast", ENGINE, label, f"{label}.{ENGINE}.tsv")
        translate, bstats, near = P.bbh_map(hits)
        best, per_t = best_hsp(hits)
        tseq = P.read_fasta(os.path.join(P.ROOT, "inputs", "targets", f"{label}.gene_N.faa"))
        cgseq = P.read_fasta(P.CG_FAA)
        tko, tdesc = load_target_ko(label)
        o["bbh"] = bstats
        o["blast_manifest"] = {k: v for k, v in json.load(open(hits + ".json")).items()
                               if k in ("engine_version", "n_query", "n_db", "n_hsp_lines", "n_query_with_hit",
                                        "hits_sha256", "started", "finished")}
        # target -> CG partners (reverse map)
        t2cg = defaultdict(set)
        for c, ts in translate.items():
            for t in ts:
                t2cg[t].add(c)
        # ---- replicate comparison
        rep_hits = os.path.join(REP_ROOT, "work", "trackB_v2", "blast", ENGINE, label, f"{label}.{ENGINE}.tsv")
        sensitive = set()
        if os.path.exists(rep_hits):
            tr2, st2, _ = P.bbh_map(rep_hits)
            pa = {(c, t) for c, ts in translate.items() for t in ts}
            pb = {(c, t) for c, ts in tr2.items() for t in ts}
            only_a, only_b = sorted(pa - pb), sorted(pb - pa)
            sensitive = {t for _, t in only_a + only_b}
            hl_a = sum(1 for _ in open(hits))
            hl_b = sum(1 for _ in open(rep_hits))
            o["replicate"] = {"rep_hits": rep_hits, "n_hsp_main": hl_a, "n_hsp_rep": hl_b,
                              "n_bbh_pairs_main": len(pa), "n_bbh_pairs_rep": len(pb),
                              "pairs_only_main": only_a, "pairs_only_rep": only_b,
                              "target_genes_affected": sorted(sensitive)}
        else:
            o["replicate"] = "missing"
        json.dump(o["replicate"], open(os.path.join(OUT, f"bbh_replicate_{label}.json"), "w"), indent=1)
        # ---- builds
        summ = json.load(open(os.path.join(P.RESULTS, label, f"{label}_summary.json")))
        models = {}
        for k in BUILDS:
            p = os.path.join(mdir, f"{label}_{k}.fbamodel.json")
            if os.path.exists(p):
                models[k] = json.load(open(p))
        RG = {k: model_genes(md) for k, md in models.items()}
        RX = {k: {r["id"]: r for r in md["modelreactions"]} for k, md in models.items()}
        o["builds"] = {}
        for k in models:
            b = summ["builds"][k]
            o["builds"][k] = {
                "template": b["template"], "rule": b["rule"], "n_reactions": b["n_reactions"],
                "n_gpr_reactions": b["n_gpr_reactions"], "n_geneless_kept": b["n_geneless_kept"],
                "n_genes": b["n_genes"], "ci_present": b["ci_present"], "ci_genes": b["ci_genes"],
                "n_removed": len(b["removed_gpr_reactions"] or []),
                "removed": b["removed_gpr_reactions"],
                "bio1_glpk": {c: b["fba"][c]["bio1"] for c in ("aerobic", "anaerobic", "nocarbon")},
                "bio1_gurobi": b["fba"].get("gurobi_bio1"),
                "ci_flux_aerobic": b["fba"]["aerobic"]["ci_flux"],
                "etc_fluxes_aerobic": b["fba"]["aerobic"]["fluxes"],
                "etc_fluxes_anaerobic": b["fba"]["anaerobic"]["fluxes"],
                "cobra_json": b["files"]["cobra_json"], "fbamodel_json": b["files"]["fbamodel_json"],
                "cobra_json_bytes": b["files"]["cobra_json_bytes"],
            }
            if k.endswith("janaka"):
                o["builds"][k]["janaka_changes"] = b.get("janaka_changes")
                o["builds"][k]["identical_to_platform_same_template"] = b.get(
                    "janaka_identical_to_platform_same_template")
        # ---- core GPR table
        rows = []
        for rid in sorted(T393):
            tr = T393[rid]
            tf = template_features(tr)
            pwi = pw.get(rid, {"kegg": [], "meta": [], "all": []})
            cat, csrc = categorize(rid, tr, pwi)
            row = {"organism": label, "reaction": rid, "name": tr.get("name", ""), "compartment": rid.rsplit("_", 1)[-1],
                   "category": cat, "category_source": csrc,
                   "site_kegg_maps": ";".join(pwi["kegg"]), "site_metacyc_first": (pwi["meta"] or [""])[0],
                   "template393_n_features": len(tf),
                   "template393_n_alternatives": len(tr.get("modelReactionProteins", []))}
            for k in BUILDS:
                if k not in RX:
                    continue
                if rid in RX[k]:
                    g = RG[k][rid]
                    row[f"{k}_status"] = "kept_gpr" if g else ("kept_geneless_template" if not (
                        template_features(T258[rid]) if k.startswith("t258") and rid in T258 else tf) else "kept_no_genes")
                    row[f"{k}_n_genes"] = len(g)
                else:
                    row[f"{k}_status"] = "removed_no_bbh" if tf else "removed"
                    row[f"{k}_n_genes"] = 0
            for k in (PRIMARY, RULE_B, "t393_strict"):
                row[f"{k}_gpr"] = P.gpr_string(RX[k][rid]) if k in RX and rid in RX[k] else ""
            # genes whose only BBH partners in this reaction's template GPR are CFX (HOG-expansion) features
            tfs = set(tf)
            cfx_only = [t for t in RG[PRIMARY].get(rid, []) if all(c.startswith("CFX") for c in t2cg[t] & tfs)]
            row[f"{PRIMARY}_n_genes_via_cfx_only"] = len(cfx_only)
            row["bbh_env_sensitive_genes"] = ",".join(sorted(set(RG[PRIMARY].get(rid, [])) & sensitive))
            rows.append(row)
        cols = ["organism", "reaction", "name", "compartment", "category", "category_source", "site_kegg_maps",
                "site_metacyc_first",
                "template393_n_features", "template393_n_alternatives"]
        for k in BUILDS:
            cols += [f"{k}_status", f"{k}_n_genes"]
        cols += [f"{PRIMARY}_n_genes_via_cfx_only", f"{PRIMARY}_gpr", f"{RULE_B}_gpr", "t393_strict_gpr",
                 "bbh_env_sensitive_genes"]
        tsv_write(os.path.join(OUT, f"core_gpr_{label}.tsv"), rows, cols)
        pairs = [(r["reaction"], r[f"{PRIMARY}_n_genes"], r[f"{PRIMARY}_n_genes_via_cfx_only"]) for r in rows
                 if r.get(f"{PRIMARY}_status") == "kept_gpr"]
        o["primary_gene_reaction_pairs"] = {"n_pairs": sum(p[1] for p in pairs),
                                            "n_pairs_cfx_only": sum(p[2] for p in pairs),
                                            "n_reactions_all_genes_cfx_only": sum(1 for p in pairs if p[1] and p[1] == p[2])}
        combined_rows += rows
        # ---- lost by pathway
        lost = {}
        lrows = []
        for k in (PRIMARY, RULE_B, "t393_strict"):
            if k not in RX:
                continue
            tdict = T258 if k.startswith("t258") else T393
            removed = sorted(set(tdict) - set(RX[k]))
            by = defaultdict(list)
            for rid in removed:
                by[categorize(rid, tdict.get(rid), pw.get(rid))[0]].append(rid)
            lost[k] = {"n_removed": len(removed), "by_category": dict(sorted(by.items(), key=lambda x: (-len(x[1]), x[0])))}
            for pwn, rl in lost[k]["by_category"].items():
                lrows.append({"build": k, "category": pwn, "n_lost": len(rl),
                              "reactions": ",".join(rl),
                              "names": " | ".join(T393.get(r, T258.get(r, {})).get("name", "") for r in rl)})
        o["lost_by_pathway"] = lost
        tsv_write(os.path.join(OUT, f"lost_by_pathway_{label}.tsv"), lrows,
                  ["build", "category", "n_lost", "reactions", "names"])
        # ---- gene-level BBH table (primary build)
        grows = []
        for rid in sorted(RX[PRIMARY]):
            tr = T393[rid]
            for p in tr.get("modelReactionProteins", []):
                cx = (p.get("complex_ref") or "").split("/")[-1]
                for s in p.get("modelReactionProteinSubunits", []):
                    for fr in s.get("feature_refs") or []:
                        c = P.fid(fr)
                        for t in translate.get(c, []):
                            h = best.get((t, c), {})
                            so = sources.get(c, {})
                            grows.append({"reaction": rid, "complex": cx, "role": s.get("role"), "target_gene": t,
                                          "target_ko": ";".join(tko.get(t, [])[:3]),
                                          "target_jgi_ko_def": tdesc.get(t, ""),
                                          "cg_partner": c, "source_genome": so.get("source_genome", "NOT_IN_CG"),
                                          "source_gene": so.get("source_gene", ""),
                                          "bits": h.get("bits"), "pident": h.get("pident"), "alen": h.get("alen"),
                                          "evalue": h.get("evalue"),
                                          "qcov": round((h["qend"] - h["qstart"] + 1) / len(tseq[t]), 3) if h else None,
                                          "scov": round((h["send"] - h["sstart"] + 1) / len(cgseq[c]), 3) if h else None,
                                          "env_sensitive": t in sensitive})
        # dedupe (same pair in several alternatives/roles)
        seen, gdedup = set(), []
        for r in grows:
            key = (r["reaction"], r["target_gene"], r["cg_partner"], r["role"])
            if key not in seen:
                seen.add(key)
                gdedup.append(r)
        tsv_write(os.path.join(OUT, f"gene_bbh_{label}.tsv"), gdedup,
                  ["reaction", "complex", "role", "target_gene", "target_ko", "target_jgi_ko_def", "cg_partner",
                   "source_genome", "source_gene", "bits", "pident", "alen", "qcov", "scov", "evalue",
                   "env_sensitive"])
        # source-genome tally of BBH partners in the primary build
        src_tally = defaultdict(int)
        for r in {(r["target_gene"], r["cg_partner"]): r for r in gdedup}.values():
            src_tally[r["source_genome"]] += 1
        o["primary_bbh_partner_sources"] = dict(sorted(src_tally.items(), key=lambda x: -x[1]))
        # ---- Complex I detail
        ci = {}
        for k, tdict in (("t393_platform", T393), ("t393_strict", T393), ("t281_platform",
                         {r["id"]: r for r in tmpl["281"]["modelreactions"]}), ("t258_platform", T258),
                         ("t258_janaka", T258)):
            if k not in RX:
                continue
            genes = RG[k].get(CI, [])
            gd = []
            for t in genes:
                partners = []
                for c in sorted(t2cg[t]):
                    if c not in set(template_features(tdict[CI])):
                        continue
                    h = best.get((t, c), {})
                    kos, desc = cgko.get(c)
                    so = sources.get(c, {})
                    partners.append({"cg": c, "source_genome": so.get("source_genome"), "source_gene": so.get("source_gene"),
                                     "cg_kos": kos, "cg_desc": desc, "cg_has_ci_ko": bool(set(kos) & CI_KO),
                                     "bits": h.get("bits"), "pident": h.get("pident"), "alen": h.get("alen"),
                                     "evalue": h.get("evalue"),
                                     "qcov": round((h["qend"] - h["qstart"] + 1) / len(tseq[t]), 3) if h else None,
                                     "scov": round((h["send"] - h["sstart"] + 1) / len(cgseq[c]), 3) if h else None})
                gd.append({"target_gene": t, "target_kos": tko.get(t, []), "target_jgi_desc": tdesc.get(t, ""),
                           "target_has_ci_ko": bool(set(tko.get(t, [])) & CI_KO), "env_sensitive": t in sensitive,
                           "partners_in_ci_gpr": partners})
            cov = alt_coverage(tdict[CI], translate) if CI in tdict else []
            ci[k] = {"ci_present": CI in RX[k], "n_genes": len(genes), "genes": gd,
                     "n_alternatives_template": len(cov),
                     "n_alternatives_with_any_mapped": sum(1 for a in cov if a["n_mapped_subunits"] > 0),
                     "n_alternatives_complete": sum(1 for a in cov if a["complete"]),
                     "alternatives": [{kk: a[kk] for kk in ("complex", "n_gene_bearing_subunits", "n_mapped_subunits",
                                                            "complete")} for a in cov]}
        # NuoF/E-like probes (named in the task for Caecom1) and every target gene with a CI KO
        probes = {"Caecom1": ["gene_15205", "gene_7306"]}.get(label, [])
        ci_ko_genes = sorted(g for g, ks in tko.items() if set(ks) & CI_KO)
        ci_all_ko_targets = []
        ci_feats = set(template_features(T393[CI]))
        ci_feats_258 = set(template_features(T258[CI]))
        for t in sorted(set(probes) | set(ci_ko_genes)):
            top = per_t.get(t, [])[:5]
            ci_all_ko_targets.append({
                "target_gene": t, "target_kos": tko.get(t, []), "target_jgi_desc": tdesc.get(t, ""),
                "probe": t in probes, "n_cg_hits": len(per_t.get(t, [])),
                "bbh_partners": sorted(t2cg.get(t, [])),
                "bbh_partners_in_ci_gpr_393": sorted(set(t2cg.get(t, [])) & ci_feats),
                "bbh_partners_in_ci_gpr_258": sorted(set(t2cg.get(t, [])) & ci_feats_258),
                "top_hits": [{"cg": c, "bits": b, "source_genome": sources.get(c, {}).get("source_genome"),
                              "cg_kos": cgko.get(c)[0], "in_ci_gpr_393": c in ci_feats,
                              "pident": best[(t, c)]["pident"], "alen": best[(t, c)]["alen"],
                              "evalue": best[(t, c)]["evalue"],
                              "reverse_best_target": max(((best[(tt, c)]["bits"], tt) for tt in tseq if (tt, c) in best),
                                                         default=(None, None))[1]}
                             for b, c in top]})
        ci["target_genes_with_ci_ko_or_probe"] = ci_all_ko_targets
        o["ci_summary"] = {k: {kk: v[kk] for kk in ("ci_present", "n_genes", "n_alternatives_with_any_mapped",
                                                     "n_alternatives_complete")} | {"genes": [g["target_gene"] for g in v["genes"]]}
                           for k, v in ci.items() if k != "target_genes_with_ci_ko_or_probe"}
        o["n_target_genes_with_ci_ko"] = len(ci_ko_genes)
        json.dump(ci, open(os.path.join(OUT, f"ci_detail_{label}.json"), "w"), indent=1)
        # ---- AOX
        aox_genes = sorted(g for g, ks in tko.items() if AOX_KO in ks)
        o["aox"] = {"in_template_393": AOX in T393, "propagated": False,
                    "kofam_K17893_genes": aox_genes,
                    "kofam_desc": {g: tdesc.get(g, "") for g in aox_genes},
                    "note": "frxn16346_m0 is not in 169876/393/1 (nor 281/1, 258/2); its only CFCMM source "
                            "251530/107/1 has an empty GPR, so the emulator cannot propagate AOX. Status from "
                            "our KOfam 2025-11-03 annotation (K17893)."}
        # ---- ATP matrices
        mrows = []
        for k in (PRIMARY, RULE_B):
            if k in models:
                mrows += [dict(r, build=k) for r in run_matrix(models[k], f"{label}_{k}", bool(aox_genes))]
        hyp = label == "Caecom1"
        for r in mrows:
            r["hypothetical"] = ("HYPOTHETICAL (O2 allowed; obligate anaerobe)" if hyp and r.get("aerobic") else "")
        tsv_write(os.path.join(OUT, f"atp_matrix_{label}.tsv"), mrows,
                  ["build", "solver", "model", "variant", "condition", "aerobic", "ATP_per_carbon", "status", "flag",
                   "C_in_minus_out", "aox_basis", "hypothetical"])
        o["atp_matrix"] = {f"{r['build']}|{r['solver']}|{r['variant']}|{r['condition']}": r.get("ATP_per_carbon")
                           for r in mrows if "error" not in r}
        # ---- ETC map (gene_map for graft_cfcmm_etc)
        erows = []
        for rid in ETC_MAP:
            if rid == AOX:
                g = " or ".join(aox_genes)
                erows.append({"reaction": rid, "gpr": g, "source": "KOfam_K17893" if g else "none",
                              "n_genes": len(aox_genes), "genes": ",".join(aox_genes), "gpr_ko_supported": g,
                              "n_genes_ko_supported": len(aox_genes), "genes_without_subunit_ko": "",
                              "role": ETC_ROLE[rid],
                              "status_t393_platform": "not_in_template",
                              "note": "not propagated (absent from 393/1; 251530/107/1 GPR empty). NB graft_cfcmm_etc"
                                      "(add_aox=True) does not read gene_map for AOX; set the GPR after grafting."})
                continue
            tf = template_features(T393[rid]) if rid in T393 else []
            if rid in RX[PRIMARY]:
                g = RG[PRIMARY][rid]
                st = "kept_gpr" if g else "kept_geneless_template"
                gpr = P.gpr_string(RX[PRIMARY][rid])
            else:
                g, st, gpr = [], "removed_no_bbh", ""
            note = ""
            if rid in (CI, CIII, "rxn35347_m0", "rxn08173_m0", "rxn09417_m0") and g:
                cov = alt_coverage(T393[rid], translate)
                note = (f"platform rule (single-subunit sufficiency): {sum(1 for a in cov if a['n_mapped_subunits'])}"
                        f"/{len(cov)} template alternatives have >=1 mapped subunit, "
                        f"{sum(1 for a in cov if a['complete'])} complete; a gene list is not a complete complex")
            if not tf:
                note = "geneless in the CFCMM template (kept by keep_nogene_rxn=1)"
            es = sorted(set(g) & sensitive)
            if es:
                note += f"; BLAST-environment-sensitive genes: {','.join(es)}"
            sup = (CI_KO if rid == CI else ETC_SUPPORT_KO.get(rid))
            gsup, gko_s, gnot = "", [], []
            if sup is not None and g:
                gko_s = sorted(x for x in g if set(tko.get(x, [])) & sup)
                gnot = [f"{x}[{'/'.join(tko.get(x, [])[:2]) or 'noKO'}]" for x in g if x not in gko_s]
                r2 = json.loads(json.dumps(RX[PRIMARY][rid]))
                for pp in r2.get("modelReactionProteins", []):
                    for ss in pp.get("modelReactionProteinSubunits", []):
                        ss["feature_refs"] = [fr for fr in ss.get("feature_refs") or [] if P.fid(fr) in set(gko_s)]
                gsup = P.gpr_string(r2)
            erows.append({"reaction": rid, "gpr": gpr, "source": "trackB_v2 BBH 393/1 platform rule" if gpr else
                          ("template geneless" if not tf else "none"), "n_genes": len(g), "genes": ",".join(g),
                          "gpr_ko_supported": gsup, "n_genes_ko_supported": len(gko_s),
                          "genes_without_subunit_ko": ",".join(gnot),
                          "role": ETC_ROLE[rid], "status_t393_platform": st, "note": note})
        tsv_write(os.path.join(OUT, f"etc_gpr_map_{label}.tsv"), erows,
                  ["reaction", "gpr", "source", "n_genes", "genes", "gpr_ko_supported", "n_genes_ko_supported",
                   "genes_without_subunit_ko", "role", "status_t393_platform", "note"])
        o["etc_map"] = {r["reaction"]: {"status": r["status_t393_platform"], "n_genes": r["n_genes"],
                                        "n_genes_ko_supported": r.get("n_genes_ko_supported"),
                                        "gpr_ko_supported": r.get("gpr_ko_supported"),
                                        "source": r["source"]} for r in erows}
        summary["organisms"][label] = o
    tsv_write(os.path.join(OUT, "core_gpr_Phchr4_2_Caecom1.tsv"), combined_rows, cols)
    json.dump(summary, open(os.path.join(OUT, "core_models_summary.json"), "w"), indent=1, default=str)
    print(json.dumps({l: {k: summary["organisms"][l]["builds"][k]["n_reactions"] for k in summary["organisms"][l]["builds"]}
                      for l in summary["organisms"]}, indent=1))


if __name__ == "__main__":
    main()
