"""Connect the malt-extract medium to the model (task 2).

audit_routes(model, media)                -> one row per medium compound: EX present, e0 species,
                                             direct uptake transporter(s) (direction-feasible),
                                             indirect route via an e0 reaction, classification
ensure_exchanges(model, media)            -> adds e0 species + EX_ for medium compounds lacking them
add_evidence_transporters(model, rows)    -> adds a transport reaction ONLY when the genome has
                                             gene evidence for a transporter family with that
                                             substrate (KBase DomainAnnotation Pfam/COG hits on
                                             gene_N, corroborated by the JGI product name) AND a
                                             mechanistically matching reaction exists in the Fungi
                                             template 12998/5/7 or the ModelSEED DB. Everything
                                             else is returned as a gapfill candidate.

The family -> substrate map below is background knowledge (flagged in every row); the reaction
stoichiometry is validated against the cited template / ModelSEED DB entry at run time.
"""
import gzip
import json
import os
from collections import defaultdict

import pandas as pd
from cobra import Metabolite, Reaction

from common import (DOMAIN_JSON, TEMPLATE_CACHE, base_id, db_formula_charge, msdb_compounds,
                    msdb_reactions)

INTRACELLULAR = ("c0", "m0", "x0", "r0", "v0", "g0", "n0")
# integration round (2026-11-13): BIOT_TPM_ANNO overrides the JGI-name table path (needed on poplar, where the
# default absolute /home path does not exist and _jgi_names() would silently return {})
TPM_ANNO = os.environ.get("BIOT_TPM_ANNO") or \
    "/home/freiburger/Documents/biot_business/P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv"
# integration round: BIOT_DOMAIN_SOURCE=full reads Pfam (all GA domains, not only KBase's single best Pfam per gene) and
# COG from full_annotation/pfam_kofam/results (all 12,256 JGI genes); default 'kbase' = DomainAnnotation 255060/27/1
DOMAIN_SOURCE = os.environ.get("BIOT_DOMAIN_SOURCE", "kbase")
FULL_ANNOT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                              "full_annotation", "pfam_kofam", "results")

# compound -> transporter family evidence and matching reaction
# stoich keys: (cpd, compartment) ; source: 'template' (12998/5/7 id with _c) or 'msdb'
EVIDENCE_MAP = {
    "cpd00030": dict(family="Nramp (SMF1/2-like) Mn2+/H+ symporter", domains=["PF01566", "COG1914"],
                     rxn="rxn05618", source="template", bounds=(0, 1000),
                     stoich={("cpd00030", "e0"): -1, ("cpd00067", "e0"): -1, ("cpd00030", "c0"): 1, ("cpd00067", "c0"): 1}),
    "cpd10515": dict(family="Nramp Fe2+/H+ symporter (Nramp also carries Fe2+)", domains=["PF01566", "COG1914"],
                     rxn="rxn08473", source="msdb", bounds=(0, 1000),
                     stoich={("cpd10515", "e0"): -1, ("cpd00067", "e0"): -1, ("cpd10515", "c0"): 1, ("cpd00067", "c0"): 1}),
    "cpd00034": dict(family="ZIP (ZRT1/2-like) Zn2+ uniporter", domains=["PF02535", "COG0428"],
                     rxn="rxn09390", source="msdb", bounds=(-1000, 1000),
                     stoich={("cpd00034", "c0"): -1, ("cpd00034", "e0"): 1}),
    "cpd10516": dict(family="FTR1 high-affinity iron permease (Fe3+; with FET3 ferroxidase)", domains=["PF03239", "COG0672"],
                     rxn="rxn05292", source="template", bounds=(0, 1000),
                     stoich={("cpd10516", "e0"): -1, ("cpd10516", "c0"): 1}),
    "cpd00254": dict(family="CorA (ALR1/2-like) Mg2+ channel; MRS2 (mitochondrial) is the same family",
                     domains=["PF01544", "COG0598"], rxn="rxn05616", source="template", bounds=(-1000, 1000),
                     stoich={("cpd00254", "c0"): -1, ("cpd00254", "e0"): 1}),
    "cpd00149": dict(family="CorA (ALR1-like) Mg2+/Co2+ channel", domains=["PF01544", "COG0598"],
                     rxn="rxn10474", source="template", bounds=(-1000, 1000),
                     stoich={("cpd00149", "c0"): -1, ("cpd00149", "e0"): 1}),
    "cpd00058": dict(family="Ctr high-affinity copper transporter (Ctr carries Cu+ after FRE reduction; "
                            "ModelSEED species is Cu2+)", domains=["PF04145"],
                     rxn="rxn05212", source="template", bounds=(0, 1000),
                     stoich={("cpd00058", "e0"): -1, ("cpd00058", "c0"): 1}),
    "cpd00305": dict(family="NCS1 purine-cytosine permease family (THI7/NRT1-like); genes restricted to JGI "
                            "names mentioning thiamine", domains=["PF02133", "COG1457"], name_filter="thiamin",
                     rxn="rxn09657", source="template", bounds=(0, 1000),
                     stoich={("cpd00305", "e0"): -1, ("cpd00067", "e0"): -1, ("cpd00305", "c0"): 1, ("cpd00067", "c0"): 1}),
    # acetate is NOT a malt-extract compound; added because it is the deacetylation product
    "cpd00029": dict(family="Gpr1/Fun34/YaaH (ATO/ADY2-like) acetate transporter family; the family also "
                            "includes ammonium exporters", domains=["PF01184", "COG1584"],
                     rxn="rxn05488", source="template", bounds=(-1000, 1000), not_in_medium=True,
                     stoich={("cpd00029", "e0"): -1, ("cpd00067", "e0"): -1, ("cpd00029", "c0"): 1, ("cpd00067", "c0"): 1}),
}
# medium compounds with no specific evidence (checked) -> gapfill candidates; notes for the report
WEAK_OR_NONE = {
    "cpd00063": "Ca2+: only 2 genes with the generic ion-channel domain PF00520 (cannot separate Cch1 from K+/Na+ channels)",
    "cpd11574": "molybdate: no MOT1/MOT2-type transporter family hit; not a bio1 precursor",
    "cpd00971": "Na+: no specific uptake evidence checked; not a bio1 precursor",
    "cpd00263": "pyridoxol: NCS1 family (TPN1-like) present but substrate cannot be resolved from the family",
    "cpd00104": "biotin: VHT1 is an MFS (PF07690, >100 genes) - not specific",
    "cpd00098": "choline: gene_1576 'plasma-membrane choline transporter domain' (CTL/PNS1 family, function unclear)",
}


def _domain_hits_full(org="Phchr4_2"):
    """{accession: {gene: best bitscore}} from the full-proteome Pfam 35 GA scan (dom_score) and rpsblast COG
    (bitscore) of full_annotation/pfam_kofam (every JGI gene, every domain)."""
    hits = defaultdict(dict)
    for fn, acc_col, sc_col in ((f"pfam_domains_{org}.tsv.gz", "pfam_acc", "dom_score"),
                                (f"cog_hits_{org}.tsv.gz", "cog", "bitscore")):
        with gzip.open(os.path.join(FULL_ANNOT_DIR, fn), "rt") as fh:
            rows = [ln for ln in fh if not ln.startswith("#")]
        hdr = rows[0].rstrip("\n").split("\t")
        ia, isc, ig = hdr.index(acc_col), hdr.index(sc_col), hdr.index("gene_id")
        for ln in rows[1:]:
            f = ln.rstrip("\n").split("\t")
            a, g, v = f[ia], f[ig], float(f[isc])
            if v > hits[a].get(g, float("-inf")):
                hits[a][g] = v
    return hits


def _domain_hits():
    if DOMAIN_SOURCE == "full":
        return _domain_hits_full()
    d = json.load(open(DOMAIN_JSON))
    hits = defaultdict(dict)
    for _c, feats in d["data"].items():
        for f in feats:
            for k, v in f[4].items():
                acc = k.split(".")[0]
                hits[acc][f[0]] = max(x[3] for x in v)
    return hits


def _jgi_names():
    try:
        t = pd.read_csv(TPM_ANNO, usecols=["GeneID", "Name"])
        return dict(zip(t.GeneID, t.Name.astype(str)))
    except Exception:  # pragma: no cover
        return {}


def _template_rxn(rid):
    d = json.load(open(TEMPLATE_CACHE))["data"]
    for r in d["reactions"]:
        if r["id"] == f"{rid}_c":
            st = {}
            for x in r["templateReactionReagents"]:
                cc = x["templatecompcompound_ref"].split("/")[-1]
                cpd, cmp = cc.rsplit("_", 1)
                st[(cpd, "e0" if cmp == "e" else cmp + "0")] = x["coefficient"]
            return st, r["name"], r["direction"], r["type"]
    return None, None, None, None


def _msdb_rxn(rid):
    r = msdb_reactions().get(rid)
    if not r:
        return None, None, None, None
    st = {}
    for part in r["stoichiometry"].split(";"):
        coef, cpd, cmp = part.split(":")[:3]
        st[(cpd, "e0" if cmp == "1" else "c0")] = float(coef)
    return st, r["name"], r["reversibility"], "msdb"


def _same(st_a, st_b):
    if st_a is None or st_b is None:
        return False
    a = {k: float(v) for k, v in st_a.items()}
    b = {k: float(v) for k, v in st_b.items()}
    neg = {k: -v for k, v in b.items()}
    return a == b or a == neg


def _uptake_ok(rxn, met_e):
    c = rxn.metabolites[met_e]
    return (c < 0 and rxn.upper_bound > 0) or (c > 0 and rxn.lower_bound < 0)


def direct_transporters(model, cpd):
    mid = f"{cpd}_e0"
    if mid not in model.metabolites:
        return []
    me = model.metabolites.get_by_id(mid)
    out = []
    for r in sorted(me.reactions, key=lambda x: x.id):   # round 2: stable order
        if r.boundary:
            continue
        ins = [m for m in r.metabolites if m.compartment in INTRACELLULAR and base_id(m.id) == cpd]
        if ins and r.metabolites[me] * r.metabolites[ins[0]] < 0:
            out.append({"reaction": r.id, "uptake_feasible": _uptake_ok(r, me), "gpr": r.gene_reaction_rule,
                        "bounds": r.bounds})
    return out


def audit_routes(model, media):
    rows = []
    for cpd, v in media.items():
        mid = f"{cpd}_e0"
        has_e0 = mid in model.metabolites
        ex = model.reactions.get_by_id(f"EX_{cpd}_e0") if f"EX_{cpd}_e0" in model.reactions else None
        dt = direct_transporters(model, cpd)
        up = [t for t in dt if t["uptake_feasible"]]
        indirect = []
        if has_e0 and not up:
            me = model.metabolites.get_by_id(mid)
            for r in sorted(me.reactions, key=lambda x: x.id):   # round 2: stable order
                if r.boundary or not all(m.compartment == "e0" for m in r.metabolites) or not _uptake_ok(r, me):
                    continue
                prods = [m for m, c in r.metabolites.items() if (c > 0) == (r.metabolites[me] < 0)
                         and base_id(m.id) not in ("cpd00001", "cpd00067")]
                for p in prods:
                    if p.id.startswith("cpd") and any(t["uptake_feasible"] for t in direct_transporters(model, base_id(p.id))):
                        indirect.append(f"{r.id}->{p.id}")
        if not has_e0:
            cls = "no_e0_species"
        elif up and any(t["gpr"] for t in up):
            cls = "direct_uptake_gene_linked"
        elif up:
            cls = "direct_uptake_geneless"
        elif indirect:
            cls = "indirect_via_e0_reaction"
        else:
            cls = "no_uptake_route"
        rows.append({"cpd": cpd, "name": v.get("name", ""), "medium_uptake_cap": -v["ex_lb"],
                     "has_e0": has_e0, "has_EX": ex is not None,
                     "uptake_transporters": ";".join(f"{t['reaction']}[{'G' if t['gpr'] else '-'}]" for t in up),
                     "other_transport_not_uptake": ";".join(t["reaction"] for t in dt if not t["uptake_feasible"]),
                     "indirect_e0_routes": ";".join(indirect[:6]), "class": cls})
    return rows


def ensure_exchanges(model, media):
    added = []
    for cpd in media:
        mid = f"{cpd}_e0"
        if mid not in model.metabolites:
            f, q = db_formula_charge(cpd)
            m = Metabolite(mid, formula=f, charge=q, compartment="e0",
                           name=msdb_compounds().get(cpd, {}).get("name", cpd))
            m.notes["added_by"] = "media_connect.ensure_exchanges"
            model.add_metabolites([m])
        rid = f"EX_{cpd}_e0"
        if rid not in model.reactions:
            r = Reaction(rid, name=f"Exchange for {cpd}", lower_bound=0, upper_bound=1000)
            r.add_metabolites({model.metabolites.get_by_id(mid): -1})
            r.notes["added_by"] = "media_connect.ensure_exchanges"
            model.add_reactions([r])
            added.append(rid)
    return added


def add_evidence_transporters(model, audit_rows, include_acetate=True):
    """Returns (added_rows, candidate_rows)."""
    hits, names = _domain_hits(), _jgi_names()
    need = {r["cpd"]: r for r in audit_rows if r["class"] in ("no_e0_species", "no_uptake_route")}
    if include_acetate and not any(t["uptake_feasible"] for t in direct_transporters(model, "cpd00029")):
        need["cpd00029"] = {"cpd": "cpd00029", "name": "Acetate", "class": "not_in_medium(deacetylation product)"}
    added, cands = [], []
    for cpd, row in need.items():
        ev = EVIDENCE_MAP.get(cpd)
        base = {"cpd": cpd, "name": row.get("name", ""), "audit_class": row["class"]}
        if ev is None:
            reason = WEAK_OR_NONE.get(cpd, "no transporter family evidence checked for this compound")
            if row["class"] == "no_e0_species" and cpd in ("cpd15495", "cpd01329"):
                reason = "handled by extracellular hydrolysis (extracellular.py)"
            cands.append({**base, "decision": "gapfill_candidate", "reason": reason})
            continue
        genes = {}
        for dom in ev["domains"]:
            for g, s in hits.get(dom, {}).items():
                genes.setdefault(g, []).append(f"{dom}:{s:g}")
        if ev.get("name_filter"):
            genes = {g: v for g, v in genes.items() if ev["name_filter"] in names.get(g, "").lower()}
        if ev["source"] == "template":
            src_st, src_name, src_dir, src_type = _template_rxn(ev["rxn"])
        else:
            src_st, src_name, src_dir, src_type = _msdb_rxn(ev["rxn"])
        match = _same(src_st, ev["stoich"])
        info = {**base, "family_evidence": ev["family"], "domains_searched": ";".join(ev["domains"]),
                "genes": ";".join(sorted(genes)), "gene_hits": " | ".join(f"{g}({','.join(v)}) {names.get(g, '')[:60]}"
                                                                         for g, v in sorted(genes.items())),
                "source_reaction": f"{ev['source']}:{ev['rxn']}", "source_name": src_name,
                "source_direction": src_dir, "source_type": src_type, "stoich_matches_source": match,
                "genes_already_in_model": ";".join(g for g in sorted(genes) if g in model.genes),
                "map_status": "family->substrate map is background knowledge (unverified)"}
        if not genes or not match:
            cands.append({**info, "decision": "gapfill_candidate",
                          "reason": "no gene evidence" if not genes else "source stoichiometry mismatch"})
            continue
        rid = f"{ev['rxn']}_c0"
        if rid in model.reactions:
            rid = f"{ev['rxn']}_EVID_c0"
        st = {}
        for (c, cmp), coef in ev["stoich"].items():
            mid = f"{c}_{cmp}"
            if mid not in model.metabolites:
                f, q = db_formula_charge(c)
                model.add_metabolites([Metabolite(mid, formula=f, charge=q, compartment=cmp,
                                                  name=msdb_compounds().get(c, {}).get("name", c))])
            st[model.metabolites.get_by_id(mid)] = coef
        r = Reaction(rid, name=f"{src_name} [{ev['family'][:60]}]", lower_bound=ev["bounds"][0],
                     upper_bound=ev["bounds"][1])
        r.add_metabolites(st)
        model.add_reactions([r])
        r.gene_reaction_rule = " or ".join(sorted(genes, key=lambda g: int(g.split("_")[-1])))
        r.notes.update({"added_by": "media_connect.add_evidence_transporters", "evidence": ev["family"],
                        "evidence_domains": ";".join(ev["domains"]), "source_reaction": f"{ev['source']}:{ev['rxn']}"})
        added.append({**info, "decision": "added", "reaction": rid, "bounds": str(r.bounds),
                      "equation": r.build_reaction_string()})
    return added, cands
