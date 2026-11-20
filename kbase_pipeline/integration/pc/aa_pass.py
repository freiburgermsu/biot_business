"""v2 amino-acid pass (A1) for the Phchr4_2 chain (pc_full.py s4, after the V1 vitamin additions). READ-ONLY inputs.

Same method as the F4 vitamin pass (evidence.py module_reaction_support), applied to the amino-acid KEGG modules of
inputs/kegg_modules_aa_2026-11-20.tsv / inputs/kegg_module_reactions_aa_2026-11-20.tsv (make_kegg_aa_table.py):
  steps()           one row per module REACTION line (KEGG RN ids, main substrates -> products = the biosynthetic
                    direction), with the module KOs of that RN (ORTHOLOGY lines) and the assigned KOfam genes
  step_table(m)     per step: ModelSEED reactions (DB KEGG aliases), Fungi-template presence, presence in the model,
                    open in the biosynthetic direction or not, genes of the step's KOs anywhere in the model GPRs
  candidates(m)     ADD decisions for steps that are absent from the model: ADD_gene_supported (a module-KO gene is
                    assigned and the template has the reaction), ADD_spontaneous (KEGG REACTION line without any KO:
                    non-enzymatic step, gene-less, flagged), missing_no_gene (left to gapfill, gene-less, flagged)
  denovo(m, md)     max de novo production of every target with ALL amino-acid uptakes closed (bio1 off)
Nothing here touches KBase."""
import collections
import csv
import os
import re

import evidence as ev

HERE = os.path.dirname(os.path.abspath(__file__))
AA_TSV = os.path.join(HERE, "inputs", "kegg_modules_aa_2026-11-20.tsv")
AA_RX_TSV = os.path.join(HERE, "inputs", "kegg_module_reactions_aa_2026-11-20.tsv")
# route group -> (target ModelSEED compound, name); chorismate is the shared aromatic precursor
TARGETS = collections.OrderedDict([
    ("aa_Pro", ("cpd00129", "L-proline")), ("aa_Lys", ("cpd00039", "L-lysine")), ("aa_Ile", ("cpd00322", "L-isoleucine")),
    ("aa_chorismate", ("cpd00216", "chorismate")), ("aa_Phe", ("cpd00066", "L-phenylalanine")),
    ("aa_Tyr", ("cpd00069", "L-tyrosine")), ("aa_Trp", ("cpd00065", "L-tryptophan")), ("aa_Arg", ("cpd00051", "L-arginine")),
    ("aa_His", ("cpd00119", "L-histidine")), ("aa_Glu", ("cpd00023", "L-glutamate")), ("aa_Met", ("cpd00060", "L-methionine")),
    ("NAD_from_Trp", ("cpd00003", "NAD (niacin uptake closed)"))])
# the 20 proteinogenic amino acids (+ cystine, GSH, ornithine/citrulline, peptides of the medium are not present)
AA20 = ["cpd00035", "cpd00051", "cpd00132", "cpd00041", "cpd00084", "cpd00053", "cpd00023", "cpd00033", "cpd00119",
        "cpd00322", "cpd00107", "cpd00039", "cpd00060", "cpd00066", "cpd00129", "cpd00054", "cpd00161", "cpd00065",
        "cpd00069", "cpd00156"]
AA_RELATED = ["cpd00381", "cpd00042", "cpd00064", "cpd00274", "cpd00218"]   # cystine, GSH, ornithine, citrulline,
# niacin: closed together with the 20 amino acids in the prototrophy tests


def _read(path):
    with open(path) as fh:
        return list(csv.DictReader([l for l in fh if not l.startswith("#")], delimiter="\t"))


def kegg_cpd_index(msdb_cpds):
    """{KEGG C id: [ModelSEED cpd ids]} from the DB compound aliases ('KEGG: C00025; C01234')."""
    idx = collections.defaultdict(list)
    for cid, row in sorted(msdb_cpds.items()):
        for part in (row.get("aliases", "") or "").split("|"):
            if part.startswith("KEGG:"):
                for k in re.findall(r"C\d{5}", part):
                    idx[k].append(cid)
    return idx


def steps():
    """One row per module REACTION line with the KOs of its RN ids (ORTHOLOGY lines of the same module)."""
    orth = _read(AA_TSV)
    out = []
    for r in _read(AA_RX_TSV):
        rns = r["rn"].split()
        kos, ecs, defs = set(), set(), set()
        for o in orth:
            if o["module"] == r["module"] and set(o["rn"].split()) & set(rns):
                kos.add(o["ko"])
                ecs.update(o["ec"].split())
                defs.add(o["definition"])
        out.append({"module": r["module"], "group": r["group"], "order": int(r["order"]), "rn": rns,
                    "substrates": re.findall(r"C\d{5}", r["substrates"]), "products": re.findall(r"C\d{5}", r["products"]),
                    "kos": sorted(kos), "ec": sorted(ecs), "definition": "; ".join(sorted(defs)) or "(no KO: spontaneous)"})
    return out


def step_genes(kos):
    """{gene: (ko, score_over_threshold, rank_in_gene)} over ASSIGNED KOfam KOs."""
    out = {}
    for g, rows in ev.gene_kos().items():
        for r in rows:
            if r["ko"] in kos:
                v = (r["ko"], float(r["score_over_threshold"]), int(r["rank_in_gene"]))
                if g not in out or v[1] > out[g][1]:
                    out[g] = v
    return dict(sorted(out.items(), key=lambda kv: int(kv[0].split("_")[1])))


def _orient(rxn, subs, prods):
    """+1 when the model reaction consumes the KEGG substrates in its forward direction, -1 when it produces them,
    0 undetermined. subs/prods are sets of ModelSEED base ids."""
    v = []
    for x, c in rxn.metabolites.items():
        b = x.id.rsplit("_", 1)[0]
        if b in subs:
            v.append(1 if c < 0 else -1)
        elif b in prods:
            v.append(1 if c > 0 else -1)
    if v and all(s == 1 for s in v):
        return 1
    if v and all(s == -1 for s in v):
        return -1
    return 0


def step_table(m, msdb_rxns, msdb_cpds, tpl_ids):
    alias = ev._kegg_alias_index(msdb_rxns)
    kc = kegg_cpd_index(msdb_cpds)
    tpl_by_base = collections.defaultdict(list)
    for t in tpl_ids:
        tpl_by_base[t.rsplit("_", 1)[0]].append(t)
    by_base = collections.defaultdict(list)
    for r in m.reactions:
        by_base[r.id.rsplit("_", 1)[0]].append(r)
    gene_rxns = collections.defaultdict(list)
    for r in m.reactions:
        for g in r.genes:
            gene_rxns[g.id].append(r.id)
    rows = []
    for s in steps():
        subs = {c for k in s["substrates"] for c in kc.get(k, [])}
        prods = {c for k in s["products"] for c in kc.get(k, [])}
        ms = sorted({x for rn in s["rn"] for x in alias.get(rn, [])})
        genes = step_genes(set(s["kos"]))
        present, open_need = [], []
        for b in ms:
            for r in sorted(by_base.get(b, []), key=lambda z: z.id):
                o = _orient(r, subs, prods)
                ok = (o == 1 and r.upper_bound > 1e-9) or (o == -1 and r.lower_bound < -1e-9)
                present.append(f"{r.id}{list(r.bounds)}o{o}")
                if ok:
                    open_need.append(r.id)
        elsewhere = sorted({rid for g in genes for rid in gene_rxns.get(g, [])
                            if rid.rsplit("_", 1)[0] not in ms})
        in_tpl = sorted({t for b in ms for t in tpl_by_base.get(b, [])})
        if open_need:
            status = "present_open"
        elif present:
            status = "present_blocked_or_closed"
        elif not s["kos"]:
            status = "missing_spontaneous"
        elif genes and in_tpl:
            status = "missing_gene_supported"
        elif genes:
            status = "missing_gene_supported_not_in_template"
        else:
            status = "missing_no_gene"
        rows.append({"group": s["group"], "module": s["module"], "order": s["order"], "rn": " ".join(s["rn"]),
                     "kegg_substrates": " ".join(s["substrates"]), "kegg_products": " ".join(s["products"]),
                     "kos": ";".join(s["kos"]), "ec": ";".join(s["ec"]), "step": s["definition"][:90],
                     "genes(score/threshold,rank)": ";".join(f"{g}:{v[0]}:{v[1]:.2f}:r{v[2]}" for g, v in genes.items()),
                     "modelseed_rxns": ";".join(ms), "in_fungi_template": ";".join(in_tpl),
                     "in_model(bounds,orient)": ";".join(present), "open_in_biosynthetic_direction": ";".join(open_need),
                     "step_genes_on_other_model_reactions": ";".join(elsewhere)[:300], "status": status})
    return rows


def denovo(m, md, apply_media_json, closed=AA20 + AA_RELATED, extra_close=()):
    """Max de novo production of each target (bio1 off) on medium md with every amino acid (and AA_RELATED, incl.
    niacin) uptake closed. Returns rows."""
    import cobra
    rows = []
    for grp, (cpd, nm) in TARGETS.items():
        mid = f"{cpd}_c0"
        if mid not in m.metabolites:
            rows.append({"group": grp, "target": mid, "name": nm, "max_denovo": None})
            continue
        with m:
            apply_media_json(m, md)
            for c in list(closed) + list(extra_close):
                ex = f"EX_{c}_e0"
                if ex in m.reactions:
                    m.reactions.get_by_id(ex).lower_bound = 0.0
            for r in m.reactions:
                if r.id.startswith("bio"):
                    r.bounds = (0.0, 0.0)
            dm = cobra.Reaction("TEST_DM_aa")
            m.add_reactions([dm])
            dm.add_metabolites({m.metabolites.get_by_id(mid): -1})
            dm.bounds = (0.0, 1000.0)
            m.objective = dm
            v = m.slim_optimize(error_value=float("nan"))
        rows.append({"group": grp, "target": mid, "name": nm, "max_denovo": None if v != v else round(float(v), 6)})
    return rows


# ----------------------------------------------------------------------------------------------------------------------
# candidates for s4 (compartment-aware coverage of every module step)
# ----------------------------------------------------------------------------------------------------------------------
CURRENCY = {"cpd00001", "cpd00067", "cpd00002", "cpd00008", "cpd00018", "cpd00012", "cpd00009", "cpd00003", "cpd00004",
            "cpd00005", "cpd00006", "cpd00010", "cpd00011", "cpd00013", "cpd00242"}


def _cpd_sets(kc, msdb_cpds, kegg_ids):
    """ModelSEED base ids for KEGG C ids, closed under the DB 'linked_compound' field (e.g. allysine cpd01046 /
    cpd02522 'L-2-aminoadipate 6-semialdehyde', both KEGG C04076)."""
    out = set()
    for k in kegg_ids:
        cs = set(kc.get(k, []))
        if cs & CURRENCY:          # e.g. KEGG C00014 NH3 -> cpd00013 (+ other ammonium ids): a currency species
            continue
        for c in sorted(cs):
            out.add(c)
            for l in (msdb_cpds.get(c, {}).get("linked_compound", "") or "").split(";"):
                if l.startswith("cpd"):
                    out.add(l)
    return out - CURRENCY


def coverage(m, steps_, kc, msdb_cpds, ignore_bounds=False):
    """{(module, order): {compartment: [reaction ids]}}: a model reaction (single compartment, open in that direction)
    covers a step when it consumes every main substrate and forms every main product of the step (KEGG REACTION line;
    currency species ignored). A reaction that covers no single step but consumes the substrates of step i and forms the
    products of a later step j of the same module, and has no other main species (a lumped template reaction, e.g. the
    custom L-2-aminoadipate reductase r-0650 or histidinol dehydrogenase rxn00859), covers steps i..j."""
    by_mod = collections.defaultdict(list)
    for s in steps_:
        s["_subs_k"] = [_cpd_sets(kc, msdb_cpds, [k]) for k in s["substrates"]]
        s["_prods_k"] = [_cpd_sets(kc, msdb_cpds, [k]) for k in s["products"]]
        s["_subs_k"] = [x for x in s["_subs_k"] if x]
        s["_prods_k"] = [x for x in s["_prods_k"] if x]
        s["_subs"] = set().union(*s["_subs_k"]) if s["_subs_k"] else set()
        s["_prods"] = set().union(*s["_prods_k"]) if s["_prods_k"] else set()
        by_mod[s["module"]].append(s)
    cov = collections.defaultdict(lambda: collections.defaultdict(list))
    for r in sorted(m.reactions, key=lambda z: z.id):
        if r.boundary or len(r.compartments) != 1 or (r.bounds == (0, 0) and not ignore_bounds):
            continue
        comp = next(iter(r.compartments))
        for d in (1, -1):
            if not ignore_bounds and ((d == 1 and r.upper_bound <= 1e-9) or (d == -1 and r.lower_bound >= -1e-9)):
                continue
            cons = {x.id.rsplit("_", 1)[0] for x, c in r.metabolites.items() if c * d < 0}
            prod = {x.id.rsplit("_", 1)[0] for x, c in r.metabolites.items() if c * d > 0}
            main = (cons | prod) - CURRENCY
            tag = f"{r.id}{'' if d == 1 else '(rev)'}"
            for mod, ss in by_mod.items():
                full = lambda s, cons=cons, prod=prod: (s["_subs_k"] and s["_prods_k"]
                                                        and all(x & cons for x in s["_subs_k"])
                                                        and all(x & prod for x in s["_prods_k"]))
                single = [s for s in ss if full(s)]
                for s in single:
                    cov[(mod, s["order"])][comp].append(tag)
                if single:
                    continue
                for i, a in enumerate(ss):
                    if not (a["_subs_k"] and all(x & cons for x in a["_subs_k"])):
                        continue
                    for b in ss[i + 1:]:
                        if b["_prods_k"] and all(x & prod for x in b["_prods_k"]) and main <= (a["_subs"] | b["_prods"]):
                            for s in ss[i:ss.index(b) + 1]:
                                cov[(mod, s["order"])][comp].append(tag + "[lump]")
    return cov


def candidates(m, msdb_rxns, msdb_cpds, tpl_ids, home="c0"):
    """One row per module step with the decision for the s4 amino-acid pass (home compartment c0, as V1):
      covered            some open model reaction in c0 converts the step's substrate to its product
      ADD_localisation_duplicate   covered only outside c0 by a reaction with a module-KO gene; c0 copy of the template
                                   '_c' reaction with the module-KO genes (flagged, as F4 / decision D8)
      ADD_gene_supported           not covered anywhere; a module-KO gene is ASSIGNED (KOfam) and the Fungi template has
                                   the reaction (EC-consistent with the KO when the RN maps to several ModelSEED ids)
      ADD_spontaneous              not covered; KEGG lists no KO for the RN (non-enzymatic): gene-less, flagged
      (column c0_closed_in_biosynthetic_direction: c0 reactions that would cover the step if they were open in the
       biosynthetic direction, e.g. an O2-consuming oxidase or a direction-restricted reaction; cause (d))
      missing_not_in_template / missing_no_gene   reported; never added here"""
    kc = kegg_cpd_index(msdb_cpds)
    alias = ev._kegg_alias_index(msdb_rxns)
    kec = ev.ko_ec()
    st = steps()
    cov = coverage(m, st, kc, msdb_cpds)
    pot = coverage(m, st, kc, msdb_cpds, ignore_bounds=True)
    tpl_set = set(tpl_ids)
    rows = []
    for s in st:
        c = cov.get((s["module"], s["order"]), {})
        genes = step_genes(set(s["kos"]))
        ms_ids = sorted({x for rn in s["rn"] for x in alias.get(rn, [])})
        ko_ecs = {e for g, v in genes.items() for e in kec.get(v[0], ())} or set(s["ec"])
        pick = []
        for b in ms_ids:
            if f"{b}_c" not in tpl_set:
                continue
            ecs = {e for e in (msdb_rxns.get(b, {}).get("ec_numbers", "") or "").split("|") if e}
            pick.append((0 if (ecs & ko_ecs or not ko_ecs) else 1, b))
        pick = [b for k, b in sorted(pick) if k == min(x[0] for x in pick)] if pick else []
        # c0 reactions that would cover the step if they were open in the biosynthetic direction (cause d)
        blocked = sorted({x.split("(")[0].split("[")[0] for x in pot.get((s["module"], s["order"]), {}).get(home, [])}
                         - {x.split("(")[0].split("[")[0] for x in c.get(home, [])})
        if c.get(home):
            dec = "covered"
        elif c and genes and pick:
            dec = "ADD_localisation_duplicate"
        elif c:
            dec = "covered_outside_c0_only(no module-KO gene or no template c copy)"
        elif not s["kos"]:
            dec = "ADD_spontaneous" if pick else "missing_spontaneous_not_in_template"
        elif genes and pick:
            dec = "ADD_gene_supported"
        elif genes:
            dec = "missing_not_in_template"
        else:
            dec = "missing_no_gene"
        rows.append({"group": s["group"], "module": s["module"], "order": s["order"], "rn": " ".join(s["rn"]),
                     "step": s["definition"][:90], "kos": ";".join(s["kos"]),
                     "genes": " or ".join(genes), "gene_kos": ";".join(f"{g}:{v[0]}({v[1]:.2f},rank{v[2]})" for g, v in genes.items()),
                     "coverage": "; ".join(f"{k}:{','.join(v[:4])}" for k, v in sorted(c.items())),
                     "c0_closed_in_biosynthetic_direction": ";".join(blocked), "modelseed_rxns": ";".join(ms_ids),
                     "template_c_picked": ";".join(f"{b}_c" for b in pick if dec.startswith("ADD")),
                     "decision": dec})
    return rows


# explicit additions outside the KEGG amino-acid steps, each with its evidence (applied by pc_full s4 after candidates())
EXTRA_ADDITIONS = {
    "rxn00973_c": ("aa_Glu", "gene_6059",
                   "cytosolic aconitase (citrate <=> isocitrate, c0 copy of the draft's rxn00973_m0 with the draft GPR "
                   "gene_6059). Without it no net 2-oxoglutarate reaches the cytosol (no cytosolic aconitase; the "
                   "2-oxodicarboxylate carrier r-1104_m0 only exchanges 2-oxoglutarate for 2-oxoadipate), so Glu, Gln, Pro, "
                   "Arg and Lys cannot be made without amino acids in the medium (KEGG M00010 step R01325/R01900). "
                   "Cytosolic NADP-isocitrate dehydrogenase rxn00198_c0 (gene_9882, K00031) is already in c0; fungal "
                   "aconitase Aco1 is dual-localised to cytosol and mitochondria (yeast ACO1). Gene evidence is weaker "
                   "than KOfam: gene_6059 is assigned K17450 (homoaconitase, 1470/1302) and its K01681 aconitase score "
                   "is below threshold (827/1382); the best K01681 hit gene_12314 (1056/1382) is unassigned. "
                   "Flagged localisation_duplicate + KOfam_K01681_unassigned."),
}


def aa_cases(m, md, apply_media_json, added, gapfilled_by_stage, msdb_rxns, ec_genes):
    """Per amino-acid target on medium md (all 20 amino acids + niacin closed): max de novo, the A1 (s4) additions and the
    gapfilled reactions that are ESSENTIAL for it (closing one -> 0), gene-less essential steps with post-hoc KOfam-EC
    genes, and the case label (as pc_full.vitamin_cases)."""
    import cobra
    stage_of = {rid: st for st, ids in gapfilled_by_stage.items() for rid in ids}

    def dn(mid, closed=()):
        with m:
            apply_media_json(m, md)
            for c in AA20 + AA_RELATED:
                ex = f"EX_{c}_e0"
                if ex in m.reactions:
                    m.reactions.get_by_id(ex).lower_bound = 0.0
            for r in m.reactions:
                if r.id.startswith("bio"):
                    r.bounds = (0.0, 0.0)
            for rid in closed:
                if rid in m.reactions:
                    m.reactions.get_by_id(rid).bounds = (0.0, 0.0)
            d = cobra.Reaction("TEST_DM_aa")
            m.add_reactions([d])
            d.add_metabolites({m.metabolites.get_by_id(mid): -1})
            d.bounds = (0.0, 1000.0)
            m.objective = d
            v = m.slim_optimize(error_value=float("nan"))
        return 0.0 if v != v else float(v)
    rows = []
    for grp, (cpd, nm) in TARGETS.items():
        mid = f"{cpd}_c0"
        d0 = dn(mid) if mid in m.metabolites else None
        ess_a1 = [rid for rid in sorted(added) if d0 and d0 > 1e-6 and dn(mid, [rid]) <= 1e-6]
        ess_gf = [rid for rid in sorted(stage_of) if d0 and d0 > 1e-6 and dn(mid, [rid]) <= 1e-6]
        geneless = [rid for rid in ess_gf + ess_a1 if not m.reactions.get_by_id(rid).gene_reaction_rule]
        post = []
        for rid in geneless:
            ecs = [e for e in (msdb_rxns.get(rid.rsplit("_", 1)[0], {}).get("ec_numbers", "") or "").split("|") if e]
            cand = sorted({g for e in ecs for g in ec_genes.get(e, {})}, key=lambda g: int(g.split("_")[1]))
            post.append(f"{rid}[EC {','.join(ecs) or 'none'}]:" + (",".join(cand) if cand else "no KOfam gene"))
        if not d0 or d0 <= 1e-6:
            case = "NOT producible without amino acids in the medium"
        elif ess_gf:
            case = f"de novo needs {len(ess_gf)} gapfilled reaction(s) (gene-less in the model GPR)"
        elif ess_a1:
            case = "de novo via A1 additions (s4) + draft reactions"
        else:
            case = "de novo via draft reactions"
        rows.append({"target_group": grp, "target": mid, "name": nm, "max_denovo_all_aa_closed": round(d0, 6) if d0 is not None else None,
                     "case": case, "essential_A1_additions": ";".join(ess_a1),
                     "essential_gapfilled": ";".join(f"{x}({stage_of[x]})" for x in ess_gf),
                     "essential_geneless_posthoc_kofam_ec": " | ".join(post)})
    return rows
