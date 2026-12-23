"""Version 4 (2026-12-23, user decisions): the approved KEGG-reaction gene links and the thiamine mis-mapping block.

LINKS: gene-less reactions whose KOfam-ASSIGNED gene (score/threshold >= 1) belongs to a KO that KEGG links to the
reaction's own KEGG RN (rest.kegg.jp/link/ko/reaction, 2026-11-24), while the ModelSEED record still carries an older or
partial EC, so the EC-exact v3 rule cannot match. This is an explicit list approved by the user, not a general rule.
Every entry is re-checked against the KOfam table at run time. GPR strings only; no bound or stoichiometry changes.
"""
import v3_gpr as v3g

STATUS = "kofam_gene(KEGG-RN link)"
LINKS = {
    "Phchr4_2": {
        "rxn00224": ("gene_4930", "K01772", "R00310", "ferrochelatase; DB EC 4.99.1.1, now 4.98.1.1"),
        "rxn02063": ("gene_2935", "K00511", "R02874", "squalene epoxidase ERG1; DB EC 1.14.13.132 / 1.14.99.7, now 1.14.14.17"),
        "rxn04680": ("gene_6669", "K18586", "R06866", "COQ4, polyprenylbenzoate decarboxylase; DB EC 4.1.1.-, now 4.1.1.130"),
        "rxn11683": ("gene_2827", "K07750", "R07509", "C-4 methylsterol oxidase ERG25; DB EC 1.14.13.72, now 1.14.18.9")},
    "Caecom1": {
        "rxn00910": ("gene_1119", "K25004", "R01224", "methylenetetrahydrofolate reductase (NADPH); DB EC 1.5.1.20, now 1.5.1.53"),
        "rxn04954": ("gene_1119", "K00297", "R07168", "methylenetetrahydrofolate reductase (NADH); DB EC 1.5.1.20, now 1.5.1.54")}}

R14HM = "r__DASH__14__DASH__hm"
R14HM_WHY = ("custom ribonucleotide-reductase reaction 'TPP + reduced thioredoxin <=> H2O + dTDP + oxidised thioredoxin' "
             "written on cpd00056, which is THIAMIN diphosphate in ModelSEED. Run backwards it made thiamin diphosphate "
             "from dTDP, creating C, N and S: the model's only 'de novo thiamine'. The genome has no THI5/NMT1 or ThiC, and "
             "thiamine is the only vitamin the fungus requires (Kirk et al. 1978). Blocked as in the Caecom1 chain.")


def attach_links(model, *, gene_ko_tsv, stage, org, note_fn=None):
    assigned = {(x["gene"], x["ko"]): x for x in v3g.load_kofam(gene_ko_tsv) if x["ratio"] >= 1.0}
    rows = []
    for b, (gene, ko, rn, why) in sorted(LINKS[org].items()):
        rid = f"{b}_c0"
        row = {"organism": org, "stage": stage, "reaction": rid, "gene": gene, "ko": ko, "kegg_reaction": rn, "basis": why}
        if rid not in model.reactions:
            rows.append(dict(row, action="reaction_not_in_model"))
            continue
        r = model.reactions.get_by_id(rid)
        if r.gene_reaction_rule.strip():
            rows.append(dict(row, action="has_gpr(kept)", gpr_after=r.gene_reaction_rule))
            continue
        x = assigned[(gene, ko)]                          # KeyError = the approved evidence is gone: stop
        r.gene_reaction_rule = gene
        ev = f"{gene}:{ko}@{x['ratio']:.3f}(rank{x['rank']},KEGG {rn})"
        r.notes["gpr_status"] = STATUS
        r.notes["kofam_kegg_rn"] = f"{ev}; {why}"
        if note_fn is not None:
            note_fn(r, f"{stage}: GPR attached through the KEGG reaction link ({ev}; user-approved)")
        rows.append(dict(row, action="GPR_attached", gpr_after=gene, evidence=ev, score_over_threshold=x["ratio"],
                         rank=x["rank"], bounds=str(r.bounds)))
    return rows


def block_r14hm(model, stage):
    """(0, 0) on r-14-hm in every compartment; idempotent."""
    rows = []
    for r in sorted(model.reactions, key=lambda z: z.id):
        if r.id.rsplit("_", 1)[0] == R14HM and r.bounds != (0, 0):
            rows.append({"stage": stage, "reaction": r.id, "bounds_before": str(r.bounds), "bounds_after": "(0, 0)",
                         "action": "blocked", "gpr": r.gene_reaction_rule, "justification": R14HM_WHY,
                         "equation": r.build_reaction_string(True)[:200]})
            r.bounds = (0.0, 0.0)
            r.notes["v4_blocked"] = "thiamin namespace mis-mapping (see pc/v4_links.py)"
    return rows
