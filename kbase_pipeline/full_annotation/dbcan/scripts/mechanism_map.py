"""Per-mechanism CAZyme map for extracellular reaction GPRs (step 6, scripts/s06_mechanism_gprs.py).

Why this exists (round-1 review, major): the per-GROUP OR-strings in intermediate/gpr_gene_lists_<org>.tsv put AA9 LPMOs
and the GH9/GH48 extension families in the same cellulose_endo_exo list as the hydrolases, so an AA9 gene alone could
switch on a lumped hydrolysis reaction. This file splits the families by catalytic MECHANISM, so that each model
reaction gets the GPR of the enzymes that actually catalyse it.

Each mechanism lists (source_group, family, subfamily_mode, subfamilies, role):
  source_group  : the group in reaction_group_genes_<org>.tsv whose rows (evidence + secretion) are reused
  subfamily_mode: 'all' | 'include' | 'exclude' - same semantics as group_map.RULES (re-evaluated here on the
                  `subfamily` column; any intended difference from group_map is listed in RULE_DIFFERENCES)
  role          : 'core'           - family named for this mechanism in the task/synthesis list
                  'extension'      - not in the synthesis list but the CAZy family definition gives the same
                                     activity (GH48 = reducing-end cellobiohydrolase, GH9 = endoglucanase);
                                     kept in the recommended GPR
                  'low_confidence' - in the synthesis list but the chemistry fit is weak (CE4: fungal members are
                                     mostly chitin N-deacetylases, an amide hydrolysis, not O-acetyl ester
                                     hydrolysis); kept in gpr_secreted, left out of gpr_recommended

EC numbers and family activities are CAZy family definitions from background knowledge (not re-verified in this
run). Every role/exclusion choice is justified by family biochemistry or by per-gene annotation evidence (CDD
best hit, JGI product name); none uses a benchmark.
"""
from group_map import GH5_CELLULASE

ORG_AEROBIC = {"Phchr4_2": True, "Caecom1": False}  # C. churrovis is an obligate anaerobe (no O2 for AA9/AA3_1)

# GH13 subfamilies that are not dextrin hydrolases: GH13_8/9 branching enzymes, GH13_25 glycogen-debranching
# enzyme glucanotransferase domain (both as group_map) PLUS GH13_22 = the GH13 domain of the multi-TM
# alpha-1,3-glucan synthase Ags1 (EC 2.4.1.183; Phchr4_2 gene_1893: CDD best cd11323 "alpha 1,3-glucan synthase",
# JGI name "GH13 and GT5 protein", 13 TM helices). The GH13_22 exclusion is new here (group_map keeps it).
GH13_DEXTRIN_EXCLUDE = {"GH13_8", "GH13_9", "GH13_22", "GH13_25"}

MECHANISMS = [
    {
        "mechanism": "CBH",
        "label": "cellobiohydrolase (processive exo-beta-1,4-glucanase)",
        "chemistry": "cellulose chain end + H2O -> cellobiose (hydrolysis)",
        "ec": "3.2.1.91 (GH6, non-reducing end); 3.2.1.176 (GH7, GH48, reducing end)",
        "aerobic_only": False,
        "families": [
            ("cellulose_endo_exo", "GH6", "all", set(), "core"),
            ("cellulose_endo_exo", "GH7", "all", set(), "core"),
            ("cellulose_endo_exo", "GH48", "all", set(), "extension"),
        ],
        "caveat": "GH6 and GH7 also contain endoglucanases (EC 3.2.1.4); CBH assignment is per family, not per gene.",
    },
    {
        "mechanism": "EG",
        "label": "endo-beta-1,4-glucanase (cellulase)",
        "chemistry": "cellulose internal beta-1,4 bond + H2O -> two shorter chains (hydrolysis)",
        "ec": "3.2.1.4",
        "aerobic_only": False,
        "families": [
            ("cellulose_endo_exo", "GH5", "include", GH5_CELLULASE, "core"),
            ("cellulose_endo_exo", "GH12", "all", set(), "core"),
            ("cellulose_endo_exo", "GH45", "all", set(), "core"),
            ("cellulose_endo_exo", "GH9", "all", set(), "extension"),
        ],
        "caveat": "GH5 cellulase subfamilies only (GH5_1/2/4/5/22/25; assumption from CAZy); GH12 also has "
                  "xyloglucanases; GH9 includes processive endoglucanases.",
    },
    {
        "mechanism": "BGL",
        "label": "beta-glucosidase",
        "chemistry": "cellobiose (cello-oligosaccharide) + H2O -> glucose (hydrolysis)",
        "ec": "3.2.1.21",
        "aerobic_only": False,
        "families": [
            ("beta_glucosidase", "GH1", "all", set(), "core"),
            ("beta_glucosidase", "GH3", "all", set(), "core"),
        ],
        "caveat": "GH3 also holds beta-xylosidases (3.2.1.37) and beta-N-acetylglucosaminidases (3.2.1.52); GH1 also "
                  "beta-galactosidases/beta-mannosidases. Genes whose JGI name states another activity are flagged.",
    },
    {
        "mechanism": "LPMO",
        "label": "AA9 lytic polysaccharide monooxygenase (oxidative, NOT a hydrolase)",
        "chemistry": "cellulose + O2 + 2 e- (reductant) + 2 H+ -> oxidised chain ends (C1 aldonolactone / C4 ketoaldose) + H2O",
        "ec": "1.14.99.54 (C1); 1.14.99.56 (C4)",
        "aerobic_only": True,
        "families": [
            ("cellulose_endo_exo", "AA9", "all", set(), "core"),
        ],
        "caveat": "Use only as the GPR of a separate O2- and reductant-consuming reaction, aerobic organism only. "
                  "The reductant can be CDH (see LPMO_electron_donor_CDH) or other donors; GPR = AA9 alone.",
    },
    {
        "mechanism": "LPMO_electron_donor_CDH",
        "label": "AA3_1 cellobiose dehydrogenase (electron donor to AA9)",
        "chemistry": "cellobiose + acceptor -> cellobiono-1,5-lactone + reduced acceptor (LPMO, or quinones)",
        "ec": "1.1.99.18",
        "aerobic_only": True,
        "families": [
            ("cellulose_auxiliary_oxidative", "AA3", "include", {"AA3_1"}, "core"),
        ],
        "caveat": "Auxiliary only: for an explicit (AA9) and (AA3_1) LPMO+CDH reaction. Not a cellulose depolymerase.",
    },
    {
        "mechanism": "dextrin",
        "label": "dextrin / maltooligosaccharide hydrolysis (alpha-amylase, glucoamylase, alpha-glucosidase)",
        "chemistry": "malto-dextrin + H2O -> shorter dextrins / maltose / glucose (hydrolysis)",
        "ec": "3.2.1.1 (GH13 alpha-amylase); 3.2.1.3 (GH15 glucoamylase); 3.2.1.20 (GH31/GH13 alpha-glucosidase); "
              "3.2.1.41 (GH13_14 pullulanase)",
        "aerobic_only": False,
        "families": [
            ("dextrin_hydrolysis", "GH13", "exclude", GH13_DEXTRIN_EXCLUDE, "core"),
            ("dextrin_hydrolysis", "GH15", "all", set(), "core"),
            ("dextrin_hydrolysis", "GH31", "all", set(), "core"),
        ],
        "caveat": "'GH13 secreted subfamilies' = hydrolytic GH13 subfamilies that pass the Phobius gate (one subfamily "
                  "can hold both secreted and intracellular paralogs, e.g. Caecom1 GH13_28). GH31 genes whose best CDD "
                  "model is GANAB/GANC (ER glucosidase II / neutral alpha-glucosidase) or alpha-xylosidase are flagged.",
    },
    {
        "mechanism": "CE_acetyl_esterase",
        "label": "carbohydrate O-acetyl esterase (cellulose-acetate deacetylation = INFERENCE)",
        "chemistry": "acetylated glucan unit + H2O -> glucan unit + acetate (ester hydrolysis)",
        "ec": "3.1.1.72 (acetyl xylan esterase: CE1, CE4, CE16); 3.1.1.6 (CE16 acetylesterase); 3.1.1.74 (CE5 cutinase); "
              "3.5.1.41 (CE4 chitin deacetylase)",
        "aerobic_only": False,
        "families": [
            ("acetyl_esterase_CA_deacetylation", "CE1", "all", set(), "core"),
            ("acetyl_esterase_CA_deacetylation", "CE5", "all", set(), "core"),
            ("acetyl_esterase_CA_deacetylation", "CE16", "all", set(), "core"),
            ("acetyl_esterase_CA_deacetylation", "CE4", "all", set(), "low_confidence"),
        ],
        "caveat": "Activity on cellulose acetate is OUR INFERENCE for every family. CE5 HMM was not searched and the "
                  "Pfam surrogate PF01083 found 0 genes. CE4 (NodB, metal-dependent) is low confidence: fungal CE4 are "
                  "mostly chitin/chitooligosaccharide N-deacetylases.",
    },
]

# Where the mechanism subfamily rule intentionally differs from group_map.RULES (checked at run time).
RULE_DIFFERENCES = {("dextrin", "GH13"): "GH13_22 (alpha-1,3-glucan synthase GH13 domain) excluded here, kept by group_map"}

# ---- per-gene flags -------------------------------------------------------------------------------------------
# EXCLUDE-grade flags remove a gene from gpr_recommended (it stays in gpr_secreted / gpr_family_only).
# They rest on annotation evidence independent of any benchmark.
#  GH31: best-scoring CDD model (KBase DomainAnnotation, all CDD hits) says the gene is not an extracellular dextrinase.
GH31_EXCLUDE_CDD = {
    "cd06603": "GH31_CDD_GANAB: best CDD cd06603 = GANC/GANAB (ER glucosidase II alpha / neutral alpha-glucosidase), not a secreted dextrinase",
    "cd06593": "GH31_CDD_AXYL: best CDD cd06593 = alpha-xylosidase YicI-like, not a dextrinase",
}
#  BGL: JGI product name states a different specific activity (and does not mention 'glucosidase').
BGL_NAME_CONFLICT_RE = r"xylosidase|glucosaminidase|hexosaminidase|N-acetyl|galactosidase|mannosidase|arabinofuranosidase|glucuronidase"

# Family -> Pfam accession(s) expected for that family (as group_map.FAMILY_PFAM, plus GH48/AA3_1 not needed).
from group_map import FAMILY_PFAM  # noqa: E402

MECHANISM_ORDER = [m["mechanism"] for m in MECHANISMS]
