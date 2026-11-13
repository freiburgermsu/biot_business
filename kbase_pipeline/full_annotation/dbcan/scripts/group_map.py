"""Family -> extracellular reaction-group map (synthesis.md step 5, plus documented extensions).

Each rule: (group, family, subfamily_mode, subfamilies, in_synthesis_list, note)
  subfamily_mode:
    'all'      - any gene carrying the parent family qualifies (subfamily ignored)
    'include'  - only genes whose resolved subfamily is in `subfamilies` qualify
    'exclude'  - genes qualify unless their resolved subfamily is in `subfamilies`
Genes that carry the parent family but fail the subfamily rule are still listed with
include_by_family_rule=False and the reason, so downstream code can re-gate.

ASSUMPTIONS (subfamily -> activity) are from CAZy/literature background knowledge and are NOT
verified in this run, except where a JGI product name confirmed it (GH13_25 = glycogen
debranching enzyme glucanotransferase domain, Caecom1 gene_4199).
"""

GH5_CELLULASE = {"GH5_1", "GH5_2", "GH5_4", "GH5_5", "GH5_22", "GH5_25"}
GH5_MANNANASE = {"GH5_7", "GH5_8"}
GH13_EXCLUDE = {"GH13_8", "GH13_9", "GH13_25"}

RULES = [
    # --- dextrin / maltodextrin hydrolysis (malt extract) ---
    ("dextrin_hydrolysis", "GH13", "exclude", GH13_EXCLUDE, True,
     "alpha-amylase/alpha-glucosidase/pullulanase family; GH13_8/GH13_9 = branching transglycosylases, GH13_25 = glycogen "
     "debranching enzyme (cytosolic) are excluded; other subfamilies kept and left to the secretion gate"),
    ("dextrin_hydrolysis", "GH15", "all", set(), True, "glucoamylase (exo-1,4-alpha-glucosidase)"),
    ("dextrin_hydrolysis", "GH31", "all", set(), True,
     "alpha-glucosidase; NOTE ER glucosidase II alpha subunit is GH31 and SP-positive (ER-resident) -> secretion call may be a false positive"),
    # --- cellulose endo/exo ---
    ("cellulose_endo_exo", "GH5", "include", GH5_CELLULASE, True,
     "only cellulase/endoglucanase subfamilies (GH5_1,2,4,5,22,25); GH5_7/8 -> mannan group; GH5_9 (exo-1,3-beta-glucanase), "
     "GH5_12/15/31/50 etc. are not cellulases (assumption)"),
    ("cellulose_endo_exo", "GH6", "all", set(), True, "cellobiohydrolase II / endoglucanase"),
    ("cellulose_endo_exo", "GH7", "all", set(), True, "cellobiohydrolase I (EC 3.2.1.176) / endoglucanase I; NOT EC 3.2.1.21"),
    ("cellulose_endo_exo", "GH12", "all", set(), True, "endoglucanase / xyloglucanase"),
    ("cellulose_endo_exo", "GH45", "all", set(), True, "endoglucanase"),
    ("cellulose_endo_exo", "AA9", "all", set(), True, "LPMO; needs O2 + electron donor (e.g. CDH AA3_1) -> aerobic P. chrysosporium only"),
    ("cellulose_endo_exo", "GH9", "all", set(), False,
     "EXTENSION (not in synthesis list): endoglucanase/processive endocellulase; major in anaerobic-fungal cellulosomes"),
    ("cellulose_endo_exo", "GH48", "all", set(), False,
     "EXTENSION (not in synthesis list): reducing-end cellobiohydrolase; dominant exoglucanase of anaerobic-fungal cellulosomes"),
    # --- beta-glucosidase ---
    ("beta_glucosidase", "GH1", "all", set(), True, "beta-glucosidase (family also has beta-galactosidase/beta-mannosidase activities)"),
    ("beta_glucosidase", "GH3", "all", set(), True, "beta-glucosidase; family also contains beta-xylosidases and beta-N-acetylglucosaminidases"),
    # --- cellulose-acetate deacetylation (INFERENCE) ---
    ("acetyl_esterase_CA_deacetylation", "CE1", "all", set(), True, "acetyl xylan/feruloyl esterase; activity on cellulose acetate = OUR INFERENCE"),
    ("acetyl_esterase_CA_deacetylation", "CE4", "all", set(), True,
     "NodB polysaccharide deacetylase; mostly chitin deacetylases in fungi; CA activity = OUR INFERENCE"),
    ("acetyl_esterase_CA_deacetylation", "CE5", "all", set(), True,
     "cutinase; CE5 HMM was NOT in the 344 HMMs searched; Pfam PF01083 (Cutinase) used as surrogate; CA activity = OUR INFERENCE"),
    ("acetyl_esterase_CA_deacetylation", "CE16", "all", set(), True, "acetylesterase (SGNH); CA activity = OUR INFERENCE"),
    # --- hemicellulose (completeness) ---
    ("hemicellulose_xylan_backbone", "GH10", "all", set(), False, "endo-1,4-beta-xylanase"),
    ("hemicellulose_xylan_backbone", "GH11", "all", set(), False, "endo-1,4-beta-xylanase"),
    ("hemicellulose_xylan_backbone", "GH30", "include", {"GH30_7", "GH30_8"}, False,
     "glucuronoxylanase/xylobiohydrolase subfamilies only (GH30_3/5 = beta-1,6-glucanase/galactanase excluded; assumption)"),
    ("hemicellulose_xylan_backbone", "GH8", "all", set(), False, "ambiguous: endoxylanase/endoglucanase/chitosanase"),
    ("hemicellulose_xylan_debranching", "GH43", "all", set(), False, "beta-xylosidase / alpha-L-arabinofuranosidase (all subfamilies)"),
    ("hemicellulose_xylan_debranching", "GH51", "all", set(), False, "alpha-L-arabinofuranosidase"),
    ("hemicellulose_xylan_debranching", "GH62", "all", set(), False, "alpha-L-arabinofuranosidase (HMM NOT searched)"),
    ("hemicellulose_xylan_debranching", "GH67", "all", set(), False, "alpha-glucuronidase"),
    ("hemicellulose_xylan_debranching", "GH115", "all", set(), False, "xylan alpha-1,2-glucuronidase"),
    ("hemicellulose_xylan_debranching", "GH39", "all", set(), False, "beta-xylosidase (ambiguous family)"),
    ("hemicellulose_mannan", "GH5", "include", GH5_MANNANASE, False, "beta-mannanase subfamilies GH5_7/GH5_8"),
    ("hemicellulose_mannan", "GH26", "all", set(), False, "beta-mannanase"),
    ("hemicellulose_mannan", "GH2", "all", set(), False, "beta-mannosidase / beta-galactosidase"),
    ("hemicellulose_mannan", "GH27", "all", set(), False, "alpha-galactosidase (galactomannan side chains)"),
    ("hemicellulose_mannan", "GH36", "all", set(), False, "alpha-galactosidase"),
    ("hemicellulose_xyloglucan", "GH74", "all", set(), False, "xyloglucanase"),
    ("hemicellulose_esterase", "CE1", "all", set(), False, "acetyl xylan / feruloyl esterase"),
    ("hemicellulose_esterase", "CE2", "all", set(), False, "acetyl xylan esterase"),
    ("hemicellulose_esterase", "CE4", "all", set(), False, "acetyl xylan esterase / polysaccharide deacetylase"),
    ("hemicellulose_esterase", "CE6", "all", set(), False, "acetyl xylan esterase"),
    ("hemicellulose_esterase", "CE12", "all", set(), False, "acetyl xylan esterase"),
    ("hemicellulose_esterase", "CE15", "all", set(), False, "4-O-methyl-glucuronoyl esterase"),
    ("hemicellulose_esterase", "CE16", "all", set(), False, "acetylesterase"),
    # --- auxiliary for oxidative cellulose attack ---
    ("cellulose_auxiliary_oxidative", "AA3", "include", {"AA3_1"}, False,
     "AA3_1 cellobiose dehydrogenase (CDH), electron donor to AA9; aerobic only"),
]

# Pfam surrogates used (a) for CE5 (no HMM searched) and (b) as an orthogonal support column.
FAMILY_PFAM = {
    "GH5": ["PF00150"], "GH6": ["PF01341"], "GH7": ["PF00840"], "GH12": ["PF01670"], "GH45": ["PF02015"],
    "AA9": ["PF03443"], "GH9": ["PF00759"], "GH48": ["PF02011"], "GH1": ["PF00232"], "GH3": ["PF00933", "PF01915"],
    "GH13": ["PF00128"], "GH15": ["PF00723"], "GH31": ["PF01055"], "CE4": ["PF01522"], "CE5": ["PF01083"],
    "GH10": ["PF00331"], "GH11": ["PF00457"], "GH43": ["PF04616"],
}
# Families for which a Pfam-only gene (no dbCAN/JGI evidence) is admitted to a group (evidence_tier='pfam_only').
PFAM_ONLY_ADMIT = set(FAMILY_PFAM)

# Accessory module flags (reported per gene; not gating)
MODULE_PFAM = {"CBM1_fungal_CBD": "PF00734", "CBM10_fungal_dockerin": "PF02013"}
