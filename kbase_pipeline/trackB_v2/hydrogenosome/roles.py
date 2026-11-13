"""Role definitions for the C. churrovis hydrogenosome module evidence scan.

Each role lists the ModelSEED reaction id(s) used in hydrogenosome_cc, the EC numbers, the KEGG KOs and the
Pfam names (as eggNOG-mapper writes them) that identify the enzyme. The KO list is a starting cross-check list;
the scan also reports every KO that the annotation table actually attaches to EC / description matches, and the
output records the KO each gene carries (the table wins over this list).
"""

ROLES = [
    # role, rxn ids, EC numbers, KOs, Pfam names, description regex
    dict(role="PFOR", rxns=["rxn05938"], ecs=["1.2.7.1"], kos=["K00169", "K00170", "K00171", "K00172", "K03737"],
         pfams=["POR_N", "POR", "PFOR_II"], desc=r"pyruvate[: -]ferredoxin|pyruvate synthase|\bnifJ\b"),
    dict(role="PFL", rxns=["rxn00157"], ecs=["2.3.1.54"], kos=["K00656"], pfams=["PFL-like", "Gly_radical"],
         desc=r"formate C-acetyltransferase|pyruvate formate[- ]lyase(?! activat)"),
    dict(role="PFL_AE", rxns=["rxn00157 (activase)"], ecs=["1.97.1.4"], kos=["K04069"], pfams=[],
         desc=r"formate[- ]lyase[- ]activat|pyruvate formate lyase activating"),
    dict(role="HYD_FeFe", rxns=["rxn05759"], ecs=["1.12.7.2"], kos=["K00532", "K00533", "K00534"],
         pfams=["Fe_hyd_lg_C", "Fe_hyd_SSU"], desc=r"\[FeFe\]|iron[- ]hydrogenase|Fe-only hydrogenase|ferredoxin hydrogenase|(?<!de)hydrogenase"),
    dict(role="HYD_BIFURC", rxns=["rxn16350"], ecs=["1.12.1.4", "1.12.1.3", "1.12.1.2"],
         kos=["K17992", "K17993", "K17994", "K17997", "K17998", "K17999", "K18330", "K18331", "K18332", "K00334", "K00335"],
         pfams=["Complex1_51K", "NADH_4Fe-4S", "SLBB", "2Fe-2S_thioredx"],
         desc=r"NAD(P)?-reducing hydrogenase|bifurcat|NADH(-quinone| ubiquinone| dehydrogenase \[ubiquinone\]) (oxidoreductase )?(subunit )?(E|F)\b|flavoprotein 1|flavoprotein 2|24 kDa|51 kDa"),
    dict(role="ASCT", rxns=["rxn25164"], ecs=["2.8.3.18", "3.1.2.1", "2.8.3.8"], kos=["K18118", "K01067"],
         pfams=["AcetylCoA_hydro", "AcetylCoA_hyd_C"], desc=r"acetyl-CoA hydrolase|succinyl-CoA:acetate CoA-transferase|acetate:succinate CoA|CoA-transferase"),
    dict(role="SCS", rxns=["rxn00285"], ecs=["6.2.1.5", "6.2.1.4"], kos=["K01899", "K01900", "K01902", "K01903"],
         pfams=["Ligase_CoA", "ATP-grasp_2", "CoA_binding"], desc=r"succinyl-CoA (synthetase|ligase)|succinate-?-CoA ligase"),
    dict(role="ME", rxns=["rxn00159", "rxn00161"], ecs=["1.1.1.38", "1.1.1.39", "1.1.1.40"], kos=["K00027", "K00028", "K00029"],
         pfams=["malic", "Malic_M"], desc=r"malic enzyme|oxaloacetate-decarboxylating"),
    dict(role="PEPCK_GTP", rxns=["rxn00305"], ecs=["4.1.1.32"], kos=["K01596"], pfams=["PEPCK_GTP", "PEPCK_N", "PEPCK_C"],
         desc=r"phosphoenolpyruvate carboxykinase \(GTP\)|PEPCK.*GTP"),
    dict(role="PEPCK_ATP", rxns=["rxn00247"], ecs=["4.1.1.49"], kos=["K01610"], pfams=["PEPCK_ATP"],
         desc=r"phosphoenolpyruvate carboxykinase \(ATP\)|PEPCK.*ATP"),
    dict(role="MDH", rxns=["rxn00248"], ecs=["1.1.1.37"], kos=["K00024", "K00025", "K00026"], pfams=["Ldh_1_N", "Ldh_1_C"],
         desc=r"malate dehydrogenase(?! \(oxaloacetate)"),
    dict(role="ADHE", rxns=["rxn00171", "rxn00543"], ecs=["1.2.1.10"], kos=["K04072", "K04073"], pfams=["Aldedh", "Fe-ADH"],
         desc=r"bifunctional (acetaldehyde|aldehyde)-?CoA/alcohol dehydrogenase|adhE|acetaldehyde dehydrogenase \(acetylating\)"),
    dict(role="ADH_other", rxns=["rxn00543"], ecs=["1.1.1.1"], kos=["K00001", "K13953", "K13954", "K00121"], pfams=["ADH_N", "ADH_zinc_N", "Fe-ADH"],
         desc=r"alcohol dehydrogenase"),
    dict(role="DLDH_NAD", rxns=["rxn00500"], ecs=["1.1.1.28"], kos=["K03778"], pfams=["2-Hacid_dh", "2-Hacid_dh_C"],
         desc=r"D-lactate dehydrogenase(?! \(cytochrome)"),
    dict(role="DLDH_cyt", rxns=["rxn00146"], ecs=["1.1.2.4"], kos=["K00102"], pfams=[], desc=r"D-lactate dehydrogenase \(cytochrome"),
    dict(role="FUM", rxns=["rxn00799", "rxn30674"], ecs=["4.2.1.2"], kos=["K01679", "K01676", "K01677", "K01678"],
         pfams=["Lyase_1", "FumaraseC_C", "Fumerase", "Fumerase_C"], desc=r"fumarate hydratase|fumarase"),
    dict(role="FRD", rxns=["rxn00284"], ecs=["1.3.1.6", "1.3.5.4", "1.3.5.1", "1.3.8.-"],
         kos=["K18561", "K00234", "K00235", "K00236", "K00237", "K00239", "K00240", "K00241", "K00242", "K00244", "K00245", "K00246", "K00247"],
         pfams=["FAD_binding_2", "Succ_DH_flav_C"], desc=r"fumarate reductase|succinate dehydrogenase"),
    dict(role="PPDK", rxns=["rxn00151"], ecs=["2.7.9.1"], kos=["K01006"], pfams=["PPDK_N"], desc=r"pyruvate,? ?phosphate dikinase"),
    dict(role="PPS", rxns=["rxn00147"], ecs=["2.7.9.2"], kos=["K01007"], pfams=[], desc=r"phosphoenolpyruvate synthase|pyruvate,? ?water dikinase"),
    dict(role="PK", rxns=["rxn00148"], ecs=["2.7.1.40"], kos=["K00873", "K12406"], pfams=["PK", "PK_C"], desc=r"pyruvate kinase"),
]

# Housekeeping KOs used as a proteome-completeness control (glycolysis core + NDK + ribosomal protein L3).
CONTROL_KOS = {"GAPDH": "K00134", "PGK": "K00927", "ENO": "K01689", "TPI": "K01803", "FBA_II": "K01624",
               "PFK": "K00850", "HXK": "K00844", "NDK": "K00940", "RPL3": "K02925", "ACT": "K05692"}

ANAEROBIC = ["Piromyces_finnis"]
CHYTRID_EARLY = ["Rhizoclosmatium_globosum", "Spipu1_Spizellomyces_punctatus_DAOM_BR117", "Ganpr1_Gonapodya_prolifera_v1_0",
                 "Allma1_Allomyces_macrogynus_ATCC_38327", "Catan2_Catenaria_anguillulae_PL171_v2_0",
                 "Rozal_Rozella_allomycis_CSF55_single_cell_v1_0", "Enccu1_Encephalitozoon_cuniculi_GB_M1"]
