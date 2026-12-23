# Source material for the collaborator report: open questions and data requests for the *P. chrysosporium* and *C. churrovis* metabolic models

Compiled 2026-11-24 from the repository `biot_business` (branch `media-profile-id-fixes`, HEAD `3e19433`), read-only. Every number below is read or recomputed from a file in this repository; the file path is given under each table or after each number. Paths are relative to the repository root unless they start with `kbase_pipeline/`, which is also relative to the repository root.

> **Update 2026-12-23.** The models have moved on and are saved in KBase: *P. chrysosporium* **276551/42/3** (v4) and
> *C. churrovis* **276551/43/2, 44/2, 45/2, 46/2, 50/1** (v3). Two things in this document are now out of date:
> (1) **thiamine** - the model no longer makes thiamine (the mis-mapped reaction behind that is blocked), so it now
> *requires* thiamine, as Kirk et al. 1978 report; the thiamine uptake cap in the two aerobic media was raised to
> 0.02 mmol/gDW/h, which is an assumption (`kbase_pipeline/media/README.md`, "Thiamine cap"). (2) **gene links** - the
> six links that were "awaiting a decision" are attached. Since none of the open questions has been answered yet, each
> possible answer was instead assumed true in turn: the results, with their caveats, are in
> `kbase_pipeline/integration/hypotheticals/README.md`. Three literature findings from 2026-12-23 matter for question
> 1.6 and 2.6: *C. churrovis* is published as **not growing on maltose or sucrose** (the modelled medium supplies about
> 90 % of its sugar carbon that way), its H2 is made by a **non-bifurcating NADH-dependent** route (Zhang et al. 2026,
> this species), and **p-aminobenzoate is experimentally essential** in the closest modelled relative.

**Readers.** Experimental microbiologists with no metabolic-modelling background. Each section starts with a plain-language explanation, then the numbers, then the open questions.

**Model versions used.**
- *P. chrysosporium* (JGI Phchr4_2): model **version 2** (`kbase_pipeline/integration/pc/results_v2/`, final model `kbase_pipeline/integration/export/inputs/Phchr4_2_pc_full_final.json`, md5 `e692364f5eb9c248eadd481315cecb7b`, the md5 that `kbase_pipeline/integration/pc/README.md` gives for the v2 final model; recorded in KBase as 276551/42/2 per git commit `3e19433`). `kbase_pipeline/integration/RESULTS_FULL.md` still reports **version 1** numbers for this organism (for example growth 0.612993 h-1). Use the v2 numbers below.
- *C. churrovis* (JGI Caecom1): **version 2** (`kbase_pipeline/integration/cc/results_v2/`, summary `kbase_pipeline/integration/cc/results_v2/summary_v2.md`). The recommended biomass variant is `bio1_tetrahymanol_hemin` (`kbase_pipeline/integration/cc/README.md`, "Version 2").

**Conventions.**
- Fluxes are in mmol per gram dry weight per hour (mmol/gDW/h); growth rates are in h-1.
- "glc-eq" = glucose equivalents (carbon atoms / 6).
- Differential expression (DE) = DESeq2 padj < 0.05 and |log2 fold change| > 1. In the gene tables, a **bold** log2FC meets both cut-offs.
- "Inference" marks a statement that is reasoning or background knowledge, not a measurement or a model output.
- gene_N ids are the JGI GeneCatalog GFF ids; they are mapped to JGI protein IDs with `kbase_pipeline/trackB_v2/results/Phchr4_2.proteinId_to_gene.tsv` and `kbase_pipeline/trackB_v2/results/Caecom1.proteinId_to_gene.tsv`. The protein IDs in the dbCAN tables (`kbase_pipeline/full_annotation/dbcan/reaction_mechanism_genes_<org>.tsv`) agree with these maps for every gene (0 mismatches, checked).

### Short glossary for non-modellers
- **Metabolic model (flux balance model).** A list of the organism's chemical reactions with their exact stoichiometry. The computer finds the set of reaction rates (fluxes) that maximises an objective, usually growth, without breaking mass balance and within set limits on nutrient uptake. It predicts what is *possible* and *most efficient*. It has no enzyme kinetics, no regulation and no physical accessibility of solid substrates.
- **Uptake ceiling.** The maximum rate at which a nutrient may enter the cell. The model's absolute growth rate scales with it, so an assumed ceiling gives an assumed growth rate.
- **Biomass reaction (bio1).** A recipe for 1 g of cell dry weight: how many mmol of each amino acid, nucleotide, sugar polymer, lipid and cofactor, plus an ATP cost for assembly (growth-associated maintenance, GAM).
- **GPR (gene-protein-reaction rule).** The genes that encode the enzyme for a reaction. "A or B" = isozymes; "A and B" = subunits of one complex.
- **Gapfilling.** An algorithm adds the fewest reactions needed for growth. A **gene-less** (gapfilled) reaction has no gene evidence in the genome; it is a hypothesis.
- **GIMME inconsistency score.** How much flux the model must push through reactions whose genes are expressed below the median, to reach 90 % of its maximum growth in a condition. A high score means the model's optimal behaviour fits the measured expression poorly.

## 0. Numbers at a glance

| quantity | value | source file |
|---|---|---|
| *P. chrysosporium* DE genes vs blank (padj < 0.05, abs(log2FC) > 1): SACA / GFCA / cellulose | 17 / 3,787 / 3,177 (all 17 SACA genes are up) | `P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv` (recomputed) |
| CAZymes among the up-regulated genes (JGI `CAZ_anno`): SACA / GFCA / cellulose | 14 / 78 / 77 | `P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv` (recomputed) |
| Model growth on the simulation medium `MaltExtract_aerobic`, acetate re-uptake allowed: blank / cellulose / GFCA / SACA | 1.595371 / 2.795158 / 3.371056 / 3.579007 h-1 | `kbase_pipeline/integration/pc/results_v2/s9_pfba_scenarios.tsv` |
| Same, acetate re-uptake blocked | 1.595371 / 2.795158 / 2.795158 / 2.795158 h-1 (acetate secreted: GFCA 18.0, SACA 24.5 mmol/gDW/h) | same |
| Maximum non-growth ATP, gas exchange not limiting: blank / cellulose / GFCA / SACA | 314.08 / 614.08 / 758.08 / 810.08 mmol ATP/gDW/h | same |
| GIMME inconsistency score: blank / SACA / GFCA / cellulose | 53.3 / 124.8 / 47.6 / 43.6 | `kbase_pipeline/integration/pc/results_v2/s9_gimme.tsv` |
| Degree of substitution (DS) used in the model, SACA / GFCA | 2.45 / 1.8, **placeholders, not measured** | `kbase_pipeline/integration/pc/results_v2/s5_extracellular_reactions.tsv` |
| Model carbon-uptake ceiling (malt extract) | 10 glc-eq/gDW/h of carbohydrate + 3.083 glc-eq/gDW/h of amino acids = 78.5 C-mmol/gDW/h; cellulose / CA substrate: a further 10 glc-eq/gDW/h (placeholder) | `kbase_pipeline/media/README.md`; `kbase_pipeline/integration/pc/README.md` |
| Model growth on the chemically defined medium `KirkDefined_aerobic` | 1.199399 h-1 (1.199177 with thiamine removed) | `kbase_pipeline/integration/pc/results_v2/s8_nutrient_requirements_defined_medium.tsv`; `kbase_pipeline/integration/pc/README.md` |
| bio1 glycogen | 1.430104 mmol glucosyl/gDW = 231.878 mg/gDW | final model JSON (above) |
| bio1 growth-associated ATP (GAM) | 60 mmol ATP/gDW (template value, not calibrated); no non-growth maintenance set | final model JSON |
| Sum of bio1 components | 0.85–0.94 g/gDW depending on the counting convention (section C.2); README: "≈ 0.93" | final model JSON (recomputed) |
| *C. churrovis* anaerobic ATP per glucose (maximum) | 4.0, with products 4 H2 + 2 acetate + 2 CO2; 3.0 without the bifurcating hydrogenase | `kbase_pipeline/integration/cc/results_v2/CCF_s10_glucose_atp_yield.tsv`, `CCF_s10_maxATP_product_spectrum.tsv` |
| *C. churrovis* model growth, `MaltExtract_anaerobic(_hemin)`, recommended variant | 0.450543 h-1 (other variants 0.451941–0.453057); with cellulose 0.454549 (L-cysteine-import-limited) | `kbase_pipeline/integration/cc/results_v2/summary_v2.md` |
| Replicates per condition, inferred from DESeq2 standard errors | SACA : each other group = 4 : 5 (median variance ratio 1.2504) | recomputed from `Pc_DESeq_jgi_08272025.csv`; `kbase_pipeline/expression/README.md` |

## 1. The five known questions, and what the repository already shows

| # | question | what the repository shows | why the model needs it |
|---|---|---|---|
| 1 | Was *C. churrovis* grown in this malt-extract medium, and anaerobically? | Nothing. `C_churrovis/` holds the genome only; its metabolomics and proteomics folders are empty placeholders (`C_churrovis/README.md`). Every *C. churrovis* growth and product number is conditional on this medium (`kbase_pipeline/integration/cc/README.md`, "Open collaborator question"). The recommended model variant also assumes a hemin supplement that is **not** in the malt-extract recipe (section D.4). | Sets every uptake bound of the *C. churrovis* model. |
| 2 | DS (or % acetyl) of SACA and GFCA | Only the words "highly-acetylated" (SACA) and "lowly-acetylated" (GFCA) (`P_chrysosporium/Additonal_info/Experimental_conditions_and_file_info.docx`). The model uses DS 2.45 and 1.8 as placeholders. | DS sets how much acetate each glucose unit releases, and so the model's ranking of the substrates (section A.3, B.3). |
| 3 | Replicates per condition; raw count or TPM matrix | Only DESeq2 summary statistics. The replicate ratio was inferred (4 : 5) but the absolute number was not. `TPM_filtered_DESeq_cazyme_anno_08272025.csv` contains no TPM values (section E). | Per-sample data are needed for proper expression integration and for replicate-level variance. |
| 4 | Strain names (*P. chrysosporium* RP-78? *C. churrovis* strain A?) | No strain name anywhere in the repository (searched for "RP-78", "RP78", "strain", "ATCC", "BKM-F" in `P_chrysosporium/`, `C_churrovis/`, `kbase_pipeline/research/`, `kbase_pipeline/integration/RESULTS_FULL.md` and the READMEs of `integration/pc`, `integration/cc` and `hydrogenosome_cc`). The genomes are JGI Phchr4_2 (GeneCatalog 2021-04-19) and Caecom1 (GeneCatalog 2017-12-13). | The models are built from these two genomes; a different strain would need a check. |
| 5 | Biomass, growth or time-course data | None in the repository. | All absolute growth rates are set by an assumed uptake ceiling (section C). |

## A. Cellulose and cellulose-acetate degradation

### A.1 In plain words

Cellulose and cellulose acetate (CA) are solid polymers that are too large to enter the cell, so the fungus secretes enzymes that cut them into small sugars outside the cell. In the model these steps are written as extracellular reactions (compartment `e0`), each linked to the secreted enzymes that the genome encodes:

1. **Deacetylation (carbohydrate esterases, CE).** In cellulose acetate, many of the three hydroxyl groups on each glucose unit carry an acetyl group. An acetyl esterase hydrolyses the ester and releases acetic acid (acetate + H+), leaving a plain glucose unit. The model assumes this is done by secreted CE1 and CE16 enzymes. Activity of these families on cellulose acetate is an **inference** from their known activity on acetylated plant polysaccharides (flag `CA_INFERENCE` in the dbCAN tables).
2. **Cellulose chain cleavage.**
   - *Cellobiohydrolases (CBH; GH6, GH7)* work from the chain ends and release cellobiose (two glucose units).
   - *Endoglucanases (EG; GH5, GH12, GH45)* cut inside the chain and create new chain ends.
   - *Lytic polysaccharide monooxygenases (LPMO, AA9)* break the chain by oxidation, not hydrolysis. They need O2 and an electron donor. In the model the donor is cellobiose dehydrogenase (CDH, AA3_1), which oxidises cellobiose to cellobionolactone and passes the electrons on.
3. **Cellobiose to glucose (beta-glucosidases, BGL; GH3).** Cellobiose + H2O -> 2 glucose.
4. **Dextrin hydrolysis (GH13 alpha-amylase, GH15 glucoamylase, GH31 alpha-glucosidase).** These break down the malto-oligosaccharides of the malt extract to maltose and glucose.

Glucose and maltose are then taken up and metabolised inside the cell. Acetate released by deacetylation can also be taken up and respired (8 ATP per acetate in this model).

**What the model cannot represent (important for reading the results).**
- CBH and EG are written with the *same* stoichiometry (H2O + 2 glucose units -> cellobiose), so the model cannot tell them apart. In the scenario solutions it uses one or the other arbitrarily (for example GFCA uses EG with acetate re-uptake on and CBH with it off; `s9_pfba_scenarios.tsv`).
- The LPMO reaction carries **zero flux in all 48 scenario solutions** (`s9_pfba_scenarios.tsv`): in a flux balance model it only costs O2 and sugar. Its real benefit, opening the crystalline surface and creating new chain ends, is a rate (kinetic) effect that this kind of model does not contain.
- The model assumes every glucose unit of the solid substrate is equally accessible and that every acetyl group can be removed. There is no rate limit on any step.

### A.2 The model's extracellular reactions (*P. chrysosporium*)

| reaction | step | equation (as in the model) | genes in GPR (families) |
|---|---|---|---|
| `CADEAC_SACA_e0` | deacetylation of SACA | ca_unit_SACA + 2.45 H2O -> glucan_unit + 2.45 acetate + 2.45 H+ | 6 (CE1 x2, CE16 x4) |
| `CADEAC_GFCA_e0` | deacetylation of GFCA | ca_unit_GFCA + 1.8 H2O -> glucan_unit + 1.8 acetate + 1.8 H+ | same 6 |
| `CBH_e0` | cellobiohydrolase | H2O + 2 glucan_unit -> cellobiose | 8 (GH6 x1, GH7 x7) |
| `EG_e0` | endoglucanase | H2O + 2 glucan_unit -> cellobiose | 5 (GH5 x2, GH12 x2, GH45 x1) |
| `LPMO_CDH_e0` | LPMO + CDH (oxidative) | O2 + cellobiose + 2 glucan_unit -> H2O + 2 cellobiono-1,5-lactone | (any of 14 AA9) **and** CDH gene_7349 (AA3_1) |
| `BGL_e0` | beta-glucosidase | H2O + cellobiose -> 2 glucose | 3 (GH3) |
| `DEXEXO_DP2_e0` ... `DP6_e0` | exo-hydrolysis of maltose ... maltohexaose to glucose | e.g. H2O + maltose -> 2 glucose | 5 (GH15 x1, GH31 x4) |
| `DEXENDO_DP4_e0` ... `DP6_e0` | endo-hydrolysis of maltotetraose ... maltohexaose | e.g. H2O + maltotetraose -> 2 maltose | gene_7375 (GH13) |

Source: `kbase_pipeline/integration/pc/results_v2/s5_extracellular_reactions.tsv` (equations, GPRs, families); GPRs come from the `gpr_recommended` column of `kbase_pipeline/full_annotation/dbcan/reaction_mechanism_gprs_Phchr4_2.tsv` (secreted = Phobius signal peptide and no transmembrane segment outside it; Phobius confidence MEDIUM, SignalP 6 / DeepTMHMM not run). "glucan_unit" and "ca_unit" are pseudo-compounds for one anhydroglucose unit of cellulose or of CA. All 14 reactions are element- and charge-balanced with the database formulas.

### A.3 How the degree of substitution (DS) enters the model

The deacetylation reaction is written per anhydroglucose unit of CA:

    ca_unit + DS H2O -> glucan_unit + DS acetate + DS H+

So DS is the number of acetate molecules released per glucose unit (maximum 3). The model uses **SACA DS = 2.45** and **GFCA DS = 1.8**. These are **placeholders, not measurements** (`s5_extracellular_reactions.tsv`, notes column: "PLACEHOLDER DS (not measured; collaborator to provide)").

Consequences in the model (`kbase_pipeline/integration/pc/results_v2/s5_substrate_atp.tsv`, `s5_deacetylation_atp_check.tsv`):
- ATP per glucose unit, aerobic: cellulose glucan_unit 30.0; GFCA ca_unit 44.4 = 30 + 1.8 x 8.0; SACA ca_unit 49.6 = 30 + 2.45 x 8.0. The extra ATP is exactly DS x 8 ATP from respiring the released acetate.
- Deacetylation itself makes no ATP (difference between the CA unit and glucan unit + DS acetate fed together = 0.0, aerobic and anaerobic).
- Anaerobically every substrate gives 2.0 ATP per glucose unit and acetate is not used.

**What we need:** measured DS (or % acetyl by weight) of both materials, ideally also the substitution pattern (C2 / C3 / C6) and any plasticiser or additive content, and the physical form (powder, film, particle size).

### A.4 Gene table for every enzyme in the model's extracellular GPRs (*P. chrysosporium*), with DESeq2 results

All model-GPR genes of each mechanism are listed. For the CE (acetyl esterase) mechanism, the CE candidates that did **not** enter the model are also listed (not secreted by Phobius, or CE4, a low-confidence family whose fungal members are mostly chitin deacetylases). "baseMean" = DESeq2 mean normalised count over all samples.

| mechanism | gene | JGI protein ID | CAZy family (subfamily) | secreted | in model GPR | baseMean | SACA vs blank log2FC | padj | GFCA vs blank log2FC | padj | cellulose vs blank log2FC | padj | flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CE acetyl esterase | gene_5838 | 6306464 | CE1 | N | N | 4,762 | +0.14 | 1.000 | **-1.12** | 0.010 | +0.66 | 0.154 |  |
| CE acetyl esterase | gene_6514 | 6317811 | CE1 | Y | Y | 5,323 | +2.22 | 1.000 | **-3.21** | 0.003 | **-2.31** | 0.040 | family from JGI annotation only |
| CE acetyl esterase | gene_7903 | 6321706 | CE1 | Y | Y | 2,174 | **+2.73** | 0.002 | -1.12 | 0.060 | **-1.75** | 0.003 | family from JGI annotation only |
| CE acetyl esterase | gene_1134 | 6255665 | CE16 | N | N | 493 | +0.20 | 1.000 | **-1.29** | 9.0e-08 | -0.32 | 0.238 |  |
| CE acetyl esterase | gene_2080 | 6270122 | CE16 | N | N | 4,183 | -0.09 | 1.000 | -0.17 | 0.265 | -0.14 | 0.378 |  |
| CE acetyl esterase | gene_2081 | 6270137 | CE16 | N | N | 3,733 | +0.06 | 1.000 | **+2.08** | 6.2e-37 | **+2.57** | 1.8e-56 |  |
| CE acetyl esterase | gene_2190 | 6272099 | CE16 | Y | Y | 824 | **+3.00** | 0.012 | -0.34 | 0.682 | **+2.22** | 0.002 |  |
| CE acetyl esterase | gene_4994 | 6423020 | CE16 | Y | Y | 28 | +1.67 | 1.000 | **-4.26** | 3.4e-04 | -1.35 | 0.227 |  |
| CE acetyl esterase | gene_4996 | 6155368 | CE16 | Y | Y | 42 | +1.49 | 1.000 | +1.30 | 0.099 | **+3.78** | 2.4e-07 | absent from TPM_filtered file |
| CE acetyl esterase | gene_7027 | 6287992 | CE16 | Y | Y | 169 | **+3.50** | 0.005 | +1.17 | 0.158 | +1.02 | 0.236 |  |
| CE acetyl esterase | gene_232 | 6240490 | CE4, low-confidence family | N | N | 12,557 | -0.26 | 1.000 | **+1.42** | 9.3e-05 | **+2.25** | 3.4e-10 | SP + C-terminal TM (cell-surface anchor?); family from JGI annotation only |
| CE acetyl esterase | gene_2644 | 5052853 | CE4, low-confidence family | N | N | 253 | +0.05 | 1.000 | -0.72 | 0.037 | +0.40 | 0.283 |  |
| CE acetyl esterase | gene_3322 | 6204373 | CE4, low-confidence family | N | N | 11,844 | -0.10 | 1.000 | +0.69 | 2.0e-04 | +0.12 | 0.590 | SP + C-terminal TM (cell-surface anchor?); family from JGI annotation only |
| CE acetyl esterase | gene_5874 | 6307329 | CE4, low-confidence family | N | N | 7,709 | +0.07 | 1.000 | +0.09 | 0.689 | -0.22 | 0.275 | SP + C-terminal TM (cell-surface anchor?); family from JGI annotation only |
| CE acetyl esterase | gene_7793 | 6320122 | CE4, low-confidence family | N | N | 19,762 | -0.14 | 1.000 | +0.69 | 4.6e-04 | -0.02 | 0.930 | family from JGI annotation only |
| CBH | gene_2103 | 6270442 | GH6 | Y | Y | 4,459 | +1.55 | 0.865 | **-1.64** | 0.015 | **-2.06** | 0.002 |  |
| CBH | gene_258 | 4685949 | GH7 | Y | Y | 384 | +0.33 | 1.000 | **+3.61** | 4.2e-07 | **+3.18** | 1.2e-05 |  |
| CBH | gene_260 | 6240801 | GH7 | Y | Y | 384 | +0.28 | 1.000 | **+3.50** | 3.6e-05 | **+3.58** | 3.1e-05 |  |
| CBH | gene_3334 | 6389728 | GH7 | Y | Y | 122 | +0.05 | 1.000 | **-1.49** | 2.3e-06 | -0.97 | 0.003 |  |
| CBH | gene_3732 | 4147120 | GH7 | Y | Y | 2,066 | +2.87 | 0.147 | -1.45 | 0.093 | -1.44 | 0.104 |  |
| CBH | gene_11048 | 6369114 | GH7 | Y | Y | 839 | +0.20 | 1.000 | -0.20 | 0.562 | -0.15 | 0.681 |  |
| CBH | gene_11052 | 4285573 | GH7 | Y | Y | 554 | -0.05 | 1.000 | **-1.05** | 3.7e-06 | -0.34 | 0.179 |  |
| CBH | gene_11053 | 6369164 | GH7 | Y | Y | 69 | -0.17 | 1.000 | **-1.39** | 6.3e-06 | -0.76 | 0.015 |  |
| EG | gene_7427 | 6294504 | GH12 | Y | Y | 3,038 | **+3.53** | 1.3e-06 | -0.20 | 0.775 | -1.17 | 0.056 |  |
| EG | gene_8718 | 5614446 | GH12 | Y | Y | 157 | +0.01 | 1.000 | -0.69 | 0.097 | **-1.03** | 0.013 |  |
| EG | gene_4671 | 6225233 | GH45 (GH45_3) | Y | Y | 388 | **+2.45** | 0.016 | +0.37 | 0.581 | +0.31 | 0.654 | family from JGI annotation only |
| EG | gene_5841 | 6306490 | GH5 (GH5_5) | Y | Y | 519 | +0.08 | 1.000 | -0.41 | 0.534 | -0.06 | 0.944 |  |
| EG | gene_9334 | 6342173 | GH5 (GH5_5) | Y | Y | 1,511 | +1.79 | 0.237 | -0.40 | 0.516 | +0.53 | 0.393 |  |
| LPMO (AA9) | gene_117 | 4666479 | AA9 | Y | Y | 680 | **+5.31** | 0.001 | **+4.55** | 2.4e-05 | **+3.73** | 7.4e-04 |  |
| LPMO (AA9) | gene_555 | 6245968 | AA9 | Y | Y | 5,344 | **+4.59** | 7.7e-04 | -0.92 | 0.365 | **-2.18** | 0.024 |  |
| LPMO (AA9) | gene_2922 | 4020447 | AA9 | Y | Y | 1,051 | +1.83 | 0.254 | +0.65 | 0.289 | +0.78 | 0.206 |  |
| LPMO (AA9) | gene_2924 | 4020689 | AA9 | Y | Y | 551 | +0.17 | 1.000 | **-1.39** | 9.9e-07 | -0.22 | 0.506 |  |
| LPMO (AA9) | gene_2927 | 6198566 | AA9 | Y | Y | 37,160 | -0.10 | 1.000 | **+1.74** | 1.1e-11 | **+1.18** | 8.1e-06 |  |
| LPMO (AA9) | gene_4127 | 6107262 | AA9 | Y | Y | 8,522 | +0.37 | 1.000 | **+1.82** | 9.4e-08 | **+1.02** | 0.004 |  |
| LPMO (AA9) | gene_4945 | 6411755 | AA9 | Y | Y | 570 | +0.26 | 1.000 | **-2.96** | 7.3e-21 | **-2.73** | 7.6e-18 |  |
| LPMO (AA9) | gene_8090 | 6324151 | AA9 | Y | Y | 10,142 | +0.14 | 1.000 | **+1.29** | 2.0e-08 | +0.88 | 2.0e-04 |  |
| LPMO (AA9) | gene_8886 | 5632188 | AA9 | Y | Y | 466 | +3.16 | 0.084 | +1.58 | 0.077 | **+2.05** | 0.022 |  |
| LPMO (AA9) | gene_8937 | 6120337 | AA9 | Y | Y | 24 | +4.08 | 0.403 | **+3.96** | 0.004 | **+4.86** | 3.7e-04 | absent from TPM_filtered file |
| LPMO (AA9) | gene_8938 | 6428572 | AA9 | Y | Y | 105 | +3.15 | 0.649 | +1.61 | 0.209 | +1.94 | 0.133 |  |
| LPMO (AA9) | gene_8939 | 5638821 | AA9 | Y | Y | 154 | +0.17 | 1.000 | **+1.84** | 8.8e-04 | -0.14 | 0.851 |  |
| LPMO (AA9) | gene_11470 | 6375382 | AA9 | Y | Y | 908 | +0.48 | NA | +0.31 | NA | -0.74 | NA | Cook's outlier: padj NA, LFC valid; absent from TPM_filtered file |
| LPMO (AA9) | gene_11505 | 6375896 | AA9 | Y | Y | 199 | +0.25 | 1.000 | -0.43 | 0.061 | +0.04 | 0.878 |  |
| CDH (LPMO electron donor) | gene_7349 | 6293230 | AA3 (AA3_1) | Y | Y | 538 | +2.42 | 0.190 | **+2.02** | 0.005 | **+1.52** | 0.044 |  |
| BGL | gene_20 | 6236997 | GH3 | Y | Y | 1,074 | +0.65 | 1.000 | **+1.34** | 3.1e-04 | **+1.71** | 4.3e-06 |  |
| BGL | gene_1062 | 6254490 | GH3 | Y | Y | 22,184 | -0.14 | 1.000 | +0.50 | 0.300 | +0.08 | 0.897 |  |
| BGL | gene_5980 | 5366833 | GH3 | Y | Y | 366 | +0.02 | 1.000 | **-3.17** | 1.4e-14 | **-2.35** | 1.8e-08 |  |
| dextrin | gene_7375 | 6293771 | GH13 (GH13_32) | Y | Y | 3,760 | -0.04 | 1.000 | +1.36 | 0.182 | +0.44 | 0.710 |  |
| dextrin | gene_7884 | 6321431 | GH15 | Y | Y | 3,788 | +0.61 | 1.000 | -0.90 | 0.017 | -0.07 | 0.883 |  |
| dextrin | gene_2664 | 6279726 | GH31 (GH31_1) | Y | Y | 14,685 | +0.10 | 1.000 | -0.79 | 0.105 | **-1.50** | 0.001 |  |
| dextrin | gene_4165 | 6217047 | GH31 (GH31_1) | Y | Y | 2,091 | -0.63 | 1.000 | **-1.99** | 1.1e-04 | -0.94 | 0.092 |  |
| dextrin | gene_4169 | 6217183 | GH31 (GH31_1) | Y | Y | 21,031 | -0.19 | 1.000 | +0.57 | 0.025 | +0.27 | 0.335 |  |
| dextrin | gene_4187 | 6217434 | GH31 (GH31_1) | Y | Y | 11,541 | +0.74 | 1.000 | +0.46 | 0.314 | +0.20 | 0.701 |  |

Sources: genes, families, secretion and GPR membership `kbase_pipeline/full_annotation/dbcan/reaction_mechanism_genes_Phchr4_2.tsv` (column `in_gpr_recommended`), `secretion_Phchr4_2.tsv`; protein IDs `kbase_pipeline/trackB_v2/results/Phchr4_2.proteinId_to_gene.tsv`; DESeq2 values `P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv`. The 8 CBH genes are a family-level call: GH6/GH7 also contain endoglucanases (flag `FAMILY_LEVEL_CBH`). BGL gene_10423 (GH3, JGI "beta-xylosidase") and GH31 gene_7072 (ER glucosidase II) were excluded upstream.

### A.5 Which carbohydrate-esterase candidates respond to SACA and to GFCA

**Data (from the table above and the table below).**
- **On SACA**, 3 of the 6 secreted CE genes in the model GPR are significantly up: **gene_7903** (CE1, "acetyl xylan esterase", protein 6321706) log2FC +2.73, padj 0.0018; **gene_2190** (CE16, protein 6272099) +3.00, padj 0.012; **gene_7027** (CE16, protein 6287992) +3.50, padj 0.0051. These 3 are among the only 17 DE genes on SACA (section B.2). gene_6514 (CE1) is +2.22 but padj 1.0.
- **On GFCA**, **none** of the 6 secreted model CE genes is up. Two are significantly **down**: gene_6514 (CE1) -3.21, padj 0.0027, and gene_4994 (CE16) -4.26, padj 0.00034; gene_7903 is -1.12 (padj 0.060).
- The CE-family genes that **are** up on GFCA are outside the model's secreted set: **gene_2081** (CE16, protein 6270137, no Phobius signal peptide) +2.08, padj 6.2e-37 (also +2.57 on cellulose); **gene_232** (CE4, protein 6240490, signal peptide plus a C-terminal transmembrane segment, so probably cell-surface anchored; CE4 is mostly chitin deacetylases) +1.42, padj 9.3e-05; **gene_7094** (CE9, protein 6289101, "Metallo-dependent hydrolase"; CE9 is the N-acetylglucosamine-6-phosphate deacetylase family, normally intracellular: CAZy family definition, background knowledge) +2.84, padj 7.4e-06.
- On cellulose, two model CE genes are up: gene_2190 (+2.22, padj 0.0020) and gene_4996 (CE16 "GDSL lipase/esterase", +3.78, padj 2.4e-07).
- The GIMME analysis agrees: in GFCA the deacetylation reaction `CADEAC_GFCA_e0` is one of the reactions whose genes are below the expression threshold but which the model is forced to use (`kbase_pipeline/integration/pc/results_v2/s9_gimme.tsv`, column `required_penalised`).

**Inference (three readings, not tested).** If GFCA is degraded about as well as cellulose (its transcriptome resembles cellulose; section B.1), then either (a) GFCA is deacetylated by an enzyme outside this CE1/CE16 set (for example the induced but non-secreted-by-prediction CE16 gene_2081, whose signal peptide may have been missed, or a non-CAZy esterase/lipase), (b) deacetylation happened early and the esterase genes were already switched off at the sampling time, or (c) at low DS enough unsubstituted glucose runs exist for cellulases to act without much deacetylation. Conversely, on SACA the fungus does induce three secreted esterases but not the main cellulase programme. A time course with esterase activity and acetate release (section B.6) would separate these readings.

All CE-family genes in the *P. chrysosporium* genome (dbCAN strict hits plus the JGI CAZy annotation):

| gene | JGI protein ID | CE family | JGI product name | secreted (Phobius) | in model CE GPR | SACA vs blank log2FC | padj | GFCA vs blank log2FC | padj | cellulose vs blank log2FC | padj |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gene_232 | 6240490 | CE4 | carbohydrate esterase family 4 protein | N | N | -0.26 | 1.000 | **+1.42** | 9.3e-05 | **+2.25** | 3.4e-10 |
| gene_2080 | 6270122 | CE16 | hypothetical protein | N | N | -0.09 | 1.000 | -0.17 | 0.265 | -0.14 | 0.378 |
| gene_2081 | 6270137 | CE16 | hypothetical protein | N | N | +0.06 | 1.000 | **+2.08** | 6.2e-37 | **+2.57** | 1.8e-56 |
| gene_2190 | 6272099 | CE16 | hypothetical protein | Y | Y | **+3.00** | 0.012 | -0.34 | 0.682 | **+2.22** | 0.002 |
| gene_3322 | 6204373 | CE4 | carbohydrate esterase family 4 protein | N | N | -0.10 | 1.000 | +0.69 | 2.0e-04 | +0.12 | 0.590 |
| gene_4994 | 6423020 | CE16 | hypothetical protein | Y | Y | +1.67 | 1.000 | **-4.26** | 3.4e-04 | -1.35 | 0.227 |
| gene_4996 | 6155368 | CE16 | GDSL lipase/esterase | Y | Y | +1.49 | 1.000 | +1.30 | 0.099 | **+3.78** | 2.4e-07 |
| gene_5805 | 6305790 | CE15 | glucuronoyl esterase | Y | N | +1.61 | 0.314 | +0.17 | 0.780 | +0.90 | 0.100 |
| gene_5838 | 6306464 | CE1 | carbohydrate esterase family 1 protein | N | N | +0.14 | 1.000 | **-1.12** | 0.010 | +0.66 | 0.154 |
| gene_5874 | 6307329 | CE4 | glycoside hydrolase/deacetylase | N | N | +0.07 | 1.000 | +0.09 | 0.689 | -0.22 | 0.275 |
| gene_6514 | 6317811 | CBM1;CE1 | acetyl xylan esterase | Y | Y | +2.22 | 1.000 | **-3.21** | 0.003 | **-2.31** | 0.040 |
| gene_7027 | 6287992 | CE16 | hypothetical protein | Y | Y | **+3.50** | 0.005 | +1.17 | 0.158 | +1.02 | 0.236 |
| gene_7094 | 6289101 | CE9 | Metallo-dependent hydrolase | not predicted (not a candidate of any reaction group) | N | +0.25 | 1.000 | **+2.84** | 7.4e-06 | **+4.38** | 3.0e-12 |
| gene_7793 | 6320122 | CE4 | carbohydrate esterase family 4 protein | N | N | -0.14 | 1.000 | +0.69 | 4.6e-04 | -0.02 | 0.930 |
| gene_7903 | 6321706 | CE1 | acetyl xylan esterase | Y | Y | **+2.73** | 0.002 | -1.12 | 0.060 | **-1.75** | 0.003 |
| gene_8572 | 6331140 | CE8 | carbohydrate esterase family 8 protein | not predicted (not a candidate of any reaction group) | N | -0.31 | 1.000 | **-2.05** | 2.3e-12 | **-1.21** | 5.6e-05 |
| gene_11628 | 4381412 | CE8 | Pectin lyase fold/virulence factor | not predicted (not a candidate of any reaction group) | N | +1.00 | 1.000 | **-1.88** | 4.6e-04 | -0.40 | 0.518 |
| gene_12136 | 4426359 | CBM1;CE15 | hypothetical protein | Y | N | +2.41 | 0.065 | **-1.33** | 0.045 | -1.25 | 0.066 |

Sources: `kbase_pipeline/full_annotation/dbcan/gene_families_Phchr4_2.tsv` (column `families_merged`), `secretion_Phchr4_2.tsv`, `Pc_DESeq_jgi_08272025.csv`. Phobius was run only on candidates of a reaction group, so CE8, CE9 and CE15 genes have no secretion call. *P. chrysosporium* has no CE5 (cutinase) gene: the CE5 HMM returns 0 rows at c-Evalue <= 1e-15 (`kbase_pipeline/full_annotation/dbcan/README.md`).


### A.6 Comparison: *C. churrovis* (no transcriptome)

*C. churrovis* is anaerobic, so the model has **no LPMO/CDH reaction** (AA9 needs O2). Gut fungi assemble cellulases into a cellulosome through dockerin domains, so the model replaces separate CBH and EG reactions with one reaction `CELLULASE_e0` whose GPR is (any CBH gene) **and** (any EG gene). The deacetylation reactions use the same placeholder DS values (2.45 / 1.8) as *P. chrysosporium*. There are no expression data for this organism.

| model reaction | family | genes (gene_N = JGI protein ID; * = no Phobius signal peptide; d = dockerin domain PF02013) |
|---|---|---|
| CBH part of `CELLULASE_e0` | GH48 | gene_2508=162374 d, gene_5775=417587 d, gene_5787=400904 d, gene_5788=621773 d, gene_5842=623630 d, gene_8688=625070 |
| CBH part of `CELLULASE_e0` | GH6 | gene_1359=522681 d, gene_4813=263126 d, gene_5515=402088*, gene_5517=452806, gene_6991=454962 d, gene_10035=456122 d, gene_10443=434870 d, gene_12067=463370 d, gene_13447=437239 d, gene_23051=424724 d |
| EG part of `CELLULASE_e0` | GH45 | gene_2819=519230, gene_4842=417014 d, gene_7010=419597, gene_7946=519729 d, gene_7947=456043 d, gene_9801=421053 d, gene_10509=422713 d, gene_13313=462963 d, gene_16292=629647 d, gene_23977=633620 d |
| EG part of `CELLULASE_e0` | GH5 | gene_1645=445740 d, gene_2209=620628 d, gene_2220=523322 d, gene_3808=396033, gene_4253=432020, gene_6107=431379 d, gene_6393=525528 d, gene_6449=453342 d, gene_6670=419287, gene_8487=68170 d, gene_8488=624134 d, gene_14801=628646 d, gene_21553=470987 d |
| EG part of `CELLULASE_e0` | GH9 | gene_80=618519 d, gene_2782=620335 d, gene_2785=488607 d, gene_3395=523000 d, gene_3396=620163 d, gene_5227=622075 d, gene_8724=434958 d, gene_8779=624940 d |
| `BGL_e0` | GH1 | gene_3015=223378, gene_3016=448933, gene_6264=623220, gene_6265=433339, gene_10885=157167, gene_20583=466317 |
| `BGL_e0` | GH3 | gene_622=518852 d, gene_6686=623289, gene_7775=56904, gene_11812=627289, gene_11960=105877, gene_12802=465561, gene_25104=629964 |
| `DEXEXO_DP2-6_e0` | GH31 | gene_1139=444194 |
| `DEXENDO_DP4-6_e0` | GH13 | gene_3367=446159 |
| `CADEAC_SACA_e0` / `CADEAC_GFCA_e0` | CE1 | gene_2261=523353 d, gene_4356=250097, gene_5897=246743, gene_6148=456103, gene_6149=69273, gene_6150=624180, gene_6151=581171, gene_6160=434246, gene_7558=435797 d, gene_8016=457122, gene_8275=458708 d, gene_9328=529032, gene_11477=423038 d, gene_14618=408374, gene_14734=628892*, gene_19200=476562*, gene_19415=556840 |
| `CADEAC_SACA_e0` / `CADEAC_GFCA_e0` | CE16 | gene_1963=446115 d, gene_14418=626868, gene_17120=499875, gene_23915=627520, gene_25991=532037, gene_27353=531186 |

Gene counts per GPR: CBH 16, EG 31, BGL 13, dextrin exo 1 (GH31 gene_1139), dextrin endo 1 (GH13 gene_3367), CE 23 (CE1 + CE16). For comparison, *P. chrysosporium*: CBH 8, EG 5, BGL 3, dextrin 6, CE 6, plus 14 AA9 and 1 CDH.

Sources: `kbase_pipeline/integration/cc/results_v2/CCF_s5_cazyme_layer.tsv`, `CCF_s5_truncated_model_genes.tsv`; `kbase_pipeline/full_annotation/dbcan/reaction_mechanism_genes_Caecom1.tsv`, `secretion_Caecom1.tsv`; protein IDs `kbase_pipeline/trackB_v2/results/Caecom1.proteinId_to_gene.tsv`. Genes marked * without a dockerin flag (gene_5515 GH6 "exocellobiohydrolase CbhB", gene_14734 and gene_19200 CE1) are **truncated JGI gene models** added without the secretion gate (gene_5515 starts with Lys and probably lacks its N-terminus, so a signal peptide cannot be seen). gene_3808 and gene_6670 (GH5) are also truncated models; their dockerin status is unknown, not absent (`kbase_pipeline/full_annotation/dbcan/README.md`, caveat 6).

In the *C. churrovis* model, cellulose barely raises growth (0.450543 -> 0.454549 h-1, recommended variant), because growth is then capped by L-cysteine import (section D.3); the model uses only 2.92 of the 10 glc-eq/gDW/h of cellulose offered (`kbase_pipeline/integration/cc/results_v2/CCF_s10_scenarios.tsv`, `uptakes` column, `EX_glucan_unit_e0`). Cellulose mainly raises the possible fermentation output (section D.1).


## B. The discrepancy between the transcriptome and the stoichiometric model

### B.1 What the transcriptome shows

The fungus responds strongly to GFCA and to cellulose and hardly at all to SACA. In expression terms SACA looks like the no-substrate blank and GFCA looks like cellulose.

| contrast | DE genes (padj < 0.05, abs(log2FC) > 1) | up | down | CAZymes up (JGI `CAZ_anno`) | CAZymes up (dbCAN strict or JGI) | CAZymes down (JGI `CAZ_anno`) |
|---|---|---|---|---|---|---|
| SACA_v_blank | 17 | 17 | 0 | 14 | 14 | 0 |
| GFCA_v_blank | 3,787 | 1,737 | 2,050 | 78 | 82 | 108 |
| cellulose_v_blank | 3,177 | 1,768 | 1,409 | 77 | 82 | 62 |
| cellulose_v_SACA | 3,163 | 1,678 | 1,485 | 64 | 68 | 84 |
| GFCA_v_SACA | 3,717 | 1,623 | 2,094 | 72 | 75 | 121 |
| GFCA_v_cellulose | 1,361 | 292 | 1,069 | 11 | 12 | 53 |

Sources: recomputed from `P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv` (11,811 genes); CAZyme labels from the `CAZ_anno` column of `TPM_filtered_DESeq_cazyme_anno_08272025.csv` (356 annotated genes; only genes kept in that file can be counted) and from `kbase_pipeline/full_annotation/dbcan/gene_families_Phchr4_2.tsv` (`families_merged`). 20 genes have padj = NA (Cook's outliers) and are not counted as DE.

Further evidence that SACA ≈ blank and GFCA ≈ cellulose (`kbase_pipeline/expression/README.md`, reconstructed per-condition expression): correlation of log2 expression SACA~blank 0.990 and GFCA~cellulose 0.966, against 0.87–0.89 for the other pairs; genes with |Δlog2| > 1 vs blank: SACA 171, GFCA 3,100, cellulose 2,607.

### B.2 The 17 genes that respond to SACA

All 17 are up-regulated; 14 are CAZymes. They include 2 LPMOs (AA9), the 2 model endoglucanases gene_7427 (GH12) and gene_4671 (GH45), a GH11 xylanase and the 3 secreted esterases of section A.5. Several of them are significantly **down** on GFCA and/or cellulose (bold negative values), so the SACA response is a small, specific set and not a weak version of the cellulose programme. The main GH7 cellobiohydrolases induced on GFCA and cellulose (gene_258 +3.61 / +3.18, gene_260 +3.50 / +3.58) are not changed on SACA (+0.33, +0.28; section A.4).

| gene | JGI protein ID | JGI product name | CAZy (JGI `CAZ_anno`) | in model extracellular GPR | baseMean | SACA vs blank log2FC | padj | GFCA vs blank log2FC | padj | cellulose vs blank log2FC | padj |
|---|---|---|---|---|---|---|---|---|---|---|---|
| gene_117 | 4666479 | Glycosyl hydrolase family 61-domain containing protein | AA9 | LPMO | 680 | **+5.31** | 0.001 | **+4.55** | 2.4e-05 | **+3.73** | 7.4e-04 |
| gene_555 | 6245968 | Glycoside hydrolase | AA9 | LPMO | 5,344 | **+4.59** | 7.7e-04 | -0.92 | 0.365 | **-2.18** | 0.024 |
| gene_5143 | 6232824 | endo-1,4-B-xylanase B | CBM1; GH11 | - | 771 | **+4.35** | 4.4e-07 | **+2.78** | 4.7e-05 | **+1.62** | 0.025 |
| gene_7427 | 6294504 | glycoside hydrolase family 12 protein | GH12 | EG | 3,038 | **+3.53** | 1.3e-06 | -0.20 | 0.775 | -1.17 | 0.056 |
| gene_7027 | 6287992 | hypothetical protein | CE16 | CE | 169 | **+3.50** | 0.005 | +1.17 | 0.158 | +1.02 | 0.236 |
| gene_6871 | 6085212 | NAD(P)-binding protein | - | - | 150 | **+3.04** | 2.3e-09 | +0.71 | 0.121 | +0.79 | 0.092 |
| gene_2190 | 6272099 | hypothetical protein | CE16 | CE | 824 | **+3.00** | 0.012 | -0.34 | 0.682 | **+2.22** | 0.002 |
| gene_7903 | 6321706 | acetyl xylan esterase | CE1 | CE | 2,174 | **+2.73** | 0.002 | -1.12 | 0.060 | **-1.75** | 0.003 |
| gene_6845 | 6415017 | galactose mutarotase-like protein | - | - | 1,974 | **+2.52** | 0.016 | **-2.39** | 6.6e-05 | **-1.72** | 0.006 |
| gene_10974 | 6367984 | Pectin lyase fold/virulence factor | GH28 | - | 2,054 | **+2.46** | 0.016 | **-2.31** | 7.3e-05 | **-1.91** | 0.001 |
| gene_4671 | 6225233 | endoglucanase V-like protein | GH45_3 | EG | 388 | **+2.45** | 0.016 | +0.37 | 0.581 | +0.31 | 0.654 |
| gene_2744 | 6280767 | beta-glucosidase | GH3 | - | 1,677 | **+2.43** | 6.5e-13 | **+1.83** | 1.8e-10 | **+1.33** | 6.1e-06 |
| gene_7898 | 6321616 | Glycoside hydrolase superfamily | CBM1; GH5_7 | - | 1,061 | **+2.29** | 8.5e-13 | **-1.58** | 1.6e-08 | **-1.68** | 2.7e-09 |
| gene_1831 | 6265406 | galactan 1,3-beta-galactosidase | GH43_24 | - | 304 | **+2.10** | 2.8e-04 | **-1.16** | 0.005 | -0.90 | 0.038 |
| gene_6883 | 6286310 | glycoside hydrolase family 3 protein | GH3 | - | 5,825 | **+1.93** | 0.004 | **+3.19** | 6.0e-15 | **+3.19** | 9.1e-15 |
| gene_8033 | 5516274 | expressed protein | - | - | 386 | **+1.60** | 0.002 | -0.63 | 0.081 | **-1.62** | 3.9e-06 |
| gene_11915 | 6378475 | glycoside hydrolase | GH5_22 | - | 3,144 | **+1.23** | 0.030 | **+2.74** | 8.9e-21 | **+2.85** | 3.8e-22 |

Source: `Pc_DESeq_jgi_08272025.csv`; names and `CAZ_anno` from `TPM_filtered_DESeq_cazyme_anno_08272025.csv`; protein IDs from `Phchr4_2.proteinId_to_gene.tsv`.

**Inference.** This pattern fits an initial attack on SACA (LPMOs, endoglucanases and esterases that are expressed at some basal level or induced by a weak signal) that never releases enough soluble sugar to switch on the full cellulolytic programme. It is not proof that SACA is degraded at all.


### B.3 What the model predicts for the same four conditions

**Set-up.** Simulation medium `MaltExtract_aerobic` (section C.1). In the substrate conditions the model may additionally take up 10 glc-eq/gDW/h of cellulose, GFCA or SACA. This substrate supply is a **placeholder**, as is DS. Each condition was solved with and without allowing the released acetate to be taken back up.

| readout (model v2) | blank | cellulose | GFCA | SACA |
|---|---|---|---|---|
| growth, acetate re-uptake allowed (h-1) | 1.595371 | 2.795158 | 3.371056 | 3.579007 |
| growth, acetate re-uptake blocked (h-1) | 1.595371 | 2.795158 | 2.795158 | 2.795158 |
| acetate secreted when re-uptake is blocked (mmol/gDW/h) | 0 | 0 | 18.0 (= 10 x 1.8) | 24.5 (= 10 x 2.45) |
| O2 uptake / CO2 release at maximum growth, re-uptake allowed (mmol/gDW/h) | 22.40 / 23.22 | 39.49 / 41.65 | 54.89 / 57.69 | 60.45 / 63.48 |
| maximum ATP for maintenance (no growth), gas exchange not limiting, re-uptake allowed (mmol ATP/gDW/h) | 314.08 | 614.08 | 758.08 | 810.08 |
| same, re-uptake blocked | 314.08 | 614.08 | 614.08 | 614.08 |
| same, O2 and CO2 exchange capped at 100 mmol/gDW/h | 314.08 | 506.94 | 506.94 | 506.94 (all O2-limited) |
| GIMME inconsistency score (threshold = median score 5.57, growth >= 0.9 x max) | 53.3 | 43.6 | 47.6 | **124.8** |
| GIMME: low-expression reactions that must carry flux | 159 | 96 | 84 | 157 |
| E-Flux growth at vmax 10,000 (expression-capped fluxes; h-1) | 0.738 | 0.467 | 0.591 | 0.700 |

Sources: `kbase_pipeline/integration/pc/results_v2/s9_pfba_scenarios.tsv` (growth, exchanges, ATP), `s9_gimme.tsv`, `s9_eflux_shared_pfba_agreement.tsv`; `kbase_pipeline/integration/pc/README.md` ("Determinism and acceptance", s9 bullet). The same numbers are in the brief given to me, except that the brief did not mention that the SACA ≥ GFCA ranking needs acetate re-uptake.

**How to read it.**
- **Growth and ATP rank SACA > GFCA > cellulose > blank only because acetate is extra carbon.** The increments are exactly proportional to the placeholder DS: GFCA adds 0.5759 h-1 and SACA 0.7838 h-1 over cellulose (ratio 0.735 = 1.8 / 2.45); ATP adds 144 = 10 x 1.8 x 8 and 196 = 10 x 2.45 x 8. With acetate re-uptake blocked, the three substrates are identical.
- **GIMME says the model's SACA optimum fits the SACA transcriptome worst** (124.8, more than twice any other condition): to grow as the model wants on SACA, it must run many reactions whose genes are lowly expressed in the SACA samples. GFCA and cellulose fit better than blank. (Caveat from `kbase_pipeline/integration/pc/README.md`: the score scales with total flux, and expression integration is partly circular because the expression is the response.)
- In GFCA, the deacetylation and CBH reactions are among the low-expression reactions GIMME is forced to use; in cellulose, EG is (`s9_gimme.tsv`, `required_penalised`).

### B.4 Why the model ranks SACA at or above GFCA

1. **Stoichiometry.** Every acetyl group removed becomes an acetate that the cell can respire for 8 ATP. More acetyl groups (higher DS) means more carbon and energy per glucose unit, so the model prefers SACA (assumed DS 2.45) to GFCA (1.8).
2. **No rate limits and full accessibility.** The model assumes the substrate is fully available at the placeholder rate of 10 glc-eq/gDW/h, that the esterase can remove every acetyl group, and that nothing (crystallinity, substitution, enzyme amount, induction) slows any step. A flux balance model contains no kinetics, so it cannot represent "this substrate is hard to attack".
3. **Acetate re-uptake.** If the fungus does not take up the acetate (or it is not released), the advantage disappears.

The ranking is therefore a consequence of two assumptions (complete deacetylation and acetate re-assimilation), not a prediction about the organism. `kbase_pipeline/extracellular_gapfill_pc/README.md` (section "SACA vs GFCA") sketches, but does not implement, a dynamic model in which the deacetylation rate falls with DS and cellulase access depends on the remaining substitution; it needs the data listed in B.6.

### B.5 Likely biological reasons why the fungus does not use SACA (all **inference**, to discuss with the collaborators)

| possible reason | plain explanation | supporting observation in the data | status |
|---|---|---|---|
| Steric / accessibility limit of highly substituted CA | At DS near 2.5 almost every glucose carries acetyl groups. Cellulases need runs of unsubstituted glucose to bind and cut, so they cannot attack the chain until esterases have cleared it. | Main GH7 CBH genes not induced on SACA (A.4). | inference (background knowledge on CA biodegradability; not tested here) |
| Deacetylation is the slow first step | The esterase must act on an insoluble ester surface first. If it is slow, little sugar is released and growth on SACA stays at the blank level. | 3 secreted esterases are induced on SACA (A.5), but no broad response. | inference |
| No induction signal | Fungal cellulase programmes are switched on by soluble products of cellulose (cellobiose, cellodextrins, sophorose). If the first attack releases almost none, the programme never starts. | SACA: 17 DE genes vs 3,177 for cellulose; SACA ≈ blank overall. | inference (the induction mechanism is background knowledge) |
| Esterase specificity | The CE1 / CE16 enzymes (annotated "acetyl xylan esterase") may not accept cellulose acetate, or only some acetyl positions (C2, C3, C6). | Model CE genes are not induced on GFCA (A.5); activity of CE1 / CE16 on CA is itself an inference. | inference |
| Different materials, not only different DS | SACA and GFCA come from different suppliers; particle size, surface area, crystallinity and additives (plasticisers) may differ. | Only "highly" vs "lowly acetylated" is documented (`Experimental_conditions_and_file_info.docx`). | open question |

### B.6 Measurements that would discriminate between these explanations

| measurement | what it would show | which explanation it tests |
|---|---|---|
| Residual mass (dry weight) of SACA and GFCA over time, with abiotic controls | Whether, and how fast, each material is actually consumed. | Whether SACA is degraded at all. |
| DS (or % acetyl) before and after incubation, e.g. by titration or NMR / FTIR | Whether acetyl groups are removed from SACA, and from which positions. | Deacetylation as the slow step; esterase specificity. |
| **Acetate in the culture supernatant over time** | The model predicts 10 x DS mmol/gDW/h of acetate release if acetate is not re-used (18.0 for GFCA, 24.5 for SACA at the placeholder DS). Released acetate per glucose consumed gives the effective DS directly. Low acetate with SACA means no deacetylation; acetate accumulating means it is released but not re-used. | Deacetylation; acetate re-uptake (the second model assumption in B.4). **The single most discriminating measurement.** |
| Reducing sugars, cellobiose and glucose in the supernatant over time | Whether glucan chains are cut after deacetylation. | Accessibility; induction signal. |
| Esterase activity of culture supernatants on p-nitrophenyl acetate and on CA (film or powder) | Whether active acetyl esterases are secreted, and whether they accept CA. | Esterase specificity; deacetylation rate. |
| Secretome proteomics (which CE, GH and AA9 proteins are actually secreted on each substrate) | Confirms or rejects the model's secreted-enzyme assignments (Phobius predictions are medium confidence) and shows whether gene_2081 (CE16, predicted non-secreted) is secreted. | Esterase identity (A.5 readings a-c). |
| Growth or biomass on each substrate (dry weight, ergosterol or protein as a proxy on solids) | Whether SACA supports any growth above blank. | All; also calibrates C. |
| O2 uptake and CO2 evolution rates | The model predicts O2 uptake rising from 22.4 (blank) to 39.5 / 54.9 / 60.5 mmol/gDW/h (cellulose / GFCA / SACA) if the substrates were fully used. Measured respiration shows how much substrate is really oxidised. | Substrate use; calibrates uptake rates. |
| Sampling time of the RNA-seq relative to growth phase; a second time point | Whether esterases were induced early and switched off. | Reading (b) in A.5. |

## C. Growth and biomass (*P. chrysosporium* model)

### C.1 The assumed carbon-uptake ceiling

**In plain words.** A flux balance model needs an upper limit on how fast each nutrient can enter the cell. Nobody has measured these limits for this fungus on this medium, so they were set by assumption: every organic nutrient of the malt-extract recipe may be taken up at a rate proportional to its concentration, with one common factor k chosen so that the **carbohydrates add up to 10 mmol glucose-equivalents per gDW per hour**. The amino acids of the peptone come on top.

- k = 0.370261 L/gDW/h (carbohydrate glc-eq in the medium 27.008 mM; 10 / 27.008).
- Carbohydrate uptake caps (mmol/gDW/h): maltose 2.588, maltotriose 0.507, maltotetraose 0.0949, maltopentaose 0.0728, maltohexaose 0.220, glucose 0.945, sucrose 0.0996, fructose 0.0944.
- Amino acids add 3.083 glc-eq, so the total organic carbon cap is 13.086 glc-eq = **78.5 C-mmol/gDW/h**. At the optimum the model takes up all of it (C in 78.503 C-mmol/gDW/h; `s9_pfba_scenarios.tsv`, blank row).
- The same k applies to the vitamins (caps 3.8e-7 to 1.5e-3 mmol/gDW/h).
- The CA / cellulose substrate in the scenarios is a separate placeholder of 10 glc-eq/gDW/h.
- The defined medium `KirkDefined_aerobic` caps glucose at 10 mmol/gDW/h (28 mM glucose).

Sources: `kbase_pipeline/media/README.md` ("How the malt-extract fluxes were set"); `kbase_pipeline/media/out/MaltExtract_aerobic.tsv`, `KirkDefined_aerobic.tsv`; medium composition `P_chrysosporium/Additonal_info/media_concentration_profile.csv` (5.00 g/L malt extract + 1.25 g/L peptone, from `Malt_extract_media.docx`; the decomposition into single compounds is an estimate from typical Difco malt extract and Bacto peptone compositions, lot-to-lot variation 10–30 %).

### C.2 The biomass composition (bio1)

**In plain words.** The biomass reaction is the model's recipe for 1 g of dry cells. It is the generic template from the KBase fungal model builder, not a measurement on *P. chrysosporium*. The only documented change for this project is the glycogen unit (231.9 mg/gDW kept at constant mass, decision D2 in `kbase_pipeline/integration/pc/README.md`).

| component class | mmol/gDW | mg/gDW (formula mass of the consumed species) | % of the 1 g |
|---|---|---|---|
| protein (20 free amino acids) | 3.5614 | 450.5 | 45.0 |
| glycogen (glucosyl units) | 1.4301 | 231.9 | 23.2 |
| trehalose | 0.3479 | 119.1 | 11.9 |
| RNA (UTP, GTP, CTP + RNA share of ATP) | 0.1272 | 63.0 | 6.3 |
| DNA (dATP, dTTP, dGTP, dCTP) | 0.0083 | 4.0 | 0.4 |
| lipid: 5 sterols (ergosterol, lanosterol, fecosterol, zymosterol, episterol) | 0.0724 | 29.0 | 2.9 |
| cofactors, vitamins and ions (29 species at 0.004897 each, net of the apo-ACP released) | 0.1371 | 44.2 | 4.4 |
| **sum (monomer basis)** | | **941.7** | 94.2 |

How the table was computed (my calculation; method stated because the README's "≈ 0.93 g/gDW" does not state its convention):
- Each species consumed by bio1 is counted at its model formula mass (element masses; R groups = 0). Amino acids are counted as free amino acids and nucleotides as triphosphates.
- ATP: bio1 consumes 60.029641 mmol and releases 60.000000 mmol ADP, so 60.000000 is the growth-associated ATP cost (GAM, hydrolysed, no mass) and 0.029641 mmol is RNA monomer (counted under RNA).
- Not counted: H2O, H+, ADP, Pi, PPi (released), and the three massless placeholders "Protein biosynthesis", "DNA replication", "RNA transcription" (cpd17041–cpd17043; each is produced from nothing by its own reaction, rxn13782–rxn13784).
- Alternative conventions: subtracting the PPi released by polymerisation (0.135486 mmol/gDW in bio1) gives **917.9 mg/gDW**; additionally counting amino acids as protein residues (minus one H2O each) gives **853.7 mg/gDW**. The README's ≈ 930 mg/gDW lies within this 0.85–0.94 g/gDW range.
- Glycogen: 1.430104 mmol glucosyl units x 162.14 g/mol = 231.88 mg/gDW (protein residues alone: 386.3 mg/gDW; RNA as NMP 40.6 mg; DNA as dNMP 2.5 mg).

Source: bio1 of `kbase_pipeline/integration/export/inputs/Phchr4_2_pc_full_final.json` (v2 final model, md5 e692364f5eb9c248eadd481315cecb7b); the glycogen coefficient is documented in `kbase_pipeline/integration/pc/README.md` (D2).

**What the recipe does not contain** (all from the bio1 species list above; the cell-wall point is also in `kbase_pipeline/research/synthesis.md`, "Biomass caveats"):
- **No phospholipids, no fatty acids, no triacylglycerols.** The only lipids are 5 sterols at 0.014486 mmol/gDW each (29.0 mg/gDW, 2.9 %).
- **No cell-wall polymers** (no chitin, no beta-glucan, no mannan). The only carbohydrates are glycogen and trehalose (351.0 mg/gDW, 35.1 %).
- **All 29 cofactors, vitamins and ions use the same placeholder coefficient**, 0.004897 mmol/gDW.
- **Energy costs are template values:** GAM = 60 mmol ATP/gDW (not calibrated). No non-growth maintenance ATP is set: the ATP-hydrolysis reaction rxn00062_c0 has bounds 0 to 1000 and no forced minimum.

### C.3 Simulated growth rates and why they are not yet predictions

| medium | model growth (h-1) | doubling time | carbon in (C-mmol/gDW/h) | fraction of carbon into biomass | biomass yield |
|---|---|---|---|---|---|
| `MaltExtract_aerobic` (blank) | 1.595371 | 26 min | 78.503 | 0.703 | 0.703 C-mol biomass per C-mol taken up |
| `KirkDefined_aerobic` (glucose 10 mmol/gDW/h, NH4+) | 1.199399 | 35 min | 60.0 (glucose) | – | 0.666 g dry weight per g glucose |

Sources: growth and carbon from `kbase_pipeline/integration/pc/results_v2/s9_pfba_scenarios.tsv` (blank row: C_in 78.5032, C_biomass 55.2198) and `s8_nutrient_requirements_defined_medium.tsv`; doubling time = ln 2 / growth rate and yields are my arithmetic. `kbase_pipeline/integration/pc/README.md` (open issue 1) already flags these rates as high and gives "yield ≈ 0.67 gDW per g glucose".

**Why the absolute rate is an assumption, not a prediction.** In a flux balance model that is limited by carbon, growth rate = (carbon uptake rate x fraction of carbon put into biomass) / (carbon content of 1 gDW of biomass). Here: 78.5 x 0.703 / 34.6 C-mmol/gDW = 1.595 h-1. The uptake rate is the assumed ceiling of C.1. The yield depends on the uncalibrated biomass recipe and GAM. Halving the assumed ceiling halves the predicted growth rate. Relative comparisons between conditions are more meaningful than absolute rates, but they too depend on the uptake assumptions.

Background knowledge, not from any repository file: specific growth rates reported for filamentous fungi in submerged culture are typically well below 1 h-1, so a 26-minute doubling time is not plausible for *P. chrysosporium*. The collaborators' own data should replace this statement.

### C.4 Measurements that would calibrate growth and biomass

| measurement | what it calibrates |
|---|---|
| Dry-weight time course on malt extract (blank) and on each substrate, from inoculation to stationary phase | Maximum specific growth rate; lag; final biomass. |
| Glucose, maltose and malto-oligosaccharide (and amino-acid) consumption rates over the same time course | The real uptake ceilings that replace the assumed 10 glc-eq/gDW/h. |
| Biomass yield (g dry weight per g sugar consumed) | Together with the uptake rate, fixes GAM and the maintenance ATP. |
| Macromolecular composition: total protein, total carbohydrate, **glycogen**, trehalose, chitin / glucan (cell wall), lipid (and ergosterol), RNA, DNA | Replaces the template recipe (C.2); the model now assumes 23 % glycogen, 0 % cell wall and 3 % lipid. |
| Elemental composition (C, H, N, O, S, P) of the mycelium | Checks the biomass formula and carbon content (34.6 C-mmol/gDW in the model, about 41.6 % C by mass). |
| O2 uptake and CO2 production rates (respiratory quotient) | The model predicts 22.4 mmol O2 and 23.2 mmol CO2 per gDW per h at maximum growth on blank malt extract. |
| Inoculum type and amount, culture volume (20 mL per culture per `Malt_extract_media.docx`), temperature, shaking, substrate loading (g/L of SACA, GFCA, Avicel) | Needed to set up a dynamic (time-course) model. |



## D. *C. churrovis* specifics

### D.1 Fermentation in the hydrogenosome

**In plain words.** *C. churrovis* has no mitochondrial respiration: KOfam finds 0 genes for Complex III, Complex IV, the F1Fo ATP synthase, alternative oxidase, NDH-2 or succinate dehydrogenase (`kbase_pipeline/integration/cc/README.md`, C3). It makes ATP by fermentation. Glucose is split to phosphoenolpyruvate (PEP) in the cytosol. There is **no pyruvate kinase** gene; instead GTP-dependent PEP carboxykinase turns PEP into oxaloacetate and makes GTP, and malate dehydrogenase reduces oxaloacetate to malate. Malate enters the **hydrogenosome**, an organelle derived from mitochondria. There malic enzyme makes pyruvate and CO2. Pyruvate is split to acetyl-CoA either by PFOR (which releases CO2 and passes electrons to ferredoxin) or by pyruvate formate-lyase (PFL, which releases formate). The acetyl group leaves as acetate through acetate:succinate CoA-transferase, and succinyl-CoA synthetase recovers the energy of the thioester as ATP. The electrons are dumped as **H2**: the [FeFe]-hydrogenase takes them from ferredoxin, and the bifurcating hydrogenase takes NADH and ferredoxin electrons together. Side branches lead to lactate, ethanol, formate and succinate.

**Model predictions** (anaerobic, 1 glucose, maximum ATP; identical in all 5 biomass variants; `kbase_pipeline/integration/cc/results_v2/CCF_s10_glucose_atp_yield.tsv`, `CCF_s10_maxATP_product_spectrum.tsv`):

| case | ATP per glucose | products per glucose |
|---|---|---|
| model as built | **4.0** | 4 H2 + 2 acetate + 2 CO2 (carbon balance 0) |
| bifurcating hydrogenase rxn16350_m0 off | 3.0 | 1 H2 + 1 acetate + 1 succinate |
| all hydrogenases off | 3.0 | formate + acetate + succinate (1 each), with 1 CO2 taken up |
| PFOR off (PFL only) | 3.0 | formate + acetate + succinate (1 each), with 1 CO2 taken up |
| mixed ferredoxin convention (2-electron Fd on PFOR only) | 3.333 | 1.33 H2 + 1.33 acetate + 0.67 succinate + 0.67 CO2 |

My accounting (inference, consistent with the model numbers): glycolysis to PEP is ATP-neutral, each PEP gives one GTP at PEP carboxykinase and each acetyl-CoA gives one ATP at succinyl-CoA synthetase, so 2 + 2 = 4 per glucose. Without the bifurcating hydrogenase the hydrogenosomal NADH must be re-oxidised by reducing fumarate to succinate, which diverts carbon away from the ATP-yielding acetate branch. At 50 % of maximum ATP the model can make up to 1.33 formate, 1.11 succinate, 1 ethanol and 1 D-lactate per glucose, so the product mix is not determined by the model; measured product ratios would pin it down. In the blank malt-extract growth scenario (recommended variant) the model secretes H2 30.85, acetate 15.44, CO2 15.10 and formate 0.06 mmol/gDW/h (`summary_v2.md`).

**The pathway genes in the model** (inclusion rule: Piromyces-anchored homology evidence or an assigned KOfam KO of the role; per-gene evidence in `kbase_pipeline/integration/cc/results_v2/CCF_s3_hydrogenosome_gene_evidence.tsv`; GPRs in `CCF_s3_module_gprs.tsv`; Piromyces-anchored homology table `kbase_pipeline/trackB_v2/results/hydrogenosome_gpr_evidence_Caecom1.tsv`):

| enzyme | model reaction | location | what it does | genes: gene_N (JGI protein ID) | evidence per gene |
|---|---|---|---|---|---|
| PEP carboxykinase, GTP (PEPCK) | rxn00305_c0 | cytosol | PEP + CO2 + GDP -> oxaloacetate + GTP (replaces pyruvate kinase) | gene_561 (521426) or gene_1599 (444775) or gene_6820 (622707) or gene_11494 (458969) | gene_561: Piromyces: confirmed; KOfam K01596 (3.06 x threshold); Pfam architecture OK<br>gene_1599: Piromyces: confirmed; KOfam K01596 (3.09 x threshold); Pfam architecture OK<br>gene_6820: Piromyces: confirmed; KOfam K01596 (3.12 x threshold); Pfam architecture OK<br>gene_11494: Piromyces: confirmed; KOfam K01596 (3.09 x threshold); Pfam architecture OK |
| malate dehydrogenase (MDH) | rxn00248_c0 / _m0 | cytosol, hydrogenosome | oxaloacetate + NADH -> malate | gene_8579 (457264) or gene_9746 (549951) or gene_11949 (437342) | gene_8579: Piromyces: confirmed; KOfam K00026 (1.08 x threshold); Pfam architecture OK<br>gene_9746: Piromyces: confirmed; KOfam below threshold (best 0.56); Pfam architecture OK<br>gene_11949: Piromyces: confirmed; KOfam K00026 (1.13 x threshold); Pfam architecture OK |
| malic enzyme (ME) | rxn00159_m0 / rxn00161_m0 | hydrogenosome | malate + NAD(P)+ -> pyruvate + CO2 + NAD(P)H | gene_5291 (419661) or gene_6307 (528304) or gene_12257 (462551) | gene_5291: Piromyces: confirmed; KOfam K00027;K00029 (2.59 x threshold); Pfam architecture OK<br>gene_6307: Piromyces: confirmed; KOfam K00027;K00029 (2.60 x threshold); Pfam architecture OK<br>gene_12257: Piromyces: confirmed; KOfam K00029 (1.44 x threshold); Pfam architecture OK |
| pyruvate:ferredoxin oxidoreductase (PFOR) | rxn05938_m0 | hydrogenosome | pyruvate + CoA + 2 Fd(ox) -> acetyl-CoA + CO2 + H+ + 2 Fd(red) (Fd counted as 1-electron carrier) | gene_10504 (530611) | gene_10504: Piromyces: current_gpr_unsupported; KOfam K03737 (2.99 x threshold); Pfam architecture OK |
| [FeFe]-hydrogenase | rxn05759_m0 | hydrogenosome | 2 Fd(red) + 2 H+ -> H2 + 2 Fd(ox) | gene_12921 (243125) | gene_12921: Piromyces: confirmed; KOfam below threshold (best 0.95); Pfam architecture OK |
| bifurcating hydrogenase (HydA + NuoF-like + NuoE-like) | rxn16350_m0 | hydrogenosome | NADH + 2 Fd(red) + 3 H+ -> 2 H2 + NAD+ + 2 Fd(ox) (electron bifurcation) | gene_12921 (243125) and gene_15205 (557447) and gene_7306 (454874) | gene_12921: Piromyces: confirmed; KOfam below threshold (best 0.95); Pfam architecture OK<br>gene_15205: Piromyces: confirmed; KOfam below threshold (best 0.94); Pfam architecture OK<br>gene_7306: Piromyces: confirmed; KOfam K03943 (1.05 x threshold); Pfam architecture OK |
| acetate:succinate CoA-transferase (ASCT) | rxn25164_m0 | hydrogenosome | acetyl-CoA + succinate -> acetate + succinyl-CoA | gene_6719 (454624) | gene_6719: Piromyces: confirmed; KOfam below threshold (best 0.90); Pfam architecture OK |
| succinyl-CoA synthetase (SCS), alpha / beta | rxn00285_m0 | hydrogenosome | succinyl-CoA + ADP + Pi -> succinate + CoA + ATP | (gene_3139 (519176) or gene_6874 (526974)) and gene_5864 (453440) | gene_3139: Piromyces: confirmed; KOfam K01899 (1.07 x threshold); Pfam architecture OK<br>gene_6874: Piromyces: confirmed; KOfam K01899 (1.06 x threshold); Pfam architecture OK<br>gene_5864: Piromyces: confirmed; KOfam K01900 (1.21 x threshold); Pfam architecture OK |
| fumarase | rxn30674_c0 / _m0 | cytosol, hydrogenosome | malate <-> fumarate + H2O | gene_1426 (522116) | gene_1426: Piromyces: confirmed; KOfam K01679 (1.45 x threshold); Pfam architecture OK |
| D-lactate dehydrogenase | rxn00500_c0 | cytosol | pyruvate + NADH <-> D-lactate | gene_6893 (454611) | gene_6893: Piromyces: confirmed; KOfam K03778 (1.41 x threshold); Pfam architecture OK |
| bifunctional alcohol / acetaldehyde dehydrogenase (ADHE) | rxn00171_c0 | cytosol | acetyl-CoA + NADH <-> acetaldehyde (+ ethanol via ADH rxn00543_c0, 15 genes) | gene_1740 (446673) or gene_27389 (427451) | gene_1740: Piromyces: current_gpr_unsupported; KOfam K04072 (1.88 x threshold); Pfam architecture OK<br>gene_27389: Piromyces: current_gpr_unsupported; KOfam K04072 (1.88 x threshold); Pfam architecture OK |
| pyruvate formate-lyase (PFL) + activating enzyme | rxn00157_m0 / _c0 | hydrogenosome, cytosol | pyruvate + CoA -> acetyl-CoA + formate | (any of 39 PFL genes) and (any of 3 PFL-activating-enzyme genes: gene_2307, gene_3538, gene_5038); 42 genes in total, full GPR in the model JSON `kbase_pipeline/integration/cc/models_v2/Caecom1_cc_full_final_bio1_tetrahymanol_hemin.json` (truncated at 300 characters in `CCF_s3_module_gprs.tsv`) | all included as Piromyces-anchored or KOfam-assigned (`CCF_s3_hydrogenosome_gene_evidence.tsv`, 78 PFL and 6 PFL_AE gene-reaction rows) |
| pyruvate kinase | – | – | absent | 0 KOfam hits (K00873, K12406); no reaction in the model | `CCF_s3_pk_pepck_ppdk_evidence.tsv` |
| ATP-dependent PEP carboxykinase | rxn00247_c0 | – | blocked | 0 genes (K01610) | same |
| pyruvate phosphate dikinase (PPDK) | – | – | absent | best hit gene_12803 at 0.205 x threshold (K01006) | same |

Genes excluded as weak evidence: the second HydA-like gene gene_7959 (KOfam 0.35 x threshold, no reciprocal anchor), D-LDH gene_6051 / gene_6987 / gene_7143 (K03778 at 0.47–0.64), gene_22874 (ADH), FRD gene_10964 and the CybS-like anchor gene_3204 (`CCF_s3_hydrogenosome_gene_evidence.tsv`, `include = False`).

**Inferences to flag.**
- The **bifurcating hydrogenase** is an inference: gene_15205 (NuoF-like, KOfam K03942 at 0.94 of threshold) and gene_7306 (NuoE-like, K03943, the only Complex-I-type KO in the genome) are assigned as partners of HydA gene_12921. This assignment is what makes the yield 4 rather than 3 ATP per glucose.
- **PFOR gene_10504** has KOfam K03737 (2.99 x threshold) and the PFOR Pfam domains but no Piromyces anchor (`current_gpr_unsupported` in the Piromyces table; "unusually long gene model").
- The fumarate reductase GPR (gene_7807 or ((gene_6751 or gene_9175) and gene_2680)) is a placeholder: the database has no rhodoquinone-coupled reaction.
- `kbase_pipeline/hydrogenosome_cc/README.md` notes that measured gut-fungal product profiles are typically rich in formate, lactate and ethanol, and that PFL dominating over PFOR is background knowledge (unverified there).

**What we need:** fermentation products of *C. churrovis* in the medium actually used (H2, formate, acetate, lactate (D or L), ethanol, succinate, CO2), ideally per glucose consumed, and whether hydrogenase activity is NADH-dependent.


### D.2 Pantothenate (vitamin B5) and the missing panD step

**In plain words.** Coenzyme A is made from pantothenate, which is made from pantoate and beta-alanine. Bacteria make beta-alanine by decarboxylating aspartate (enzyme panD); *C. churrovis* has **no panD gene**. The gapfill algorithm added the aspartate decarboxylase reaction **rxn00346_c0** (L-aspartate + H+ -> CO2 + beta-alanine). The only gene attached to it is **gene_1073 (JGI protein 398576)**, which KOfam assigns to **glutamate decarboxylase** (K01580, EC 4.1.1.15; score 1.132 x threshold, rank 1). It was attached only because the database record for rxn00346 lists two ECs (4.1.1.11; 4.1.1.15) and the gene matches the second one. Activity of this enzyme on aspartate is therefore an **inference**.

- Other pantothenate / CoA genes are present: panB gene_9680 (436316), panE (3 genes), panC (2 genes), PPCDC gene_7691 (403577), dephospho-CoA kinase (2 genes), and the added PPCS step rxn12512_c0 (gene_7138, protein 89122) (`kbase_pipeline/integration/cc/README.md`, V1 table; `CCF_s4_kegg_module_pass.tsv`).
- Pantothenate is in the malt-extract profile at 2.5e-5 g/L = 1.14e-4 mM (`media_concentration_profile.csv`). With the model's proportional uptake cap (C.1), an organism that had to import all its pantothenate would be capped at about 0.0043 h-1 (`kbase_pipeline/media/out/checks/vitamin_ceiling.tsv`, column `mu_ceiling_if_auxotroph_per_h`; computed with the same template cofactor coefficients as these models). So in the model the panD inference decides between growth (0.45 h-1) and near-zero growth.
- Without the rxn00346 <- gene_1073 inference, pantothenate is a candidate auxotrophy (`kbase_pipeline/integration/cc/README.md`, v2 open issue 1).

Sources: `kbase_pipeline/integration/cc/results_v2/CCF_s7_s8_kofam_gpr_attachments.tsv`, `CCF_s9_vitamin_cases.tsv`, `CCF_s7_s8_gapfilled_reactions.tsv`; `summary_v2.md` ("C-4b attachments").

**Question for the collaborators:** does *C. churrovis* grow without pantothenate (or without beta-alanine)?

### D.3 Cysteine and sulfur

**In plain words.** Most fungi make cysteine from sulfate: they activate sulfate (ATP sulfurylase, APS kinase), reduce it to sulfide (PAPS reductase, sulfite reductase) and attach the sulfide to serine. *C. churrovis* has **none of the sulfate-assimilation genes** (no KOfam hit for K00958, K13811, K00860, K00390), so the model **cannot make cysteine from sulfate**.

- It does have cysteine synthase (K01738: gene_9764, protein 142878; gene_12514, protein 520133) and serine acetyltransferase (K00640: gene_809, protein 44738), which could use **sulfide** if sulfide is supplied. The draft model has no O-acetylserine reaction for them, so a sulfide route is not represented.
- The model makes cysteine from methionine by reverse transsulfuration (cystathionine route; gene_1417, protein 522105, carries the cystathionine lyase activity), but only as fast as methyl groups turn over.
- In practice the model takes cysteine from the peptone. With cellulose added, growth (0.454549 h-1) is **capped by L-cysteine import** (0.0237 mmol/gDW/h = 0.064 mM x the uptake factor k; `CCF_s10_scenarios.tsv`, `uptakes`).

Sources: `kbase_pipeline/integration/cc/README.md` (open issue 3; v2 open issue 5); protein IDs from `Caecom1.proteinId_to_gene.tsv`.

**Questions:** Does *C. churrovis* require cysteine or methionine (an organic sulfur source)? Which **reducing agent** was used in the anaerobic medium (cysteine-HCl and Na2S are common choices in anaerobic media; background knowledge)? Both would change the sulfur supply of the model.

### D.4 Heme, hemin and siroheme

**In plain words.** The template biomass recipe contains heme and siroheme (each 0.004897 mmol/gDW). *C. churrovis* has **0 genes** for the core tetrapyrrole steps ALAD, PBGD and UROS (`kbase_pipeline/integration/cc/README.md`, C2), and it has no cytochrome-based respiration (D.1). The model therefore cannot make heme or siroheme from genes. Two things were done:
- **Heme:** biomass variants either drop heme (`_noheme`) or take it up from a **hemin supplement** (`_hemin`, through a gene-less ATP-dependent heme transporter rxn05148_c0, uptake 0.0022 mmol/gDW/h at maximum growth; `CCF_s10_scenarios.tsv`). The supplement (heme 0.001 mM, a placeholder) is **not in the malt-extract recipe** (`kbase_pipeline/integration/export/media/MaltExtract_anaerobic_hemin.tsv`). The **recommended** variant `bio1_tetrahymanol_hemin` assumes this supplement.
- **Siroheme:** every variant still contains siroheme, which the gapfill supplies through **7 gene-less steps**: ALAS rxn00599, ALAD rxn00029, PBGD rxn00060, UROS rxn02264, uroporphyrinogen methyltransferase rxn02287, sirohydrochlorin dehydrogenase rxn10621 and sirohydrochlorin ferrochelatase rxn10623 (`CCF_s7_s8_gapfilled_reactions.tsv`, all "enzymatic_no_gene_evidence"). Siroheme is the cofactor of sulfite and nitrite reductases; since the organism has no sulfate assimilation (D.3), it may not need siroheme at all (**inference**). Dropping it from the biomass was proposed but not done (`kbase_pipeline/integration/cc/README.md`, C2).

Model sensitivity is small: growth 0.451941 (nosterol_hemin) vs 0.453057 h-1 (nosterol_noheme) (`summary_v2.md`).

**Questions:** Was hemin (or rumen fluid, or another heme source) in the *C. churrovis* medium? Does growth depend on it?

### D.5 Tetrahymanol instead of ergosterol

**In plain words.** Fungal membranes normally contain ergosterol, whose synthesis needs O2 at several steps. *C. churrovis* has no genes for the O2-dependent ergosterol steps (no ERG1, ERG11, ERG25 or ERG3; 0 cytochrome P450 domains genome-wide), but it has a **squalene-tetrahymanol cyclase**, which makes the sterol substitute tetrahymanol from squalene **without O2**. The model's recommended biomass contains tetrahymanol.

| step | gene (JGI protein ID) | evidence |
|---|---|---|
| squalene-tetrahymanol cyclase (STC; rxn02064_c0, squalene + H2O -> tetrahymanol, added by hand) | gene_7790 (456585) | Pfam SQHop_cyclase N and C domains; 730 aa; 39 % identity to *Tetrahymena* THC1; named as the *C. churrovis* STC in Butkovich 2025 (as cited in the evidence table); KOfam K26054 has no threshold |
| squalene synthase (ERG9; rxn00498 / rxn02062 / rxn28880 / rxn04147) | gene_12122 (465791) | KOfam K00801 at 2.84 x threshold |
| HMG-CoA reductase, class II (rxn01501_c0, NADPH form, added) | gene_1025 (445132) | KOfam K00054 at 2.09 x threshold; NADPH preference is a **sequence inference** (Cys at the Asp146 NAD-specificity position, Arg before the GGG loop) |
| rest of the mevalonate route (all in the draft) | acetoacetyl-CoA thiolase gene_5850 (548888); HMG-CoA synthase gene_1463 (444498); mevalonate kinase gene_2484 (429049); phosphomevalonate kinase gene_8190 (456403); diphosphomevalonate decarboxylase gene_4933 (453535); IPP isomerase gene_106 (442433); FPP synthase gene_1643 (398799) | KOfam assigned, 2.5–7.9 x threshold (gene_5850 is not in the sterol evidence table; its gene comes from the model route table) |

Sources: `kbase_pipeline/research/sterol/genome_evidence_Caecom1_vs_Phchr4_2.tsv`; `kbase_pipeline/integration/cc/results_v2/CCF_s4_tetrahymanol_route.tsv`; `kbase_pipeline/integration/cc/README.md` (C-5); protein IDs for genes not in the sterol table from `Caecom1.proteinId_to_gene.tsv`.

**The coefficient 0.005 mmol/gDW (2.14 mg/gDW) is an assumption**; no measured content exists. Sensitivity (`CCF_s10_tetrahymanol_sensitivity.tsv`): growth 0.451945 / 0.451383 / 0.450543 / 0.448595 h-1 at 0 / 0.002 / 0.005 / 0.012 mmol/gDW; the route costs 54 ATP per tetrahymanol (0.45 % of the biomass ATP cost at 0.005). The route passes all checks with O2 closed (`CCF_s9_tetrahymanol_route_checks.tsv`).

**Questions:** Measured tetrahymanol (and any sterol or hopanoid) content of *C. churrovis* biomass? Were ergosterol, Tween 80 or other lipid supplements added to the medium?

### D.6 Spermidine (polyamines)

**In plain words.** Spermidine is a small polyamine in the biomass recipe (0.004897 mmol/gDW). The canonical fungal route is ornithine -> putrescine -> spermidine, with S-adenosylmethionine as the aminopropyl donor. *C. churrovis* has all canonical genes: ornithine decarboxylase rxn00470_c0 (gene_9163, protein 457763), SAM decarboxylase rxn00127_c0 (gene_11551, 461026), spermidine synthase rxn01406_c0 (gene_14690, 467357) and MTA phosphorylase rxn01022_c0 (gene_12630, 465168; gene_19993, 478984). But the by-product of spermidine synthase, methylthioadenosine (MTA), cannot be recycled: the methionine-salvage pathway needs O2 (the ARD dioxygenase), and there are no genes for the dehydratase, enolase-phosphatase or MTA nucleosidase steps. With no way to dispose of MTA, the model instead makes spermidine through a **gene-less, non-canonical homospermidine route** added by gapfill: rxn01405 (run in reverse), rxn00015 (homospermidine synthase), and the 2,4-diaminobutyrate route rxn04786 / rxn07465 (`CCF_s7_s8_gapfilled_reactions.tsv`, all "enzymatic_no_gene_evidence"). The same route class was rejected for *P. chrysosporium*.

Candidate fixes, each needing evidence (none applied; `kbase_pipeline/integration/cc/README.md`, open issue 0): an MTA or methylthioribose excretion reaction; dropping spermidine from the biomass; or accepting the route as a labelled gapfill.

**Questions:** Does *C. churrovis* excrete MTA or methylthioribose? Is its polyamine content known?

### D.7 Vitamins

**In plain words.** For each vitamin the model either has the genes for its synthesis, makes it through gapfilled reactions that have no gene in the genome, or must take it up. A vitamin that is made only through gene-less reactions is a **candidate auxotrophy**: the organism may in fact need it from the medium.

| vitamin | model case (all 5 variants) | genes found (gene_N, JGI protein ID) | genes missing | in malt extract (mM) | import-only growth ceiling on the simulation medium (h-1) |
|---|---|---|---|---|---|
| folate | made only through gene-less gapfill steps (s8) | FolE gene_7248 (458379), Fol1 gene_10388 (186372), FolC gene_8327 (459830), DHFR gene_3048 (448994) | pabB / ADC synthase (EC 2.6.1.85), pabC (4.1.3.38), FolQ, FolX | 5.66e-6 | 0.00014 |
| thiamine | made only through gene-less gapfill steps (s8) | THI6 / HMP kinase gene_7984 (434887), TMP synthase / HET kinase gene_2446 (429025), TPK gene_4412 (526274) | THI4, ThiC, THI5 (thiazole and pyrimidine synthesis) | 5.66e-5 | 0.0043 |
| riboflavin | made only through gene-less gapfill steps (s8) | RIB1 gene_9752 (436014), RIB4 gene_7877 (456424), RIB7 gene_9392 (435186; no template reaction), phosphatases, kinase, FAD synthetase | DHBP synthase RibB (4.1.99.12), deaminase (3.5.4.26), riboflavin synthase (2.5.1.9) | 1.33e-5 | 0.0005 |
| pantothenate | genes + added reactions + one gapfilled step with an inferred gene (D.2) | see D.2 | panD | 1.14e-4 | 0.0043 |
| pyridoxal (B6) | genes (draft route) | PLP synthase gene_401 (443115) / gene_7810 (420259), pyridoxal kinase gene_9068 (111120) | – | 1.48e-4 (pyridoxine) | 0.011 |
| NAD (niacin) | genes + added reactions (anaerobic aspartate route) | NadA gene_8 (442252), NadB gene_9175 (420020; fumarate-using form), QPRT gene_9036 (461223), NMNAT gene_905 (443798), NAD synthetase gene_2333 (519352) | kynurenine pathway (O2-dependent) | 2.03e-3 (nicotinate) | 0.077 |
| biotin | uptake only; **not in the biomass recipe**, so the model does not test a biotin requirement | BioB gene_4822 (621886) / gene_10331 (622874) | BioF, BioA, BioD | 1.02e-6 | not applicable |

Sources: `kbase_pipeline/integration/cc/results_v2/CCF_s9_vitamin_cases.tsv`, `summary_v2.md` (vitamin cases and route counts); gene lists `kbase_pipeline/integration/cc/README.md` (V1 "KOs found per vitamin"); concentrations `media_concentration_profile.csv`; ceilings `kbase_pipeline/media/out/checks/vitamin_ceiling.tsv` (computed for the earlier fixture drafts with the same cofactor coefficients). Without the s8 gene-less vitamin completion the model grows at only 0.000143 h-1, capped by folate import (`summary_v2.md`, "s7 growth").

**Questions:** Which of folate (or p-aminobenzoate), thiamine, riboflavin, biotin and pantothenate does *C. churrovis* require? A vitamin drop-out growth test would answer this directly.

### D.8 Can *C. churrovis* grow in this malt-extract medium at all?

**Model answer.** Yes, at 0.450543 h-1 (recommended variant; 0.451941–0.453057 h-1 for the others), anaerobically on `MaltExtract_anaerobic(_hemin)` (the aerobic recipe with O2 set to 0). Growth is limited by the sugars (glucose, sucrose, maltose and the malto-oligosaccharides at their uptake caps; fructose is not taken up in the solution); with cellulose added, by L-cysteine import (`kbase_pipeline/integration/cc/README.md`, C-D2; `CCF_s10_scenarios.tsv`, `uptakes`). Products: mainly H2, acetate and CO2 (D.1).

**But this answer rests on:**
1. the assumed uptake caps (C.1; same proportional rule as for *P. chrysosporium*);
2. gene-less gapfilled syntheses of folate, riboflavin and thiamine (D.7), siroheme (D.4) and spermidine (D.6);
3. the panD inference for pantothenate (D.2);
4. an organic sulfur source from the peptone (D.3);
5. a hemin supplement that is not in the recipe (D.4, recommended variant only);
6. the assumed tetrahymanol content (D.5).

Nothing in the repository says that *C. churrovis* was ever grown in this medium. **Question 1** (section 1) is therefore the first thing to settle, together with the actual medium recipe (rumen fluid? reducing agent? hemin? vitamin solution? carbon source and concentration?), the gas phase (CO2, N2?) and the strain.

## E. Transcriptomics data: what we have, how it was used, and what we need

### E.1 How per-condition expression was reconstructed

**In plain words.** The models need an expression level for every gene in every condition. The collaborators sent DESeq2 *comparison* tables (log2 fold changes between conditions and one overall mean, baseMean, per gene), not per-sample values. Per-condition levels were therefore back-calculated. For each gene, baseMean is the replicate-weighted average of the four condition means, and each log2 fold change versus blank gives that condition's ratio to the blank mean. Solving these equations gives each condition's mean:

    baseMean = sum_g n_g q_g / N   (N = sum of n_g)
    q_blank  = N * baseMean / sum_g (n_g * 2^l_g),   q_g = q_blank * 2^l_g   (l_g = log2FC of condition g vs blank, l_blank = 0)

With equal replicate numbers this is q_blank = 4 * baseMean / (1 + 2^l_SACA + 2^l_GFCA + 2^l_cellulose). The means were then divided by transcript length and scaled to a TPM-like scale with one global constant (K = 0.02589).

- **The matrix the models use is weighted 5 : 4 : 5 : 5 (blank : SACA : GFCA : cellulose), not equal replicates.** I checked: `kbase_pipeline/expression/out/Phchr4_2_expression_tpmlike_linear.tsv` (read by the model chain) is identical to `lengthnorm_global_reps5455_transcript.csv` (maximum difference 0) and differs from the equal-replicate version (`lengthnorm_global_equalreps_transcript.csv`). The difference between the two weightings is small: median 1.1 %, maximum 18.75 % (genes expressed only in SACA) (`kbase_pipeline/expression/README.md`).
- The reconstruction reproduces every DESeq2 contrast to <= 1.8e-15, but this only shows internal consistency: the replicate weights cannot be confirmed this way, and the values are DESeq2 fitted group means, not measured averages (`kbase_pipeline/expression/README.md`, "What this validation does and does not show").

Sources: `kbase_pipeline/expression/README.md` section 1; `kbase_pipeline/expression/scripts/reconstruct_expression.py`.

### E.2 The replicate ratio

DESeq2's standard errors depend on how many replicates each group has. Solving the six contrasts' squared standard errors for the four group variances, for the 6,240 genes with baseMean > 1,000, gives variance ratios relative to blank of **SACA 1.2504** (interquartile range 1.2500–1.2512), GFCA 1.0028 and cellulose 1.0039 (my recomputation from `Pc_DESeq_jgi_08272025.csv`; identical to `kbase_pipeline/expression/README.md`). A variance ratio of 1.25 = 5/4 means **SACA has 4 replicates for every 5 in the other groups** (4 : 5, or 8 : 10). The standard errors of all-zero "sentinel" contrasts agree: 4.435 for SACA contrasts and 4.181 for the others, and 4.435^2 / 4.181^2 = 1.125 = (1/4 + 1/5) / (1/5 + 1/5). **The absolute number of replicates cannot be recovered** from these tables.

### E.3 The "TPM_filtered" file contains no TPM values

`P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv` has 10,870 rows and 43 columns: `ProteinID`, `GeneID`, the same 36 DESeq2 columns as `Pc_DESeq_jgi_08272025.csv` (6 contrasts x baseMean, log2FoldChange, lfcSE, stat, pvalue, padj), then `padjmin`, `Protein_name`, `TranscriptID`, `Name`, `CAZ_anno`. **There is no TPM column.** It is the DESeq2 table filtered to 10,870 of 11,811 genes (presumably by a TPM threshold) and annotated. Matching the kept and dropped genes against the reconstructed matrices suggests the filter was a standard per-sample TPM on transcript (exon) length with an effective cut-off of about 1.7 TPM on the group means (**inference**: 73 genes, 0.62 %, are misclassified by that single threshold; `kbase_pipeline/expression/README.md`).

### E.4 Genes without values

| category | number | what it means | consequence |
|---|---|---|---|
| genes with padj = NA in every contrast | 20 | DESeq2 flagged a Cook's-distance outlier (one sample dominates). Their log2FC values are valid. | Not counted as DE. One is in a model GPR: gene_11470 (AA9 LPMO, protein 6375382). |
| rows with a zero-LFC "sentinel" in at least one contrast | 156 | log2FC = 0, stat = 0, pvalue = 1: DESeq2's output when both groups have all-zero counts. Very low counts (baseMean median 0.17). | The reconstruction sets those groups to 0 (`kbase_pipeline/expression/README.md`). |
| GFF genes absent from the DESeq2 table | 445 of 12,256 | Probably pre-filtered as not expressed; the filter is unknown. The smallest baseMean in the table is 0.0234. | Treated as unmeasured (`kbase_pipeline/expression/out/gff_genes_absent_from_deseq.csv`). |
| model genes not in the DESeq2 table | 1 of 832 | gene_4502 (protein 6390270, "NADP-dependent oxidoreductase domain-containing protein"), one of 6 isozymes on pyridoxine 4-oxidoreductase rxn01249_c0. | Reaction still scored from its other 5 genes (`kbase_pipeline/integration/pc/results_v2/s9_E1_coverage.json`). |
| model genes in DESeq2 but absent from the TPM_filtered file | 7 | Filtered out by the collaborators' TPM threshold. | Fine for modelling (the DESeq2 values are used), but these genes have no CAZy or name annotation in that file. |

Cook's-outlier genes (padj NA): gene_3431 (4096607), gene_2787 (6104630), gene_3049 (6200416), gene_3087 (6200839), gene_10903 (6366994), gene_11123 (6370395), gene_11264 (6372146), gene_11470 (6375382), gene_11866 (6377963), gene_12102 (6180154), gene_12103 (6180155), gene_4350 (6220159), gene_1847 (6265646), gene_7193 (6290503), gene_7442 (6294756), gene_7371 (6426333), gene_5900 (5350245), gene_8506 (6330329), gene_8744 (6417758), gene_8986 (5641928).

Model genes absent from the TPM_filtered file: gene_1847 (6265646, glutamine-hydrolyzing asparagine synthase; on rxn00416_c0); gene_2248 (6414254, hypothetical protein; on RXN2T__DASH__45__DASH__450__DASH__45__DASH__L2R_c0, RXN2T__DASH__45__DASH__451__DASH__45__DASH__L2R_c0, RXN2T__DASH__45__DASH__452__DASH__45__DASH__L2R_c0); gene_4996 (6155368, GDSL lipase/esterase; on CADEAC_GFCA_e0, CADEAC_SACA_e0); gene_8348 (6393819, Methylthioadenosine phosphorylase; on rxn01022_c0); gene_8937 (6120337, glycoside hydrolase family 61 protein D; on LPMO_CDH_e0); gene_9958 (5813411, acetyl-coenzyme a synthetase; on rxn00674_c0); gene_11470 (6375382, family 61 endoglucanase; on LPMO_CDH_e0, RXN__DASH__45__DASH__2043__DASH__45__DASH__L2R__DASH__91__DASH__CCO__DASH__45__DASH__EXTRACELLULAR__DASH__93_e0).

Sources: `Pc_DESeq_jgi_08272025.csv`, `TPM_filtered_DESeq_cazyme_anno_08272025.csv`, the v2 model JSON, `P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz` (product names).

### E.5 What we need from the collaborators

1. **The per-sample raw count matrix** (genes x samples, e.g. featureCounts or HTSeq output) and, if available, per-sample TPM with the gene lengths used.
2. **A sample sheet**: sample ID, condition, biological replicate number, batch / sequencing run, culture vessel, harvest time and growth stage. This settles the replicate numbers (E.2) and allows replicate-level expression integration.
3. **Library sizes** (total and mapped reads) and DESeq2 size factors.
4. **The DESeq2 script**: design formula, any pre-filtering (why 445 genes are missing), whether log2 fold changes were shrunk (lfcShrink), and the filter used for the TPM_filtered file.
5. **Strain** of *P. chrysosporium* used for RNA-seq, and the genome / annotation version the reads were mapped to (the gene ids match JGI Phchr4_2 GeneCatalog 2021-04-19: all 11,811 DESeq2 genes are GFF `gene_N` ids).
6. **Culture details** missing from `Experimental_conditions_and_file_info.docx` (which ends mid-sentence after the list of contrasts): substrate loading (g/L of SACA, GFCA, Avicel), incubation time before harvest, temperature, shaking or static, inoculum.


## F. *P. chrysosporium*: amino acids and thiamine

### F.1 Amino-acid biosynthesis steps added in model version 2

**In plain words.** *P. chrysosporium* grows on a chemically defined medium with glucose and ammonium as the only carbon and nitrogen sources (Kirk et al. 1978, as cited in `kbase_pipeline/integration/pc/README.md`), so it must make all 20 amino acids. Version 1 of the model could not: it needed 8 amino acids (Pro, Lys, Ile, Phe, Tyr, Arg, His, Trp) from the medium. Version 2 adds the missing steps from KEGG amino-acid pathway modules, using only genes that KOfam assigns to the step's KEGG orthology group. Most steps were missed by the automatic draft because the draft transfers a reaction to a gene only when the gene's best template protein is the one linked to that reaction (strict mutual-best rule; 11 steps), or because the draft had the step only in the mitochondrion while the next steps are in the cytosol (8 steps plus aconitase) (`kbase_pipeline/integration/pc/results_v2/A1_why_not_captured.tsv`, summarised in `kbase_pipeline/integration/pc/README.md`).

Of the 75 KEGG module steps, the v1 final model had 53 present and open, 17 missing with a supporting gene, 1 present but closed, 2 missing with no gene (bacterial argF/argE of M00845), 1 missing spontaneous step and 1 missing gene-supported step absent from the template (`kbase_pipeline/integration/pc/results_v2/post/A1_steps_in_v1_final.tsv`).

Reactions added (21):

| amino acid | model reaction | enzyme / step | gene(s): gene_N (JGI protein ID) | KOfam KO (score / threshold, rank) | type of addition |
|---|---|---|---|---|---|
| Pro | rxn02374_c0 | glutamate-5-semialdehyde -> 1-pyrroline-5-carboxylate (spontaneous) | – (no gene) | – | spontaneous (no enzyme; gene-less) |
| Pro | rxn00931_c0 | pyrroline-5-carboxylate reductase | gene_1915 (6266940) | gene_1915:K00286(2.27,rank1) | gene-supported (KOfam) |
| chorismate | rxn01255_c0 | chorismate synthase | gene_4333 (6219818) | gene_4333:K01736(4.12,rank1) | gene-supported (KOfam) |
| Tyr | rxn01269_c0 | prephenate dehydrogenase; prephenate dehydrogenase (NADP+) | gene_1705 (6263578) | gene_1705:K00211(1.67,rank1) | gene-supported (KOfam) |
| Tyr | rxn00527_c0 | aromatic-amino-acid transaminase | gene_618 (6246966) or gene_1558 (6261623) | gene_618:K00838(1.51,rank1); gene_1558:K00838(1.20,rank1) | gene-supported (KOfam) |
| His | rxn02835_c0 | phosphoribosyl-AMP cyclohydrolase | gene_404 (6243117) | gene_404:K14152(1.26,rank1) | gene-supported (KOfam) |
| Arg | rxn01917_c0 | N-acetyl-gamma-glutamyl-phosphate reductase / acetylglutamate kinase; acetylglutamate kina | gene_7558 (6296835) | gene_7558:K12659(1.94,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Arg | rxn02465_c0 | N-acetyl-gamma-glutamyl-phosphate reductase; N-acetyl-gamma-glutamyl-phosphate reductase / | gene_7558 (6296835) | gene_7558:K12659(1.94,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Lys | rxn00202_c0 | homocitrate synthase | gene_9177 (6339575) | gene_9177:K01655(2.06,rank1) | gene-supported (KOfam) |
| Lys | rxn02466_c0 | homoaconitase | gene_6059 (6310714) | gene_6059:K17450(1.13,rank1) | gene-supported (KOfam) |
| Lys | rxn03034_c0 | homoaconitate hydratase | gene_6826 (6285280) | gene_6826:K01705(2.35,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Lys | rxn01419_c0 | homoisocitrate dehydrogenase | gene_943 (6252753) | gene_943:K05824(1.29,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Lys | rxn01423_c0 | 2-aminoadipate transaminase | gene_618 (6246966) or gene_1558 (6261623) | gene_618:K00838(1.51,rank1); gene_1558:K00838(1.20,rank1) | gene-supported (KOfam) |
| Lys | rxn01663_c0 | saccharopine dehydrogenase (NADP+, L-glutamate forming) | gene_10427 (6359923) or gene_10444 (6360229) | gene_10427:K24034(1.42,rank2); gene_10444:K24034(1.10,rank2) | gene-supported (KOfam) |
| Lys | rxn00510_c0 | saccharopine dehydrogenase, L-lysine forming | gene_6044 (6310462) | gene_6044:K00290(2.83,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Ile | rxn08043_c0 | acetolactate synthase | gene_1706 (6263591) or gene_4901 (6228856) | gene_1706:K01652(1.45,rank1); gene_4901:K01653(5.36,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Ile | rxn03437_c0 | dihydroxy-acid dehydratase | gene_4696 (6225521) or gene_8075 (6323899) | gene_4696:K01687(1.48,rank1); gene_8075:K01687(1.58,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Arg | rxn01019_c0 | ornithine carbamoyltransferase | gene_2799 (6196654) | gene_2799:K00611(1.59,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Arg | rxn01434_c0 | argininosuccinate synthase | gene_3474 (6206580) | gene_3474:K01940(5.17,rank1) | gene-supported (KOfam) |
| Met | rxn04954_c0 | methylenetetrahydrofolate reductase (NADH) (fungal MET12/MET13) | gene_2154 (6271409) or gene_3800 (6212178) | gene_2154:K00297(1.97,rank1); gene_3800:K00297(1.95,rank1) | cytosolic copy of a mitochondrial-only draft reaction |
| Glu | rxn00973_c0 | aconitase (citrate -> isocitrate), cytosolic copy | gene_6059 (6310714) | KOfam K01681 aconitase unassigned; gene is homoaconitase K17450 | explicit cytosolic aconitase copy |

Source: `kbase_pipeline/integration/pc/results_v2/s4_A1_aa_reactions_added.tsv`; protein IDs `Phchr4_2.proteinId_to_gene.tsv`. Methionine was added as one manual line (MTHFR, map00670), because KEGG's methionine module is the bacterial / plant route. The "cytosolic copy" additions (9 reactions plus aconitase) are flagged `localisation_duplicate`: in the fungus several of these steps are mitochondrial with carriers, which the model does not resolve (open issue 5 of `kbase_pipeline/integration/pc/README.md`). The aconitase gene evidence is weak: no gene is assigned the aconitase KO K01681.

### F.2 The defined medium and growth on it

`KirkDefined_aerobic` (`kbase_pipeline/media/out/KirkDefined_aerobic.tsv`): glucose 28 mM (uptake <= 10 mmol/gDW/h), NH4+ 2.4 mM as the only nitrogen source, phosphate, sulfate, K+, Mg2+, Ca2+, Cl-, Na+, Fe2+/Fe3+, Mn2+, Zn2+, Cu2+, Co2+, molybdate, thiamine (1 mg/L thiamine-HCl), O2, CO2, H2O, H+. Salts and trace elements follow a recipe that cites Kirk et al. 1978 (as transcribed in PMC11921375); tartrate, the dimethylsuccinate buffer, nitrilotriacetate, B and Al are not offered (`kbase_pipeline/integration/pc/README.md`, D3).

- Model growth: **1.199399 h-1**. Removing any one of 15 nutrients stops growth: glucose, NH4+, phosphate, K+, Mg2+, sulfate, Ca2+, Cl-, Fe2+, Fe3+, Mn2+, Zn2+, Cu2+, Co2+ and O2 (`kbase_pipeline/integration/pc/results_v2/s8_nutrient_requirements_defined_medium.tsv`). Na+, molybdate and thiamine are not essential in the model. Fe2+ and Fe3+ are both essential only because the template biomass lists both.
- No amino acid is required from the malt-extract medium any more (v1: 8).
- Maximum de novo synthesis with all 20 amino acids closed (mmol/gDW/h, `s8_A1_aa_cases_defined_medium.tsv`):

| target | max de novo (mmol/gDW/h) | additions it depends on |
|---|---|---|
| L-proline | 10.55 | rxn00931_c0, rxn00973_c0, rxn02374_c0 |
| L-lysine | 7.83 | rxn00202_c0, rxn00510_c0, rxn00973_c0, rxn01419_c0, rxn01423_c0, rxn01663_c0, rxn02466_c0, rxn03034_c0 |
| L-isoleucine | 8.00 | rxn03437_c0, rxn08043_c0 |
| chorismate | 5.94 | rxn01255_c0 |
| L-phenylalanine | 5.77 | rxn01255_c0 |
| L-tyrosine | 5.94 | rxn00527_c0, rxn01255_c0, rxn01269_c0 |
| L-tryptophan | 4.74 | rxn01255_c0 |
| L-arginine | 9.25 | rxn00973_c0, rxn01019_c0, rxn01434_c0 |
| L-histidine | 8.87 | rxn02835_c0 |
| L-glutamate | 12.20 | rxn00973_c0 |
| L-methionine | 6.97 | rxn04954_c0 |
| NAD (niacin uptake closed) | 2.36 | rxn01255_c0 |

### F.3 Thiamine (noted only; investigated separately)

Kirk et al. 1978 report that thiamine is the only vitamin *P. chrysosporium* requires on the defined medium ("thiamine was the only vitamin required", as quoted in `kbase_pipeline/integration/pc/README.md`). The model, however, makes thiamine itself: growth on `KirkDefined_aerobic` without thiamine is 1.199177 h-1 vs 1.199399 with it (`kbase_pipeline/integration/pc/README.md`, v2 table and open issue 2). This contradiction is being investigated separately. A thiamine drop-out growth test with the collaborators' strain would settle it for this strain.


## G. Consolidated list of questions and data requests (draft for the report)

Priority: **1** = blocks the main conclusions; **2** = needed to calibrate the models; **3** = refines a specific pathway.

| # | organism | question or data request | priority | section |
|---|---|---|---|---|
| 1 | *P. chrysosporium* | DS or % acetyl of SACA and GFCA; supplier product numbers; substitution pattern if known; physical form (powder / film, particle size); additives such as plasticisers | 1 | A.3, B.5 |
| 2 | *P. chrysosporium* | Acetate concentration in the culture supernatants over time (all four conditions) | 1 | B.6 |
| 3 | *P. chrysosporium* | Residual mass of SACA / GFCA / Avicel over time, and DS of the residual CA | 1 | B.6 |
| 4 | *P. chrysosporium* | Per-sample raw count matrix, sample sheet (replicates, batch, harvest time), library sizes, DESeq2 script (pre-filter, shrinkage), and the TPM filter used | 1 | E |
| 5 | *P. chrysosporium* | Strain used (RP-78?) and the genome version reads were mapped to | 2 | 1, E.5 |
| 6 | *P. chrysosporium* | Culture details: substrate loading (g/L), incubation time before RNA harvest, temperature, shaking, inoculum, growth phase at harvest | 1 | E.5, C.4 |
| 7 | *P. chrysosporium* | Dry-weight time course and sugar consumption rates on blank malt extract and on each substrate; biomass yield | 2 | C.4 |
| 8 | *P. chrysosporium* | Biomass composition (protein, carbohydrate, glycogen, cell wall, lipid, RNA / DNA) or elemental composition | 2 | C.2, C.4 |
| 9 | *P. chrysosporium* | Esterase activity of supernatants on p-nitrophenyl acetate and on CA; reducing sugar / cellobiose release; secretome proteomics if available | 2 | A.5, B.6 |
| 10 | *P. chrysosporium* | O2 uptake and CO2 production rates | 3 | B.6, C.4 |
| 11 | *P. chrysosporium* | Does the strain require thiamine on a defined medium? | 3 | F.3 |
| 12 | *C. churrovis* | Was it grown in this malt-extract medium, anaerobically? If not, the actual recipe: rumen fluid, reducing agent (cysteine-HCl? Na2S?), hemin, vitamin solution, carbon source and concentration, gas phase | 1 | D.8 |
| 13 | *C. churrovis* | Strain (strain A?) | 2 | 1 |
| 14 | *C. churrovis* | Fermentation products per glucose (H2, formate, acetate, lactate, ethanol, succinate, CO2) | 2 | D.1 |
| 15 | *C. churrovis* | Growth or biomass data on glucose / cellobiose / cellulose (and on CA, if tested) | 2 | D.8 |
| 16 | *C. churrovis* | Vitamin requirements: folate or pABA, thiamine, riboflavin, biotin, pantothenate (drop-out test) | 2 | D.2, D.7 |
| 17 | *C. churrovis* | Requirement for an organic sulfur source (cysteine / methionine) vs sulfide | 2 | D.3 |
| 18 | *C. churrovis* | Requirement for hemin | 3 | D.4 |
| 19 | *C. churrovis* | Tetrahymanol / sterol content of biomass; sterol or Tween supplements in the medium | 3 | D.5 |
| 20 | *C. churrovis* | MTA / methylthioribose excretion; polyamine content | 3 | D.6 |

## H. Discrepancies with the numbers in the brief, and numbers I could not verify

### H.1 Verified exactly as given in the brief
- DE genes vs blank (padj < 0.05, |log2FC| > 1): SACA 17, GFCA 3,787, cellulose 3,177 (recomputed). SACA ≈ blank and GFCA ≈ cellulose holds.
- v2 growth on the simulation medium: blank 1.595371, cellulose 2.795158, GFCA 3.371056, SACA 3.579007 h-1 (`s9_pfba_scenarios.tsv`, acetate re-uptake on).
- GIMME inconsistency: blank 53.3, SACA 124.8, GFCA 47.6, cellulose 43.6 (`s9_gimme.tsv`).
- Glycogen 231.9 mg/gDW (231.878; 1.430104 mmol glucosyl units).
- Carbon-uptake ceiling 10 glc-eq/gDW/h for the carbohydrates (`kbase_pipeline/media/README.md`).
- Replicate ratio blank : SACA : GFCA : cellulose = 5 : 4 : 5 : 5 (as a ratio; median variance ratio 1.2504).
- The TPM_filtered file has no TPM columns.
- *C. churrovis*: 4 H2 + 2 acetate + 2 CO2 and 4.0 ATP per glucose; 3.0 without the bifurcating hydrogenase; panD gap filled by rxn00346 with glutamate decarboxylase gene_1073 via a secondary EC; STC gene_7790, squalene synthase gene_12122, HMGR gene_1025; tetrahymanol 0.005 mmol/gDW assumed; folate, thiamine and riboflavin gene-less; biotin uptake only.
- *P. chrysosporium* KirkDefined_aerobic growth 1.199 h-1 (1.199399); thiamine made by the model (1.199177 without it).

### H.2 Discrepancies or necessary qualifications
1. **SACA ≥ GFCA needs acetate re-uptake.** With acetate re-uptake blocked, cellulose, GFCA and SACA all give 2.795158 h-1 and 614.08 ATP; the acetate is secreted (18.0 / 24.5 mmol/gDW/h). The brief presents the ranking without this condition.
2. **The deacetylation equation contains H+:** ca_unit + DS H2O -> glucan_unit + DS acetate + **DS H+** (the brief omits the H+).
3. **The expression matrix used by the models is weighted 5 : 4 : 5 : 5, not equal replicates.** `reconstruct_expression.py` defaults to 5 : 4 : 5 : 5; the equal-replicate formula of the brief exists only as the alternative output `*_equalreps*` (checked: the model's matrix equals `lengthnorm_global_reps5455_transcript.csv`).
4. **"Max ATP per condition" has two values.** With gas exchange not limiting: 314.08 / 614.08 / 758.08 / 810.08 (blank / cellulose / GFCA / SACA). With O2 and CO2 exchange capped at 100: 314.08 for blank and 506.94 for all three substrates (O2-limited).
5. **CE genes induced on GFCA:** none of the 6 secreted CE genes in the model GPR is induced on GFCA (gene_6514 and gene_4994 are significantly down). The CE-family genes induced on GFCA are gene_2081 (CE16, no predicted signal peptide), gene_232 (CE4, low-confidence family, probable surface anchor) and gene_7094 (CE9). On SACA, 3 secreted model CE genes are induced (gene_7903, gene_2190, gene_7027).
6. **Cysteine:** *C. churrovis* cannot make cysteine **from sulfate**. The model can make it from methionine (reverse transsulfuration, limited by methyl turnover); in practice it takes cysteine from peptone, and cysteine import caps growth with cellulose.
7. **Pantothenate "is supplied in malt extract"** at only 1.14e-4 mM; with the model's proportional uptake rule an auxotroph would be capped near 0.0043 h-1, so the panD inference decides whether the model grows.
8. **Hemin:** the recommended *C. churrovis* variant assumes a hemin supplement that is not in the malt-extract recipe; all variants still need siroheme through 7 gene-less steps.
9. **Biomass mass closure "≈ 0.93 g/gDW":** I obtain 0.942 (monomer basis), 0.918 (net of released PPi) or 0.854 (amino acids as residues); the README's convention is not stated. GAM = 60 mmol ATP/gDW; no non-growth maintenance is set.
10. **Biotin** is not in the *C. churrovis* (or *P. chrysosporium*) biomass recipe, so "uptake only" does not test a biotin requirement.
11. **`kbase_pipeline/integration/RESULTS_FULL.md` is out of date for both organisms.** It reports *P. chrysosporium* v1 (growth 0.612993 h-1, Trp / niacin-limited; v1 GIMME and E-Flux values) and *C. churrovis* v1 (0.454549 h-1 in all 4 variants). The v2 values are in `kbase_pipeline/integration/pc/README.md` ("Version 2") / `pc/results_v2/` and `kbase_pipeline/integration/cc/README.md` ("Version 2") / `cc/results_v2/`. In v2, 0.454549 h-1 is the *C. churrovis* growth **with cellulose** (cysteine cap); blank growth is 0.450543–0.453057 h-1.
12. *C. churrovis* ATP per glucose is also 3.0 with PFOR off or all hydrogenases off, and 3.333 with an inconsistent ferredoxin convention; the 4.0 depends on the bifurcating-hydrogenase subunit assignment (an inference) and on a consistent ferredoxin convention.
13. rxn00346 (panD) was added at gapfill stage s7 in four biomass variants and at s8 in the recommended tetrahymanol variant (`summary_v2.md`).

### H.3 Numbers or statements I could not verify
- **No model simulation was re-run.** All growth, ATP, GIMME, E-Flux and scenario values are read from the result tables named above. I recomputed only: DE counts, CAZyme counts, the replicate ratio, the bio1 mass breakdown, yields, doubling times and the identity of the expression matrix.
- The convention behind the README's "≈ 0.93 g/gDW".
- Literature growth rates for *P. chrysosporium* (the statement in C.3 is background knowledge, not from a repository file).
- Strain identities (no strain name anywhere in the repository).
- The origin of the DS placeholders 2.45 and 1.8 (no source given; only "PLACEHOLDER").
- The malt-extract and peptone composition (`media_concentration_profile.csv` is an estimate from typical commercial compositions, not a measurement).
- The Kirk et al. 1978 quotation and the PMC11921375 recipe (taken from `kbase_pipeline/integration/pc/README.md`; the papers were not opened).
- "Butkovich 2025 names 456585 as *C. churrovis* STC" (taken from `genome_evidence_Caecom1_vs_Phchr4_2.tsv`; not checked).
- The vitamin import-only growth ceilings (`vitamin_ceiling.tsv`) were computed on earlier fixture drafts with the same cofactor coefficients, not on the v2 models.
- The KBase object reference 276551/42/2 for the *P. chrysosporium* v2 model is taken from the git commit message, not checked in KBase.
- Phobius secretion calls are medium confidence (SignalP 6 / DeepTMHMM not run).

## I. Source files used

| topic | files |
|---|---|
| experimental design, medium | `P_chrysosporium/Additonal_info/Experimental_conditions_and_file_info.docx`, `Malt_extract_media.docx`, `media_concentration_profile.csv`; `C_churrovis/README.md` |
| transcriptome | `P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv`, `TPM_filtered_DESeq_cazyme_anno_08272025.csv`; `kbase_pipeline/expression/README.md`, `kbase_pipeline/expression/out/` |
| CAZymes and secretion | `kbase_pipeline/full_annotation/dbcan/README.md`, `reaction_mechanism_gprs_<org>.tsv`, `reaction_mechanism_genes_<org>.tsv`, `secretion_<org>.tsv`, `gene_families_<org>.tsv` |
| gene id to protein id | `kbase_pipeline/trackB_v2/results/Phchr4_2.proteinId_to_gene.tsv`, `Caecom1.proteinId_to_gene.tsv` |
| *P. chrysosporium* model v2 | `kbase_pipeline/integration/pc/README.md`; `kbase_pipeline/integration/pc/results_v2/` (`s5_extracellular_reactions.tsv`, `s5_substrate_atp.tsv`, `s5_deacetylation_atp_check.tsv`, `s9_pfba_scenarios.tsv`, `s9_gimme.tsv`, `s9_eflux_shared_pfba_agreement.tsv`, `s9_E1_coverage.json`, `s4_A1_aa_reactions_added.tsv`, `s8_A1_aa_cases_defined_medium.tsv`, `s8_nutrient_requirements_defined_medium.tsv`, `A1_why_not_captured.tsv`, `post/A1_steps_in_v1_final.tsv`); model JSON `kbase_pipeline/integration/export/inputs/Phchr4_2_pc_full_final.json` |
| media | `kbase_pipeline/media/README.md`; `kbase_pipeline/media/out/MaltExtract_aerobic.tsv`, `KirkDefined_aerobic.tsv`, `checks/vitamin_ceiling.tsv`; `kbase_pipeline/integration/export/media/MaltExtract_anaerobic_hemin.tsv` |
| extracellular design notes | `kbase_pipeline/extracellular_gapfill_pc/README.md` |
| *C. churrovis* model v2 | `kbase_pipeline/integration/cc/README.md`; `kbase_pipeline/integration/cc/results_v2/` (`summary_v2.md`, `CCF_s3_module_gprs.tsv`, `CCF_s3_hydrogenosome_gene_evidence.tsv`, `CCF_s3_pk_pepck_ppdk_evidence.tsv`, `CCF_s5_cazyme_layer.tsv`, `CCF_s5_truncated_model_genes.tsv`, `CCF_s7_s8_gapfilled_reactions.tsv`, `CCF_s7_s8_kofam_gpr_attachments.tsv`, `CCF_s9_vitamin_cases.tsv`, `CCF_s10_glucose_atp_yield.tsv`, `CCF_s10_maxATP_product_spectrum.tsv`, `CCF_s10_scenarios.tsv`, `CCF_s10_tetrahymanol_sensitivity.tsv`, `CCF_s4_tetrahymanol_route.tsv`); model JSON `kbase_pipeline/integration/cc/models_v2/Caecom1_cc_full_final_bio1_tetrahymanol_hemin.json` (gitignored, present locally) |
| hydrogenosome evidence | `kbase_pipeline/trackB_v2/results/hydrogenosome_gpr_evidence_Caecom1.tsv`; `kbase_pipeline/hydrogenosome_cc/README.md` |
| sterols / tetrahymanol | `kbase_pipeline/research/sterol/genome_evidence_Caecom1_vs_Phchr4_2.tsv` |
| background and plan | `kbase_pipeline/research/synthesis.md`; `kbase_pipeline/integration/RESULTS_FULL.md` (v1 numbers) |
