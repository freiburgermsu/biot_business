# integration/cc: C. churrovis (Caecom1) on the full-gene Track A v2 draft

`cc_full.py` (driver) and `cc_full_lib.py` (library) take the **full-gene Track A v2 draft**
(`trackA_v2/results/full/Caecom1_full.fbamodel.json`, 830 reactions / 387 genes, genome 276551/10/1, all stored
reversible) through stages s0-s10 and apply fixes C1, C2, C3, V1 and X1. They import and wrap the round-2 code.

## Version 3 (2026-12-23): the user-approved KEGG-reaction gene link; saved to KBase

**Saved (2026-12-23).** The five variants are now in narrative 276551: `bio1_nosterol_noheme` **43/2**,
`bio1_nosterol_hemin` **44/2**, `bio1_ergosterol_noheme` **45/2**, `bio1_ergosterol_hemin` **46/2** (version 2 of each;
v2 itself was never saved, so these carry v2 + v3 together) and the recommended `bio1_tetrahymanol_hemin` as the **new
object 276551/50/1**. Each was read back byte-identical and re-checked on the saved Media: growth 0.450543-0.453057 h-1,
ATP 4.0 per glucose anaerobically (`../export/results/verify_saved.json`).

**The only model change against v2** is one GPR, from the user's decision to attach gene links that KEGG supports even
where the ModelSEED EC has since been renumbered (shared rule and table: `../pc/v4_links.py`; log
`results_v3/CCF_s7_s8_kegg_rn_gpr_links.tsv`):

| variant | reaction | gene (KO, score/threshold, rank) | KEGG | why the EC-exact rule missed it |
|---|---|---|---|---|
| nosterol_noheme, nosterol_hemin, ergosterol_hemin, tetrahymanol_hemin | rxn00910_c0 MTHFR (NADPH) | gene_1119 (K25004, 1.061, rank 2) | R01224 | DB EC 1.5.1.20, now 1.5.1.53 |
| ergosterol_noheme | rxn04954_c0 MTHFR (NADH) | gene_1119 (K00297, 2.080, rank 1) | R07168 | DB EC 1.5.1.20, now 1.5.1.54 |

Each variant gains exactly one link, on whichever MTHFR reaction its own gapfill chose; gene_1119 was already on
rxn31870_m0 in every variant. Genes stay at 578 (572 exported). **NADPH is the better supported cofactor** (K25004 holds
the fungal enzymes, including yeast MET13/MET12, and gene_1119 is 51.5 % identical to MET13; the higher K00297 ratio is a
domain-threshold artefact), so `ergosterol_noheme` is inconsistent with the other four. Swapping its reaction changes
nothing: growth 0.453057, ATP 4.0, identical product FVA ranges (independent check, 2026-12-23).

**Determinism.** Runs `cc/results_v3` (PYTHONHASHSEED 0) and `cc/results_v3_rerun` (4242) on poplar: all 17 stage and
final models byte-identical, 46 of 49 tables identical, the other 3 timing only. The independent checker gives the same
result as v2 on every test (A-I) for all five variants.

**Open issues: all of v2's remain** (below), and two more from the literature check of 2026-12-23:
1. **The bifurcating-hydrogenase inference now has a direct experimental answer, and it points the other way.** Zhang et
   al. 2026 (mBio 17:e0164326, PMID 42560076) measured H2:NAD+ oxidoreductase activity but **no** pyruvate:ferredoxin
   oxidoreductase activity in the organelle fraction of *C. churrovis* itself, and reconstituted [FeFe] Hyd + NuoE/NuoF
   making H2 from NADH without ferredoxin. The model uses the bifurcating hydrogenase rxn16350_m0 plus PFOR rxn05938_m0.
   What-if runs are in `../hypotheticals/` (block H): with the measured route the ATP yield stays 4.0 per glucose and
   growth is unchanged, but the products move from H2 30.9 / formate 0.06 to H2 15.4 / acetate 15.4 / formate 15.5, much
   closer to the measured formate-rich profiles. Changing the mechanism needs a decision.
2. **p-aminobenzoate is experimentally essential in the closest modelled relative** (Wilken et al. 2021, *Neocallimastix
   lanati*), but in this model pABA has exactly one producing reaction, the gene-less rxn03841_c0, and removing folate
   changes growth only in the 6th decimal. Folate/pABA is a likely real auxotrophy the model does not reproduce.

## Version 2 (2026-11-20): glycogen/ACP carbon (C-D2), gene links (C-4), tetrahymanol (C-5)

**Status of the biomass variants (v2).**

| variant | status | sim. growth h-1 | gapfill-medium growth h-1 |
|---|---|---|---|
| **bio1_tetrahymanol_hemin** | **recommended (literature + genome)** | 0.450543 | 0.455037 |
| bio1_nosterol_noheme | iNlan20 convention | 0.453057 | 0.457187 |
| bio1_nosterol_hemin | iNlan20 convention (+ hemin) | 0.451941 | 0.456051 |
| bio1_ergosterol_noheme | not supported (sensitivity only) | 0.453057 | 0.457187 |
| bio1_ergosterol_hemin | not supported (sensitivity only) | 0.451941 | 0.456051 |

- Ergosterol: Caecom1 has no ERG1 / ERG11 / ERG25 / ERG3 gene and 0 P450 domains (`../../research/sterol/genome_evidence_Caecom1_vs_Phchr4_2.tsv`), so these variants only test a sterol supplement.
- All numbers: final v2 run on poplar (`/scratch/afreiburger/biot_poplar/integration_ccv2/cc/results_v2`, PYTHONHASHSEED 0, 16:09-16:22 CST), copied to `results_v2/` (tables) and `models_v2/` (gitignored). The v1 outputs in `results/` and `models/` are unchanged.
- Run: `CC_ROOT=/scratch/afreiburger/biot_poplar/integration_ccv2 bash sync_poplar.sh`, then on poplar `CC_ROOT=<root> CC_OUT=cc/results_v2 nohup bash code/kbase_pipeline/integration/cc/run_cc_full.sh` (about 13 min). The v2 build uses its own poplar root, a hard-linked copy of the shared code tree; `sync_poplar.sh` refuses to sync when a shared input differs from git HEAD. FVA workers are capped at `BIOT_PROCESSES` (4).
- Nothing was saved to KBase and no git commit was made.

### C-D2: glycogen and polymer carbon accounting

**Finding.** Caecom1 did not have the Phchr4_2 glycogen problem. The v1 chain had already rewritten the branching enzyme rxn09399 to 4 amylose + H2O -> glycogen (C24H42O21), so no glycogen reaction created carbon. The v1 strict residual of 0.0245 C-mmol/gDW/h (all 4 variants) came from the acyl-carrier protein instead:
- the draft writes ACP as `HRS` and every acyl-ACP as acyl-`RS`, with the 4'-phosphopantetheine arm hidden in R; apo-ACP is `HOR`;
- so CoA + apo-ACP -> PAP + ACP (rxn06023) loses 11 C per turnover, and bio1 (ACP consumed, apo-ACP released, 0.0049 each) carries that carbon into biomass uncounted: 0.0049 x 11 x 0.4545 = 0.0245.

**Changes (`cc_full_lib.apply_polymer_units`, `rescale_glycogen_biomass`; they replace `cc_curation.apply_polymer_repairs` at s1, in the gapfill candidate pool and after every gapfill integration).**
1. One glycogen unit = one anhydroglucosyl residue, C6H10O5 (162.14 g/mol). cpd00155 (c0, e0) gets that formula. Every DB and template glycogen synthase, phosphorylase and glucosidase already transfers one residue per turnover.
2. rxn09399 (branching enzyme) goes back to the DB stoichiometry, 1 amylose residue -> 1 glycogen residue (the v1 4:1 rewrite is undone). Amylose keeps its v1 formula C6H10O5.
3. Pool reactions on the residue basis: rxn10348 (alpha-amylase) becomes 5 amylose + H2O -> maltopentaose. Rewrites for the glycogen(n-1)-carrier reactions rxn09398, rxn08615, rxn05740 and rxn10533 are defined, but the round-2 blacklist already excludes them (DB mass imbalance). Any polymer reaction still C-unbalanced is blocked: in the pool these are the starch reactions rxn06094 and rxn06096 (starch C36 vs amylose C6) and rxn10363 (glycogen phosphorylase on branching glycogen). None of them is in the model.
4. bio1 glycogen coefficient, at constant glycogen mass:
   - 0.347863 mmol/gDW x M(C24H42O21) 666.578 g/mol = 231.88 mg/gDW;
   - 231.88 / M(C6H10O5) 162.141 = **1.430104 mmol residues/gDW** (factor 4.1111, not 4, because the C24 formula includes one H2O per 4 residues);
   - glycogen carbon rises from 8.349 to 8.581 C-mmol/gDW (+2.8 %). Log: `results_v2/CCF_s1_glycogen_unit_rescale.tsv`.
5. ACP family (34 metabolites at s1, e.g. ACP HRS -> C11H22N2O7PS, butyryl-ACP C4H7ORS -> C15H28N2O8PS, apo-ACP HOR -> HO): the DB formula with the carrier-protein R group omitted. The protein appears unchanged on both sides of every reaction, so every ACP reaction stays balanced, and the independent checker (which treats any R formula as unknown) can now count the carbon.
6. Other biomass polymers: there are none. bio1 contains glycogen, and trehalose is a defined disaccharide (C12H22O11, made by TPS1/TPS2, balanced). Glucan, chitin and mannan are not in the Caecom1 bio1. The non-biomass polymer species with R-dropped draft formulas (cellulose / 1,3-beta-glucan / 1,4-beta-mannan `C6H10O52`, chitin `C8H13NO52`, starch `C12H20O102`) have the right carbon count. They carry no flux at the optimum and were not changed (they are the 6 pre-existing E-test flags of the independent checker).

**Strict carbon balance** (C_in - C_out - mu x biomass C, every species counted with the carbon written in its formula; s9 `CCF_s9_strict_carbon_balance.tsv`):

| | v1 models (C24 glycogen, ACP `HRS`) | v2 models |
|---|---|---|
| residual, all variants (C-mmol/gDW/h) | 0.0245 (rxn06023) | **0.0** (all 5; also 0.0 in the independent checker's F test) |
| C-unbalanced reactions carrying flux | rxn06023_c0 | none |

Growth effect: v2 growth on the simulation medium is now sugar-limited (glucose, sucrose, maltose and malto-oligosaccharides at their bounds). With the v1 glycogen carbon (1.39145 residues) bio1_nosterol_noheme would grow at 0.454274 instead of 0.453057, so the residue basis explains most of the change from v1 (0.454549, which was capped by cysteine uptake).

### C-4: gene links for gapfilled reactions

**Why the links were missing (v1 code).**
- `hydrogenosome_cc/scripts/cc_gapfill.py` `integrate()` (l. 388-416) sets `gpr_status = "gapfilled_no_gene"` on every integrated reaction (l. 405) and never writes a GPR.
- The genes it does find come from `evidence_class()` (l. 366-385) through `_ec_gene_index()` (l. 352-363). That index holds CDD/Pfam/TIGR domain descriptions that quote an EC (`cazyme_gating/cache/dms_2959_59_2.json`), not KOfam. They are written only to the report column `domain_EC_genes(not used as GPR)` (l. 411).
- v1 s4 (`cc_full_lib.vitamin_gene_additions`, v1 l. 893) used only the curated `VITAMIN_ECS` / `PRECURSOR_ECS`. The Phchr4_2 F4 KEGG-module pass (`../pc/evidence.py` `module_reaction_support` / `vitamin_candidates`) had not been ported, and there was no amino-acid module at all. So the BCAA, citrate-synthase and purine steps reached the model only through gene-less gapfill.

**(a) s4 KEGG-module pass (`kegg_module_additions`; table `results_v2/CCF_s4_kegg_module_pass.tsv`).**
- Modules: the 2026-11-13 vitamin + bio1-precursor snapshot (M00034, M00048, M00050, M00115, M00119, M00120, M00123-M00127, M00133, M00134, M00573, M00577, M00840, M00841, M00895-M00899, M00911-M00913, M00916, M00950, map00790_pABA, map00760_NADK).
- The amino-acid modules of the Pc v2 pass (M00010, M00015, M00022-M00026, M00028, M00030, M00433, M00570, M00844, M00845, map00220_CPSA, map00250_GDH; copied at 15:37 CST, md5 in `inputs/README_kegg_snapshot.txt`).
- Terpenoid backbone M00095, M00849 and M00367 (fetched 2026-11-20). M00849's archaeal steps have no Caecom1 gene. Its K00054 class II HMGR, and the HMGR ECs in general, are excluded here: C-5 adds HMGR with a cofactor decision.
- Rules: KEGG RN -> ModelSEED via DB aliases (EC fallback); gene support = KOfam-assigned genes of the line's KO; Fungi-template reactions only; O2/H2O2/O2- reactions never added; NAD forms of NADPH-only DHFR never added.
- Direction: Fungi template, then DB, then the module's REACTION line (main substrate -> product, using the reaction's own KEGG alias), else reversible. Aminotransferases (EC 2.6.1.-) stay reversible, because M00119 runs the valine aminotransferase in the degradation direction.
- Decisions: 29 ADD_gene_supported, 11 ADD_localisation_duplicate (c0 copies of m0-only enzymes, flagged), 94 present, 50 missing_no_gene, 41 not in the template, 2 NOT_added (DHFR-NAD rxn00684; NadB-O2 rxn00338), 2 excluded (HMGR rxn01500 / rxn01501).

| module group | reactions added (genes) |
|---|---|
| Arg | NAGS rxn00192_c0 dup (gene_7878), ornithine acetyltransferase rxn01636_c0 dup (gene_7878), NAGK rxn01917_c0 and NAGSA-DH rxn02465_c0 (gene_1739, gene_16704) |
| Glu (M00010) | citrate synthase rxn00256_c0 (gene_680), IDH-NAD rxn00505_c0 and IDH-NADP rxn00198_c0 dup (gene_3000) |
| His | rxn02160_c0 (gene_3237), HisC rxn02320_c0 (gene_13394), rxn02835_c0 (gene_1915), rxn03135_c0 (gene_12640) |
| Ile/Val | Thr deaminase rxn00737_c0 dup, ALS rxn08043_c0 dup (gene_9762/13095/13851), KARI rxn03435_c0 dup + rxn03436_c0 (gene_2920), DHAD rxn03437_c0 (gene_1766), BCAT rxn01575_c0 (gene_1622) |
| Lys | homocitrate synthase rxn00202_c0 (gene_6865/12108), homoaconitase rxn02466_c0 + rxn03034_c0 dup (gene_895/2642), HIDH rxn01419_c0 (gene_7837), AAR rxn06675_c0 / rxn06802_c0 (gene_14270) |
| Phe / Pro / Trp | rxn01000_c0 (gene_7811) / rxn00931_c0 (gene_2695), rxn02373_c0 (gene_19885) / anthranilate synthase rxn00726_c0 (gene_2300/2301/2327) |
| folate | Fol1 c0 copies rxn02200/02201/02503/02504_c0 (gene_10388), rxn03167_c0 (alkaline phosphatases gene_55/1014; module KO K01077) |
| pantothenate / CoA | Val aminotransferase rxn00903_c0 (gene_1622), PPCS rxn12512_c0 (gene_7138) |
| purine | GAR synthetase rxn02895_c0 (gene_6229), GMP synthase rxn00916_c0 (gene_1401), PurK/PurE rxn05114_c0 / rxn05115_c0 (gene_9204/15723) |
| pyridoxal | rxn03445_c0 (gene_11274, SerC/PdxF) |
| terpenoid | HMG-CoA synthase (DB form) rxn01454_c0 (gene_1463/11410) |

s4 adds 72 reactions in all: 30 from the v1 vitamin-EC pass, 40 from the module pass and 2 from C-5. Every s4 audit stays 0.

**(b) s7/s8 KOfam GPRs on gapfilled reactions (`attach_kofam_gprs_to_gapfilled`; every row in `results_v2/CCF_s7_s8_kofam_gpr_attachments.tsv`).**
- Rule: GPR = OR(genes) only when a gene is KOfam-assigned (score/threshold >= 1, any rank) to a KO whose EC equals one of the reaction's full DB ECs.
- It applies to single-compartment, non-boundary, non-token reactions without a GPR. Pfam/CDD and sub-threshold evidence are never used.
- Status `gapfilled_kofam_gene(EC-exact)`. 11 distinct reactions, 50 attachments over the 5 variants:

| reaction | DB EC | GPR (KO, score/threshold, rank) | variants |
|---|---|---|---|
| rxn00137_c0 | 3.1.3.7 | gene_7693 (K01082 1.447 r1) | 5 |
| rxn00605_c0 TPS1 | 2.4.1.15 | gene_782/11969 (K00697 r1), gene_1606/3355/13576 (K16055 r1) | 5 |
| rxn00898_c0 DHAD | 4.2.1.9 | gene_1766 (K01687 1.600 r1) | 5 |
| rxn02185_c0 ALS | 2.2.1.6 | gene_9762/13095 (K01652 r1), gene_13851 (K01653 4.971 r1) | 5 |
| rxn02186_c0 KARI | 1.1.1.86 | gene_2920 (K00053 6.823 r1) | 5 |
| rxn06023_c0 AcpS | 2.7.8.7 | gene_6456, gene_7066 (K00997 ~1.13, **rank 3**; gene_7066 is the FAS) | 5 |
| rxn09399_c0 GBE | 2.4.1.18 | gene_917/6787/6789 (K00700 r1) | 5 |
| rxn00527_c0 Tyr-AT | 2.6.1.1;2.6.1.5;2.6.1.57;2.6.1.9 | gene_2673 (K14454 GOT, 2.6.1.1), gene_13394 (K00817 HisC, 2.6.1.9) - **multi-EC DB record** | 5 |
| rxn00346_c0 panD | 4.1.1.11;4.1.1.15 | gene_1073 (K01580 **glutamate** decarboxylase, matched 4.1.1.15) - **multi-EC DB record** | 5 (s7 in 4, s8 in tetrahymanol) |
| rxn00306_c0 / rxn00520_c0 SCS | 6.2.1.4 | gene_5864 (K01900 r1), gene_3139/6874 (K01899 **rank 2**); OR of both subunits (not AND) | 3 / 2 |

- The multi-EC rows meet the rule only through a secondary EC of the DB record, so the activity on this substrate is an inference. They are flagged `kofam_ec_exact_multi_ec`. rxn00346 matters: it flips the pantothenate case (below).
- Rank-1 vs any rank: rank>1 rows are used for rxn06023 (both genes, rank 3) and for the K01899 genes gene_3139 / gene_6874 on rxn00306 / rxn00520 (rank 2). Every other attached gene is rank 1, and each of these reactions also has a rank-1 gene except rxn06023.
- Round-3 scan rerun (`../verify/round3/geneless_with_gene_scan.py`, unchanged, `results_v2/verify_v2/scan_v2Cc_*.tsv`): **0** gene-less reactions with an EC-exact rank-1 KOfam gene in all 5 models (v1: 18, of which 17 carried flux).

**Vitamin cases, re-derived** (`CCF_s9_vitamin_cases.tsv`; identical in all 5 variants except where noted). Route counts are the pFBA route with every gapfill reaction open, as s4 additions / s7 gapfilled + KOfam GPR / s8 gapfilled + KOfam GPR / s7 gene-less / s8 gene-less:

| vitamin | case v2 | route counts (nosterol_hemin; tetrahymanol) | v1 case |
|---|---|---|---|
| folate | gapfilled gene-less (s8) | 9/0/0/1/5 | gapfilled gene-less (s8) |
| thiamine | gapfilled gene-less (s8) | 5/0/0/2/7 | gapfilled gene-less (s8) |
| riboflavin | gapfilled gene-less (s8) | 9/0/0/3/3 | gapfilled gene-less (s8) |
| pantothenate / CoA | genes + s4 additions + gapfilled with KOfam GPR (s7; s7+s8 in tetrahymanol) **[via the secondary EC of rxn00346: GAD gene_1073 as aspartate decarboxylase]** | 10/4/0/5/2; 10/3/1/5/2 | gapfilled gene-less (s8) |
| pyridoxal | genes (draft route) | 4/0/0/2/2 | genes (draft route) |
| NAD | genes + added reactions (s4) | 10/0/0/4/2 | genes + s4 |
| biotin | uptake only | - | uptake only |

- Without the rxn00346 GAD inference, pantothenate is again a candidate auxotrophy: there is no panD gene.
- Folate, riboflavin and thiamine have no gene for pabB/pabC, RibB/RibE (3.5.4.26 / 2.5.1.9 / 4.1.99.12) or ThiC/THI4. Their s4 module additions (the Fol1 c0 copies, purine steps) do sit on the routes.
- The independent checker blocks ALL gene-less reactions, including generic s7 steps such as adenylosuccinate lyase rxn00800/rxn03136 (no KOfam gene for 4.3.2.2) and aconitase rxn00973. With that stricter test only PLP is made de novo (indep_verify G).

**v3 completeness check (2026-11-24, task T3; no model change).** Every reaction WITHOUT a GPR in all 5 v2 models (not only flux-carrying or gapfilled ones; closed (0,0) reactions and transports included) was scanned with the v3 rule of `../pc/v3_gpr.py` (KOfam-assigned, score/threshold >= 1, any rank, KO EC = a full DB EC; spontaneous, exchange/biomass/pseudo and O2/H2O2/O2- reactions not eligible): `../verify/v3/geneless_ec_scan.py`, outputs `results_v3/scan_v2/v2Cc_<variant>_{geneless_census,attach_dry_run}.tsv` and `_summary.json`. **No reaction matches in any variant** (open gene-less: 31-32 gapfilled, 37-38 transports, 2 spontaneous, 8 biomass/pseudo; closed: 2), so the C-4b attachment above is complete and the v2 payloads are unchanged. Per-variant counts, the remaining gene-less enzymatic reactions with their best sub-threshold KOfam hits, and the GFF reverse check: `../../reports/gene_mapping_status.md`.

### C-5: tetrahymanol (recommended variant)

**Route** (s4, `results_v2/CCF_s4_tetrahymanol_route.tsv`): acetyl-CoA -> acetoacetyl-CoA (rxn00178, gene_5850) -> HMG-CoA (rxn30701 / rxn01454, gene_1463) -> **mevalonate (HMGR rxn01501_c0, NADPH, reductive only, gene_1025; added)** -> MVK rxn01607 (gene_2484) -> PMVK rxn02322 (gene_8190) -> MVD rxn00829 (gene_4933) -> IDI rxn00830 (gene_106) -> GPP / FPP rxn01213_c0 / rxn01466_c0 (gene_1643; already in the draft, so the research table's 'absent from model' note is outdated) -> squalene (rxn00498 + rxn02062 NADPH / rxn28880 NADH / rxn04147, all gene_12122, draft) -> **tetrahymanol (rxn02064_c0, squalene + H2O, forward only, gene_7790; added by hand)**. The only missing steps were HMGR and rxn02064.

**HMGR cofactor: NADPH (rxn01501, EC 1.1.1.34).** Evidence in `inputs/hmgr_cofactor_evidence/` (alignment script, UniProt references, PubMed abstracts).
- At the Pseudomonas mevalonii NAD-specificity residue Asp146 (Friesen et al. 1996, PMID 8810898), gene_1025 has **Cys**. Every NAD(H)-specific class II enzyme (P. mevalonii, B. cenocepacia, D. acidovorans) and the dual A. fulgidus enzyme has Asp there; the NADPH enzymes have Tyr.
- At the Leu152 position before the GGG loop, gene_1025 has **Arg**, as the NADPH-preferring S. pneumoniae (Miller & Kung 2018, PMID 29224355) and E. faecalis MvaE do (K-R-GGG). The NADH enzymes have G/N-L-GGG.
- This is a sequence inference; no Caecom1 activity has been measured.
- The NADH form rxn01500 is blacklisted in the gapfill, because both forms together would act as a transhydrogenase.
- Sensitivity: the NADH form gives the same growth (0.450543) and ATP (4.0; 54 ATP per tetrahymanol).

**Biomass.** bio1_tetrahymanol_hemin = bio1_nosterol_hemin (the 5 template sterols and UQ8 removed, heme kept and supplied as hemin) + tetrahymanol cpd03625 at **0.005 mmol/gDW** (2.14 mg/gDW). The coefficient is an **assumption**; no measured content exists. The medium is MaltExtract_anaerobic(+_gapfill)_hemin, the same as the _hemin variants, so no new Media object is needed.

**Acceptance for the route** (`CCF_s9_tetrahymanol_route_checks.tsv`, all pass):
- tetrahymanol demand with the O2/H2O2/O2- exchanges closed is 0.726, and no O2-, H2O2- or O2--containing reaction is in its route;
- 0 with no carbon source;
- the anaerobic glucose ATP yield falls from 4.0 to 3.46 when 0.01 tetrahymanol per glucose is forced, an ATP cost of 54 mol ATP per mol tetrahymanol: the route consumes ATP, it does not create it;
- NAD(P)H and reduced-Fd drains with no carbon are 0;
- the independent checker passes all tests on this model.

**Coefficient sensitivity** (`CCF_s10_tetrahymanol_sensitivity.tsv`, final model, no re-gapfill):

| tetrahymanol mmol/gDW (mg/gDW) | growth sim. | growth gapfill med. | ATP/glucose | route ATP cost mmol/gDW (% of bio1 GAM 60) |
|---|---|---|---|---|
| 0 | 0.451945 | 0.456467 | 4.0 | 0 |
| 0.002 (0.86) | 0.451383 | 0.455894 | 4.0 | 0.108 (0.18 %) |
| **0.005 (2.14)** | **0.450543** | **0.455037** | 4.0 | 0.270 (0.45 %) |
| 0.012 (5.15) | 0.448595 | 0.453050 | 4.0 | 0.648 (1.08 %) |
| HMGR blocked | 0 | 0 | - | - |

### v2 acceptance (`CCF_s9_acceptance.tsv`, all 5 variants)

| test | value (all 5) |
|---|---|
| ATP / GTP / PPi from nothing, every compartment, H+ open/closed, O2 closed/offered | 0 |
| reductant drains incl. reduced Fd; electron creation with 10 free ATP | 0 / 0 |
| O2 / H2O2 / superoxide production with their exchanges closed (2 media, every compartment) | 0 / 0 / 0 |
| net O2 production with O2 uptake open (biomass closed; FVA at max growth) | 0 |
| reactions open in a DB-forbidden direction (H2O-tolerant matcher) | 0 |
| ATP per carbon, every C exchange | max 0.667 (glucose, malto-oligosaccharides) |
| STRICT carbon balance at max growth | 0 |
| growth on inorganic ions only | 0 |

**Independent checker** (`../verify/round3/indep_verify.py`, unchanged; `results_v2/verify_v2/v2Cc_*_summary.json`), all 5 models:
- A, energy/redox creation: 0/88 failures. B, O2/H2O2/O2- with O2 closed: 0/28.
- C1, structural oxidant violations: 0. C2, net O2 secretion: 0.
- D: no non-whitelisted reaction is open against the DB; at the optimum only GAPDH rxn00781 carries flux against the DB, plus SDH/FRD rxn00288_m0 (0.05) in ergosterol_hemin and tetrahymanol_hemin; both are whitelisted.
- E: the same 6 flags as v1 (CELLU-e pseudo-polymer; cellulose / 1,3-beta-glucan at 4 ATP per C6 unit).
- F: residual 0 (v1: 0.024).
- G: gene-less with KOfam gene 0.
- I: 41-42 H2O-consuming one-direction reactions. New: homocitrate synthase, HMG-CoA synthase rxn01454, homoaconitase and squalene-tetrahymanol cyclase, all in the correct biosynthetic direction. Gone: v1 rxn09399.

**s10** (`CCF_s10_*`):
- Anaerobic glucose ATP is 4.0 in all 5 variants. With the bifurcating hydrogenase rxn16350_m0 off, or all hydrogenases off, or PFOR off, it is 3.0; with PFOR-only Fd halving it is 3.333.
- The max-ATP spectrum is 4 H2 + 2 acetate + 2 CO2.
- Blank growth on the simulation medium: see the table at the top. Products, e.g. tetrahymanol: H2 30.85, acetate 15.44, CO2 15.10, formate 0.06.
- +cellulose (10 glc-eq, placeholder): 0.454549 in every variant (the L-cysteine cap of v1).

**Gapfill sizes (s7 / s8 per variant):** nosterol_noheme 53/15, nosterol_hemin 52/15, ergosterol_noheme 53/15, ergosterol_hemin 52/15, tetrahymanol_hemin 52/16. v1: 64-67 / 18-20. Final models have 1716-1717 reactions and 578 genes (v1: 1690-1692 / 552).

**Determinism.** Two full runs from s0 (PYTHONHASHSEED 0 and 4242, `cc/results_v2` and `cc/results_v2_rerun` on poplar):
- all 17 stage and final model JSONs are md5-identical;
- 43 of 47 tables are byte-identical, and the other 4 differ only in `seconds` / `build_s` / CCF_meta timing (`results_v2/verify_v2/determinism_compare_runs.txt`).

**KBase export (no save).** Scripts are in `../export/v2/` (copies of the git-HEAD export scripts with v2 paths). The genome_ref is 276551/10/1 and the template 12998/5/7. Every object passes the round trip, typespec (0 jsonschema errors), the ATP matrix, growth and the KBase-Media checks.
- The exported glycogen is C6H10O5 with coefficient 1.430104, the ACP family has the new formulas, HMGR rxn01501 is '<' and rxn02064 is '>'.
- Payload provenance: script `kbase_pipeline/kbase_export/export_fbamodel.py`, command line `integration/export/v2/build_exports_v2.py`.
- Validator fix in the v2 copy: the inherited `+cellulose` growth check set the glucan bound before `L.growth` re-applied the medium, so it tested blank growth. That was invisible in v1, where both were cysteine-capped.

| object (ws 276551) | payload md5 | bytes | in ws |
|---|---|---|---|
| Caecom1_cc_full_final_bio1_nosterol_noheme | 3b9007eecd80fadc1e0e99b4bd1aad9e | 2415382 | yes (43) -> version 2 |
| Caecom1_cc_full_final_bio1_nosterol_hemin | cc6f52db7fbe1e79231faf9834cf36de | 2414294 | yes (44) -> version 2 |
| Caecom1_cc_full_final_bio1_ergosterol_noheme | 8712d371c42af4785b67e98c0a315c4f | 2415567 | yes (45) -> version 2 |
| Caecom1_cc_full_final_bio1_ergosterol_hemin | 784cd0c206c44342ba217cb25d64550d | 2414405 | yes (46) -> version 2 |
| **Caecom1_cc_full_final_bio1_tetrahymanol_hemin** | 84c77d4865a40a38e7a2caa9af77530b | 2415215 | new |

Payloads: `../export/v2/payloads/<name>.save_objects.json` (manifest `payload_manifest.json`). Validation: `../export/v2/results/`. Refreshed read-only ws listing: `../export/v2/checks/kbase_readonly_checks.json`. No new Media payload is needed.

**Open issues (v2).**
1. **The pantothenate case depends on rxn00346 <- GAD gene_1073** (a secondary EC of the multi-EC DB record). The same is true of rxn00527 <- HisC. The rule as given admits them; reject them if only the primary EC should count.
2. **Localisation.** 11 c0 copies of m0-only enzymes were added (flagged `localisation_duplicate`). The hydrogenosomal versus cytosolic location of BCAA, Lys, Arg and Fol1 activity is not resolved.
3. **Subunit logic.** The SCS GPR from C-4b is OR over the alpha and beta genes, not AND.
4. **No measured tetrahymanol content.** The 0.005 coefficient is an assumption (sensitivity above). HMGR NADPH is a sequence inference.
5. Unchanged from v1: no de novo cysteine (no sulfate-assimilation genes); spermidine through the gene-less homospermidine route; the bifurcating-hydrogenase inference (4 vs 3 ATP); the malt-extract medium is a collaborator question.

**v2 files.**
- Code: `cc_full.py`, `cc_full_lib.py` (v2 section at the end), `run_cc_full.sh` / `sync_poplar.sh` (CC_ROOT / CC_OUT), `make_kegg_tables_cc.py`, `verify/v2_verify.sh` (determinism + independent checker + gene-less scan on poplar), `verify/summarize_v2.py` (-> `results_v2/summary_v2.md`).
- Inputs: `inputs/` (KEGG snapshot + `README_kegg_snapshot.txt` with md5s; `hmgr_cofactor_evidence/`).
- Outputs: `results_v2/` (all CCF_ tables; new: `CCF_s1_glycogen_unit_rescale`, `CCF_s4_kegg_module_pass`, `CCF_s4_tetrahymanol_route`, `CCF_s7_s8_kofam_gpr_attachments`, `CCF_s9_strict_carbon_balance`, `CCF_s9_o2_open`, `CCF_s9_tetrahymanol_route_checks`, `CCF_s10_tetrahymanol_sensitivity`), `results_v2/verify_v2/`, `models_v2/` (gitignored).
- Export: `../export/v2/{build_exports_v2,validate_exports_v2,build_payloads_v2,kbase_readonly_checks_v2}.py`, `out/`, `results/`, `payloads/`, `checks/`.


## Version 1 (integration rounds 2-3; outputs in `results/`, `models/`)

**Integration round 2 (second verification, 2026-11-13).** Some direction layers that were Cc-only now live in the shared
library `atp_harness/biot_model_tools.py`, so the P. chrysosporium chain uses the same rules. These are: the DB whitelist,
the direction corrections, the oxidant rule, the carboxylase rule, H2O-tolerant DB orientation, and the hydrolysis-rule
guard. See "Verifier fixes, integration round 2" below. `hydrogenosome_cc/` is still unchanged.

**Where the numbers come from.** All numbers below are from the final integration-round-2 run of 2026-11-13 (16:57-17:20
CST, `cc/results` on poplar, copied to `results/` and `models/`), unless a section says otherwise.
- Software: Gurobi 13.0.1, cobra 0.29.1, modelseedpy 0.4.3, 1 thread per solve, PYTHONHASHSEED=0.
- ModelSEED DB: snapshot `5389554a` (the pinned ferredoxin-one-electron branch).
- Logs and tables are in `results/`.
- The previous verified run (`cc/results_fix3`, 13:57-14:16) is kept on poplar. Local copies are in the session scratchpad
  backup.
- Nothing was written to KBase and no KBase job was started. The chain read cached public objects only: CFCMM 251530/2/2
  and the Fungi template 12998/5/7.

**Adversarial verification (2026-11-13) fixed three defects; see "Verification fixes" below.**
1. The round-2 hydrolysis direction rule had reversed four condensations (cystathionine beta-synthase x3, dihydropteroate
   synthase), which removed cysteine synthesis.
2. The C1 DB layer missed two reactions whose H2O differs from the DB.
3. The V1 classification ignored gene-less s7 additions.

After these fixes, growth on the simulation medium moved from 0.3827 to 0.4545 h-1, and all audits stay 0.

**Open collaborator question:** whether C. churrovis was grown in this malt-extract medium is not known. Every growth and
scenario number is conditional on it.

## Run

```bash
bash integration/cc/sync_poplar.sh      # local: rsync code + inputs (same relative layout) to poplar .../integration/code/kbase_pipeline/
ssh poplar 'cd /scratch/afreiburger/biot_poplar/integration && setsid nohup bash code/kbase_pipeline/integration/cc/run_cc_full.sh > cc/run_cc_full.log 2>&1 < /dev/null &'
rsync -a poplar:/scratch/afreiburger/biot_poplar/integration/cc/results/ integration/cc/results/   # models/ -> integration/cc/models (gitignored)
```

- A run takes about 20-25 min.
- On poplar, `cc/results` holds the final integration-round-2 run (copied here). The other directories are kept:
  - `cc/results_round2a` and `cc/results_round2b`: the two intermediate round-2 runs;
  - `cc/results_fix3`: the verified run;
  - `cc_pre_verifierfix_backup/results`: the builder's original run.
- `run_cc_full.sh [stage]` stops after the given stage (`s0`...`s10`).
- **Determinism.** A second run used a different `PYTHONHASHSEED` and ran concurrently into `cc/results_rerun`. All 15
  model JSONs and 34 of 37 TSVs were byte-identical. The other 3 TSVs (`CCF_stage_table`, `CCF_s7_s8_gapfill_summary`,
  `CCF_s7_s8_gapfill_rounds`) differ only in their `seconds` / `build_s` columns.
- **The verifier reproduced the pre-fix run.** It used `PYTHONHASHSEED=777` (`cc/results_verify`) and got the same
  byte-level result: 15/15 models and every TSV except the timing columns.
- **Three post-fix runs.** `results_fix`, `results_fix2` and `results_fix3` (fix3 adds verification fix 3) produced
  byte-identical models (15/15) and stage tables that differ only in `seconds`.
  - In `CCF_s10_scenarios.tsv`, `results_fix2` differs from the other two in 2 cells of `flux_rxn00543_c0`. This is an
    alternate pFBA optimum through an NAD/NADP ADH pair; products and growth are identical.

## Stage table (`results/CCF_stage_table.tsv`)

How to read the columns:
- **ATP columns:** mol ATP per mol substrate, from the CFCMM ATP test (carbon uptake = 1).
- **guard:** glucose, anaerobic, with PFOR and both PFL copies knocked out.
- **from nothing:** maximum ATP / GTP / PPi hydrolysis with no carbon. It is tested in every compartment that has the
  species, with H+ exchange open and closed and O2 closed and offered.
- **e-:** H2 / formate / acetate / ethanol / succinate / D-lactate export with no carbon and 10 free ATP.
- **drains:** NAD(P)H, quinol, FADH2 and reduced-ferredoxin drains plus H2 / formate export, with no carbon, in every
  compartment (40-48 tests).
- **O2/H2O2:** maximum production through a temporary demand reaction in every compartment, with the O2, H2O2 and
  superoxide exchanges closed in both directions. It is run on 2 media (14 tests), described under C1.
- **DB viol.:** reactions open in a ModelSEED-DB-forbidden direction, excluding the whitelist.
- **growth:** h-1 on MaltExtract_anaerobic (simulation medium) and on the `_gapfill` medium, plus the variant supplements.
- `*` marks an unbounded LP that hit the cap.

| stage | rxns (open) | genes | glc anaer. | glc, O2 offered | guard | no C an/aer | acetate | from nothing ATP/GTP/PPi | e- | drains | O2 / H2O2 | DB viol. | growth sim. | growth gapfill |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| s0 Track A full draft | 1521 (1521) | 387 | 1000* | 1000* | 1000 | 1000* / 1000* | 0* | 1000 / 1000 / 1000 (c0, m0) | 0 | 1000 | **1000 / 1000** | 137 | - | - |
| s1 directions + DB + oxidant + audits | 1521 (1516) | 387 | 0 | 0 | 0 | 0 / 0 | 0 | 1000 / 1000 / 0 (m0 only) | 0 | 0 | **0 / 0** | 0 | - | - |
| s2 respiration / spurious ETC blocked | 1521 (1493) | 387 | 0 | 0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | - | - |
| s3 hydrogenosome module | 1552 (1523) | 458 | **4.0** | 4.0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | - | - |
| s4 vitamin-gene additions (+ spermidine precursor route) | 1582 (1553) | 474 | 4.0 | 4.0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | - | - |
| s5 CAZyme layer | 1599 (1569) | 552 | 4.0 | 4.0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | - | - |
| s6 biomass variants (pre-gapfill) | 1606 (1575) | 552 | 4.0 | 4.0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | 0 (all 4) | 0 (all 4) |
| s7 gapfill, vitamin-open medium (each variant) | 1670-1673 | 552 | 4.0 | 4.0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | 0.000143 | 0.469-0.472 |
| s8 gapfill remainder, simulation medium (each variant) | 1690-1692 | 552 | 4.0 | 4.0 | 0 | 0 / 0 | 0 | 0 / 0 / 0 | 0 | 0 | 0 / 0 | 0 | **0.4545** | 0.469-0.472 |

Notes on individual stages:
- **s0:** the draft makes O2 and H2O2 internally. The route reverses thioredoxin peroxidase `r-0590_c0` and spermidine
  oxidase `rxn01401_c0`, combined with the RNA/GTP token isomer swap and `rxn38902/3`
  (`results/CCF_oxidant_creation_test.tsv`). This is the round-2 artefact, now present in the full-gene draft.
- **s1:** the remaining m0 ATP-from-nothing (1000) comes from the mitochondrial F1Fo `r-0246_m0`. It is driven by an H+
  cycle through the pyrimidine-nucleotide carrier reactions `r-1526/1530/1531_m0`, which carry gene_28109, a gene that
  only the full JGI proteome contributes. Stage s2 removes it by blocking F1Fo.
- **s7:** the variants reach 0.469 (ergosterol_noheme) to 0.472 (nosterol_noheme) on the gapfill medium (final integration-round-2 run; the verified run gave 0.470-0.477). On the simulation medium growth stays at 0.000143, capped by
  the folate import ceiling, as in round 2.
- **s8:** the gene-less vitamin completion removes the folate cap. Growth on the simulation medium is 0.4545 in all four
  variants (pre-fix 0.3827).
- **Across the four variants:** the anaerobic ATP matrix and every audit are identical, and simulation-medium growth is
  identical to 6 digits. The gapfill-medium growth and the number of gapfilled reactions differ by variant after the fix.

**What holds growth at 0.4545 h-1.** At their medium bounds are L-cysteine uptake (0.0237) and the malt sugars (glucose
0.945, maltose 2.588, maltotriose 0.507, maltotetraose 0.095, maltopentaose 0.073, maltohexaose 0.220, sucrose
cpd00076 0.0996).
- After the fix, cysteine is also made from methionine by reverse transsulfuration: Met -> SAM -> SAH -> Hcy -> CBS ->
  cystathionine -> CGL. Methionine uptake is 0.029 of 0.076.
- That route is limited by methyl-group turnover: SAM -> SAH needs a methyl acceptor, and the biomass methylations are
  the only sink. So growth without cysteine uptake is still 0.
- There is no sulfate assimilation. KOfam finds no ATP-sulfurylase K00958/K13811, no APS kinase K00860 and no PAPS
  reductase K00390.
- With cellulose added, the same uptakes bind and growth does not change.

## Verification fixes (adversarial verification, 2026-11-13)

The verifier re-ran the orchestrator on poplar and reproduced the builder's stage table byte for byte
(`cc/results_verify`, `PYTHONHASHSEED=777`). It then ran its own checks with its own code, not the chain's audit
functions; their results are listed after this section. Three defects were fixed in this directory only
(`cc_full.py`, `cc_full_lib.py`). The chain was then re-run on poplar, and `results/` and `models/` now hold that run.

1. **Condensations reversed by the round-2 hydrolysis rule (C1 scope; changes results).**
   - The rule had set cystathionine beta-synthase (`rxn00953_c0`, `r-0338_c0`, `r910_c0`; gene_10852, K01697) to
     cystathionine hydrolysis. That left the model with no cysteine synthesis, which the pre-fix README called "a
     candidate auxotrophy".
   - It had also set dihydropteroate synthase (`rxn02200_m0`, Fol1 gene_10388) to hydrolysis.
   - The DB field of these reactions is `=`, so the DB layer did not catch them.
   - Fix: `DIRECTION_CORRECTIONS` (C1 item 6).
   - Effect: simulation-medium growth goes from 0.3827 to 0.4545 h-1 in all four variants. s7 / s8 add 60-66 / 19-21
     reactions (pre-fix 57-58 / 20). Every audit stays 0.
2. **"Global" DB enforcement missed reactions whose H2O differs from the DB.**
   - `cc_gapfill.db_direction` needs an exact metabolite-set match (only H+ ignored). It returned no orientation for
     `rxn30701` (HMG-CoA synthase, DB `>`) and `rxn34008` (sulfite reductase, DB `<`). Both were open in the
     DB-forbidden direction while `n_db_direction_violations` reported 0.
   - Fix: an H2O-tolerant fallback in `cc_full_lib.db_direction`.
   - `rxn30701` is now restricted. `rxn34008` is whitelisted with a justification and set to sulfite reduction.
   - The verifier's independent orientation check finds no other unresolved `>` / `<` reaction among the 148-180 per model.
3. **V1 classification ignored gene-less s7 additions.**
   - After fix 1, the s7 gapfill (vitamin-open medium) added the gene-less bacterial panD `rxn00346`. The old classifier
     blocked only s8 additions, so it reported pantothenate as "genes + added reactions (s4)" in one variant.
   - Fix: `vitamin_classification` also blocks s7 gene-less additions whose DB EC is one of that vitamin's
     `VITAMIN_ECS`, and names the stage(s) that carry the route.
   - A first attempt that blocked every s7 gene-less addition was too broad: it blocked generic steps, such as amino-acid
     transport, that every cofactor route needs. It was replaced before the final run.

**Independent checks (verifier's own code in `verify/`: `indep_check.py`, `cys_check.py`, `orient_cmp.py`), final models:**
- ATP / GTP / CTP / UTP / PPi and NADH / NADPH / FADH2 / reduced Fd / quinol / cyt c / GSH / Trx / H2 drains from nothing:
  - every compartment, H+ open and closed, O2 closed and offered;
  - 140 tests per model; **all 0**.
- The same tests detect the artefacts of the pre-fix s0 and s1 models (positive control).
- O2 / H2O2 / superoxide demand in every compartment with their exchanges closed:
  - all uptakes open, and the simulation medium; H+ open and closed;
  - 28 tests per model; **all 0**.
- ATP per carbon, every C-containing exchange, O2 closed and offered: maximum 0.667 (glucose and the glucans). No
  exchange is above glucose.
- Carbon balance at maximum growth: residual 0.0245 C-mmol, all from `rxn06023_c0`.
- DB direction:
  - The DB-forbidden directions still open are only the justified whitelist: `rxn00781`, `rxn00288_m0`, `rxn01225`,
    `rxn34008`.
  - At the optimum, flux runs against the DB direction only in GAPDH `rxn00781` and in `rxn00288_m0`, through the
    `r0275` shuttle (open issue 9).
- All 550 GPR genes are `gene_N` ids present in `Caecom1_GeneCatalog_20171213.gff3`.
- **Remaining finding: free H+.** With the H+ exchange closed, free H+ can be made in c0 and m0. This comes from
  H-unbalanced draft pairs: saccharopine DH `rxn00510/00511`, `rxn01149/01150`, and `r0275`. It is a mass-balance
  defect, not an energy one: the ATP tests with H+ closed are 0.
- **Determinism:** see Run. The models are byte-identical over 3 post-fix runs. 2 s10 pFBA cells are not unique.

## Round-3 adversarial verification (2026-11-19)
No code in this chain was changed in round 3. The verifier's code and outputs are in `../verify/round3/`.

**Reproduction and determinism.**
- The chain was re-run end to end on poplar twice with the current code, once with PYTHONHASHSEED 0 (`verify5/cc/`) and once with 4242 (`verify5/cc2/`).
- All 15 stage/final models are identical to `results/models/` in both runs: reactions, bounds, stoichiometry and GPRs.
- 35 of 39 tables are byte-identical. `CCF_stage_table.tsv`, `CCF_s7_s8_gapfill_summary.tsv` and `CCF_s7_s8_gapfill_rounds.tsv` differ only in the `seconds`/`build_s` columns, and `CCF_meta.json` only in timing.
- This closes the open issue "Determinism was not re-checked for the final Cc run". The thiamine/pantothenate case flip did not occur between these two seeds.

**Independent audits** (`../verify/round3/indep_verify.py`, all four variants) all pass:
- **Energy and redox creation:** 88 tests, 0 fail. Every NTP/PPi/acetyl-CoA/NAD(P)H/flavin/quinol/cyt c/Fd/H2/GSH pair, in every compartment, with O2 and H+ each closed or open.
- **O2/H2O2/O2- creation with O2 closed:** 28 tests, 0 fail, on the simulation medium and with every uptake open.
- **O2 opened artificially** (−100): no reaction makes or uses O2 at the optimum. Maximum net O2 secretion is 0, and there is no structural oxidant-forming direction.
- **Flux against the DB direction:** only GAPDH rxn00781 (whitelisted). There are no non-whitelisted open violations, and the independent all-compartment matcher agrees with the chain's matcher.
- **ATP per carbon, every exchange (666):** the maximum is 0.667 ATP per C, from glucose and the malto-oligosaccharides (4 ATP per hexose). No exchange without a formula gives ATP, except the cellulose pseudo-polymer `CELLU-e`: 12 ATP per unit.
- **Carbon balance at the optimum:** residual 0.024 of about 62 C-mmol/gDW/h. No flux-carrying reaction with a full formula is carbon-unbalanced.
- **Growth on the simulation medium:** 0.454549 h-1 in all four variants.

**Findings (judgment calls, not applied):**
1. **17 gapfilled gene-less reactions carry flux although a rank-1 KOfam gene exists for their EC, and no copy of the reaction carries that gene** (`../verify/round3/checks/scan_v5Cc_nn.tsv`). The strongest:
   - pantothenate precursor route: KARI rxn02186_c0 / rxn03436_c0 (gene_2920, K00053, score/threshold 6.82); acetolactate synthase rxn02185_c0 / rxn03194_c0 (gene_13851 K01653 4.97, gene_13095 K01652); DHAD rxn00898_c0 / rxn03437_c0 (gene_1766 K01687);
   - GAR synthetase rxn02895_c0 (gene_6229 K01945, 4.81) on the purine/folate route;
   - citrate synthase rxn00256_c0 (gene_680 K01647);
   - glycogen branching rxn09399_c0 (K00700);
   - Tyr and Ile aminotransferases;
   - succinyl-CoA ligase rxn00520_c0.

   So the "gapfilled gene-less (s8)" vitamin cases for folate, thiamine, riboflavin and pantothenate partly stand on reactions with genes. The Pc chain's F4 approach (KEGG-module KOs as gene-supported additions before gapfill) has not been applied here. Folate also uses c0 copies of DHPS and DHNA rxn02200_c0 / rxn02504_c0 whose gene_10388 sits on the m0 copies. That is a localisation choice.
2. **No de novo cysteine.** With Cys, cystine and GSH uptake closed, growth is 0 in every variant, even with Met in the medium. CBS r-0338 and CGL r-0339 are connected, but with biomass closed the measured demands are SAM 0.076, SAH 0 and homocysteine 0 (`../verify/round3/checks/v5Cc_cys_probe.txt`). The exact block with biomass drawing was not traced. Caecom1 has no sulfate-assimilation genes. Cysteine is a required medium component of the model; state it as a model property.
3. **Spermidine stays on the gene-less homospermidine route.** Caecom1 has no K01243 (MTA nucleosidase) and no MDE1/ARD genes, so the "MTA has no sink" open issue is confirmed and not fixable from the annotation.
4. **The final model JSONs keep `bio1` as objective while `bio1` has bounds (0, 0).** Callers must set the variant objective (as `cc_full_lib.growth` does).

## Verifier fixes, integration round 2 (2026-11-13)

The second verification found several defects in shared or Pc paths. The shared ones were fixed at the source in
`atp_harness/biot_model_tools.py`, so this chain now runs the same rules as the Pc chain. Full description and evidence:
`atp_harness/README.md`, "Verifier fixes".

The chain was re-run three times on poplar (`cc/results_round2a`, `_round2b`, and the final `cc/results`, 16:57-17:20 CST).
Each run added one fix found by the previous one. Numbers below are from the final run.

| fix | change at the source | effect on Caecom1 |
|---|---|---|
| F1 hydrolysis guard | `restore_directions(hydrolysis_guard=True, gene_ec=...)`: the hydrolysis rules are not applied to condensing enzymes (EC 4.2.1.- / 2.5.1.-, no class-3 EC). s1 passes the Caecom1 KOfam gene ECs (`gene_ko_Caecom1.tsv`) | Round 2 set 129 reactions with a hydrolysis rule. The guard releases 5, **all wrong in round 2**: cystathionine beta-synthase rxn00953_c0, r910_c0, r-0338_c0; dihydropteroate synthase rxn02200_m0; tryptophan synthase rxn00474_c0. Enumeration: `atp_harness/results/hydrolysis_rule_audit_Caecom1.tsv` |
| F1 consistency | `DIRECTION_CORRECTIONS` / `DB_DIRECTION_WHITELIST` / `apply_direction_corrections` moved to bt; `cc_full_lib` imports the tables (same entries) | The 4 condensations now reach s1 reversible, and the corrections set them condensation-only (`CCF_s1_direction_corrections.tsv`). Their final orientation is identical to the verified run, so the Cc correction is now consistent with the source fix rather than undoing a source error. Tryptophan synthase is set '>' by the Fungi template directly; before, it needed a DB `conflict_db_overrides` |
| shared table entries | ERG6 rxn03063: whitelist + correction to the SAM-consuming direction (DB '<' is wrong). MTAP rxn01022: whitelist + correction to MTA phosphorolysis. SCS rxn31087 whitelisted (not in Caecom1) | rxn03063_c0 (gene_19443) **'<' -> '>'**. Before, it ran only as fecosterol + SAH -> zymosterol + SAM |
| F3 H2O-tolerant DB orientation | `bt._orientation_vs_db(h2o_tolerant=True)` (same rule as `_orient_h2o_tolerant` here) | Used by the audit fix chooser. The s1 DB layer gives 37 restricted, 1 conflict, 5 whitelisted (fix3: 38 / 2 / 4). The differences are exactly rxn00474 and rxn03063 |
| F2 oxidant rule | moved to bt; `cc_full_lib.oxidant_direction` delegates. New case: O2 and H2O2 on opposite sides -> net-oxidant-consuming direction | s1 oxidant log identical to fix3 (8 already consuming, 4 restricted) |
| carboxylase rule | moved to bt, extended from HCO3- to CO2 as carbon donor | r0822_c0 (gene_7044, biotin-carboxylase half-reaction: holo-carboxylase + ATP + CO2 -> carboxybiotin-BCCP + ADP + Pi) **'=' -> '>'** |
| guarded hydrolysis rule on gapfill candidates / integrated reactions / s4 additions | `bt.hydrolysis_rule_direction`, applied in `restrict_gapfill_pool`, after gapfill integration and at s4 (`L.apply_hydrolysis_rule`) | Run round2a showed that the gapfill had added three hydrolase or lyase reactions in reverse, with no gene. All are now gone: rxf00051_c0 (pyruvate + Hcy + NH4+ -> cystathionine, all 4 variants), ACC deaminase rxn00738_c0 ('<', 3 variants), SAM hydrolase rxn00125_c0 ('<', 1 variant). The reverse ACC synthase rxn00128_c0 ('<', MTA + ACC -> SAM) went with them, so the gapfill no longer makes SAM from MTA |
| etc_redox cyt c branch | substrate:cyt c oxidoreductases run cyt-c-reducing | D-LACDcm_c0 (gene_5678) is blocked anyway (hydrogenosome_block: no cyt c) |
| V1: spermidine precursor route (F2 method, applied to Cc as well) | `PRECURSOR_ECS` (KEGG M00133 / M00134 / M00034 ECs, without the generic aminotransferases) added to `vitamin_gene_additions` | s4 adds 6 gene-supported reactions: MTAP rxn01022_c0 (gene_12630 or gene_19993), MTR-1P isomerase rxn03057_c0 (gene_2669), rxn05106_c0 (gene_4829), rxn03264_c0, and the aminopropyltransferases rxn02061_c0 / rxn12049_c0 (gene_14690; EC-level matching admits these). See the open issue below on why spermidine still uses a gene-less route |

**Results of the final rerun** (`results/CCF_stage_table.tsv`, `CCF_s9_acceptance.tsv`):
- From s2 to s8, in all 4 variants, every audit stays 0: ATP / GTP / PPi from nothing in every compartment, reductant
  drains, electron creation, O2 and H2O2 production with O2 closed, and DB-direction violations.
- Anaerobic glucose ATP is 4.0; the cytosolic guard gives 0. `CCF_s10_glucose_atp_yield.tsv` and
  `CCF_s10_maxATP_product_spectrum.tsv` are byte-identical to the verified run.
- Growth on the simulation medium is **0.454549 h-1 in all 4 variants**, unchanged.
- Growth on the gapfill medium is 0.471746 / 0.471718 / 0.468601 / 0.471330 (nosterol_noheme / nosterol_hemin /
  ergosterol_noheme / ergosterol_hemin). The verified run gave 0.471386 / 0.475378 / 0.470028 / 0.476584.
- Gapfill sizes, s7 / s8 (`CCF_s7_s8_gapfilled_reactions.tsv`):

  | variant | this run | verified run |
  |---|---|---|
  | nosterol_noheme | 67 / 19 | 65 / 19 |
  | nosterol_hemin | 67 / 19 | 66 / 20 |
  | ergosterol_noheme | 64 / 20 | 60 / 21 |
  | ergosterol_hemin | 67 / 18 | 62 / 21 |

- **Reactions whose orientation changed** in the final models versus the verified run
  (`results/verifier_round2/final_model_diff_<variant>.tsv`, from `../pc/diagnostics/compare_bounds.py`):
  - in all 4 variants: rxn03063_c0 '<' -> '>', r0822_c0 '=' -> '>', and rxn03419_c0 '=' -> '>' (formamidopyrimidine
    NTP amidohydrolase, a V1 folate addition (GTP cyclohydrolase I EC, gene_7248), restricted to hydrolysis by the guarded
    hydrolysis rule at s4; `CCF_s4_db_oxidant_enforcement.tsv`);
  - in one variant: rxn00903_c0;
  - 8-20 gapfill reactions per variant are added or removed. These are the removed reverse-hydrolase routes above and the
    s4 spermidine additions, plus alternative gapfill solutions after the pre-gapfill model changed.
- **New O2-open check** (`verify/o2_open_check.py` -> `results/CCF_verifier2_o2_open_check.tsv`), run on the 4 final
  models on the simulation medium: **0 failures in 40 tests**.
  - Structurally, 0 open directions are forbidden by the oxidant rule.
  - Maximum net O2 secretion with O2 uptake allowed is 0, with catalase/SOD open and with them blocked.
  - Maximum O2 / H2O2 demand with O2 closed is 0 in every compartment.
- **Spermidine route** (`verify/spermidine_route_check.py` -> `results/CCF_verifier2_spermidine_route.tsv`).
  - Spermidine synthase rxn01406_c0 (gene_14690) and SAM decarboxylase rxn00127_c0 (gene_11551) carry 0 flux.
  - Spermidine is made through the gene-less homospermidine route: rxn01405_c0 '<' + rxn00015_c0 + rxn04786_c0 +
    rxn07465_c0, each 0.0022. Blocking these four reactions drops growth to 0.
  - The cause is that MTA has no sink, so spermidine synthase cannot run. The methionine-salvage cycle cannot close in
    Caecom1: KOfam assigns no MTRu-1P dehydratase (K08964/K16054), no enolase-phosphatase (K09880), and no
    O2-dependent ARD dioxygenase (K08967). The ARD step cannot run anaerobically anyway. There is also no
    MTA/SAH nucleosidase (K01243/K01244).
  - This is reported, not fixed; see open issues.

**V1 case table re-derived** (`CCF_s9_vitamin_cases.tsv`). New count columns give the gene-less s7 (vitamin-EC) and s8
candidates, and the s7 / s8 / s4 reactions on the de novo route:

| vitamin | case (4 variants) | route: s8 gene-less / s4 gene-supported |
|---|---|---|
| folate | gapfilled gene-less (s8), all 4 | 8 / 2 |
| thiamine | gapfilled gene-less (s8), all 4 | 7 / 4 |
| riboflavin | gapfilled gene-less (s8), all 4 | 3 / 5 |
| pantothenate/CoA | gene-less s8 in 3 variants (3-4 s8); s7+s8 in ergosterol_hemin (1 s7 + 2 s8) | 2-4 / 4 |
| pyridoxal | genes (draft route), all 4 | 2 / 2 |
| NAD | genes + s4 additions, all 4 | 2 / 5 |
| biotin | uptake only, all 4 | – |

- s8 gene-less candidates per variant: 18-20. s7 gene-less vitamin-EC candidates: 0-1.
- **Thiamine changed between runs.** In the verified run it was gene-less s8 in the two _noheme variants and uptake
  only in the _hemin ones. In round2a it was again split across variants. It is now gene-less s8 in all 4. The case
  depends on which of several equal-cost s7/s8 gapfill solutions MSGapfill picks. Read it as "no gene route; de novo
  only through gene-less gapfill reactions", not as a variant effect.

**Not done for Cc in this round.**
- The full KEGG-module V1 extension of the Pc chain (`../pc/inputs/kegg_modules_2026-11-13.tsv`) was used only for the
  spermidine precursor ECs. Cc V1 otherwise keeps its curated `VITAMIN_ECS`, which already contains the steps the Pc
  verifier flagged, e.g. 3.5.1.9 BNA7.
- Determinism was not re-checked for the final run. The verified run's determinism checks used the same code paths.

## Fixes

### C1: O2 artefact (global ModelSEED-DB direction enforcement with a whitelist)
`results/CCF_s1_db_direction_enforcement.tsv`, `CCF_s1_oxidant_rule.tsv`, `CCF_s1_namespace_polymer_fixes.tsv`

**1. Global DB enforcement (`enforce_db_directions`).** After `restore_directions_cc` (round-2 layers with the
gut-fungal exclusions), every reaction with a ModelSEED reversibility of `>` or `<` (orientation-checked,
`cc_gapfill.db_direction`, with an H2O-tolerant fallback added by the verification) is restricted to that direction.
- At s1: 38 reactions restricted, 2 conflicts, 4 whitelisted. The pre-fix run had 37 restricted and 3 whitelisted.
- The fallback resolves `rxn30701` (HMG-CoA synthase, DB `>`; now restricted) and `rxn34008` (sulfite reductase; see the
  whitelist). The exact-stoichiometry matcher had returned no orientation for both, because the model writes H2O and
  the DB does not. They were open in the DB-forbidden direction while the stage table reported 0 violations.
- The same rule runs again on every reaction added later: s3, s4, s6, and the gapfill integration in s7/s8.
- After every stage, 0 reactions remain open in a DB-forbidden direction.

**Whitelist (`DB_DIRECTION_WHITELIST`, each entry with a written justification):**

| id | DB says | why the DB direction is not used |
|---|---|---|
| rxn00781 GAPDH | `<` | Round-1 finding. Near-equilibrium; glycolytic in every fermenter. |
| rxn00288 SDH/FRD | `<` | Round-1 finding. Physiologically reversible. |
| rxn00616 FAD-G3PDH | `<` | Round-1 finding. Absent from this draft. |
| **rxn01225** guanine deaminase | `<` (xanthine + NH3 -> guanine) | **New, found by this chain.** Its only known activity is irreversible hydrolytic deamination. It conflicted with the hydrolysis rule. |
| rxn16350 | `?` | Documentation only. The module sets the H2-evolving direction. |
| **rxn34008** sulfite reductase (NADPH) | `<` (H2S + NADP+ -> sulfite + NADPH) | **Added by the verification.** Thermodynamically wrong: sulfite reduction by NADPH has dG'0 ~ -115 kJ/mol. `DIRECTION_CORRECTIONS` sets the sulfite-reducing direction. Moot in Caecom1, which has no sulfite source (no sulfate assimilation genes). |

**DB-over-layer conflicts (the DB wins).**
- `rxn00474_c0`, tryptophan synthase: the hydrolysis rule had set Trp + H2O -> Ser + indole. The DB `>` gives the
  correct TrpB direction.
- `rxn38902_c0`: blocked anyway (see 3).

**2. Oxidant rule (`apply_oxidant_rule`).** Custom ids and DB `=`/`?` reactions are not reached by the DB layer, so this
rule covers them. Any O2 / H2O2 / superoxide chemistry runs only in the oxidant-consuming direction, except catalase and
SOD, which run in the O2-producing direction.
- Justification: reducing O2 or H2O2 with an organic, thiol or NAD(P)H donor has dG'0 far below -50 kJ/mol.
- It restricted 4 reactions: `r-0590_c0`, `r-0591_m0` and `r-0592_x0` (thioredoxin peroxidases, which made H2O2 from
  water) and `r0613_c0`.
- 8 reactions were already in the oxidant-consuming direction, among them `rxn01401_c0` (DB `>`).

**3. Electron, isomer and namespace artefacts that the s0 audit routes and the s9 vitamin route check exposed.**
- `r-14-hm_c0` is blocked (`MISMAPPED`). It is a custom ribonucleotide-reductase reaction written on cpd00056, which is
  thiamin diphosphate in ModelSEED, not ribothymidine-DP. Run backwards it made ThDP from dTDP, and it was the model's only
  'de novo thiamin' route.
- `rxn38902` / `rxn38903` are blocked. They are ChlamyCyc NTPase mis-mappings (`cc_gapfill.ELECTRON_CREATING`). With
  ribonucleotide reductase and thioredoxin they made NAD(P)H from ATP (drains 1000 at s1 before this fix).
- New polymer-token rule (`apply_polymer_token_rule`): the 8 `NTP <=> PPi + RNA/DNA token` reactions (`r646`-`r653`)
  run only in the polymerisation direction. With both directions open, ATP -> RNA -> GTP interconverts purines.
- The round-2 custom-NAD namespace blocks were applied: `POS5-1/2` blocked, `rxn09753_m0` H+ -1. U105, U101, U55 and U68
  are absent from this draft.

**4. Biotin-carboxylase rule (`apply_carboxylase_rule`, new).** ATP + HCO3- + X -> ADP + Pi + X-COO- runs only in the
ATP-consuming direction. It applies to the model at s1, to every gapfill candidate pool (`restrict_gapfill_pool`) and to
integrated additions.
- Found by an earlier run of this chain: the gapfill had added gene-less pyruvate carboxylase `rxn00250_c0` (DB `=`) in
  **reverse**. Together with GTP-PEPCK this makes two NTP per PEP. The cytosol then reached 4 ATP per glucose as
  glucose -> 2 D-lactate, without the hydrogenosome, and the hydrogenase knock-outs no longer lowered the yield.

**5. New ATP-safety guard in the gapfill acceptance (`safety_profile_cc`).**
- *O2/H2O2 creation:* must stay 0.
- *Cytosolic guard:* glucose ATP with PFOR and PFL knocked out must not exceed the pre-gapfill value, which is 0.
- The guard rejected the gene-less oxaloacetate decarboxylase `rxn00162_c0` in s7 (all 4 variants). With GTP-PEPCK that
  reaction is a pyruvate-kinase bypass. Caecom1 has no pyruvate kinase gene (KOfam K00873: 0 hits). The gapfill found an
  alternative in round 2 of its loop. In `bio1_nosterol_hemin` the first solution did not contain it.

**6. Direction corrections (`DIRECTION_CORRECTIONS`, `apply_direction_corrections`; added by the verification).**
- The round-2 `restore_directions` hydrolysis rule (`hydrolysis_rule:general_hydrolase`) sends any reaction with H2O as
  a substrate in the hydrolysis direction. That also catches condensations that release water and runs them backwards.
  Their DB field is `=`, so the DB layer does not catch them.
- Each correction names the compound the reaction must produce. It runs at s1 before the DB layer and inside
  `enforce_db_directions`, so it covers s3, s4, s6 and the gapfill integration. It also runs on the gapfill candidate
  pool (`restrict_gapfill_pool`).
- Corrected at s1 (`results/CCF_s1_direction_corrections.tsv`):

| reaction | enzyme (gene, KO) | before | after |
|---|---|---|---|
| `rxn00953_c0` | cystathionine beta-synthase (gene_10852, K01697) | cystathionine + H2O -> Ser + Hcy | Ser + Hcy -> cystathionine + H2O |
| `r-0338_c0` | same enzyme, custom copy on the L-cystathionine (`s-0888`) that CGL `r-0339` uses | as above | as above |
| `r910_c0` | CBS serine-sulfhydrase activity (gene_10852) | Cys + H2O -> Ser + H2S | Ser + H2S -> Cys + H2O; its H2S is the custom `m252` (namespace duplicate, no source) |
| `rxn02200_m0` | dihydropteroate synthase (Fol1 gene_10388, K00796) | dihydropteroate hydrolysis | pABA + pterin -> dihydropteroate + H2O |
| `rxn34008_c0` | sulfite reductase (NADPH) | reversible | sulfite-reducing |

- The verifier reviewed all 135 hydrolysis-rule reactions.
  - The other 130 are true hydrolases (phosphatases, NTPases, peptidases, glycosidases, thioesterases, deaminases), or
    they already run in the physiological direction: threonine synthase `rxn01069` / `rxn03446` and the vacuolar and
    plasma-membrane H+-ATPases.
  - `rxn00474` (tryptophan synthase) was already fixed by the DB layer.

**Acceptance (`CCF_s9_acceptance.tsv`, all 4 final models).** With the O2 / H2O2 / superoxide exchanges closed, maximum
O2 and H2O2 production is **0** in every compartment on two media:
- (a) MaltExtract_anaerobic_gapfill plus the ergosterol and heme supplements;
- (b) every uptake open except the oxidants.

Also 0 on every model: ATP / GTP / PPi from nothing, reductant drains including reduced Fd, electron creation, growth on
inorganic ions only, and DB-direction violations.

### C2: biomass variants (sterol x heme), all four built (`CCF_s6_biomass_variants.tsv`)
Construction:
- The variants come from `hy.make_biomass_variants`: the 5 sterols are removed or replaced by ergosterol uptake
  (coefficient 0.0724), and ubiquinone-8 is removed.
- Each is then split by heme (`cpd00028_c0`, 0.0049): removed (`_noheme`), or kept and taken up (`_hemin`).
- **Heme uptake** uses `EX_cpd00028_e0` and the Fungi-template ATP-dependent heme transport `rxn05148_c0`. It is
  gene-less and stands in for a hemin supplement: the DB has no separate hemin compound, and Fe(III) reduction is not
  represented.
- Supplements: ergosterol -1 and heme -1 mmol/gDW/h. Both are assumptions; neither is in the malt-extract profile.
- The original `bio1` is closed.

All four variants grow at 0.454549 h-1 on the simulation medium. On the gapfill medium they grow at 0.471386
(nosterol_noheme), 0.475378 (nosterol_hemin), 0.470028 (ergosterol_noheme) and 0.476584 (ergosterol_hemin); the s7 gapfill
solutions differ by variant.
- On the simulation medium L-cysteine and the sugars bind, not sterol or heme.
- At maximum growth the hemin variants take up heme at 0.0022 and the ergosterol variants take up ergosterol at 0.0329
  (`CCF_s10_scenarios.tsv`, `uptakes`).

**User decision needed: which variant is primary.** Tetrahymanol is background knowledge only (unverified) and is not
modelled.
- Even the `_noheme` variants need **siroheme** (`cpd00557`, in bio1). The gapfill supplies it through 7 gene-less
  tetrapyrrole steps: ALAS `rxn00599`, ALAD `rxn00029`, PBGD `rxn00060`, UROS `rxn02264`, `rxn02287`, and
  `rxn10621/rxn10623`. Caecom1 has 0 ALAD / PBGD / UROS genes.
- Dropping siroheme from the biomass would be a further option. It was not done.

### C3: hydrogenosome module with evidence GPRs; spurious ETC blocked
`CCF_s2_*`, `CCF_s3_*`

**s2: respiration blocked.**
- `hy.block_aerobic_respiration` blocks 4 mitochondrial F1Fo reactions, 13 respiratory-quinone reactions and 3
  cytochrome-c reactions, plus the justified extras (PDH `rxn00154_m0`, `rxn31087_m0`, `r0576_c0`, `rxn38903_c0`, and
  `rxn00147_m0` forward only).
- **KOfam (full proteome): Caecom1 has 0 genes with a CIII, CIV, F1Fo, AOX, NDH-2 or SDH KO.** Its only CI KO is
  gene_7306 (NDUFV2/NuoE, K03943), which the module uses as the NuoE-like subunit of the bifurcating hydrogenase.
- In `CCF_s2_etc_kofam_evidence.tsv`, only 1 of the 23 respiratory-chain reactions has a GPR gene that carries an ETC KO
  (the NADH:Q `RNADH...` with gene_7306). All of them are blocked except the vacuolar and plasma-membrane H+-ATPases,
  which run in the hydrolysis direction only. The 23 rows include `bio1`, which the tag classifier also picks up.

**s3: module GPRs (`CCF_s3_module_gprs.tsv`, per-gene evidence in `CCF_s3_hydrogenosome_gene_evidence.tsv`).**
- **Inclusion rule:** a gene is included if it has Piromyces-anchored evidence (`confirmed` / `new_candidate`; never
  `*_weak` or `current_gpr_unsupported`) **or** an assigned KOfam KO of the role. Pfam architecture is recorded with each
  gene. Result: 143 gene-role rows included and 8 excluded.
- **Excluded:** the NAR1 homolog gene_7959 (weak), gene_22874 (weak), the D-LDH weak genes gene_6051 / gene_6987 /
  gene_7143 (KOfam K03778 at 0.47-0.64), FRD gene_10964 (weak; KO <= 0.2), and the CybS anchor gene_3204.
- gene_10504 (PFOR) and gene_1740 / gene_27389 (ADHE) are `current_gpr_unsupported` in the Piromyces table. They are
  kept because KOfam assigns them K03737 and K04072.

| reaction | GPR |
|---|---|
| PFOR rxn05938_m0 | gene_10504 |
| PFL rxn00157_m0/c0 | (39 PFL genes) and (3 PFL-AE genes) |
| [FeFe]-H2ase rxn05759_m0 | gene_12921 |
| bifurcating H2ase rxn16350_m0 | gene_12921 and gene_15205 (NuoF-like, PF01512) and gene_7306 (NuoE-like) |
| ASCT rxn25164_m0 | gene_6719 |
| SCS rxn00285_m0 | (gene_3139 or gene_6874) and gene_5864, subunits split by Pfam |
| malic enzyme rxn00159/00161_m0 | gene_5291 or gene_6307 or gene_12257 |
| MDH rxn00248_c0 / _m0 | gene_8579 or gene_9746 or gene_11949 |
| **GTP-PEPCK** rxn00305_c0 | gene_561 or gene_1599 or gene_6820 or gene_11494 (K01596) |
| ATP-PEPCK rxn00247_c0 | blocked (0 genes) |
| ADHE / ADH | rxn00171_c0: 2 genes; rxn00543_c0: 15 genes |
| D-LDH rxn00500_c0 | gene_6893 |
| FUM rxn30674 | gene_1426 |
| FRD placeholder rxn00284_m0 | gene_7807 or ((gene_6751 or gene_9175) and gene_2680) |
| PPS rxn00147 | gene_15484 plus 4 PF01326 PEP-synthase-like genes |

**Absences (`CCF_s3_pk_pepck_ppdk_evidence.tsv`, KOfam):**
- Pyruvate kinase: 0 hits, and no reaction in the model.
- PPDK (K01006): best hit 0.205 of threshold; no reaction in the model.
- ATP-PEPCK: 0 genes.

**Two transports the module needed.** The Track A draft has no CO2 route m0<->c0 and none c0<->e0. Without them glucose
gave 0 ATP; with only the m0 route it gave 3.33, on CO2-neutral routes. `ensure_diffusion` adds the DB uniport
`rxn05467` (`_m0` and `_c0`) as passive diffusion, flagged gene-less.

### V1: vitamins (`CCF_s4_vitamin_gene_additions.tsv`, `CCF_s9_vitamin_cases.tsv`)
**Method.**
- Biosynthesis ECs for each vitamin (listed in `VITAMIN_ECS`) are mapped to KOs through the KOfam ko_list, and the KOs
  to assigned Caecom1 genes.
- An EC with genes whose ModelSEED reaction is in the Fungi template but missing from the draft is a propagation gap.
  **24 reactions were added** with GPR = OR(genes) (`gpr_status=kofam_gene_supported`). The KOs used for each step are
  in the `kos` / `ko_definitions` columns of `CCF_s4_vitamin_gene_additions.tsv`.
- The NAD-dependent variants of DHFR (EC 1.5.1.3: `rxn00684`, `rxn01601`, `rxn14120`) are **not** added. Eukaryotic
  DHFR is NADPH-specific, and with the NADPH variants they form a net NADPH -> NADH transhydrogenase.
- O2-dependent steps are listed but not added. Example: NadB gene_9175 on `rxn00262` / `rxn00338`; the fumarate-using
  `rxn08168` was added.
- The gapfill then ran on the vitamin-open medium (s7, as in round 2). The remainder was gapfilled on the **simulation**
  medium (s8: 19-21 gene-less reactions per variant, 18 shared by all four).

**KOs found per vitamin (KO groups by EC):**

| vitamin | genes found for | genes missing for |
|---|---|---|
| folate | FolE gene_7248, Fol1 gene_10388, FolC gene_8327, DHFR gene_3048 | pabB/ADC synthase (2.6.1.85), pabC (4.1.3.38), FolQ, FolX |
| thiamine | THI6/HMP kinase gene_7984, TMP synthase / HET kinase gene_2446, TPK gene_4412 | THI4 and ThiC: no template reaction |
| riboflavin | RIB1 gene_9752, phosphatase gene_1576/2410/2411/2412, RIB4 gene_7877, kinase and FAD synthetase | RibB / DHBP synthase (4.1.99.12), deaminase (3.5.4.26), riboflavin synthase (2.5.1.9). RIB7 gene_9392 (1.1.1.302) has no template reaction. |
| pantothenate / CoA | panB gene_9680, panE ×3, panC ×2, PPCDC gene_7691, DPCK ×2 | panD (beta-alanine), PPCS |
| pyridoxal | PLP synthase gene_401/7810 (no template reaction for 4.3.3.6), pyridoxal kinase gene_9068 | - |
| biotin | BioB gene_4822/10331 | BioF, BioA, BioD |
| NAD | QPRT gene_9036, NadA gene_8, NadB (K00278 on gene_9175), NMNAT gene_905, NAD synthetase gene_2333 | kynurenine-pathway oxygenases (O2) |

**Case per vitamin (simulation medium, vitamin uptake closed).**
- Test: maximum demand of the cofactor form, first with the gene-less additions blocked, then with them open. The
  blocked additions are every s8 addition plus the s7 additions whose DB EC is one of that vitamin's `VITAMIN_ECS`
  (verification fix 3).
- A route counts as 'genes + s4' only if one of that vitamin's own s4 additions (`notes.vitamin`) carries flux in it.
- The `4.3.3.6` PLP synthase genes have no template reaction; the draft's `rxn05144_c0` (gene_401) is the pyridoxal route.

| vitamin | case | detail |
|---|---|---|
| folate | **gapfilled gene-less (s8)**, all 4 | s8: ADC synthase `rxn01257` and ADC lyase `rxn03841` (no pabB / pabC gene), the dihydroneopterin phosphatase `rxn03167`, and c0 copies of `rxn02504` / `rxn02200`. The draft has these two genes (Fol1) in m0, where the corrected `rxn02200_m0` now runs in the synthesis direction. |
| riboflavin | **gapfilled gene-less (s8)**, all 4 | DHBP synthase `rxn05040`, deaminase `rxn02475`, riboflavin synthase `rxn00048` |
| pantothenate / CoA | **gapfilled gene-less**: s7+s8 in nosterol_noheme, s8 in the other 3 | bacterial-type aspartate decarboxylase `rxn00346` (panD), added in s7 in nosterol_noheme and in s8 elsewhere |
| thiamine | **gapfilled gene-less (s8)** in the 2 `_noheme` variants; **uptake only** in the 2 `_hemin` variants | In `_noheme`, the s4 kinase / TMP-synthase additions `rxn02484` and `rxn02305` sit in the route, but the HMP-P and thiazole syntheses are gene-less s8 additions (`rxn08131` ThiC-type, `rxf00051/00076/00235`, TMP kinase `rxn00438`). The `_hemin` variants have no de novo route: with thiamine closed, growth is 0.454147 (vs 0.454549). There is no THI4 / ThiC / THI5 gene; THI4 and ThiC have no template reaction. |
| pyridoxal | genes (draft route), all 4 | Pdx1-type PLP synthase `rxn05144_c0` (gene_401) |
| nicotinate / NAD | genes + s4 additions, all 4 | NadA `rxn02988` + NadB-fumarate `rxn08168` + `rxn02155` (aspartate route, anaerobic) |
| biotin | **uptake only**, all 4 | No de novo route even after s8. Growth is not biotin-limited at 3.8e-7 uptake. |

### X1: extracellular CAZyme layer (`CCF_s5_cazyme_layer.tsv`, `CCF_s5_truncated_model_genes.tsv`)
- The layer is built by `extracellular.add_mechanism_reactions` (round-2, unchanged) on the full-proteome tables in
  `full_annotation/dbcan`, using `gpr_recommended` per mechanism.
- **CBH_e0 and EG_e0 are replaced by one cellulosome-aware `CELLULASE_e0`** with GPR = (CBH genes) **and** (EG genes),
  because exo and endo activity sit together on the dockerin complex. The dockerin genes are listed in the reaction notes.
- Other reactions: `BGL_e0`; `DEXEXO_DP2-6` (gene_1139) and `DEXENDO_DP4-6` (gene_3367); `CADEAC_SACA_e0` /
  `CADEAC_GFCA_e0`, whose DS is a **parameter**: SACA 2.45 and GFCA 1.8 are **PLACEHOLDERS**.
- No LPMO or CDH: the AA9 mechanism is not applicable, so there is no oxidative AA9 reaction.
- The draft's carbon-creating `RXN-2043_e0` (+18 C per flux) is closed.
- **Truncated JGI models.** These are the gained, untranslated genes.
  - gene_5515 (GH6 CBH) and gene_14734 / gene_19200 (CE1) join their mechanism's GPR as family-only members, without the
    secretion gate, flagged `truncated_model`.
  - gene_3808 and gene_6670 (GH5 EG) were already recommended (they passed the gate) and are flagged too.

## s10 results (`CCF_s10_*`)

**Anaerobic glucose ATP yield (CFCMM test; `CCF_s10_glucose_atp_yield.tsv`). It is 4.0 in all 4 variants, inside the
expected 2-4.**
- Products: 4 H2 + 2 acetate + 2 CO2, carbon balance 0.
- No step targeted this value.

| case | ATP / glucose |
|---|---|
| as built | 4.0 |
| bifurcating hydrogenase `rxn16350_m0` off | 3.0 (1 H2 + 1 acetate + 1 succinate) |
| all hydrogenases off | 3.0 (formate + acetate + succinate) |
| PFOR off (PFL only) | 3.0 |
| **ferredoxin convention:** PFOR Fd coefficients halved only (2-e- Fd on PFOR, 1-e- elsewhere) | **3.333** |
| ferredoxin convention: every Fd coefficient halved (consistent 2-e- Fd) | 4.0 |

So the 4.0 depends on two things:
- **The inferred bifurcating-hydrogenase subunit assignment.** It is an inference. Without the bifurcating hydrogenase
  the yield is 3.
- **A consistent ferredoxin convention.** The pinned DB (branch `ferredoxin-one-electron`) writes PFOR and both
  hydrogenases with 2 Fd per electron pair. Mixing conventions, which is what a DB branch with only PFOR changed would do,
  reproduces the 3.33 that round 2 saw when the shared DB checkout switched branch.

**Max-ATP product spectrum** (`CCF_s10_maxATP_product_spectrum.tsv`, `bio1_nosterol_noheme`).
- At 100 % of max ATP: H2 4, acetate 2, CO2 2. Formate, ethanol, lactate and succinate are all 0.
- At 50 % (FVA max per glucose): formate 1.33, succinate 1.11, ethanol 1, D-lactate 1, acetate 2.33. L-lactate is 0
  (no L-LDH).

**Scenarios on MaltExtract_anaerobic (+ variant supplements) with the s8 models** (`CCF_s10_scenarios.tsv`,
`CCF_s10_scenario_product_fva.tsv`). These are from the final integration-round-2 run. Fluxes are mmol/gDW/h for
`bio1_nosterol_noheme`. Across the variants:
- growth is identical;
- FVA maxima at 90 % growth differ by < 1 % for H2, acetate and CO2, and by up to 5 % for formate, succinate, ethanol
  and D-lactate;
- pFBA fluxes differ more: H2 27.35-28.16, formate 0.77-1.02.

| scenario | growth h-1 | pFBA H2 / formate / acetate / succinate / ethanol / D-lactate / CO2 | FVA max at 90 % growth: H2 / acetate / formate / succinate / ethanol / D-lactate |
|---|---|---|---|
| blank | 0.4545 | 27.35 / 1.02 / 14.76 / 1.07 / 0 / 0 / 12.26 | 32.3 / 17.0 / 4.84 / 4.90 / 2.45 / 2.42 |
| + cellulose (glucan_unit <= 10 glc-eq, PLACEHOLDER) | 0.4545 | 10.49 / 0.09 / 10.24 / 9.97 / 0 / 0 / 0 | 72.3 / 43.7 / 27.3 / 21.2 / 22.5 / 22.4 |
| reference: s7 model (no s8 vitamin completion), blank | 0.000143 | - | - |

Reading the table:
- **Cellulose does not change growth.** Growth is capped by L-cysteine uptake plus methyl-limited transsulfuration
  (see the stage-table notes). Cellulose raises the fermentation capacity: maximum H2 goes from 32.3 to 72.3.
- pFBA picks only 2.28 glc-eq of the cellulose, through `CELLULASE_e0` (1.239) and `BGL_e0` (1.239).
- When a non-carbon uptake binds, the pFBA product split is not predictive. For example, with cellulose succinate goes
  up, formate falls to 0.09 and the CO2 FVA range includes uptake.
- Without the s8 gene-less vitamin completion, growth is folate-capped at 0.000143 h-1, as in round 2.

## Decisions the user may override

| decision | where | alternative |
|---|---|---|
| DB direction wins over the earlier layers. Whitelist: rxn00781, rxn00288, rxn00616, rxn01225, rxn34008 (+ rxn16350, documentation only). | `cc_full_lib.DB_DIRECTION_WHITELIST` | extend with justification |
| Condensations mis-oriented by the round-2 hydrolysis rule are corrected: CBS rxn00953 / r-0338 / r910, DHPS rxn02200; sulfite reductase rxn34008 sulfite-reducing (verification) | `cc_full_lib.DIRECTION_CORRECTIONS` | fix the hydrolysis rule in round-2 `restore_directions` for both organisms |
| Oxidant rule (catalase / SOD O2-producing; everything else O2 / H2O2-consuming) | `apply_oxidant_rule` | - |
| Polymer-token rule; biotin-carboxylase rule; cytosolic over-yield guard in the gapfill acceptance | `cc_full_lib`, `safety_profile_cc` | - |
| CO2 diffusion m0<->c0 and c0<->e0 added (gene-less) | s3 `ensure_diffusion` | gapfill them instead |
| Redox-shuttle audit not run (an aerobic NDE / P:O bookkeeping test) | s1 | run `bt.audit_redox_shuttles` |
| Module gene rule: Piromyces-anchored or KOfam-assigned; weak-only genes excluded | `hydrogenosome_gprs` | include weak genes |
| CELLULASE_e0 = (CBH rec.) and (EG rec.), truncated models as OR-members | `add_cazyme_layer_full` | dockerin-only lists; separate CBH / EG |
| Heme supplied as heme (no hemin compound in the DB); supplements -1 | `SUPPLEMENTS` | collaborator media |
| s8 gene-less vitamin completion on the simulation medium (min growth 0.01, as round 2) | s8 | report the s7 models (vitamin-auxotrophic, 0.000143) |
| NAD-dependent DHFR variants not added (NADPH-specific enzyme) | `NADPH_ONLY_ECS` | add them |
| `r-14-hm` blocked (cpd00056 namespace mis-mapping) | `MISMAPPED` | - |
| DS SACA 2.45 / GFCA 1.8, cellulose 10 glc-eq: PLACEHOLDERS | X1 / s10 | collaborator values |

## Open issues
0. **Spermidine through a gene-less, non-canonical route (integration round 2).**
   - The canonical genes are present: ODC rxn00470_c0 (gene_9163), SAM decarboxylase rxn00127_c0 (gene_11551),
     spermidine synthase rxn01406_c0 (gene_14690), and now MTAP rxn01022_c0 (gene_12630 / gene_19993).
   - MTA still has no sink, because methionine salvage cannot close in an anaerobe. The ARD dioxygenase needs O2, and
     there are no dehydratase, enolase-phosphatase or MTA nucleosidase genes.
   - So the gapfill makes spermidine through the gene-less homospermidine route: rxn01405 '<' + rxn00015 + the
     2,4-diaminobutyrate route rxn04786 / rxn07465. This is the same route class the Pc verifier rejected for P.
     chrysosporium.
   - Candidate fixes, each needing evidence:
     - an MTA or MTR excretion reaction (anaerobic fungi and bacteria excrete MTA/MTR when the salvage is incomplete);
     - drop spermidine from bio1;
     - accept the route as a labelled gapfill.
   - Not applied.
1. **Biomass variant choice (C2) and siroheme.** All four variants grow identically on the simulation medium. Siroheme
   still needs 7 gene-less tetrapyrrole steps (s7).
2. **Gene-less content.**
   - s7 adds 60-66 reactions per variant:
     - 28-34 enzymatic and 22-24 transporters with no gene evidence;
     - 3 domain-EC matches, 3 exchanges and 3 pseudo-tokens.
   - The s7 additions now include gene-less branched-chain amino-acid synthesis steps (`rxn02185`, `rxn02186`,
     `rxn00898`, `rxn03194`, `rxn03435-7`). Caecom1 does have KOfam genes for these ECs (ALS K01652 gene_9762 /
     gene_13095, KARI K00053 gene_2920, DHAD K01687 gene_1766).
   - So the gapfill adds c0 copies without a GPR while genes exist. The same holds, for example, for the folate Fol1
     step `rxn02504_c0` (gene_10388, whose draft copy is in m0) and succinyl-CoA synthetase `rxn00306_c0` (SCS genes,
     hydrogenosomal).
   - A post-gapfill KOfam-EC gene annotation of gapfilled reactions is not done; it is a candidate improvement.
   - s8 adds 19-21 per variant: 17-19 enzymatic with no gene, 2 domain-EC.
   - Folate (pabB / pabC), riboflavin (RibB, RibD deaminase, RibE), pantothenate (bacterial panD) and the thiamin
     pyrimidine / thiazole syntheses (no THI4 / THI5 / ThiC gene) have **no Caecom1 gene**. They are candidate auxotrophies for the collaborator to test.
   - Biotin is uptake only.
3. **Sulfur.** L-cysteine uptake still binds.
   - Before the verification fix, the model had no cysteine synthesis. The cause was the hydrolysis-rule reversal of
     CBS, not an auxotrophy.
   - Now cysteine is also made from methionine by reverse transsulfuration, but only as far as methyl-group turnover
     allows.
   - Caecom1 has no sulfate assimilation (no K00958 / K13811 / K00860 / K00390).
   - It has cysteine synthase K01738 (gene_9764, gene_12514) and serine acetyltransferase K00640 (gene_809). The draft has
     no O-acetylserine reaction for them (cpd00722 is absent), so a sulfide-based route is not represented.
   - The draft's H2S in `r910` is the custom `m252`, a namespace duplicate of cpd00239.
   - Cystathionine is split the same way:
     - `rxn00953` (CBS) makes `cpd00424`, while the gene_1417 lyases `r-0337` / `r-0339` use the custom `s-0888`.
     - `r-0338` (CBS) makes `s-0888`, so the gene route works.
     - After the fix, s8 nevertheless added the gene-less cystathionine lyases `rxn00950_c0` (in 2 variants) and
       `rxn00742_c0` (in 2 variants) on `cpd00424`. These are K01758 activities that gene_1417 carries.
   - Merging `s-0888` into `cpd00424` would remove these gene-less duplicates. Not done.
4. **V1 scope: template reactions only (verification finding).** V1 asks for "Fungi-template / ModelSEED reactions", but
   s4 adds only Fungi-template ones. The pinned DB does have reactions for two ECs with Caecom1 genes:
   - EC 1.1.1.302, RIB7 gene_9392 (K14654): `rxn10504` / `rxn10505`. The fungal riboflavin order is RIB1 -> RIB7 ->
     deaminase. The s8 gapfill instead used the bacterial deaminase-first order (`rxn02475`).
   - EC 4.3.3.6, PLP synthase gene_401 / gene_7810: `rxn21635` / `rxn23024`.
   - This does not change any vitamin case. Riboflavin still lacks RibB / RibE genes, and pyridoxal is already served by
     the draft `rxn05144` (gene_401). The RIB7 step would carry a gene instead of a gene-less one.
5. **KOfam K00278 (NadB) is assigned to gene_9175**, which is also an FRD-flavoprotein alternative in the FRD placeholder
   GPR. The NAD route and FRD share this gene.
6. **Carbon bookkeeping.** At maximum growth the C residual is 0.0245 of 62.3 C-mmol uptake. `rxn06023_c0` (ACP
   pantetheinylation, DB-imbalanced) consumes 0.0245 C. There are 4 formula-less biomass species.
7. **Transhydrogenase-like draft pairs.** The draft keeps NAD/NADPH isozyme pairs (homoserine DH `rxn01301/rxn01302`,
   saccharopine DH `rxn00510/rxn00511`, the latter H+-unbalanced with 5 H+) that interconvert NADH and NADPH. They
   create no ATP or electrons (all audits 0) but appear in many pFBA routes.
8. **Latent proton cycle.** The pyrimidine-carrier reactions `r-1526/1530/1531_m0` (gene_28109) form a free H+ cycle.
   They are harmless while no m0 ATP synthase is open, which holds from s2 on.
9. **H-imbalanced fumarate/succinate shuttle (verification finding).** Draft custom `r0275_c0` (gene_3204) is written as
   fumarate_c0 + FADH2_m0 -> FAD_m0 + succinate_c0 + H+_c0, which is +1 H. With `rxn00288_m0` (whitelisted reversible) it
   forms a succinate_m0 / fumarate_c0 antiport that releases a free H+ in c0.
   - It carries 1.09 mmol/gDW/h at maximum growth after the fix. This puts `rxn00288_m0` in its oxidative (SDH)
     direction at the optimum.
   - It creates no ATP or electrons (all audits 0).
   - With the H+ exchange closed, free H+ can still be made in c0 and m0, also through the `rxn00510/00511` and
     `rxn01149/01150` pairs.
   - Candidate fix: block `r0275` or rebalance its H+. Not done: it is a judgment call on a draft reaction.
10. **The bifurcating-hydrogenase GPR is an inference.** It is what makes the yield 4 rather than 3.
11. **Shared working tree.** The runs used the working-tree `atp_harness/biot_model_tools.py` (synced 12:40). A concurrent
   session had added `load_fbamodel_file` and moved the body of `load_kbase_model` into `_model_from_kbase_obj`. The
   logic is unchanged; `cc_full_lib.load_trackA_draft` goes through `load_kbase_model` / `fetch_kbase_object` either way.
12. **Not done here.** KBase export of the final models (`kbase_export`), and any KBase write: none was made.

## Files

| path | content |
|---|---|
| `cc_full.py`, `cc_full_lib.py` | driver and library |
| `sync_poplar.sh`, `run_cc_full.sh` | input mirror to poplar; runner |
| `results/CCF_stage_table.tsv` | the stage table (all audit columns) |
| `results/CCF_compartment_audit.tsv`, `CCF_redox_audit.tsv`, `CCF_oxidant_creation_test.tsv` | every audit test of every stage, with pFBA routes for offenders |
| `results/CCF_s0_*` ... `CCF_s10_*` | per-stage logs and evidence (named above), incl. `CCF_s1_direction_corrections.tsv` (verification fix) |
| `verify/indep_check.py`, `verify/cys_check.py`, `verify/orient_cmp.py` | the verifier's independent checks (own LP set-ups; not used by the chain) |
| `verify/o2_open_check.py`, `verify/spermidine_route_check.py` -> `results/CCF_verifier2_o2_open_check.tsv`, `CCF_verifier2_spermidine_route.tsv` | integration round 2: O2/H2O2 checks with O2 open and closed on the simulation medium; spermidine route |
| `results/verifier_round2/final_model_diff_<variant>.tsv` | reaction-level diff (orientation, presence, GPR) of each final model vs the verified run |
| `results/CCF_meta.json`, `results/run_cc_full.log` | run metadata (DB revision, counts), log |
| `models/Caecom1_s{0..6}*.json`, `models/Caecom1_s7_<variant>.json` | stage models (cobra JSON, sort=True; gitignored) |
| `models/Caecom1_cc_full_final_<variant>.json` | **final models**, one per variant (`bio1_{nosterol,ergosterol}_{noheme,hemin}`) |
