# Amendments to the approved pipeline from the latest KBase fungal work

The two papers are Edirisinghe, Lerma-Ortiz et al. 2026, "Integrative Modeling and Analysis of Fungal Central Carbon Metabolism" (CFCMM), and Lerma-Ortiz, Edirisinghe et al. 2026, the *C. sublineola* effector paper. Every app, ref and finding below comes from the verified research findings. Any item marked *(unverified)* is my inference or could not be confirmed. **Copying anything into the new narrative is a KBase write and needs the user's approval. None of it has been done.**

## 0. Five facts that change the plan

1. **CFCMM is not a template.** It is a 218-reaction central-carbon and electron transport chain (ETC) *core model*. It is stored as the FBAModel `CoreFungalModelTemplate_V5` (**251530/2/2**). It can only be used through `kb_fungalmodeling/built_fungal_model` at the **beta tag** (v1.0.1, commit `b8d56ce94626dacafc027386e1e47eaf671fecd3`) with `template_model='Custom'`. The release tag (v1.0.0, `8e62fff`) has no Custom option. It cannot produce growth: `bio1` is cytosolic ATP hydrolysis, and `bio2` cannot carry flux. It was built from 12 Ascomycota models and 1 Mucoromycota model. It contains no basidiomycete model, no Neocallimastigomycota model and no hydrogenosome.
2. **The plan describes step 3 incorrectly.** `built_fungal_model` does not build from `NewKBaseModelTemplates/Fungi` (12998/5/7). It runs a BLAST proteome comparison (ProteomeComparison) and then calls `fba_tools/propagate_model_to_new_genome` on a template *FBAModel*. For `default_temp`, that model is `master_fungal_template_fix` (**25992/245/2**: 11,083 reactions, of which 7,366 are non-ModelSEED custom IDs). The Fungi NewModelTemplate is only inherited as `template_ref`, which makes it the pool of **gapfilling candidates**.
3. **The gapfill pool has a bacterial ETC.** Every gene-linked reaction in the Fungi template is cytosolic, and its `domain` field is `'Bacteria'`. Its respiration runs from cytosol to extracellular space: `rxn10122_c` (NADH dehydrogenase, ubiquinone-8, 3.5 H+), `rxn10806_c` (bd oxidase on menaquinol-8) and `rxn10042_c` (F1F0 ATPase taking 4 H+ from e). **`rxn10806` and `rxn10042` are flagged `is_obsolete=1` in the current ModelSEEDDatabase** (git `5389554a`, which I checked). Mitochondria and peroxisomes contain only gene-less `rxf` gapfill reactions. Expect a distorted P/O ratio until the ETC is replaced.
4. **The genomes in the user's earlier narrative have the wrong genetic code.** 255060/12/1 (Phchr4_2) and 255060/3/1 (Caecom1) were imported with `taxon_id=null`, which gave genetic code 11 and Domain Unknown. Also, 255060/18/1 and 255060/25/1 were propagated from **iMM904** (the beta default), not from the consolidated template. Do not reuse either.
5. **KBase has no secretome, SignalP or EffectorP app at any tag.** The Colletotrichum paper ran SignalP 6.0, EffectorP 3.0, TMHMM, WoLF PSORT and LOCALIZER *outside* KBase. Its only in-KBase annotation was `kb_DRAM`, which wrote only KO/EC terms to the Genome.

---

## 1. Step-by-step amendments

### Step 0: staging and fixes (CHANGE)
- **Phchr4_2:** copy the collaborator genome **255368/3/1** (`Pchry_genome`, cba23's narrative). It was built from the same `Phchr4_2_GeneCatalog_20210419.gff3`, with taxon_id 273507, genetic code 1, Eukaryota and 12,256 CDS. Copying needs approval. The alternative is to re-import the repo files (step 1).
- **Caecom1:** the public **197387/1052/1** has genetic code 1 but is built from `Caecom1_filtered_genes_2024-07-12.gff3.gz`. The repo's CAZy/HMMER results (`HMMER_output_TAB/*-Caecom1.hitout.txt`, `CAZY_hits*.csv`) and the staged files (`C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3`, `..._proteins_20171213.aa.fasta.gz`) use the **2017 GeneCatalog**. **Re-import the 2017 catalog** so gene IDs match. Use 197387/1052/1 only as a cross-check.
- Stage the CFCMM objects to copy, with approval: **251530/2/2** (CoreFungalModelTemplate_V5); **251530/17/2** (FungalTemplateGenome, which must keep that exact object name); and the ATP-test media **251530/93/2** (GlucoseMMAerobic) and **251530/94/7** (Glucose-anaerobic).

### Step 1: genome import (CHANGE)
- App: `kb_uploadmethods/import_gff_fasta_as_genome_from_staging` (release 1.0.57, `5b934646`). Set **`taxon_id` explicitly** (Phchr 273507, Caecom 2019372), **`genetic_code=1`**, `genome_type='fungi'` and `source='JGI'`. In all five uploads checked, a null `taxon_id` gave genetic code 11 and Domain Unknown.

### Step 2: QC (ADD)
- Check genetic code 1, Domain Eukaryota, and a CDS count close to the gene catalog. Phchr4_2 should have about 12,256.
- *Optional:* `kb_busco/run_busco` (**dev only**, v0.1.0 `d57a3085`, BUSCO 6.1.0, Assembly input). Its default lineage is `bacteria_odb12.2`, so set a fungal lineage. It is a dev app, so treat the result as advisory.
- *Optional:* `kb_DRAM/run_kb_dram_annotate_genome` (release 0.1.2, `935498b6`, bitscore 60, rbh_bitscore 350). This is the route the CFCMM authors used. It adds KO and EC ontology events only, which gives evidence independent of BLAST for checking gene-reaction links later.
- Run `DomainAnnotation/annotate_domains_in_a_genome` (1.0.10, `Pfam-35.0-only`). Use it to check Pfam evidence for CAZymes and esterases, and to look for an **alternative oxidase (AOX)** gene and Complex I subunits in Phchr4_2. Neither has been checked yet *(unverified)*.

### Step 3: model building (CHANGE: two tracks plus a graft)
**Track A, genome-scale draft (growth model):**
- `kb_fungalmodeling/built_fungal_model` with **`template_model='default_temp'` set explicitly** (the beta default is iMM904), **`gapfill_model=0`** and `translation_policy='translate_only'`.
- Do not use `add_ugr`. fba_tools does not recognise it and it extends the model from **all** genes through the inherited template.
- Pin the tag and record it, because the tags behave differently:
  - Release (`8e62fff`): `keep_nogene_rxn=0`.
  - Beta (`b8d56ce`): `keep_nogene_rxn=1`. Gene-less reactions are kept unless they appear in one of the source GEMs, because the "best-matching source" exemption is dead code. This inflated the earlier draft to 4,204 reactions.
- **Recommendation:** release `default_temp` for Track A, so gene-less reactions are not carried over. Compare the result with the earlier 255060/31/1 (2,144 reactions).
- **Audit after the build:**
  - Count custom (non-`rxn`/`cpd`) reactions.
  - Check that every malt-extract compound in the mM media profile has an exchange on a `cpd` ID.
  - Check the directions of any z0→c0 reactions re-added as `<=>`. These can create loops.

**Track B, CFCMM core model (energetics QC; P. chrysosporium only):**
- `kb_fungalmodeling/built_fungal_model` **tag beta** with `template_model='Custom'`, `custom_model=<copied CoreFungalModelTemplate_V5>`, `gapfill_model=0`, `translation_policy='translate_only'` and `proteintr_ref=null`. These are exactly the parameters in narrative 251530, cells 4–40.
- Precondition: the model and `FungalTemplateGenome` must both be in the running workspace. Expect a BLAST of the genome against about 44,788 pooled template proteins.
- Benchmark: the per-species core models in the paper keep 194–216 of the 218 reactions. **A count well below 194 means the reciprocal best-BLAST-hit (BBH) mapping failed** for this distant basidiomycete. The BBH reference contains no *Phanerochaete*; its only basidiomycetes are Cryptococcus, Ustilago and Rhodotorula (CNAG/UMAG/RHTO prefixes).
- **Check whether Complex I `frxn13726_m0` propagated.** Absent means the 22-ATP class; present means the 30-ATP class.
- For C. churrovis, run Track B only as a diagnostic of which core gene-protein-reaction rules (GPRs) BBH-map. Its output will contain a mitochondrial ETC the organism does not have. Hydrogenosomal homologs of the 51/24 kDa Complex I subunits could also create a false-positive Complex I.

**Graft (code cell, cobrakbase):** replace the Track A ETC with the curated CFCMM chain. Take GPRs in Phchr4_2 gene IDs from the Track B output.
- Add: `frxn13726_m0` (Complex I, Q6, 5 H+ in and 4 out), `frxn35348_m0` (Complex III), `rxn35347_m0` (Complex IV), `rxn08173_m0` (ATP synthase, 4 H+[c0] in), `rxn09780_c0` (ADP/ATP carrier, proton-coupled), `rxn09523_m0` and `rxn09524_m0` (internal and external NADH dehydrogenases, NDI/NDE), and `rxn09417_m0` (succinate dehydrogenase).
- Remove or block: `rxn10122_c`, `rxn10806_c`, `rxn10042_c`, `rxn10113_c`, `rxn13726_c` and `rxn06108_c` (cytosolic quinone reactions).
- **Pitfalls:**
  - The `frxn` IDs do not exist in the ModelSEED database, so `fba_tools/edit_metabolic_model` cannot add them by ID. Use a code cell.
  - CFCMM uses ubiquinone-6 (cpd15290/15291), while the Fungi and master templates use ubiquinone-8. Harmonise the quinones or add a transfer reaction; otherwise the quinone pool is disconnected.
  - 67 of the 216 CFCMM reactions are H+ or charge unbalanced against the current database.
  - **Re-run the ATP test (step 8) after any graft.**

### Step 4: media (KEEP, plus ADD test media)
- Keep the mM-based malt-extract media.
- Add ATP-test media. Either copy 251530/93/2 and 94/7, or build them the way the FSP237 repo does:
  - Close all exchanges, then open H2O, Pi, CO2, H+, NH3, sulfate, Fe2+, Na+ and K+ in both directions.
  - Glucose uptake 1. O2 open for aerobic, closed for anaerobic.
  - Also: acetate 1 (for the deacetylation route), and no carbon at all.
  - The CoA and oxaloacetate in 94/7 are inert, because the model has no e0 species for them.
- **C. churrovis:** set O2 uptake to 0. The Fungi biomass needs sterols (ergosterol, lanosterol, zymosterol, fecosterol, episterol), which require O2. The CFCMM paper itself warns that sterols and unsaturated fatty acids are needed under low oxygen. Either remove the sterols from the C. churrovis biomass or allow their uptake, and record the choice. Otherwise gapfilling will add O2-dependent steps.
  - *(Unverified, from background knowledge:* anaerobic gut fungi make tetrahymanol instead of ergosterol.)

### Step 5: custom extracellular reactions (KEEP; CHANGE how genes are gated)
- Follow the CFCMM `SUC2` pattern (`rxn00575_e0`): hydrolysis outside the cell, then uptake of the monomer. CFCMM has no maltose, dextrin, cellobiose, cellulose or xylose uptake. These routes have to come from the genome-scale model plus our own reactions.
- **Gate each reaction's GPR on (dbCAN family) AND (SignalP 6.0 positive) AND NOT (transmembrane, TMHMM/DeepTMHMM).** Family sets:
  - Dextrin: GH13, GH15, GH31.
  - Cellulose: GH5, GH6, GH7, GH12, GH45 and AA9, plus β-glucosidase GH1/GH3. AA9 needs O2 or an electron donor, so it applies only to P. chrysosporium.
  - Cellulose-acetate deacetylation: CE1, CE4, CE5 (cutinase) and CE16. Activity on cellulose acetate is **our inference**; the Colletotrichum paper makes no such claim.
- Take ECs from CAZy family definitions, **not** from the Colletotrichum Table 2 GH tab. That tab puts GH7 under EC 3.2.1.21; GH7 enzymes are EC 3.2.1.91/3.2.1.176 or endoglucanases.
- For C. churrovis, take cellulase and xylanase stoichiometry from iNlan20_KBase1's lumped `R-r-cellulase_e0`, `R-r-xylanase_e0`, `rxn10401_e0` (dextrin) and `rxn09952_e0`. Use dbCAN's `cellulosome` category for dockerin-bearing proteins.
- **After adding the reactions, re-run the ATP tests.** Deacetylation must yield no ATP. CFCMM's reference yield for acetate is 8.25 ATP aerobic and 0 anaerobic.

### Step 6: gapfilling (KEEP the app; ADD safeguards)
- App: `fba_tools/gapfill_metabolic_model` release 2.2.1 (`b083384`), on blank malt-extract media, with `atp_production_check=1` (the default).
- **Reject** any gapfilled reaction from the bacterial ETC set listed in step 3. Remember that candidates can only land in c, m or x.
- **For every added reaction, apply the CFCMM paper's evidence rule:** keep it only if "(1) the fungal enzyme catalyzes the specific reaction in question, or (2) the enzyme is known to occur in fungi…".
- **Re-implement the FSP237 "ATP-safe" check** (`janakagithub/fsp237`, `atp_safe_expand.py`; read it but do not import it). Add reactions in batches, bisect, and blacklist any reaction that raises ATP per glucose above baseline. The FSP237 authors also set NGAM = 1.0 and removed NADH-sink shortcuts.
- **C. churrovis:** gapfill anaerobically, and only **after** adding the hydrogenosome set from section 3. Gapfilling cannot create gene-linked m0 reactions.

### Step 7: expression (KEEP; ADD a cross-check)
- `kb_uploadmethods` expression import, then the fba_tools run with expression constraints, as planned. Phchr4_2 gene IDs must match the DESeq2 IDs.
- Add a code cell that scores GPRs the FSP237 way: score = max over OR of min over AND of mean log2(TPM+1). Run E-Flux and GIMME (biomass ≥ 90% of maximum). iMAT is optional because it needs a MILP solver. Report Spearman ρ between expression score and flux, and the share of reactions where flux direction agrees with expression.

### Step 8: FBA (KEEP; ADD ATP QC first)
- Before any expression-constrained run, repeat the paper's protocol (251530 cells 43–58): `fba_tools/run_flux_balance_analysis` release 2.2.1, `fva=1`, `minimize_flux=1`, with the target set to ATP hydrolysis.
  - In the genome-scale model, add or use **`rxn00062_c0`** (ATP phosphohydrolase, confirmed in the database).
  - Run the matrix: aerobic and anaerobic glucose, no carbon, acetate. Do this after the build, after the graft, after step 5 and after gapfilling.
- Use the dev tag 2.2.3 only if `feature_ko_list` / simulate_ko is used; dev contains a fix for FBA with gene knockouts.

### Step 9: dFBA (KEEP; CHANGE tooling)
- **Do not use `MSATPCorrection` with ModelSEEDpy's default core template.** Verified: it raises a `KeyError` on m0 reactions such as `rxn00248_m0`. Use the hand-written ATP-yield test instead. A local core template that reproduces 30/22/12/4/2 is at `/tmp/claude-1000/-home-freiburger-Documents-biot-business/306f63df-eecc-5942-9b70-1601b88e91b9/scratchpad/research_out/CFCMM_from_S11.mstemplate.json`. Its converter is `/tmp/claude-1000/-home-freiburger-Documents-biot-business/306f63df-eecc-5942-9b70-1601b88e91b9/scratchpad/research_scripts/cfcmm_to_mstemplate.py`. It has no roles or complexes, so it cannot assign genes.
- **Biomass caveats:**
  - The Fungi template's "cell wall" is only glycogen and trehalose: no chitin and no glucans.
  - In `master_fungal_template_fix`, the cell-wall class fraction is 0.047 in the model but 0.407 in the template.
  - The yield in the dFBA is therefore biased. Either calibrate GAM/NGAM against question 5, or use the iMM904 SC5 biomass as a documented sensitivity case.

### Step 10: validation (ADD)
- **ATP-yield table** for each model at each stage (build, graft, CAZyme reactions, gapfill). Gates:
  - **P. chrysosporium, aerobic glucose:** about **30** with Complex I (expected for a basidiomycete, *unverified* until Track B shows `frxn13726_m0`), about **22** without it. **Anything above 30 is a proton or ETC artifact. Fix it before steps 7–9.**
  - **Anaerobic: about 2. No carbon: 0.**
  - **AOX sensitivity:** add `frxn16346_m0` (O2 + 2 ubiquinol-6 → 2 H2O + 2 ubiquinone-6). Make it irreversible; the paper's models stored it as reversible. Knock out `frxn35348_m0`; expect about **12**. Do this only if an AOX gene is found.
  - **C. churrovis:** the 22/30 aerobic benchmarks do **not** apply. Test anaerobically only. The expected range is about **2–4 ATP/glucose**. That is my own stoichiometric estimate, not from a source: 2 from glycolysis, plus at most 1 per pyruvate from succinyl-CoA synthetase or acetate kinase on the acetate branch. Anything above about 4 is an artifact.
- Core-model reaction count against the 194–216 benchmark. A list of every gapfilled reaction with its evidence. A futile-cycle audit (FSP237 found about 19% biomass inflation from futile cycles). Expression-flux agreement metrics. For C. churrovis, check that the fermentation-product profile (H2, formate, acetate, lactate, ethanol, succinate) is plausible; its model only generates hypotheses.

---

## 2. Decision (a): how to use CFCMM

| Use | Decision |
|---|---|
| Build a core model in KBase (beta, Custom) | **Yes, for P. chrysosporium** (Track B). Use it to settle Complex I and AOX status and to provide GPRs for the ETC graft. |
| Local ModelSEEDpy from figshare | **Yes, for QC only.** Use the S11-derived MSTemplate (figshare S11, file 64070242). Do not use the figshare files as a model source: there is no JSON or SBML, and the S11 GPRs are truncated at 32,767 characters. |
| Merge core with the genome-scale draft | **Partial: graft the ETC only** (step 3), with the Q6/Q8 harmonisation and a re-test. |
| Growth objective, gapfill template, or substitute for the genome-scale model | **No.** `bio2` cannot carry flux (its precursors are in m0; it uses R5P cpd00101 while the pathway makes cpd19028). There is an anaerobic NADH-sink gap, and no uptake routes for maltose, cellobiose, NH3 or amino acids. |
| C. churrovis | **No.** No hydrogenosome, and no PFOR, hydrogenase, PFL, acetate kinase or phosphotransacetylase. |

## 3. Decision (b): hydrogenosome coverage for C. churrovis

No KBase template or CFCMM resource covers hydrogenosomal metabolism. The closest scaffold is **iNlan20_KBase1** (25992/306/1 = 26708/37/1, *Neocallimastix lanati*). Its m0 compartment is the hydrogenosome, with 14 m0 reactions. 704 of its reactions carry GPR strings (`G_######`) but **none are linked to genome features**, so it cannot be propagated with gene evidence. It also uses **obsolete IDs**: `rxn35453` and `rxn34258` are `is_obsolete=1` in the current database.

**Compartment choice:** hydrogenosome = **m0**, as in iNlan20. KBase gapfilling only places reactions in c, m and x, and the Custom path deletes z0. Then strip or block every mitochondrial respiration reaction in the C. churrovis draft that uses O2, cytochrome c, ubiquinone, or the proton-driven ATP synthase `rxn08173_m0`.

**Minimal reaction set.** All IDs were checked in `~/Documents/ModelSEEDDatabase/Biochemistry/reaction_*.tsv` (git 5389554a); all are `is_obsolete=0` unless noted. "Fungi tpl" means present in the legacy Fungi template with protein complexes.

| Role | ID → compartment | EC | Fungi tpl |
|---|---|---|---|
| PEP carboxykinase (PEP → OAA) | rxn00247_c0 | 4.1.1.49 | yes (_c) |
| Malate dehydrogenase | rxn00248_c0 | 1.1.1.37 | yes |
| Malic enzyme, NAD / NADP | rxn00159_m0 / rxn00161_m0 | 1.1.1.38-40 | yes (_c only) |
| Pyruvate:ferredoxin oxidoreductase (PFOR; replaces obsolete rxn35453) | rxn05938_m0 | 1.2.7.1 | yes (_c only) |
| Pyruvate formate-lyase (PFL; replaces obsolete rxn34258) | rxn00157_m0 (optionally also _c0) | 2.3.1.54 | yes (_c) |
| [FeFe]-hydrogenase, Fd → H2 | rxn05759_m0 | 1.12.7.2 | **no, add manually** |
| Bifurcating hydrogenase, NAD + Fd | rxn16350_m0 | 1.12.1.4 | **no** |
| Acetate:succinate CoA-transferase | rxn25164_m0 | 2.8.3.18 | **no** |
| Succinyl-CoA synthetase, ADP (ATP-generating step) | rxn00285_m0 (prefer over rxn31087, which has no EC and mixed compartment indices) | 6.2.1.5 | yes (_c) |
| Acetate kinase / phosphotransacetylase (alternative acetate route, optional) | rxn00225 / rxn00173 | 2.7.2.1 / 2.3.1.8 | yes |
| Acetaldehyde dehydrogenase (acylating) + alcohol dehydrogenase (bifunctional ADHE) | rxn00171_c0 + rxn00543_c0 | 1.2.1.10 / 1.1.1.1 | yes |
| D-lactate dehydrogenase | rxn00500_c0 (whether the isomer is D or L is *unverified*) | 1.1.1.28 | yes |
| Fumarase | rxn00799 | 4.2.1.2 | yes |
| Fumarate reductase | **no confirmed rhodoquinone-coupled ModelSEED ID.** iNlan20's `R-CMPL1h/2h` are custom. Use rxn00288 (FAD-linked) only as a placeholder. | 1.3.99.1 | — |

- Compounds (confirmed): reduced ferredoxin cpd11620, oxidized ferredoxin cpd11621, H2 cpd11640, formate cpd00047, acetyl phosphate cpd00196, succinate cpd00036, L-malate cpd00130, D-lactate cpd00221.
- Add c0↔m0 transporters for malate, pyruvate, acetate, succinate, formate, H2, CO2 and ADP/ATP. Add exchanges for H2, formate, acetate, ethanol, lactate and succinate.
- Leave out formate hydrogenlyase `rxn08518` (gapfill-type, no EC). It would turn formate into H2 freely.
- Ferredoxin carries an R-group formula, so mass-balance checks will flag it.
- **GPRs:** BLAST C. churrovis proteins against Neolan1 (197387/2916/3), map them onto iNlan20's imported GPR strings, then apply. This mapping is *unverified*; it is untested whether the `G_` IDs are JGI protein IDs.

## 4. Decision (c): CAZyme and secretome annotation
1. **CAZy families:** the existing local HMMER/dbCAN outputs are keyed to Phchr4_2 (2021) and Caecom1 (2017). Optionally reproduce them in KBase with `kb_hmmer/HMMER_dbCAN_Search` 1.9.1 (`6c338791`; dbCAN2 v10; e-value 1e-15, coverage 35%, **plus a bitscore ≥ 100 cutoff that is stricter than standalone dbCAN** and can drop short CBM/AA hits). Report the thresholds used.
2. **Secretion (outside KBase):** SignalP 6.0 (eukaryote mode) plus TMHMM or DeepTMHMM. WoLF PSORT `extr` is optional. EffectorP is not needed for this question. Run them on exactly the protein FASTA of the imported KBase genome so gene IDs line up; the Colletotrichum effector UniProt IDs could not be joined to KBase genes for this reason.
3. **Import:** `MergeMetabolicAnnotations/import_annotations` takes a two-column TSV of gene ID and term. Use beta 1.5.5 for PF, TC or MSRXN terms; release 1.2.11 accepts only EC/KO/RO/META/MSRXN/GO/SSO. Alternatively, write the secreted-CAZyme gene list straight into the step 5 GPRs.
4. `kb_DRAM` gives KO/EC terms only. It is not CAZyme gating.

## 5. Risks and unknowns
- **Beta-tag dependency:** the only route to CFCMM is a 2021 beta app (`b8d56ce`). Its defaults differ from release, and `keep_nogene_rxn=1` inflates drafts. Its long-term reproducibility is uncertain.
- Track B for P. chrysosporium may lose central reactions (no Agaricomycete in the BBH reference). Complex I and AOX presence in Phchr4_2 is unverified.
- 66% of the default_temp reactions are custom IDs, so they may not connect to `cpd`-based media or the custom CAZyme reactions.
- Grafting Q6 onto a Q8 model, plus 67 unbalanced CFCMM reactions, can create ATP artifacts. The ATP test is mandatory after every edit.
- The C. churrovis model is weak: hydrogenosome GPRs are inferred from iNlan20, there is no fumarate reductase ID, and the sterol and biomass composition is uncertain.
- No newer CFCMM is known. ws 169876 (the source of V5), 172651 (the Colletotrichum narrative) and 28277 cannot be read. The Colletotrichum Methods text was never read (bioRxiv returned 429), so its SignalP/EffectorP thresholds are unknown.
- MSATPCorrection crashes on fungal m0 reactions with the default core template.

## 6. Questions for the user
Beyond the five questions already going to the collaborator:
1. **Approve these KBase writes:** copy 251530/2/2, 251530/17/2 (name kept), 251530/93/2 and 251530/94/7, and 255368/3/1 (from cba23's narrative), or re-import both genomes instead.
2. **Is a beta-tag app acceptable** in a narrative meant for publication (Track B)? If not, run CFCMM QC only locally from the S11 template.
3. Confirm that the DESeq2 gene IDs are Phchr4_2 GeneCatalog_20210419 protein IDs.
4. Confirm the C. churrovis gene catalog: 2017 GeneCatalog (matches the repo's CAZy hits) or 2024 filtered_genes (matches the public 197387/1052/1).
5. Accept m0 as the hydrogenosome, and removing sterols from the C. churrovis biomass for anaerobic runs?
6. Contact the authors (Edirisinghe "janakakbase", Lerma-Ortiz, Henry) for a CFCMM V6, a genome-scale fungal template, or access to ws 169876 and 172651?