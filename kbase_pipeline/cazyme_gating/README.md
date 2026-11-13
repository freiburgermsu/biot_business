# cazyme_gating: CAZyme and secretion gating tables, plus energy-metabolism markers

This step builds gene-level evidence tables for *P. chrysosporium* (JGI Phchr4_2, GeneCatalog 2021-04-19) and *C. churrovis* (JGI Caecom1, GeneCatalog 2017-12-13). The tables are used to gate the GPRs of the custom extracellular reactions (synthesis.md step 5) and to settle the ETC and hydrogenosome questions (synthesis.md steps 3, 10 and section 3).

Nothing was written to KBase. The repo was only read. All numbers below come from the runs in this folder (2026-11-12).

## Run

```bash
cd kbase_pipeline/cazyme_gating   # from the repo root; run_all.sh also cd's to its own folder
bash run_all.sh            # uses caches when present; network only when a cache is missing
bash run_all.sh --offline  # forbids new Phobius submissions (fails if a sequence is not cached)
```

The caches are gitignored: `cache/` (KBase DomainAnnotation objects and the CDD description table) and `downloads_untrusted/` (Phobius responses, Pfam HMMs). `--offline` needs `downloads_untrusted/phobius/` to be present; without it, step 3 stops with "no cached response". In this checkout both folders were copied from the round-1 build folder.

Python is `~/Documents/py_venv/bin/python` throughout. The run uses pandas, cobrakbase (for the KBase reads only) and pyhmmer 0.12.1. The KBase token is read inside cobrakbase from `~/.kbase/token` and is never printed.

| Script | Does |
|---|---|
| `scripts/fetch_domain_annotations.py` | Reads 255060/27/1 and 255060/29/1 (DomainAnnotation) **read-only** into `cache/` |
| `scripts/s00_pfam_local_scan.py` | Fetches about 98 Pfam HMMs from InterPro and runs a local pyhmmer GA-cutoff scan of the full proteomes |
| `scripts/s01_gene_families.py` | Builds gene_N to CAZy families from dbCAN hits, applies the kb_hmmer filter, merges JGI CAZ_anno and reports agreement |
| `scripts/group_map.py` | Defines the family to reaction-group rules (editable configuration) |
| `scripts/s02_reaction_group_candidates.py` | Assigns genes to groups and writes the candidate protein FASTA |
| `scripts/s03_secretion_phobius.py` | Runs Phobius SP/TM prediction on the candidates (per-sequence cache) |
| `scripts/s04_merge_groups_secretion.py` | Joins groups with secretion calls into the gate columns and GPR OR-lists |
| `scripts/s05_energy_markers.py` | Detects ETC and hydrogenosome markers (KBase DomainAnnotation plus the local Pfam scan) |
| `scripts/mechanism_map.py` | Defines the family to catalytic-mechanism rules for step 6 (editable configuration) |
| `scripts/s06_mechanism_gprs.py` | Splits the gated genes per mechanism (CBH, EG, BGL, LPMO, CDH, dextrin, CE) and writes per-mechanism GPR OR-strings in several gating variants |
| `scripts/check_domain_annotation_coords.py` | QC: DomainAnnotation feature coordinates vs the GFF (both organisms) |
| `scripts/common.py` | Paths and loaders |

## Outputs

| File | Content |
|---|---|
| `gene_families_<org>.tsv` | One row per gene with any CAZy evidence. Family sets at the strict, relaxed, JGI and merged levels; best subfamily per resolved region; JGI/HMMER agreement; suppressed cross-family hits. |
| `reaction_group_genes_<org>.tsv` | Long format, one row per gene × group × family. Evidence tier, dbCAN bitscore and coverage, Pfam support, modules (dockerin/CBM1), Phobius columns, and **`gate_pass`** (primary), `gate_pass_incl_cell_surface` and `gate_pass_any_evidence`. |
| **`reaction_mechanism_gprs_<org>.tsv`** | **Use this for model GPRs.** One row per catalytic mechanism: families (core, extension, low-confidence), EC numbers from the CAZy family definitions, `applicable` (LPMO and CDH are `N` for the anaerobe), and `n_`/`gpr_` for 8 variants (`recommended`, `secreted`, `secreted_core_only`, `secreted_incl_cell_surface`, `secreted_dbcan_strict`, `family_only`, `family_only_core_only`, `secreted_dockerin`), plus flag summaries. See step 6. |
| `reaction_mechanism_genes_<org>.tsv` | Long format, one row per gene × mechanism × family, with the evidence columns of `reaction_group_genes` plus the best CDD model, family-Pfam support, dockerin/CBM1, identical-sequence genes, TPM/DESeq file membership (Phchr4_2), the variant memberships (`in_gpr_*`) and `exclude_flags` / `caution_flags`. Rows that fail a rule or gate are kept. |
| `secretion_<org>.tsv` | Phobius result per candidate protein: SP Y/N, cleavage site, TM count and segments, `secreted`, topology, and flags for [KH]DEL, a C-terminal TM anchor and N-terminal Met. |
| `energy_markers_<org>.tsv` | One row per gene × marker. Classification, confidence, `is_positive` (False for look-alikes: NAR1, V-type, L-aspartate oxidase, the NuoG-like hydrogenase module, ambiguous/weak/partial calls, and every RQ row), domain evidence (source, coordinates, E-value, bits), JGI product name, top COG. `intermediate/energy_marker_summary.tsv` reports both `n_` (any domain match) and `n_positive_` per organism. |
| `intermediate/` | `hits_<org>.tsv` (per-domain dbCAN rows with filter flags); `jgi_vs_hmmer_family_agreement_Phchr4_2.tsv`; `group_summary.tsv`; `gpr_gene_lists_<org>.tsv` (ready-made `gene_a or gene_b` strings per group; **deprecated for GPRs**, see step 6); `s06_summary.json` (step 6 counts and consistency checks); `energy_marker_summary.tsv`; `pfam_local_<org>.tsv` and `pfam_local_hmm_versions.tsv`; JSON run summaries (`s01_summary.json`, `s02_summary.json`, `s03_phobius_log.json`); candidate FASTA files. |
| `downloads_untrusted/` | Raw Phobius JSON responses with the submitted FASTA, Pfam HMMs, and two kb_hmmer source files read only for reference. **Data only, never executed.** |

## Step 1: CAZy families (`gene_families_<org>.tsv`)

**`CAZY_H100_hits.csv` is not bitscore-filtered.**
- It holds the raw `hmmsearch --domtblout --domE 1e-15` rows from `HMMER_output_TAB/` for 344 HMMs (156 parent families).
- 945 of the 2,400 rows have a full-sequence score below 100, and 1,123 have a domain score below 100. The minimum is 47.1.
- The kb_hmmer `HMMER_dbCAN_Search` filter (catalog 1.9.1, `6c338791`; defaults e_value 1e-15, bitscore 100, model_cov_perc 35) is applied downstream, **per domain row**, on the domain bitscore and on `(hmm_to − hmm_from + 1)/model_len`. This was read in kb_hmmer `master/lib/kb_hmmer/Utils/HmmerUtil.py` lines 1148–1169. *Assumption:* master behaves like the deployed 1.9.1 git `6c338791`; this was not diffed.
- I reapplied that filter:
  - **strict** = domain bitscore ≥ 100 AND HMM coverage ≥ 35%.
  - **relaxed** = coverage ≥ 35% only. This is close to standard dbCAN and keeps short CBM/AA modules: for example, all 21 JGI-annotated CBM1 genes in Phchr4_2 fail the bitscore of 100.

| | Phchr4_2 | Caecom1 |
|---|---|---|
| domtblout rows (exact duplicates: 0) | 1,106 | 1,294 |
| rows passing strict / relaxed | 593 / 970 | 662 / 1,255 |
| genes with any row / strict / relaxed | 417 / 347 / 399 | 538 / 400 / 529 |

**Overlap resolution.** Domain rows are sorted by domain bitscore. A row is suppressed if its envelope overlaps a region already held by a *different* parent family by more than 50% of the shorter span; 2 genes in Phchr4_2 and 1 in Caecom1 had such a suppression. Rows of the same parent family that overlap are subfamily competitors, and the best-scoring subfamily is reported with the runner-up and the margin. Without this step a single GH13 gene hits up to about 30 GH13_x subfamily HMMs. After it, the 19 Phchr4_2 GH5 genes resolve to GH5_9 ×6, GH5_7 ×3, GH5_5 ×2, GH5_22 ×2, GH5_12 ×2, GH5_50 ×2, GH5_15 ×1 and GH5_31 ×1.

**JGI CAZ_anno merge (Phchr4_2).** I compared within the 10,870 genes of `TPM_filtered_DESeq_cazyme_anno_08272025.csv`:
- 356 genes are JGI-annotated and 337 pass the strict HMMER filter.
- 322 are annotated by both. Of these, 293 have identical parent-family sets and 318 share at least one family.
- 34 are JGI-only and 15 HMMER-only, which gives a gene-level Jaccard of **0.868**.
- The 4 "disjoint" genes are JGI GT0/GH0 (unclassified) placeholders.
- Per-family counts (`intermediate/jgi_vs_hmmer_family_agreement_Phchr4_2.tsv`, which counts genes per family and includes partial-overlap genes) show that JGI-only family calls are mostly short modules that fail the bitscore of 100: CBM1 ×21, GT1 ×5, CE4 ×4. Only 3 JGI-only genes carry families that were not among the 344 HMMs searched (CBM18, CBM48, GH0/GT0).
- The `families_merged` column is strict ∪ JGI.

**ID cross-check (answers synthesis question 3).** All 10,870 TPM `GeneID` values exist in the 2021 GFF, and **0** `ProteinID` values differ from the GFF `proteinId` of the same gene_N. The DESeq2 IDs are therefore Phchr4_2 GeneCatalog_20210419 IDs.

## Step 2: reaction groups (`scripts/group_map.py`)

Groups follow synthesis step 5. Rules are applied per gene, and a gene that matches a family but fails a subfamily rule is still listed, with `include_by_family_rule=False` and the reason.

- **dextrin_hydrolysis:** GH13 (excluding GH13_8 and GH13_9 branching enzymes and the GH13_25 glycogen-debranching enzyme; Caecom1 gene_4199's JGI name confirms GH13_25 = GDE glucanotransferase), GH15 and GH31.
- **cellulose_endo_exo:**
  - GH5 cellulase subfamilies only: {GH5_1, 2, 4, 5, 22, 25}.
  - GH6, GH7, GH12, GH45 and AA9.
  - Extension, flagged `in_synthesis_list=False`: GH9 and GH48, the main anaerobic-fungal cellulosome cellulases. Caecom1 has 9 GH9 and 7 GH48 genes.
- **beta_glucosidase:** GH1 and GH3.
- **acetyl_esterase_CA_deacetylation:** CE1, CE4, CE5 and CE16. Activity on cellulose acetate is **our inference**.
  - **The CE5 HMM was not among the 344 searched.** The Pfam surrogate PF01083 (Cutinase) found **0 genes in either organism**, from either the KBase object or the local GA scan.
- **Hemicellulose groups (completeness):**
  - xylan_backbone: GH10, GH11, GH30_7/8 and GH8.
  - xylan_debranching: GH43, GH51, GH67, GH115 and GH39. GH62 was not searched.
  - mannan: GH5_7/8, GH26, GH2, GH27 and GH36.
  - xyloglucan: GH74.
  - esterase: CE1, CE2, CE4, CE6, CE12, CE15 and CE16. CE3 and CE7 were not searched.
- **cellulose_auxiliary_oxidative:** AA3_1 (cellobiose dehydrogenase, the electron donor for AA9).
- **Evidence tiers:**
  - `strict` > `jgi` > `relaxed` (dbCAN coverage only) > `pfam_only` (a family Pfam on the gene with no dbCAN or JGI call).
  - Pfam evidence is the union of the KBase best Pfam and the local GA scan.
  - Module flags are taken from the same union: fungal dockerin PF02013 (CBM10) and CBM1 PF00734.
- **Subfamily-to-activity assumptions** come from CAZy background knowledge and were not verified in this run: GH5_7/8 are mannanases; GH5_9/12/15/31/50 are not cellulases; GH5_22 is a cellulase (task instruction); GH30_7/8 are glucuronoxylanases.

## Step 3: secretion (`secretion_<org>.tsv`)

- **Tool:** Phobius (Käll, Krogh & Sonnhammer 2004), a single HMM that predicts both the signal peptide and TM helices. It is free and no license is needed.
  - **Route:** the official server's JSON API, `https://phobius.sbc.su.se/api/predict` (100 sequences and 50,000 residues per request; no e-mail).
  - I tried the EBI JDispatcher Phobius REST service first. It rejected an empty e-mail. With the placeholder `anonymous@example.org` it replied "temporarily blocked from submitting new sequence analysis jobs", and I did not retry it.
  - SignalP 6 and DeepTMHMM were **not** run, so confidence is **MEDIUM**.
- **Input:** only the reaction-group candidate proteins from the public JGI GeneCatalog FASTA (Phchr4_2 157, Caecom1 318).
  - Total requests: 6 batches (Phchr4_2 2, Caecom1 4), plus 2 top-up batches of 1 and 11 sequences after the candidate set grew. The predictions are cached per sequence.
  - All proteins start with Met.
- **Rule:** `secreted = SP AND no TM helix outside the SP`.
  - Phobius models the SP h-region separately, so its TM count already excludes the SP, and in practice 0 TM helices overlapped an SP.
  - The "1 TM overlapping the SP" allowance is implemented but never triggered.
- **Flags:**
  - `c_term_TM_anchor`: an SP plus a single TM within the last 40 aa, which usually means a GPI-anchor signal or a cell-surface anchor. Phobius cannot call GPI. These genes are **not** counted as secreted, but `gate_pass_incl_cell_surface` admits them.
  - `[KH]DEL`: an ER-retention motif. No gene has one.

| | Phchr4_2 | Caecom1 |
|---|---|---|
| candidates / SP+ / secreted | 157 / 84 / 76 | 318 / 215 / 194 |
| SP + TM outside SP (of which single C-terminal anchor) | 8 (7) | 21 (18) |

**Sanity controls:**
- GH7 cellobiohydrolases: 7/7 have an SP.
- AA9: 14/16 have an SP.
- GH13_8 branching enzymes and GH13_25 GDE: 0/6 have an SP (1+1 in Phchr4_2, 3+1 in Caecom1).
- Phchr4_2 GH1 β-glucosidases: 0/2 have an SP (typical intracellular).

## Step 4: gated groups (`reaction_group_genes_<org>.tsv`)

**`gate_pass`** = the family rule is met AND the evidence is strict dbCAN or JGI AND the protein is secreted. Unique genes passing:

| group | Phchr4_2 gate_pass (by family) | Caecom1 gate_pass (by family; with dockerin) |
|---|---|---|
| dextrin_hydrolysis | 7 (GH13_32 ×1, GH15 ×1, GH31 ×5); +2 if cell-surface admitted (2 GH13_1 with a C-terminal TM anchor) | 2 (GH13_28 ×1, GH31 ×1); +1 cell-surface |
| cellulose_endo_exo | 27 (AA9 14, GH7 7, GH12 2, GH5_5 2, GH6 1, GH45 1) | 44 (GH5 11 [GH5_4 ×8, GH5_5 ×2, GH5_1 ×1], GH45 10, GH6 9, GH9 8, GH48 6); 39 carry a dockerin |
| beta_glucosidase | 4 (GH3) | 13 (GH1 6, GH3 7) |
| acetyl_esterase_CA_deacetylation | 6 (CE1 2, CE16 4); CE4 0 | 26 (CE1 15, CE16 6, CE4 5); 54 if relaxed dbCAN rows are allowed |
| hemicellulose (xylan, mannan, xyloglucan, esterases) | 7 / 5 / 7 / 2 / 8 | 24 / 20 / 8 / 0 / 41 |
| AA3_1 CDH | 1 | 0 |

Unique genes passing in any group: Phchr4_2 **68**, Caecom1 **151**. The per-group OR-strings are in `intermediate/gpr_gene_lists_<org>.tsv`. **Do not use them as model GPRs:** the `cellulose_endo_exo` string mixes AA9 LPMOs and GH9/GH48 with the hydrolases. Use the per-mechanism strings of step 6 instead.

**Notes for GPR use:**
- AA9 and AA3_1 need O2 and apply to *P. chrysosporium* only; Caecom1 has none.
- GH31 with an SP may be ER glucosidase II, which is ER-resident.
- The single Phchr4_2 GH45 in `gate_pass` (gene_4671, 206 aa, "endoglucanase V-like protein", JGI `GH45_3`) rests on **JGI CAZ_anno alone**. It has 0 dbCAN rows and 0 PF02015 in either Pfam source, and may be a GH45-like expansin/loosenin rather than a true endoglucanase. Check it before using it in a cellulose GPR.
- Phchr4_2 has no CE4 with an SP and no TM. All 5 CE4 genes are JGI/relaxed calls; 3 have an SP plus a C-terminal TM anchor (gene_232, gene_3322, gene_5874) and enter only `gate_pass_incl_cell_surface`, and 2 have no SP.
- Phchr4_2 has 0 gated GH1, so its extracellular β-glucosidase is GH3 only.
- Caecom1 dextrin hydrolysis is thin: 2 genes, with no GH15.

## Step 5: energy markers (`energy_markers_<org>.tsv`)

**Evidence sources:**
- **The KBase DomainAnnotation objects store at most one Pfam per gene.** Every one of the 12,256 and 15,009 genes has 0 or 1 distinct PF accession; Phchr4_2 malic enzyme gene_8894 carries only PF03949, not PF00390. Multi-domain rules (PFL = PF02901+PF01228, hydrogenase = PF02906+PF02256, GH + dockerin) therefore **cannot** be evaluated on these objects alone.
- I added a local pyhmmer scan with Pfam GA cutoffs over the full proteomes. It used about 98 HMMs from the current InterPro Pfam release; versions are in `intermediate/pfam_local_hmm_versions.tsv`, which is newer than the Pfam 35 used by KBase.
- The rules use the union. The KBase COG/CDD hits, which are all-hits, split look-alike families by the **best-scoring COG**: F1 vs V1 ATPase, NDH-2 vs DLD/GR/TrxR, SCS vs ACL, SDH vs L-aspartate oxidase, PFL vs other glycyl-radical enzymes.
- The DomainAnnotation objects were computed on the genetic-code-11 imports (255060/12/1, 255060/3/1). Codes 1 and 11 have the same amino-acid table and differ only in alternative start codons, and all features of both objects lie within their GFF gene spans on the same contig (Phchr4_2 12,256/12,256; Caecom1 15,009/15,009; `scripts/check_domain_annotation_coords.py`), so the gene_N calls hold.

| marker (gene_N) | Phchr4_2 | Caecom1 |
|---|---|---|
| AOX PF01786 | **1** (gene_8346, "mitochondrial alternative oxidase") | 0 |
| CI nuclear core: 49 kDa / 30 kDa / PSST / TYKY | gene_6268 / gene_5920 / gene_4747 / gene_511 (all present) | **0 / 0 / 0 / 0** |
| CI 51 / 24 / 75 kDa | gene_8762 / gene_2403 / gene_11300 | gene_15205 (51 kDa) and gene_7306 (24 kDa) present; the only "75 kDa" hit is the NuoG-like module of hydrogenase gene_12921 |
| NDH-2 (best COG1252 ≥ 200 bits, no PF02852) | 4 (gene_7573, gene_10405, gene_8453, gene_1556) + 4 weak + 6 ambiguous PF07992+PF00070 | 0 (4 ambiguous, best COG = TrxR/DLD/GOGAT) |
| CIII nuclear (cyt c1, RIP1, QCR6/7/8/9) | all present (gene_3622, gene_5436, …) | 0 |
| CIV nuclear (COX4/5A/5B/6A/6B/7) + assembly (COX11/15/17, SCO1) | present (COX7B not found) | 0 |
| F1 α / β / γ / OSCP | gene_3713 / gene_1505 / gene_9868 / gene_4834 | gene_1083 / gene_414 / gene_2208 / **0** |
| SDH1 (PF00890+PF02910) / SDH2 / SDH3-4 anchor | gene_2507 / gene_7347 / gene_9373 | gene_6751 / gene_2680 / **0**, which suggests a fumarate reductase role; see below |
| [FeFe]-hydrogenase (PF02906+PF02256+extra Fe-S/NuoG) | 0. gene_4923 (PF02906 only) is NAR1-like | **gene_12921** (634 aa) + NAR1-like gene_7959 |
| PFL (PF02901+PF01228, COG1882 best) / PFL-AE | 0 / 0 | **32** (+7 partial or other) / 3 |
| PFOR (≥ 2 PFOR domains) | 0 | 1 (gene_10504, 4,431 aa: suspicious gene model) |
| ADHE (PF00171+PF00465) | 0 | 2 (gene_1740, gene_27389; identical length) |
| malic enzyme / SCS α / SCS β | 3 (+1 partial) / 1 / 1 | 3 / 2 / 1 |
| Ach1/ASCT (PF02550+PF13336) / acetate kinase / PTA | 0 / 1 / 0 | 1 (gene_6719) / 0 / 0 |
| mitochondrially encoded ND1-6, COB, COX1-3, ATP6 | 0 | 0 |

**Review fix (2026-11-12, independent reviewer).** In an organism with no positive 49 kDa, 30 kDa, PSST or TYKY row, the 51 kDa and 24 kDa rows are now relabelled `standalone_NuoF/E-like (...)` and have `is_positive=False`.
- This affects Caecom1 gene_15205 and gene_7306.
- Before the fix they had `is_positive=True` under `complexI_nuclear`, which contradicted the interpretation below and risked a false-positive Complex I downstream.
- Phchr4_2 is unchanged. All other outputs are byte-identical after the fix.

**Interpretation.** These are hypotheses for downstream checks, not verified biology.
- **Phchr4_2:** every nuclear Complex I core subunit and an AOX gene are present. This favours the CFCMM **30-ATP class with an AOX branch**, so run the AOX sensitivity test (synthesis step 10). There are 4 good NDH-2 candidates for `rxn09523_m0`/`rxn09524_m0` GPRs; NDI vs NDE localisation is not resolved here.
- **Caecom1:**
  - No subunit of Complex I (49/30/PSST/TYKY), III or IV was found, and there is no AOX or NDH-2. This is consistent with an anaerobic, hydrogenosome-based metabolism.
  - The standalone 51 kDa (gene_15205) and 24 kDa (gene_7306) subunits are best read as the hydrogenosomal NADH-oxidising NuoF/NuoE module, **not** as Complex I. The synthesis warned that these could create a false-positive Complex I in a CFCMM Track B diagnostic.
  - The hydrogenosomal markers PFL, PFL-AE, [FeFe]-hydrogenase, PFOR, ADHE, malic enzyme, SCS, Ach1/ASCT and an SDH flavoprotein + Fe-S pair without a membrane anchor (a plausible fumarate reductase) support the synthesis section-3 reaction set.
  - **No acetate kinase or PTA** was found, which argues for the ASCT + SCS route to acetate over AckA/Pta.
  - F1 α/β/γ are present but OSCP and all CIII/CIV subunits are absent. Their role (for example, reverse ATPase activity in the hydrogenosome) is **unresolved**, and they should not be read as oxidative phosphorylation.
- **Mitochondrially encoded subunits:** ND1–6/4L, COB, COX1–3 and ATP6/8 (and ATP9, where it is mitochondrial) are absent from **both** nuclear catalogs, as expected; the zero hits were confirmed. So:
  1. Complex I/III/IV/V status can only be inferred from nuclear subunits.
  2. GPRs such as `frxn13726_m0`, `frxn35348_m0`, `rxn35347_m0` and `rxn08173_m0` cannot reference those subunits. Either build the AND-rules from nuclear subunits only, or add an explicit always-on pseudo-gene (for example, `mito_encoded`). Otherwise expression- or knockout-based GPR evaluation will treat these complexes as absent or under-expressed.
  3. The DESeq2/TPM data contain no mitochondrial transcripts for these subunits.
  4. For Caecom1, the missing mito-encoded genes prove nothing by themselves. The absence of the *nuclear* CIII/CIV/CI-core subunits is the informative signal.
- **Rhodoquinone:** PF01266 hits (Phchr4_2 20, Caecom1 3) are listed only as `RQ_uncertain`. PF01266 is a generic FAD-dependent oxidoreductase family, and RQ biosynthesis (RquA, or alternative splicing of COQ2) cannot be resolved from Pfam. **No rhodoquinone conclusion is possible from these data.**

## Step 6: per-mechanism GPRs (`reaction_mechanism_gprs_<org>.tsv`)

**Why (round-1 review, major).** `intermediate/gpr_gene_lists_<org>.tsv` has one OR-string per reaction group. The `cellulose_endo_exo` string held AA9 LPMOs (14 of the 27 Phchr4_2 genes) and the GH9/GH48 extension families (14 of the 44 Caecom1 genes) together with the hydrolases, so used as the GPR of a lumped hydrolysis reaction an AA9 gene alone could switch it on. AA9 is not a hydrolase: it uses O2 plus a reductant. Step 6 splits the genes by catalytic mechanism. It does **not** recompute evidence or secretion: it reuses the rows of `reaction_group_genes_<org>.tsv` (step 4) and adds annotation evidence per gene.

**Mechanisms** (`scripts/mechanism_map.py`; EC numbers are the CAZy family definitions, background knowledge not re-verified here):

| mechanism | core families | extension (in `recommended`) | low confidence (not in `recommended`) | EC | reaction type |
|---|---|---|---|---|---|
| CBH | GH6, GH7 | GH48 | | 3.2.1.91 / 3.2.1.176 | hydrolysis |
| EG | GH5 (GH5_1/2/4/5/22/25 only), GH12, GH45 | GH9 | | 3.2.1.4 | hydrolysis |
| BGL | GH1, GH3 | | | 3.2.1.21 | hydrolysis |
| LPMO | AA9 (alone) | | | 1.14.99.54 / .56 | **oxidative: O2 + reductant**; aerobic organism only |
| LPMO_electron_donor_CDH | AA3_1 | | | 1.1.99.18 | auxiliary electron donor for an explicit `(AA9) and (AA3_1)` reaction; aerobic only |
| dextrin | GH13 (all but GH13_8/9/22/25), GH15, GH31 | | | 3.2.1.1 / .3 / .20 / .41 | hydrolysis |
| CE_acetyl_esterase | CE1, CE5, CE16 | | CE4 | 3.1.1.72 / 3.1.1.6 / 3.1.1.74 | ester hydrolysis; **cellulose-acetate activity is an inference** |

- **Extension vs low confidence.** GH48 (reducing-end CBH) and GH9 (endoglucanase) are not in the synthesis list, but their CAZy family definitions give the same activity, and they are the main cellulases of anaerobic-fungal cellulosomes, so they stay in `recommended`. CE4 is in the synthesis list, but fungal CE4 (NodB, metal-dependent) are mostly chitin/chitooligosaccharide N-deacetylases, an amide hydrolysis (review, minor), so it is kept in `gpr_secreted` and left out of `gpr_recommended`.
- **GH6/GH7 also contain endoglucanases.** The CBH call is per family, not per gene (caution code `FAMILY_LEVEL_CBH`).
- **"GH13 secreted subfamilies"** is implemented as hydrolytic GH13 subfamilies ∩ the Phobius gate, not as a fixed subfamily list, because one subfamily can hold both secreted and intracellular paralogs (Caecom1 GH13_28: gene_3367 secreted, gene_3366 SP + C-terminal anchor, gene_3746 no SP). Secreted GH13 subfamilies found: Phchr4_2 GH13_32 (gene_7375, with a CBM20 starch-binding module by CDD) and Caecom1 GH13_28 (gene_3367); cell-surface only: Phchr4_2 GH13_1 ×2 (gene_2300, gene_11698) and Caecom1 GH13_28 ×1.
- **One rule differs from `group_map.py`:** GH13_22 is excluded from dextrin here. Phchr4_2 gene_1893 is the GH13 domain of the α-1,3-glucan synthase Ags1 (best CDD cd11323 "alpha 1,3-glucan synthase", EC 2.4.1.183; JGI name "GH13 and GT5 protein"; 13 TM helices). It is not secreted, so `gpr_secreted` is unchanged; it only leaves `family_only`. The script checks at run time that this is the only difference from the `include_by_family_rule` of step 2 (`rule_differences_vs_group_map` in `s06_summary.json`).

**GPR variants** (each `gpr_*` is an `or`-joined list sorted by gene number; `n_*` is its gene count):

| variant | rule |
|---|---|
| `recommended` | `secreted`, roles core + extension, minus genes with an exclude-grade flag. **Primary.** |
| `secreted` | rule-included family AND strict-dbCAN-or-JGI evidence AND Phobius secreted (SP, no TM outside SP). Identical to step-4 `gate_pass`; all roles. |
| `secreted_core_only` | `secreted`, core families only (drops GH48, GH9, CE4) |
| `secreted_incl_cell_surface` | also admits SP + one C-terminal TM anchor (probable GPI/cell-surface) |
| `secreted_dbcan_strict` | `secreted` but strict dbCAN evidence only: drops the JGI-only calls (review, minor) |
| `family_only` | rule-included family AND strict/JGI evidence, **no secretion requirement**. Pure family level: exclude-grade flags are not applied |
| `family_only_core_only` | `family_only`, core families only |
| `secreted_dockerin` | `secreted` AND fungal dockerin PF02013: the cellulosome-bound subset (synthesis step 5: dbCAN "cellulosome" category) |

For a mechanism that needs O2 (LPMO, CDH) in the anaerobe C. churrovis, `applicable` = `N` and every string is empty (Caecom1 has 0 AA9 and 0 AA3_1 genes anyway).

**Flags** (`reaction_mechanism_genes_<org>.tsv`; each flag is `CODE: text`; none uses a benchmark):
- Exclude-grade, removed from `recommended` only:
  - `GH31_CDD_GANAB`: the best-scoring CDD model is cd06603 (GANC/GANAB, i.e. ER glucosidase II α / neutral α-glucosidase). This answers the review's GANAB point with the KBase DomainAnnotation CDD hits instead of BLAST. Phchr4_2 **gene_7072** (cd06603 823 bits vs cd06602 332; SP, so it passed the old gate) and Caecom1 gene_272 (not secreted). The other four secreted Phchr4_2 GH31_1 genes (gene_2664, 4165, 4169, 4187) and the secreted Caecom1 gene_1139 have cd06602 (MGAM / sucrase-isomaltase / lysosomal acid α-glucosidase) as best model, 186–224 bits above cd06603, and are kept. So the Phchr4_2 secreted α-glucosidase count is 4, not 5.
  - `GH31_CDD_AXYL`: best CDD is cd06593 (α-xylosidase YicI-like). Phchr4_2 gene_2246 (GH31_3, not secreted).
  - `BGL_NAME_CONFLICT`: the JGI product name states another activity (xylosidase, NAGase, galactosidase, mannosidase and so on) and does not mention glucosidase. Phchr4_2 **gene_10423** "beta-xylosidase" (GH3, secreted). Its CDD hits are generic (PRK15098 BglX 225 bits, COG1472), so the evidence is the JGI name only. It is not moved to a xylan group here (hemicellulose is outside the step-6 mechanisms); `reaction_group_genes` still lists it under `beta_glucosidase`.
  - `NEEDS_O2`: O2-dependent mechanism in the anaerobe (no rows in this data).
- Caution codes, informational only: `JGI_ONLY` (family call from JGI CAZ_anno with no dbCAN domain passing the kb_hmmer filter: Phchr4_2 CE1 gene_6514/gene_7903, GH45 gene_4671), `NO_FAMILY_PFAM` (the family's own Pfam is absent: GH45 gene_4671 has no PF02015; all Caecom1 GH45 genes, including the 3 named "RlpA-like", do carry PF02015), `FAMILY_LEVEL_CBH`, `CA_INFERENCE`, `CE4_CHITIN_DEACETYLASE_LIKE`, `BGL_RELATED_NAME` (Caecom1 gene_6686/7775/12802 "beta-glucosidase-related glycosidase", a KOG-level name), `CELL_SURFACE_ANCHOR`, `MEMBRANE_PROTEIN` (≥ 2 TM outside the SP, e.g. Caecom1 GH5_2 with 9 TM), `NO_MET`, `IDENTICAL_SEQUENCE` (review, minor: multimapping reads), `NOT_IN_TPM_FILE` (Phchr4_2 genes absent from `TPM_filtered_DESeq_cazyme_anno_08272025.csv`: AA9 gene_8937 and gene_11470, CE16 gene_4996, all present in `Pc_DESeq_jgi_08272025.csv`), `DOCKERIN`.
- Per mechanism, `secreted_caution_flag_counts` counts the codes among the secreted genes, `secreted_genes_with_specific_cautions` lists the gene-specific ones, `secreted_not_recommended` lists what `recommended` dropped and why, and `n_secreted_unique_sequences` collapses identical proteins.

**Results** (run 2026-11-12, `bash run_all.sh --offline`; genes per variant):

| org | mechanism | recommended | secreted | core only | incl. cell surface | dbCAN strict | family only | family only, core | dockerin | secreted by family |
|---|---|---|---|---|---|---|---|---|---|---|
| Phchr4_2 | CBH | 8 | 8 | 8 | 8 | 8 | 8 | 8 | 0 | GH6 1, GH7 7 |
| Phchr4_2 | EG | 5 | 5 | 5 | 6 | 4 | 8 | 7 | 0 | GH5 2 (GH5_5), GH12 2, GH45 1 |
| Phchr4_2 | BGL | 3 | 4 | 4 | 4 | 4 | 13 | 13 | 0 | GH3 4 |
| Phchr4_2 | LPMO | 14 | 14 | 14 | 14 | 14 | 16 | 16 | 0 | AA9 14 |
| Phchr4_2 | CDH | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 0 | AA3_1 1 |
| Phchr4_2 | dextrin | 6 | 7 | 7 | 9 | 7 | 14 | 14 | 0 | GH13 1, GH15 1, GH31 5 |
| Phchr4_2 | CE_acetyl_esterase | 6 | 6 | 6 | 9 | 4 | 13 | 9 | 0 | CE1 2, CE16 4 |
| Caecom1 | CBH | 15 | 15 | 9 | 15 | 15 | 23 | 16 | 13 | GH6 9, GH48 6 |
| Caecom1 | EG | 29 | 29 | 21 | 29 | 29 | 42 | 33 | 26 | GH5 11, GH45 10, GH9 8 |
| Caecom1 | BGL | 13 | 13 | 13 | 13 | 13 | 16 | 16 | 1 | GH1 6, GH3 7 |
| Caecom1 | LPMO, CDH | 0 (not applicable) | 0 | 0 | 0 | 0 | 0 | 0 | 0 | |
| Caecom1 | dextrin | 2 | 2 | 2 | 3 | 2 | 8 | 8 | 0 | GH13 1 (GH13_28), GH31 1 |
| Caecom1 | CE_acetyl_esterase | 21 | 26 | 21 | 30 | 26 | 50 | 41 | 5 | CE1 15, CE16 6, CE4 5 |

- Unique genes in any mechanism: `secreted` Phchr4_2 45, Caecom1 85; `recommended` Phchr4_2 43, Caecom1 80. The step-4 totals of 68 and 151 also include the hemicellulose groups, which step 6 does not cover.
- **Cellulosome (Caecom1).** 45 of the 85 secreted mechanism genes carry a fungal dockerin: CBH 13/15, EG 26/29, BGL 1/13, CE 5/26 (`gpr_secreted_dockerin`). Scaffoldin/cohesin proteins were not searched, so the cellulosome is not built as a complex; the GPRs stay OR-lists because each catalytic subunit is active on its own. Phchr4_2 has 0 dockerin genes.
- **Consistency checks** (`s06_summary.json`, both organisms all `True`): the union of CBH, EG and LPMO `secreted` equals the old `cellulose_endo_exo` gate_pass list (27 and 44 genes); BGL, dextrin, CE and CDH `secreted` equal the old `beta_glucosidase`, `dextrin_hydrolysis`, `acetyl_esterase_CA_deacetylation` and `cellulose_auxiliary_oxidative` lists; no secreted gene is in two of CBH, EG and LPMO. The script stops with an error if any check fails. Caecom1 gene_5726 (GH6 + GH3 + dockerin, no SP) is the only gene in two mechanisms, and only in `family_only`.
- **How to use.** Hydrolysis reactions take `gpr_recommended` of CBH, EG, BGL, dextrin and CE_acetyl_esterase (a single lumped cellulose-hydrolysis reaction can take `CBH or EG`, since both are hydrolases). AA9 belongs **only** to a separate O2- and reductant-consuming LPMO reaction in P. chrysosporium (`gpr_recommended` of LPMO, or `(LPMO) and (LPMO_electron_donor_CDH)` for an explicit CDH-coupled reaction). Note that `extracellular_gapfill_pc/scripts/extracellular.py` (not owned here) reads `reaction_group_genes_<org>.tsv` directly and, with its default `aa9_mode="or"`, still puts AA9 into the CELLULASE_e0 GPR.
- **No benchmark** was used or compared in this step. The outputs are evidence tables; nothing was fitted.

## Assumptions and caveats

1. dbCAN coverage is only as good as the 344 HMMs the user searched (156 parent families). CE3, CE5, CE7, GH54, GH62 and AA10 were not searched, and AA16 and others are absent from the set.
2. Overlap resolution (> 50% of the shorter envelope; highest domain bitscore wins) is my heuristic. dbCAN's own parser differs in detail.
3. The subfamily-to-activity map is from background knowledge; it is listed in `group_map.py` and in the step 2 section above.
4. Phobius cannot detect GPI anchors, and it does not separate secreted proteins from ER/Golgi/vacuole-resident luminal ones. An SP with no TM is a *secretory-pathway* call. SignalP 6 + DeepTMHMM would be stronger and are license- or service-gated.
5. Activity on cellulose acetate for CE1/CE4/CE16 is an inference. For CE5 (cutinase) there is no evidence in either genome.
6. Caecom1 uses the 2017 GeneCatalog, which matches the repo's dbCAN hits. A 2024 re-import would need these IDs remapped.
7. The local Pfam scan uses the current InterPro Pfam release, while KBase used Pfam 35 via CDD. The marker table records which source supplied each domain.
8. The dockerin (PF02013) counts are 399 genes in Caecom1 by the union and 134 in the KBase object alone. Divergent fungal NCDDs may still be missed.
9. The KBase DomainAnnotation was read from the old genetic-code-11 genome imports. This is valid for gene_N, as argued above, but the new genomes should give identical gene_N IDs. That is **assumed, not checked**, because the new imports are still queued.
10. Step 6: the mechanism split is per CAZy family (GH6/GH7 are counted as CBH although both families also contain endoglucanases). The EC numbers and family activities in `mechanism_map.py` are CAZy background knowledge, not re-verified in this run.
11. Step 6 exclusion evidence is annotation-level: the best-scoring CDD model (KBase DomainAnnotation object, which keeps all CDD hits) for GH31, and the JGI product name for BGL. Neither is an orthology test; a BLAST/phylogeny against characterised GANAB/ROT2 and fungal β-xylosidases would be stronger.

## Review notes and change log

### Round 2 (2026-11-12): task `cazyme_mechanism_split`

Changes, each with its reason:

| file | change | reason |
|---|---|---|
| `scripts/mechanism_map.py` (new) | Mechanism → family rules, roles (core / extension / low confidence), EC numbers, GH31 CDD and BGL product-name exclusion rules | Round-1 review (major): the per-group cellulose OR-string mixed AA9 LPMOs and GH9/GH48 with hydrolases |
| `scripts/s06_mechanism_gprs.py` (new) | Writes `reaction_mechanism_gprs_<org>.tsv`, `reaction_mechanism_genes_<org>.tsv` and `intermediate/s06_summary.json`; checks the split against the step-4 gate_pass lists and stops on any mismatch | Same; also adds the evidence columns asked for (family Pfam, best CDD, dockerin, identical sequences, TPM-file membership) |
| `scripts/common.py` | Adds `DESEQ_FULL` (path of `Pc_DESeq_jgi_08272025.csv`) | Round-1 review (minor): 4 gated Phchr4_2 genes are absent from the TPM file; step 6 reports it per gene |
| `scripts/s04_merge_groups_secretion.py` | Adds 2 `#` header lines to `intermediate/gpr_gene_lists_<org>.tsv` marking it deprecated for model GPRs | Keep the file for backward compatibility, but warn readers. Data rows are unchanged; readers that use `comment='#'` see no difference |
| `run_all.sh` | Runs step 6 after step 5; documents that `--offline` needs `downloads_untrusted/phobius/` | Reproducibility |
| `README.md` | Run block now uses the relative repo path (it gave the old scratchpad `/tmp` path); outputs/scripts tables; new step 6 section; assumptions 10–11; this log | Documentation |
| `downloads_untrusted/` (gitignored, not committed) | Copied from the round-1 build folder | Needed for `run_all.sh --offline` (Phobius responses, Pfam HMMs) |

Not changed on purpose: `group_map.py`, s01–s03, s05 and every `reaction_group_genes`, `gene_families`, `secretion` and `energy_markers` table. `extracellular_gapfill_pc` reads `reaction_group_genes_<org>.tsv`, which is byte-identical.

**Reproducibility.** `bash run_all.sh --offline` was run once before any change (every tracked output byte-identical to the commit except the run timestamp in `intermediate/s03_phobius_log.json`) and three times after it. After the change, the only diffs against the committed outputs are the 2 header lines of each `gpr_gene_lists_<org>.tsv`, the s03 timestamp and the refreshed `intermediate/run_all_log.txt` (stdout of the last run). Every `.tsv`, `.json` and `.faa` output, including the new step-6 files, had identical md5 sums across the post-change runs.

**Round-1 review items handled here:**
- Major, mixed cellulose GPR: done (step 6).
- Minor, GH3 β-xylosidase gene_10423: flagged `BGL_NAME_CONFLICT` and dropped from BGL `recommended`; still in `secreted` and in `reaction_group_genes`.
- Minor, GH31 ×5 includes GANAB: gene_7072 identified by its best CDD model (cd06603) and dropped from dextrin `recommended`; 4 remain. This used CDD, not BLAST against ROT2/GANAB.
- Minor, 4 gated genes missing from the TPM file: flagged `NOT_IN_TPM_FILE` (3 fall in step-6 mechanisms; the 4th, GH10 gene_12278, is a xylanase and outside step 6).
- Minor, identical-sequence duplicates: `identical_sequence_genes` column and `n_secreted_unique_sequences`.
- Minor, JGI-only genes pass the gate: `JGI_ONLY` flag and the `secreted_dbcan_strict` variant.
- Minor, CE4 chemistry: CE4 is `low_confidence` and left out of CE `recommended`.

**Still open** (not part of this task): the overlap heuristic drops real second families (GT5, GH133); SDH4 PF05328 not scanned and COG1053-only flavoproteins still `is_positive`; COX7B reported as missing although it is probably metazoan-only; the Phobius cache is keyed on gene id + length rather than a sequence hash.

### End-to-end rerun (top-level `../run_all.sh`, 2026-11-12)
- The top-level pipeline runs `bash run_all.sh --offline` and tees its stdout to `intermediate/run_all_log.txt`.
- `run_all.sh` now also tees step 5's stdout to `intermediate/s05_stdout.txt` and the coordinate QC to
  `intermediate/domain_annotation_coord_check.txt`. Both files are tracked but were written by hand-run redirects, so a
  run from empty outputs did not recreate them. No script output changed.
- Rerun from empty outputs vs the previous state: every `.tsv`/`.json`/`.faa` output byte-identical; only the
  `run_utc` timestamp in `intermediate/s03_phobius_log.json` (and its echo in `run_all_log.txt`) differs.
