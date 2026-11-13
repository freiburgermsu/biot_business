# cazyme_gating: CAZyme and secretion gating tables, plus energy-metabolism markers

This step builds gene-level evidence tables for *P. chrysosporium* (JGI Phchr4_2, GeneCatalog 2021-04-19) and *C. churrovis* (JGI Caecom1, GeneCatalog 2017-12-13). The tables are used to gate the GPRs of the custom extracellular reactions (synthesis.md step 5) and to settle the ETC and hydrogenosome questions (synthesis.md steps 3, 10 and section 3).

Nothing was written to KBase. The repo was only read. All numbers below come from the runs in this folder (2026-11-12).

## Run

```bash
cd /tmp/claude-1000/-home-freiburger-Documents-biot-business/306f63df-eecc-5942-9b70-1601b88e91b9/scratchpad/pipeline/cazyme_gating
bash run_all.sh            # uses caches when present; network only when a cache is missing
bash run_all.sh --offline  # forbids new Phobius submissions (fails if a sequence is not cached)
```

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
| `scripts/check_domain_annotation_coords.py` | QC: DomainAnnotation feature coordinates vs the GFF (both organisms) |
| `scripts/common.py` | Paths and loaders |

## Outputs

| File | Content |
|---|---|
| `gene_families_<org>.tsv` | One row per gene with any CAZy evidence. Family sets at the strict, relaxed, JGI and merged levels; best subfamily per resolved region; JGI/HMMER agreement; suppressed cross-family hits. |
| `reaction_group_genes_<org>.tsv` | Long format, one row per gene × group × family. Evidence tier, dbCAN bitscore and coverage, Pfam support, modules (dockerin/CBM1), Phobius columns, and **`gate_pass`** (primary), `gate_pass_incl_cell_surface` and `gate_pass_any_evidence`. |
| `secretion_<org>.tsv` | Phobius result per candidate protein: SP Y/N, cleavage site, TM count and segments, `secreted`, topology, and flags for [KH]DEL, a C-terminal TM anchor and N-terminal Met. |
| `energy_markers_<org>.tsv` | One row per gene × marker. Classification, confidence, `is_positive` (False for look-alikes: NAR1, V-type, L-aspartate oxidase, the NuoG-like hydrogenase module, ambiguous/weak/partial calls, and every RQ row), domain evidence (source, coordinates, E-value, bits), JGI product name, top COG. `intermediate/energy_marker_summary.tsv` reports both `n_` (any domain match) and `n_positive_` per organism. |
| `intermediate/` | `hits_<org>.tsv` (per-domain dbCAN rows with filter flags); `jgi_vs_hmmer_family_agreement_Phchr4_2.tsv`; `group_summary.tsv`; `gpr_gene_lists_<org>.tsv` (ready-made `gene_a or gene_b` strings per group); `energy_marker_summary.tsv`; `pfam_local_<org>.tsv` and `pfam_local_hmm_versions.tsv`; JSON run summaries (`s01_summary.json`, `s02_summary.json`, `s03_phobius_log.json`); candidate FASTA files. |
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

Unique genes passing in any group: Phchr4_2 **68**, Caecom1 **151**. The GPR OR-strings are in `intermediate/gpr_gene_lists_<org>.tsv`.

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
