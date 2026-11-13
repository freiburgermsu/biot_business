# expression: P. chrysosporium expression matrix, KBase TSV, GPR scoring / E-Flux / GIMME-lite

All paths are relative to this directory:
`/tmp/claude-1000/-home-freiburger-Documents-biot-business/306f63df-eecc-5942-9b70-1601b88e91b9/scratchpad/pipeline/expression/`.
Python is always `~/Documents/py_venv/bin/python`. Nothing is written to KBase and no KBase job is submitted. The token is read
only inside cobrakbase, for one read-only `get_objects2` of 255060/31/1, cached in `cache/`.

```
scripts/reconstruct_expression.py   step 1+2: DESeq2 table -> per-condition matrices, lengths, KBase TSVs, QC  (~3 s)
scripts/gpr_expression.py           step 3 library: score_reactions, apply_eflux_bounds/run_eflux, gimme_lite, load_kbase_fbamodel
scripts/test_fixture.py             step 3 test on fixture model 255060/31/1 (+ synthetic GPR unit tests)
src/                                read-only downloads (NMS specs, kb_uploadmethods / FeatureValues / fba_tools source as .txt)
cache/                              cached FBAModel JSON + id map for shortened reaction IDs
out/                                all outputs (listed below)
```

Run:
```
cd scripts
~/Documents/py_venv/bin/python reconstruct_expression.py            # default: replicate weights 5:4:5:5, transcript length
~/Documents/py_venv/bin/python reconstruct_expression.py --equal-reps  # primary outputs with the brief's equal-n formula
~/Documents/py_venv/bin/python test_fixture.py [--solver glpk|gurobi] [--glc 10]
```

---------------------------------------------------------------------------------------------------------------------------

## 1. Reconstructing per-condition expression from `Pc_DESeq_jgi_08272025.csv`

### Data facts (measured in `out/reconstruction_report.json`)
* 11,811 genes, all `gene_N` (they match GFF `ID=gene_N`; 0 DESeq genes missing from the GFF). baseMean is identical across
  the 6 contrasts (max diff 0), so this is a single DESeq2 fit.
* **No NA log2FoldChange anywhere.** NAs are only in pvalue/padj, for the same 20 rows. These are Cook's-distance outliers:
  their LFCs are valid, and they are flagged in `expression_qc.csv` (`cooks_outlier_pvalue_NA`). There are no
  independent-filtering NAs: padj = 1 rather than NA for 11,425 rows in SACA_v_blank.
* **LFC additivity is exact except for 156 rows.** For 11,655 rows, cross contrast = difference of the vs-blank LFCs, with
  max error 1.8e-15. The 156 non-additive rows (max error 1.068 log2) all carry a **zero-LFC sentinel**:
  `log2FoldChange == 0 & stat == 0 & pvalue == 1` (verified for every one of the 324 zero-LFC cells; no other cell has stat 0).
  The pattern is consistent with DESeq2's handling of contrasts where both groups have all-zero counts (which internal code
  path writes it was not checked from source; note lfcSE is *not* reset, e.g. 4.435). It is the real "missing LFC" case in this table. These rows are very low-count: baseMean median 0.17, 90th percentile 0.65, max 26.3.
* **Replicates are not equal.** In a one-factor design the group estimates are independent, so Var(LFC X_v_Y) = v_X + v_Y. A
  4-variance model reproduces all 6 lfcSE per gene with relative error ≤ 1.4e-6. At high counts, v_g → α·log2(e)²/n_g. For
  6,240 genes with baseMean > 1000, the median v_g/v_blank is SACA 1.2504 (IQR 1.2500–1.2512), GFCA 1.0028 and cellulose 1.0039.
  That gives **n_SACA : n_other = 0.80, i.e. 4 : 5** (or 8 : 10). An independent check: the sentinel lfcSE values
  (4.435 for SACA contrasts, 4.181 for others) satisfy 4.435²/4.181² = 1.125 = (1/4+1/5)/(1/5+1/5).

### Formula used
q_g is the DESeq2 fitted group mean on the size-factor-normalised count scale, l_g = `g_v_blank_log2FoldChange`
(l_blank = 0), and n_g is the replicate count of group g.
```
baseMean = Σ_g n_g q_g / N                         (N = Σ n_g)
q_blank  = N·baseMean / Σ_g n_g·2^l_g,     q_g = q_blank·2^l_g
```
With equal n this is exactly the brief's `4*baseMean/(1+2^lS+2^lG+2^lC)`. **Default weights are blank 5, SACA 4, GFCA 5,
cellulose 5** (only the ratios matter). Both variants are always written (`*_reps5455*`, `*_equalreps*`).
`--equal-reps` makes the brief's version the primary output.
Sensitivity between the two: median relative difference 1.1%, max 18.75%. The max is for genes expressed only in SACA,
where the weights give 19/4 vs 4/1. Max |log2 difference| among genes with baseMean > 10 is 0.229.

Sentinel rows (156): every group in a flagged contrast is set to 0. baseMean is put on the remaining group(s) using their
direct pairwise LFC (those LFCs are not sentinels). Counts by pattern: zero GFCA+cellulose 46, zero SACA+GFCA+cellulose 45,
zero blank+GFCA+cellulose 18, zero blank+SACA+GFCA 16, plus 31 others (see `expression_qc.csv`, column `method`). For these
rows the LFCs *between a zero and a non-zero group* (e.g. GFCA_v_blank = 1.51 when blank is all-zero, lfcSE 4.4) are fitting
artefacts. They cannot be reproduced and are deliberately not used.

### Validation (reps 5:4:5:5; equal-n gives the same maxima)
| contrast | max abs error, 11,655 regular rows | sentinel pairs reconstructed as both-zero |
|---|---|---|
| SACA_v_blank / GFCA_v_blank / cellulose_v_blank | 4.4e-16 | 23/23, 36/36, 30/30 |
| cellulose_v_SACA / GFCA_v_SACA / GFCA_v_cellulose | 1.8e-15 | 56/56, 70/70, 109/109 |

On sentinel rows, contrasts between two non-zero groups are reproduced to ≤ 2.2e-16. The baseMean identity is reproduced to
a relative error of 4.9e-16.

**What this validation does and does not show.** It proves internal consistency: one fit, additive LFCs, correct sentinel
handling. It **cannot** discriminate replicate weightings, because both weightings reproduce every contrast exactly (ratios
do not depend on n). It also does not prove the LFCs are unshrunken: betaPrior contrasts are additive too. "Unshrunken" stays
an inherited assumption. The reconstructed values are **GLM-fitted group means** (ratios from the NB GLM, level from
baseMean), not literal arithmetic means of normalised counts. The two agree only approximately, because with unequal size
factors the NB MLE is not the mean of K/s. Groups whose counts are all zero but that share no all-zero contrast partner
cannot be detected; their tiny fitted value is kept. The lfcSE plateau at v ≈ 8.74 also marks *low* (not zero) counts,
because of DESeq2's minmu = 0.5 floor, so it is not used as a zero detector.

Other external checks: the medians of log2(TPM-like+1) are 4.26 / 4.29 / 4.26 / 4.26 (blank/SACA/GFCA/cellulose). The
log2 correlations are SACA~blank 0.990 and GFCA~cellulose 0.966, against 0.87–0.89 for the other pairs. Genes with
|Δlog2| > 1 vs blank number 171 (SACA), 3,100 (GFCA) and 2,607 (cellulose). This matches "SACA ≈ blank, GFCA ≈ cellulose".

### Gene lengths and the TPM-like matrices
`gene_lengths_Phchr4_2.csv` comes from the GFF3. There is exactly 1 mRNA per gene (12,256/12,256).
`transcript_len_exon_sum` is the sum of exon lengths (median 1,383 bp; range 150–15,205), and `cds_len` is the sum of CDS
lengths (median 1,122). 445 GFF genes are absent from the DESeq2 table (`gff_genes_absent_from_deseq.csv`; probably
pre-filtered as not expressed, but the filter is unknown).

* `lengthnorm_global_*` (**primary**): rpk = q/(L/1000), then × one global constant K so the mean column sum is 1e6
  (K = 0.02589). This keeps DESeq2's cross-condition ratios (median-of-ratios normalisation, robust to the few hugely
  induced CAZymes) and puts values on a TPM scale, so the "+1" in log2(x+1) is about 1 TPM. Column sums: blank 0.716e6,
  SACA 0.736e6, GFCA 1.222e6, cellulose 1.327e6.
* `tpm_percolumn_*`: classic per-sample TPM (each column sums to 1e6). Compared with the global version it rescales the
  columns by 1.397 / 1.359 / 0.818 / 0.754. It reintroduces the composition effect DESeq2 removed: in cellulose every
  non-CAZyme gene looks about 25% lower.
* `normcounts_*`: size-factor-normalised counts with no length normalisation.

External check against the authors' `TPM_filtered_DESeq_cazyme_anno_08272025.csv` (10,870 of 11,811 genes kept): a single
threshold on max-over-conditions value misclassifies 73 genes (0.62%) with per-column TPM on transcript length, 111 with
CDS length, 126 with global-scaled transcript, 244 with normcounts and 263 with baseMean. So the authors' TPM was standard
per-sample TPM on transcript (exon) length, with an effective cut-off of about 1.7 TPM on these group means. This supports
transcript length as the length to use. It does not decide which scaling suits E-Flux.

### Which matrix for E-Flux (and why)
Use the **length-normalised, globally scaled TPM-like matrix**: `Phchr4_2_expression_log2tpmlike.tsv` (log2(x+1)), or its
linear twin `lengthnorm_global_reps5455_transcript.csv`. E-Flux (score/max), the GPR min-over-AND, and percentile
thresholds all compare *different genes within one condition*. Raw or size-factor counts are biased towards long genes in
that comparison (transcript length spans 100×), so length normalisation is required. Comparing *one gene across
conditions* would not need it. The global scaling (instead of per-column TPM) keeps a fixed absolute threshold (GIMME)
comparable across conditions; for score/max within one condition the two differ only by a constant. Do **not** use the
size-factor counts for E-Flux.

---------------------------------------------------------------------------------------------------------------------------

## 2. KBase import format: `kb_uploadmethods/import_tsv_as_expression_matrix_from_staging`

Sources read (copies in `src/`):
* NMS `get_method_spec` and `get_method_full_info`, release and beta: identical parameters, v1.0.57, git
  5b9346463df88a422ff5d4f4cba421679f63c73f.
* `lib/kb_uploadmethods/Utils/ImportExpressionMatrixUtil.py` at that commit: a thin wrapper around
  `KBaseFeatureValues.tsv_file_to_matrix`.
* kbaseapps/FeatureValues (catalog release 0.0.22, git 6cdc509): `KBaseFeatureValuesImpl.tsvFileToMatrix`,
  `transform/ExpressionUploader.parseSimpleFormat`, `MatrixUtil`, and the `KBaseFeatureValues.spec` type
  `ExpressionMatrix`.

Exact format accepted (the "Simple" format):
* Plain text, split on TAB, one header line, then one row per feature. **The first header cell is ignored**; the brief and
  the app help say to use `gene-id`. The remaining header cells become `col_ids`, and `expression_condition` in fba_tools must
  match one of them exactly (Perl `eq`).
* Every data row must have exactly 1 + n_columns cells (one trailing empty cell is tolerated), or the import fails.
  Surrounding double quotes are stripped. Values are read with Java `Double.parseDouble`, so scientific notation is OK.
* Missing value = empty, `NA`, `NULL` or `-`, stored as null. `fill_missing_values=1` replaces **every** null with the
  global mean of the whole matrix (`MatrixUtil.fillMissingValues`).
* `genome_ref` (optional): row IDs are matched to Genome `feature.id`, and then to `feature.aliases`. **Unmatched rows are
  silently left out of `feature_mapping` (no error).**
* `data_type` and `data_scale` are only **stored** as `ExpressionMatrix.type` and `.scale` (ws metadata). No value is
  transformed. Defaults are `unknown` and `"1.0"`.
* The app is in NMS category **"inactive"** (release and beta), so it may not show in the Narrative app panel. The method
  still exists, with the same spec in both tags.

Files written (rows = the 11,811 DESeq2 `gene_N`; columns `blank SACA GFCA cellulose`; no missing values; no row is constant
across conditions; each file was re-parsed by a Python port of `parseSimpleFormat`, see `kbase_tsv_selfcheck` in the report):

| file | values | recommended params |
|---|---|---|
| **`out/Phchr4_2_expression_log2tpmlike.tsv`** (primary) | log2(TPM-like + 1), global scaling, transcript length, reps 5:4:5:5; range 0–15.38 | `data_type=log2_level`, `data_scale=1.0`, `fill_missing_values=0`, `genome_ref=<new Phchr4_2 genome>` |
| `out/Phchr4_2_expression_tpmlike_linear.tsv` | the same values, linear (max 42,709) | `data_type=untransformed`, `data_scale=1.0`, `fill_missing_values=0` |
| `out/Phchr4_2_expression_normcounts_linear.tsv` | size-factor-normalised counts, no length normalisation | `untransformed`, `1.0`; not for E-Flux |

Why `log2_level` for the primary: the only scale-sensitive consumer in fba_tools 2.2.1 is
`FBA.pm::process_expression_data` (when `normalization` = "none"). It caps values ≥ mean + 2 SD at 1 and divides the rest by
the highest value below the cap. On linear TPM, the heavy right tail would squash almost every gene towards 0; on log2 it
behaves. The "ON/OFF" percentile threshold described in the app help is rank-based, so the log transform does not change
it. `data_scale="1.0"` because no constant rescaling was applied. `fill_missing_values=0` because there is nothing to fill,
and the importer's fill would use the global mean, which is a poor default.

**fba_tools caveat (static reading, not run).** In fba_tools release 2.2.1 (git b083384; files in
`src/fba_tools_b083384/`, byte-identical to the research copy), `functions.pm::util_build_fba` calls
`$fbaobj->process_expression_data({object => matrix, condition => ...})`. But `FBA.pm::process_expression_data` is
`my ($self) = @_` and reads `$self->{_expsample}`. That field is set only by `PrepareForGapfilling(expsample => ...)`, and
no call site in functions.pm passes `expsample`. So in this release an expression matrix very likely produces **no reaction
expression scores** in run_flux_balance_analysis (and none in gapfilling via functions.pm). If the run report shows no
expression effect, this is why. The in-repo GPR scoring and E-Flux/GIMME below are the reliable route. The rule fba_tools
*would* apply is max over proteins, min over subunits, max over features within a subunit; subunits without features are
skipped. That is the same rule as `score_reactions` with `missing='ignore'`.

---------------------------------------------------------------------------------------------------------------------------

## 3. `scripts/gpr_expression.py`

* `score_reactions(cobra_model, expr_series, transform='log2p1', missing='ignore', or_rule='max', return_details=False)`.
  `expr_series` is **linear**, indexed by model gene IDs; log2(x+1) is applied inside. The rule walks the
  `cobra.core.gene.GPR` AST: AND = min, OR = max. Unmeasured genes are skipped (`missing='ignore'`, the fba_tools
  behaviour; optimistic for complexes) or set to 0 (`'zero'`). Returns NaN when no gene in the rule is measured.
  `or_rule='sum'` reproduces ModelSEEDpy `MSExpression` (which **sums** isozymes for TPM). The FSP237 rule is
  "mean log2(TPM+1)" over replicates; replicate-level data are not available, so this is log2 of the group mean (Jensen gap).
* `apply_eflux_bounds(model, scores, vmax, linear=False)` caps |v| of every scored *internal* reaction at
  `vmax·score/max(score)`. It only tightens existing bounds and keeps direction. Boundary and objective reactions and
  unscored reactions keep their bounds. `linear=True` scales on 2^score − 1 (classic E-Flux on TPM).
  `run_eflux(...)` wraps it in `with model:` and reports objective, number of reactions at their cap, and active reactions.
* `gimme_lite(model, scores, threshold=None, threshold_percentile=50, obj_frac=0.9)` adds the constraint
  objective ≥ 0.9·max, then minimises Σ p_r(v_r⁺ + v_r⁻) with p_r = max(0, threshold − score_r) (forward and reverse
  variables, pFBA style). Returns the inconsistency score and the number of penalised reactions carrying flux.
* `load_kbase_fbamodel(ref, cache_dir, solver)` does a read-only fetch and a cobrakbase build. cobrakbase rewrites `-` as
  `__DASH__`, so some custom reaction IDs exceeded the 255/256-character Gurobi/GLPK limit (the build crashed with both
  solvers; the longest converted ID is 508 characters). The 26 IDs longer than 200 characters after conversion are renamed `custom_<sha1[:10]>_<cmp>` before building; the mapping is in `cache/255060_31_1.id_map.csv`.

### Test on fixture 255060/31/1 (`test_fixture.py`, GLPK; `out/fixture_*`)
**Model.** The cobra model has 2,835 reactions: 2,144 KBase modelreactions, bio1, 687 `EX_` exchanges and 3 `SK_` sinks.
It has 694 genes, **all 694 present in the expression matrix** (none among the 445 GFF genes absent from DESeq2). 1,209
reactions carry a GPR; **0 contain AND**, so this fixture never exercises min-over-AND. That path is covered by 8 synthetic
GPR unit tests in the same script (all pass, including `(a and b) or (c and d)`, a missing gene inside AND, and
`missing='zero'`).

**Scores** (`fixture_reaction_scores.csv`): **1,209/1,209 GPR reactions scored in each of the 4 conditions** (0 partially
measured; `missing='zero'` gives identical scores). Score quantiles (min / Q1 / median / Q3 / max): blank 0.61/4.43/5.37/6.59/11.74,
SACA 0.49/4.49/5.39/6.54/11.67, GFCA 0.35/4.65/5.89/7.18/14.10, cellulose 0.52/4.61/5.83/7.11/13.62. Reactions with
|Δscore| > 1 log2 vs blank: SACA 15, GFCA 425, cellulose 383. `or_rule='sum'` differs from `max` for 226 reactions.

**Objective.** The draft cannot make biomass: **bio1 = 0** on glucose-minimal medium and also with all 687 exchanges open.
The test therefore uses ATP hydrolysis **`rxn00062_c0`** (present; set to [0, 1000]). **That objective is not meaningful on
this draft either.** ATP flux reaches the 1000 bound with glucose 1 aerobic, glucose 1 anaerobic, no carbon, and **with every
boundary reaction closed in both directions** (`fixture_egc_diagnostic.json`). With ll-COBRA loopless constraints (Gurobi
MILP, `fixture_egc_diagnostic.py --loopless`) it is still 1000 in all three media. Causes found:
* **All 2,144 reactions are reversible** (2,036 `=`, 108 `<=>`; maxforflux = maxrevflux = 1e6). Among them are 225
  reactions that ModelSEED marks `>` and 34 marked `<`.
* The smallest internal cycle is `rxn01353_c0` (ATP + dGDP ⇌ ADP + dGTP) + `rxn38902_c0` + `rxn38903_c0`. The last two are
  ModelSEED "NTPase" entries (Secondary Database, status OK, not obsolete; DB directions `<` and `>`) that swap adenine and
  deoxyguanine nucleotides. Because dG and A nucleosides are isomers (C10H13N5O4), **formula-based mass-balance checks do not
  flag them.**
* 264 of the 1,355 formula-checkable reactions are element-imbalanced (225 in H only); 789 reactions contain a metabolite
  without a formula or with an R group.
* Interactive probe (not saved as a script): applying ModelSEED `reversibility` plus the `L2R`/`R2L` tokens of custom IDs,
  then greedily blocking 15 cycle reactions, still left ATP = 1000 with no inputs.

So the objective values below show only that the code runs and responds to expression. **They are not ATP yields.**

**E-Flux** (`fixture_eflux_results.csv`; glucose uptake 10, aerobic; plain FBA = 1000):

| vmax (×glc) | score scale | blank | SACA | GFCA | cellulose | reactions at cap | Spearman(score, \|v\|), active |
|---|---|---|---|---|---|---|---|
| 10 (1×) | log2(x+1) | 246.7 | 249.1 | 223.9 | 231.2 | 104–109 | 0.21–0.24 |
| 100 (10×) | log2(x+1) | **1000** | **1000** | **1000** | **1000** | 105–108 | 0.25–0.36 |
| 1000 (100×) | log2(x+1) | 1000 | 1000 | 1000 | 1000 | 108–114 | 0.18–0.32 |
| 10 (1×) | linear (2^s − 1) | 9.44 | 9.82 | 3.07 | 4.33 | 129–147 | 0.47–0.53 |
| 100 (10×) | linear | 94.4 | 98.2 | 30.7 | 43.3 | 146–155 | 0.45–0.52 |
| 1000 (100×) | linear | 921.1 | 955.7 | 290.7 | 411.2 | 144–153 | 0.55–0.63 |

1,208 reactions are capped in every run (the 1,209 scored minus the objective); none is capped at 0. With the log2 score
(as specified) the caps span only 0.35/14.1 ≈ 2.5% to 100% of vmax. From vmax = 10× glucose upward the objective is pinned at
the 1000 bound in every condition, which looks like success but discriminates nothing. **Recommendation:** for E-Flux bounds
use `linear=True` (the GPR min/max is taken on log2 scores and back-transformed). Keep log2 scores for ranking and for GIMME
thresholds. On the linear scale the ordering is blank ≈ SACA > cellulose > GFCA, consistent with the DE structure.

**GIMME-lite** (`fixture_gimme_results.csv`; objective ≥ 0.9 × max; max = 1000 in every condition):
* Shared absolute threshold = 5.567 (median of pooled internal scores). Penalised reactions: blank 684, SACA 675, GFCA 515,
  cellulose 540. **Inconsistency score 0 (≤ 2e-12) in every condition**, with 0 penalised reactions active and 13–164 active
  reactions.
* Per-condition 50th-percentile thresholds (5.37 / 5.39 / 5.89 / 5.83) give the same picture.

The cycles let the model reach 90% of the ATP maximum through unpenalised reactions only, so GIMME is uninformative on this
fixture. The LP formulation itself solved optimally in all 8 runs.

### What the pipeline should do with this
1. Run the ATP test (synthesis step 8/10) on the **new** draft before any expression integration. Expect the same
   all-reversible problem if the build route is unchanged. Blacklist `rxn38902`/`rxn38903` for both build and gapfill, and
   apply ModelSEED directionality.
2. Upload `out/Phchr4_2_expression_log2tpmlike.tsv` (`log2_level`, `1.0`, `fill_missing_values=0`, genome_ref = new
   Phchr4_2 genome) as the KBase record. Do not rely on fba_tools 2.2.1 to apply it (see caveat in section 2).
3. Do expression integration locally: `score_reactions` + `run_eflux(..., linear=True, vmax≈10×substrate uptake)` +
   `gimme_lite`, on the repaired model.

## Assumptions (all flagged)
* Replicate ratio blank:SACA:GFCA:cellulose = 5:4:5:5 is inferred from lfcSE, not from sample metadata. Ask the data owner for the colData;
  `--equal-reps` gives the brief's version.
* LFCs are taken as unshrunk MLEs. Additivity is consistent with this but does not prove it.
* Reconstructed values are GLM-fitted group means, not arithmetic means of normalised counts.
* The "mean log2(x+1)" of FSP237 is implemented as log2 of the group mean (no replicate-level data available).
* Gene length = sum of exon lengths of the single mRNA (no effective-length correction for fragment size). The authors'
  TPM filter is best reproduced by this choice.
* 445 GFF genes are not in the DESeq2 table and are treated as unmeasured (left out of the TSV, not set to 0). No fixture
  gene is affected.
* Feature IDs `gene_N` are assumed identical in the new KBase genome. Confirm after import: the importer drops unmatched rows
  from `feature_mapping` without an error.

## Output files (`out/`)
| file | content |
|---|---|
| `Phchr4_2_expression_log2tpmlike.tsv` | **KBase upload (primary)**: log2(TPM-like+1), 11,811 × 4 |
| `Phchr4_2_expression_tpmlike_linear.tsv`, `Phchr4_2_expression_normcounts_linear.tsv` | alternative KBase TSVs |
| `normcounts_{reps5455,equalreps}.csv` | reconstructed fitted group means (normalised-count scale) |
| `lengthnorm_global_{reps5455,equalreps}_{transcript,cds}.csv` | length-normalised, single global scale (E-Flux input, linear) |
| `tpm_percolumn_{...}.csv` | classic per-column TPM |
| `gene_lengths_Phchr4_2.csv`, `gff_genes_absent_from_deseq.csv` | GFF-derived lengths and IDs; 445 unmeasured genes |
| `expression_qc.csv` | per-gene method (closed form or sentinel pattern), Cook's flag, lengths, values |
| `reconstruction_report.json` | every number quoted in sections 1–2 |
| `fixture_reaction_scores.csv`, `fixture_eflux_results.csv`, `fixture_gimme_results.csv`, `fixture_fluxes.csv`, `fixture_test_report.json`, `fixture_egc_diagnostic.json` | step 3 test outputs |


---------------------------------------------------------------------------------------------------------------------------

## Review notes (independent reviewer, 2026-11-12)
* Reproduced: `reconstruct_expression.py` outputs are byte-identical on re-run; fixture reaction scores and all E-Flux /
  GIMME objective values reproduce exactly.
* **Fixed:** cobrakbase returned reactions in a run-dependent order, so the degenerate FBA vertex changed between runs:
  n_at_cap, n_active, the Spearman values and GIMME n_active were not reproducible. `load_kbase_fbamodel` now rebuilds the
  model with id-sorted components (`cobra.io.model_to_dict(sort=True)`). Bounds, GPRs, stoichiometry and objective were
  checked identical. Two consecutive runs now give byte-identical `fixture_*.csv`. The `out/fixture_*` files are from the
  deterministic run, so the Spearman ranges in the table above are superseded: linear 0.47–0.54, log2 0.08–0.28. Spearman
  computed on one arbitrary optimal vertex is still not a valid agreement metric; use pFBA or FVA ranges.
* **E-Flux ordering is a normalisation artefact.** `apply_eflux_bounds` divides by the maximum score per condition. The
  top-scored reaction is r0588_c0 in blank (3,426 TPM-like) but `tr-pi_e0` in GFCA (17,588) and rxn00781_c0 in
  cellulose (12,552). With one shared maximum the order reverses (vmax 100, linear): blank 18.4, SACA 18.1, GFCA 30.7,
  cellulose 30.9. The objective here is the capped throughput of the ATP-synthase variants (ATPS_c0, ATPS3m_m0,
  ATPSYN-RXN R2L) and the NTPase cycle. It is not biology.
* Fixture energetics:
  * In the ModelSEED DB, rxn38902 has direction `<`, which is the direction the 3-cycle uses. Applying DB directions
    therefore blocks only rxn38903.
  * With rxn38902 and rxn38903 blocked and every boundary closed, a second internal cycle remains: ATPS_c0 plus
    ATPSYN-RXN R2L (different H+/ATP).
  * Loopless with no carbon gives ATP 1000 from H+ uptake alone.
  * Loopless with EX_H+ closed gives ATP 1000 through a duplicate ammonium pair, EX_cpd00013_e0 uptake vs
    EX_AMMONIUM[CCO-EXTRACELLULAR]_e0 secretion. The cause is duplicate ModelSEED/MetaCyc metabolites with secretion
    left open.
  * Of 9,209 compounds in the fixture JSON, 9,196 have charge 1, so charge-balance checks are meaningless.
