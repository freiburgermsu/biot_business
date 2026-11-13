# expression: P. chrysosporium expression matrix, KBase TSV, GPR scoring / E-Flux / GIMME

All paths are relative to this directory: `kbase_pipeline/expression/` in the repo (round 1 was built in a scratchpad
copy; that path is obsolete).
Python is always `~/Documents/py_venv/bin/python`. Nothing is written to KBase and no KBase job is submitted. The token is read
only inside cobrakbase, for one read-only `get_objects2` of 255060/31/1, cached in `cache/`.

```
scripts/reconstruct_expression.py   step 1+2: DESeq2 table -> per-condition matrices, lengths, KBase TSVs, QC  (~3 s)
scripts/gpr_expression.py           step 3 library. Round-2 API (use this): load_expression_matrix, score_matrix,
                                    shared_normaliser, eflux_bounds(norm='shared'), gimme, agreement_metrics.
                                    Round-1 functions kept unchanged: score_reactions, apply_eflux_bounds/run_eflux,
                                    gimme_lite, load_kbase_fbamodel
scripts/test_fixture.py             step 3 test on fixture model 255060/31/1 (+ 17 GPR / toy-model unit tests)  (~4.5 min GLPK)
scripts/fixture_egc_diagnostic.py   energy-generating-cycle diagnostics of the fixture (round 1, unchanged)
src/                                read-only downloads (NMS specs, kb_uploadmethods / FeatureValues / fba_tools source as .txt)
cache/                              cached FBAModel JSON + id map for shortened reaction IDs
out/                                all outputs (listed below)
```

Run:
```
cd scripts
~/Documents/py_venv/bin/python reconstruct_expression.py            # default: replicate weights 5:4:5:5, transcript length
~/Documents/py_venv/bin/python reconstruct_expression.py --equal-reps  # primary outputs with the brief's equal-n formula
~/Documents/py_venv/bin/python test_fixture.py [--solver glpk|gurobi] [--glc 10] [--no-fva]
```
Determinism check: run `test_fixture.py` twice and compare `out/fixture_output_hashes.csv` (sha256 of every
`out/fixture_*.csv`). `out/*.json` and `*.log` are gitignored, so every number quoted below is also in a tracked CSV.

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
comparable across conditions, and (round 2) it is what makes the **shared E-Flux normaliser** meaningful: with one
normaliser for all conditions, cap_r(c1)/cap_r(c2) = expression ratio on this matrix. (Round 1 divided each condition by
its own maximum, which made the global scaling irrelevant for E-Flux and cross-condition E-Flux comparisons meaningless;
see section 3.) Do **not** use the size-factor counts for E-Flux.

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

### 3a. Round-2 API (use this; the Pc chain should call these)
```python
import gpr_expression as gx                      # expression/scripts on sys.path
X  = gx.load_expression_matrix()                 # LINEAR TPM-like, genes x [blank, SACA, GFCA, cellulose], id-sorted
# set the model objective and medium first: objective and boundary reactions are never scored or capped
S  = gx.score_matrix(model, X)                   # log2 GPR scores, scored internal reactions x conditions
nz = gx.shared_normaliser(scores=S)              # E-Flux normaliser pooled over ALL conditions (compute once)
ref_p = ref_f = None
for cond in ["blank", "SACA", "GFCA", "cellulose"]:
    with model:                                  # bounds are restored on exit
        caps = gx.eflux_bounds(model, X, cond, norm="shared", vmax=VMAX, scores=S, normaliser=nz)
        p = gx.agreement_metrics(model, X, cond, method="pfba", caps=caps, scores=S, reference=ref_p)
        f = gx.agreement_metrics(model, X, cond, method="fva",  caps=caps, scores=S, reference=ref_f)
    ref_p, ref_f = (p, f) if cond == "blank" else (ref_p, ref_f)
    g = gx.gimme(model, X, cond, scores=S)       # shared threshold, objective >= 0.9 max, canonical fluxes
    row = gx.public(p)                           # drops fluxes / private keys for tables
```

| function | what it does | defaults and why |
|---|---|---|
| `load_expression_matrix(path=None, absent_as_zero=False)` | Reads `out/Phchr4_2_expression_tpmlike_linear.tsv` (linear, length-normalised, one global scale). | `absent_as_zero=True` adds the 445 GFF genes missing from DESeq2 as measured 0 (review minor item: min baseMean is 0.0234, so all-zero genes were most likely pre-filtered). Default False = round-1 behaviour (unmeasured). No fixture gene is affected. |
| `score_matrix(model, X, conditions=None, exclude=(), **score_kwargs)` | `score_reactions` for every column, restricted to scored internal reactions (not boundary, not objective, not `exclude`). | Same GPR rule as round 1 (OR = max, AND = min of log2(x+1); unmeasured genes skipped). |
| `shared_normaliser(model, X, stat='max', linear=True, scores=None)` | One normaliser N for all conditions, pooled over the weights of every scored internal reaction in every column; returns N and its provenance (argmax reaction and condition, or the number of pooled cells above a percentile). | `stat='max'`: classic E-Flux divides by the maximum expression value; one shared maximum keeps cross-condition ratios. `stat='p99'` (any `pNN`): robust to one outlier, caps are clipped at vmax so the pooled cells above the percentile saturate. Pool is **reaction level**, not gene level: on the fixture the gene-matrix maximum is 42,709 (a gene not in the model) against 17,588 for reactions, so a gene-level N would rescale every cap by a gene that has no reaction. N depends on which columns are in X and on the model's scored set (objective excluded). |
| `eflux_bounds(model, X, condition, norm='shared', vmax=1000, stat='max', linear=True, exclude=(), scores=None, normaliser=None)` | Caps \|v_r\| ≤ vmax · min(1, w_r/N) for every scored internal reaction; only tightens bounds, keeps direction; unscored reactions keep their bounds. Modifies the model (use `with model:`); returns the caps with `caps.attrs['normaliser']`. | `norm='shared'` (default): cap_r(c1)/cap_r(c2) = w_r(c1)/w_r(c2). `norm='condition'`: N from this condition only (round-1 behaviour; with `stat='max', linear=False` it reproduces `apply_eflux_bounds` bit-for-bit, unit test). `linear=True` (default here; **the round-1 `apply_eflux_bounds`/`run_eflux` default stays `linear=False`**): w = 2^score − 1 = the GPR value on the TPM-like scale (exact, because min/max commute with the monotone transform), i.e. E-Flux on linear expression as in Colijn et al. 2009. `linear=False` uses the log2 score as weight; caps then span only ~2.5–100 % of vmax. |
| `gimme(model, X, condition, threshold=None, threshold_scope='shared', threshold_percentile=50, obj_frac=0.9, required=True)` | Stage 0: objective ≥ 0.9 · max. Stage 1: minimise IS = Σ p_r (v_r⁺ + v_r⁻), p_r = max(0, threshold − score_r) (IS\* is unique, the fluxes are not). Stage 2: on the IS-optimal face, minimise Σ\|v\| over all reactions, so `fluxes`, `n_active`, `n_penalised_active` are canonical. `required_penalised` = penalised reactions with min \|v\| > 1e-6 on the IS-optimal face (2 LPs each; empty by definition when IS\* = 0). | Threshold default = median of the scores pooled over ALL conditions (one absolute threshold on the globally scaled matrix); `threshold_scope='condition'` = per-condition median (round-1 alternative). Face when IS\* ≤ 1e-7: every penalised reaction fixed at 0 (exact). A tolerance on IS instead (first draft, 1e-6) let the LP route 2e-6 flux through the penalised NTPase pair rxn38902/rxn38903 (p = 0.316) in GFCA, which then counted as "penalised active"; fixed. |
| `agreement_metrics(model, X, condition, method='pfba', fraction_of_optimum=1.0, threshold=None, reference=None, de_log2=1.0, caps=None)` | Agreement between expression and flux on the model **as passed** (apply E-Flux first if wanted). `pfba`: pFBA fluxes at the optimum (cobra `pfba`). `fva`: FVA ranges of the scored internal reactions, \|v\| range → blocked / required (range excludes 0) / variable. | Metrics (pFBA): Spearman(score, \|v\|) over **all** scored internal reactions (zeros included) and over active ones only (selection-biased, kept for comparison with round 1); on/off concordance at the shared median threshold; `n_at_cap` with `caps`. Metrics (FVA): class counts, Spearman(score, max\|v\|), Spearman(score, min\|v\|), share of high-expression reactions blocked and low-expression reactions required, `n_must_be_at_cap` (min\|v\| at the cap). `reference=` (result for e.g. blank, same method) adds the synthesis step-7 direction agreement: among reactions with \|Δscore\| > 1 log2, the share whose flux changes in the same direction (pFBA: sign of Δ\|v\| beyond 1e-6; FVA: only strictly separated \|v\| ranges count as a change). |
| `public(result)` | Drops `fluxes`, `fva` and private keys from a result dict. | |

**Checks that pin the fix** (all in `out/fixture_unit_tests.csv` or `fixture_test_report.json`):
* Toy model (5 reactions, 2 conditions): shared cap ratio = expression ratio (error 5.6e-17); `norm='condition'`
  reproduces `apply_eflux_bounds` caps and every bound exactly; `stat='p50'` clips at vmax; E-Flux objective = the shared
  cap of the bottleneck (0.3 and 0.7 exactly); pFBA direction agreement and FVA classes as derived by hand; GIMME gives
  IS = 0 with the low-expression isozyme off, and with the high one knocked out IS = (thr − 1)·9 = 42.05 with the
  low-expression route in `required_penalised`. 17/17 unit tests pass (8 GPR + 9 toy).
* Fixture: shared caps equal the Pc chain's `norm='global'` formula (`apply_eflux_bounds` with
  vmax · local_max / global_max) to ≤ 1.8e-15 per condition; cap ratio vs expression ratio error ≤ 4.5e-13; at vmax 100,
  linear, the E-Flux objectives (18.39 / 18.14 / 30.70 / 30.87) reproduce the round-1 reviewer's independent
  `eflux_sharedmax.py` (18.4 / 18.1 / 30.7 / 30.9).

### 3b. Round-1 functions (kept, behaviour unchanged; `extracellular_gapfill_pc/scripts/simulate.py` imports them)
* `score_reactions(cobra_model, expr_series, transform='log2p1', missing='ignore', or_rule='max', return_details=False)`.
  `expr_series` is **linear**, indexed by model gene IDs; log2(x+1) is applied inside. The rule walks the
  `cobra.core.gene.GPR` AST: AND = min, OR = max. Unmeasured genes are skipped (`missing='ignore'`, the fba_tools
  behaviour; optimistic for complexes) or set to 0 (`'zero'`). Returns NaN when no gene in the rule is measured.
  `or_rule='sum'` reproduces ModelSEEDpy `MSExpression` (which **sums** isozymes for TPM). The FSP237 rule is
  "mean log2(TPM+1)" over replicates; replicate-level data are not available, so this is log2 of the group mean (Jensen gap).
* `apply_eflux_bounds(model, scores, vmax, linear=False)` caps |v| of every scored *internal* reaction at
  `vmax·score/max(score)` with the **per-condition** maximum. Kept for backward compatibility only: do not compare its
  objectives across conditions (see 3c). `run_eflux(...)` wraps it in `with model:` and reports the objective and the
  number of reactions at their cap **from one FBA vertex** (not a valid agreement metric; use `agreement_metrics`).
* `gimme_lite(model, scores, threshold=None, threshold_percentile=50, obj_frac=0.9)`: the single-stage LP of round 1
  (IS is valid; its `n_active` / `n_penalised_active` come from one arbitrary vertex). Superseded by `gimme`.
* `load_kbase_fbamodel(ref, cache_dir, solver)` does a read-only fetch and a cobrakbase build. cobrakbase rewrites `-` as
  `__DASH__`, so some custom reaction IDs exceeded the 255/256-character Gurobi/GLPK limit (the build crashed with both
  solvers; the longest converted ID is 508 characters). The 26 IDs longer than 200 characters after conversion are renamed
  `custom_<sha1[:10]>_<cmp>` before building; the mapping is in `cache/255060_31_1.id_map.csv`. The model is then rebuilt
  with `model_from_dict(model_to_dict(m, sort=True))` (review fix: cobrakbase's reaction order is run-dependent).

### 3c. Test on fixture 255060/31/1 (`test_fixture.py`, GLPK; `out/fixture_*`) — code test only
**Model.** The cobra model has 2,835 reactions: 2,144 KBase modelreactions, bio1, 687 `EX_` exchanges and 3 `SK_` sinks.
It has 694 genes, **all 694 present in the expression matrix** (none among the 445 GFF genes absent from DESeq2). 1,209
reactions carry a GPR; **0 contain AND**, so this fixture never exercises min-over-AND. That path is covered by the 8
synthetic GPR unit tests (all pass, including `(a and b) or (c and d)`, a missing gene inside AND, and `missing='zero'`);
the 9 toy-model tests of 3a cover the round-2 API (`out/fixture_unit_tests.csv`, 17/17 pass).

**Scores** (`fixture_reaction_scores.csv`): **1,209/1,209 GPR reactions scored in each of the 4 conditions** (0 partially
measured). Score quantiles (min / Q1 / median / Q3 / max): blank 0.61/4.43/5.37/6.59/11.74,
SACA 0.49/4.49/5.39/6.54/11.67, GFCA 0.35/4.65/5.89/7.18/14.10, cellulose 0.52/4.61/5.83/7.11/13.62. Reactions with
|Δscore| > 1 log2 vs blank: SACA 15, GFCA 425, cellulose 383. `or_rule='sum'` differs from `max` for 226 reactions.
New column `cooks_outlier_genes` (review minor item): 2 reactions use a Cook's-outlier gene (gene_11470, gene_1847;
pvalue NA in DESeq2, LFC possibly driven by one sample). They are flagged, not down-weighted.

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
* Further mechanisms found by the round-1 review (second ATP-synthase cycle, ATP from H+ uptake, duplicate ammonium
  exchange pair) are listed in the review notes below.

**Every objective, flux and agreement number in this subsection is a code test on a model that fails the ATP test. None of
them is an ATP yield, a growth prediction or evidence about P. chrysosporium.** They show that the functions run, respond
to expression, and behave as derived for the toy model. (Round 1 read the per-condition-normalised E-Flux ordering as
"consistent with the DE structure"; that reading is withdrawn, see review notes.)

**Normalisers** (`fixture_eflux_normalisers.csv`, linear scale). Shared max = 17,587.7 (`tr-pi_e0`, GFCA); shared p99 =
2,146.8 (49 of 4,832 pooled cells above: blank 4, SACA 4, GFCA 21, cellulose 20). Per-condition maxima (round 1): blank
3,425.8 and SACA 3,250.2 (`r0588_c0`), GFCA 17,587.7 (`tr-pi_e0`), cellulose 12,552.0 (`rxn00781_c0`).

**E-Flux objective** (`fixture_eflux_results.csv`; ATP objective, glucose uptake 10, aerobic; 1,208 reactions capped in
every run; no-expression FBA = 1000):

| scale | vmax | normaliser | blank | SACA | GFCA | cellulose |
|---|---|---|---|---|---|---|
| linear | 10 | **shared max** | 1.84 | 1.81 | 3.07 | 3.09 |
| linear | 10 | per-condition max (round 1) | 9.44 | 9.82 | 3.07 | 4.33 |
| linear | 10 | shared p99 | 15.07 | 14.86 | 25.15 | 25.29 |
| linear | 100 | **shared max** | 18.39 | 18.14 | 30.70 | 30.87 |
| linear | 100 | per-condition max (round 1) | 94.43 | 98.16 | 30.70 | 43.25 |
| linear | 100 | shared p99 | 150.69 | 148.60 | 239.94 | 245.21 |
| linear | 1000 | **shared max** | 183.93 | 181.39 | 290.66 | 297.10 |
| linear | 1000 | per-condition max (round 1) | 921.12 | 955.74 | 290.66 | 411.17 |
| linear | 1000 | shared p99 | 1000 | 1000 | 1000 | 1000 |
| log2(x+1) | 10 | shared max | 206.46 | 207.11 | 223.94 | 223.39 |
| log2(x+1) | 10 | per-condition max | 246.74 | 249.10 | 223.94 | 231.16 |
| log2(x+1) | 100, 1000 | both | 1000 | 1000 | 1000 | 1000 |

What the table shows about the *method* (not the fungus): the per-condition maximum rescales each column by its own top
reaction, so the round-1 ordering (blank ≈ SACA > cellulose > GFCA) reverses under the shared maximum. Within one condition
the two normalisers differ only by a constant factor (e.g. blank: 94.43/18.39 = 5.13 = 17,587.7/3,425.8), so
within-condition metrics are the same for both; only cross-condition comparisons change. The objective here is the capped
throughput of the ATP-synthase/NTPase cycles (review), so it means nothing biologically. With log2 weights the caps span
only ~2.5–100 % of vmax and the objective is pinned at the 1000 bound from vmax 100 upward; p99 at vmax 1000 saturates in
the same way.

**pFBA agreement metrics** (`fixture_eflux_results.csv`; ranges over the 4 conditions; threshold for on/off = shared median
score 5.567):

| layer | n scored active | at cap | Spearman(score, \|v\|), all 1,208 | Spearman, active only | on/off concordance |
|---|---|---|---|---|---|
| no expression (FBA → pFBA) | 3 | – | 0.027–0.080 | (n = 3) | 0.43–0.57 |
| E-Flux linear, shared max, vmax 10 / 100 / 1000 | 281–312 / 281–312 / 285–295 | 110–126 | 0.094–0.170 | 0.47–0.53 | 0.50–0.59 |
| E-Flux linear, per-condition max, same vmax | 279–312 | 107–126 | 0.079–0.170 | 0.47–0.53 | 0.50–0.59 |
| E-Flux log2, shared max, vmax 10 | 255–273 | 90–94 | 0.088–0.138 | 0.11–0.15 | 0.51–0.59 |

The round-1 Spearman (0.47–0.54, linear) was the active-only value on one FBA vertex. Over all scored reactions it is
0.09–0.17; the active-only value is inflated by selection (only reactions that carry flux enter it). Without expression
pFBA uses 3 scored reactions (the ATP cycle).

**Direction-of-change agreement vs blank** (synthesis step 7; reactions with |Δscore| > 1 log2; pFBA):

| layer (linear, vmax 100) | SACA | GFCA | cellulose |
|---|---|---|---|
| no expression | 0/15 changed | 0/425 changed | 0/383 changed |
| E-Flux shared max | 1/2 changed agree | 100/131 = 0.76 | 77/101 = 0.76 |
| E-Flux per-condition max | 1/2 | 40/131 = 0.31 | 33/101 = 0.33 |

FVA version (strictly separated \|v\| ranges only; `fixture_agreement_fva.csv`): shared max GFCA 46/50 = 0.92, cellulose
38/40 = 0.95; per-condition max GFCA 10/42 = 0.24, cellulose 11/34 = 0.32. **Caveat:** under E-Flux, caps are
proportional to expression, so reactions sitting at their cap change flux in the direction of the expression change by
construction. A high share therefore shows that the constraint layer transmits expression changes; it is not independent
evidence of model quality. The per-condition normaliser breaks even this built-in agreement, which is the clearest
demonstration of the round-1 defect.

**FVA ranges** (`fixture_agreement_fva.csv`, `fixture_fva_ranges.csv`; fraction of optimum 1.0; 1,208 scored reactions;
~17–20 s per run with GLPK):

| layer | required | blocked | variable | Spearman(score, max\|v\|) | Spearman(score, min\|v\|) | high-expression blocked | low-expression required | must be at cap |
|---|---|---|---|---|---|---|---|---|
| no expression | 0 | 562 | 646 | 0.075–0.096 | – (all min\|v\| = 0) | 0.43–0.45 | 0 | – |
| E-Flux shared max, vmax 100 | 131–162 | 587–589 | 457–489 | 0.320–0.337 | 0.028–0.087 | 0.44–0.47 | 0.095–0.113 | 68–70 |

About 45 % of the reactions above the median score are blocked at the optimum: many draft reactions are dead ends for the
ATP objective. Spearman(score, max\|v\|) under E-Flux is again partly by construction (max\|v\| ≤ cap ∝ expression).

**GIMME** (`fixture_gimme_results.csv`; objective ≥ 0.9 × max; max = 1000 in every condition):
* Shared threshold 5.567 (median of the 4,832 pooled scores). Penalised reactions: blank 684, SACA 675, GFCA 515,
  cellulose 540. **IS = 0 in every condition** (raw solver values ≤ 2e-13), so no penalised reaction is required.
  Canonical stage-2 fluxes: 4 active reactions, 3 of them scored, Σ\|v\| = 2,250, objective flux 900, in every
  condition. Round 1 reported 13–164 active reactions from an arbitrary vertex.
* Per-condition median thresholds (5.373 / 5.391 / 5.886 / 5.832): IS = 0; GFCA and cellulose need 5 active reactions
  (Σ\|v\| = 2,450) because the 3-reaction NTPase cycle is penalised there.

The energy-generating cycles reach 90 % of the ATP maximum through unpenalised reactions only, so GIMME is uninformative on
this fixture. All 8 runs solved optimally in both stages.

**Determinism.** `test_fixture.py --solver glpk --glc 10` was run twice in separate processes: all 9 `out/fixture_*.csv`
files are byte-identical (`fixture_output_hashes.csv`), and `fixture_test_report.json` differs only in wall-clock timings.
Solver noise below 1e-9 is set to 0 in `fixture_fluxes.csv` and `fixture_fva_ranges.csv`; IS values with \|IS\| ≤ 1e-7 are
reported as 0 (raw value kept in the result dict as `_inconsistency_score_raw`). Results with Gurobi or HiGHS may pick a
different pFBA optimum where pFBA itself is degenerate (equal-cost parallel routes, e.g. isozymes); FVA classes do not
depend on that.

### What the pipeline should do with this
1. Run the ATP test (synthesis step 8/10) on the **new** draft before any expression integration. Expect the same
   all-reversible problem if the build route is unchanged. Blacklist `rxn38902`/`rxn38903` for both build and gapfill, and
   apply ModelSEED directionality. Expression results on a model that fails the ATP test cannot be interpreted.
2. Upload `out/Phchr4_2_expression_log2tpmlike.tsv` (`log2_level`, `1.0`, `fill_missing_values=0`, genome_ref = new
   Phchr4_2 genome) as the KBase record. Do not rely on fba_tools 2.2.1 to apply it (see caveat in section 2).
3. Do expression integration locally with the round-2 API (3a): `eflux_bounds(..., norm='shared')` (linear, shared max),
   `gimme(...)` (shared threshold), and report `agreement_metrics(method='pfba')` and `(method='fva', reference=blank)`.
   For the Pc chain (`extracellular_gapfill_pc/scripts/simulate.py`): its `run_eflux_layer(norm='global')` path
   (`_global_max_linear` plus vmax rescaling) is numerically the same as `eflux_bounds(norm='shared')` (verified to
   ≤ 1.8e-15); switch to `eflux_bounds` + `agreement_metrics(method='pfba', caps=caps)` so the reported fluxes are pFBA
   rather than one FBA vertex. Its `norm='condition'` rows must not be compared across conditions.
4. vmax is a free scale (the cap of the most-expressed reaction in the whole data set). Sweep it (e.g. 1×, 10×, 100×
   substrate uptake) and report all values; choosing vmax to reproduce a growth or yield benchmark would make the result
   "fitted", not "validated".

## Assumptions (all flagged)
* Replicate ratio blank:SACA:GFCA:cellulose = 5:4:5:5 is inferred from lfcSE, not from sample metadata. Ask the data owner for the colData;
  `--equal-reps` gives the brief's version.
* LFCs are taken as unshrunk MLEs. Additivity is consistent with this but does not prove it.
* Reconstructed values are GLM-fitted group means, not arithmetic means of normalised counts.
* The "mean log2(x+1)" of FSP237 is implemented as log2 of the group mean (no replicate-level data available).
* Gene length = sum of exon lengths of the single mRNA (no effective-length correction for fragment size). The authors'
  TPM filter is best reproduced by this choice.
* 445 GFF genes are not in the DESeq2 table and are treated as unmeasured (left out of the TSV, not set to 0). No fixture
  gene is affected. `load_expression_matrix(absent_as_zero=True)` sets them to 0 for local scoring (round 2, off by
  default).
* The DESeq2 object held exactly these 4 groups (19 samples at 5:4:5:5). Extra samples in the dds would bias every
  reconstructed level through baseMean (not the ratios) and would not be detectable from lfcSE (round-1 review).
* E-Flux (round 2): one shared normaliser per expression matrix and model; vmax is a free scale and is swept, not fitted.
  Expression-flux agreement is computed on pFBA fluxes (min Σ|v| among optimal solutions) or FVA ranges at the optimum,
  never on a single FBA vertex.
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
| `fixture_unit_tests.csv` | 17 unit tests (8 GPR, 9 toy-model tests of the round-2 API), expected vs got |
| `fixture_reaction_scores.csv` | per-reaction log2 scores × 4 conditions, GPR gene counts, `cooks_outlier_genes` |
| `fixture_eflux_normalisers.csv` | shared and per-condition normalisers (max, p99; linear and log2) with provenance |
| `fixture_eflux_results.csv` | E-Flux sweep (norm × stat × scale × vmax × condition): objective, pFBA agreement metrics, direction agreement vs blank (schema changed in round 2) |
| `fixture_agreement_fva.csv`, `fixture_fva_ranges.csv` | FVA agreement metrics (no expression / shared / per-condition, vmax 100) and the per-reaction ranges and classes |
| `fixture_gimme_results.csv` | two-stage GIMME, shared and per-condition thresholds |
| `fixture_fluxes.csv` | pFBA fluxes (no expression; E-Flux shared vmax 100 linear) and GIMME stage-2 fluxes |
| `fixture_output_hashes.csv` | sha256 of every `fixture_*.csv` (determinism check) |
| `fixture_test_report.json`, `fixture_egc_diagnostic.json`, `fixture_test_run.log` | full report and diagnostics (gitignored) |


---------------------------------------------------------------------------------------------------------------------------

## Review notes (independent reviewer, 2026-11-12)
* Reproduced: `reconstruct_expression.py` outputs are byte-identical on re-run; fixture reaction scores and all E-Flux /
  GIMME objective values reproduce exactly.
* **Fixed:** cobrakbase returned reactions in a run-dependent order, so the degenerate FBA vertex changed between runs:
  n_at_cap, n_active, the Spearman values and GIMME n_active were not reproducible. `load_kbase_fbamodel` now rebuilds the
  model with id-sorted components (`cobra.io.model_to_dict(sort=True)`). Bounds, GPRs, stoichiometry and objective were
  checked identical. Two consecutive runs now give byte-identical `fixture_*.csv`. The `out/fixture_*` files are from the
  deterministic run, so the Spearman ranges in the (round-1, since removed) table were superseded: linear 0.47–0.54, log2 0.08–0.28. Spearman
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

---------------------------------------------------------------------------------------------------------------------------

## Round-2 changes (2026-11-12): response to the round-1 review
Every change below is in `scripts/gpr_expression.py`, `scripts/test_fixture.py` or this README. The round-1 functions
(`score_reactions`, `apply_eflux_bounds`, `run_eflux`, `gimme_lite`, `internal_scored`, `load_kbase_fbamodel`) keep their
signatures and results, because `extracellular_gapfill_pc/scripts/simulate.py` imports them; `apply_eflux_bounds` only
moved its bound-tightening loop into the shared helper `_apply_caps` (same arithmetic; the toy test checks every bound).

1. **Shared E-Flux normaliser, now the default** (review major item 1). New `shared_normaliser` and
   `eflux_bounds(model, X, condition, norm='shared')`: N = max (or `p99`) over the scored internal reactions of ALL
   conditions of the globally scaled matrix, so cap ratios between conditions equal expression ratios.
   `norm='condition'` keeps the round-1 behaviour as an option. Reason: dividing each condition by its own maximum undoes
   the global scaling; the round-1 condition ordering came from which reaction happened to be the top one per condition
   (`r0588_c0` 3,426 in blank vs `tr-pi_e0` 17,588 in GFCA). Evidence the fix is the intended one: the fixture objectives
   at vmax 100 (18.39 / 18.14 / 30.70 / 30.87) match the reviewer's independent script, and the caps equal the Pc chain's
   `norm='global'` formula to ≤ 1.8e-15. The pool is reaction level, not gene level (the gene-matrix maximum, 42,709,
   belongs to a gene without a reaction). The new API defaults to `linear=True` (E-Flux on the TPM-like scale, as in
   Colijn et al. 2009, and as recommended in round 1); the round-1 functions keep `linear=False`.
2. **Agreement metrics from pFBA fluxes and FVA ranges** (review major item 2). New
   `agreement_metrics(model, X, condition, method='pfba'|'fva', reference=...)`. Reason: a degenerate LP has many optimal
   vertices, so Spearman / n_active / n_at_cap from `model.optimize()` depend on column order and solver path. pFBA picks
   the minimum-total-flux optimum; FVA describes the whole optimal face (required / blocked / variable). Spearman is now
   also reported over all scored reactions; the active-only value (round-1 metric) is selection-biased (0.47–0.53 vs
   0.09–0.17 over all on the fixture). The direction-of-change agreement asked for in synthesis step 7 is added via
   `reference=`, with the caveat that E-Flux builds part of it in.
3. **GIMME made canonical** (same review item: GIMME n_active came from one vertex). New `gimme(...)`: shared threshold by
   default (median of the pooled scores; per-condition kept as `threshold_scope='condition'`), stage 2 minimises Σ|v| on
   the IS-optimal face, and `required_penalised` lists penalised reactions that must carry flux (FVA on that face). A first
   draft that used IS ≤ IS* + 1e-6 as the face let 2e-6 flux through the penalised NTPase pair (p = 0.316) in GFCA; when
   IS* ≤ 1e-7 the penalised reactions are now fixed at 0 instead (exact).
4. **Biological interpretation of fixture E-Flux removed** (review major item 1, second half). Deleted from section 3: the
   sentence "On the linear scale the ordering is blank ≈ SACA > cellulose > GFCA, consistent with the DE structure" and
   the recommendation that leaned on it; the E-Flux table now shows shared and per-condition normalisers side by side and
   section 3c states that no fixture number is biology. The fixture fails the ATP test, so its E-Flux objective is the
   capped throughput of energy-generating cycles.
5. Minor review items handled because they were cheap and inside this component: `load_expression_matrix(absent_as_zero=)`
   flag for the 445 GFF genes missing from DESeq2 (default off, round-1 behaviour); `cooks_outlier_genes` column in
   `fixture_reaction_scores.csv` (2 fixture reactions); "dds contains exactly these 4 groups" added to Assumptions; README
   path fixed (it pointed at the round-1 scratchpad copy).
6. **Determinism re-checked**: two separate runs of `test_fixture.py --solver glpk` give byte-identical `out/fixture_*.csv`
   (hashes in `fixture_output_hashes.csv`); the JSON report differs only in timings.

Not addressed in round 2 (open): the log2_level rationale in section 2 still cites the dead `normalization` branch of
`process_expression_data` and omits the `fit flux vector` side effect; `--equal-reps` / `--length cds` still overwrite the
primary TSV file names; nothing here repairs the fixture's ATP problem (that belongs to `atp_harness`).
