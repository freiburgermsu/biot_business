# Track B v2: the CFCMM propagation rule, as the KBase app runs it

This file records how KBase's **Build Fungal Model** app (`kb_fungalmodeling`, beta tag `b8d56ce`, Custom-template branch) turns the CFCMM template into a model for a new genome. It is the specification that the Track B v2 emulator on poplar has to reproduce. Every rule below comes from source code or from a file on disk, and the source is cited. Nothing was submitted to KBase or written to it, and nothing under Janaka Edirisinghe's directories was modified.

Recon date: 2026-11-12. Poplar work directory: `/scratch/afreiburger/biot_poplar/`.

---

## 0. Which objects are on disk (verified)

| KBase object | On-disk file (poplar, read-only) | Evidence |
|---|---|---|
| **CG 169876/257/2** `ConsolidatedFungalGenome_expanded_v1` | `/scratch/fliu/hub_home/janakae/claude_projects/core-model-project/data/kbase/new_CG.json` (169,728,770 B, sha256 `d84eb1f1…54f3`) | 54,693 features (54,602 with protein, 9,905 `CFX*` HOG-ortholog features). These counts match `deliverables/save_result.json` (`cg_ref 169876/257/2`, `cg_feature_count 54693`), `deliverables/app_compat.json` (`cg_total_features 54693`, `cg_cfx_features 9905`) and `site/data/summary.json` (`canonical.cg = 169876/257/2`). The guard proteome `complexI_fix/data/guard/cg_proteome.faa` has the same 54,602 ids and identical sequences. |
| CG 169876/257/1 (superseded) | `baseline_1e3_snapshot/kbase/new_CG.json` | 58,883 features and 14,095 CFX features, matching `reports/save_report.json` and `docs/01_execution_log.md`. This was the first HOG save, made at the 1e-3 family cutoff. The 1e-100 rebuild replaced it as version 2. |
| 169876/255/1 era (superseded) | `build/CG_expanded.json` | 90,778 features and 0 CFX features: the one-representative-per-family build. |
| **CFCMM 169876/393/1** `CFCMM_expanded_v1_CIcorrected_v3` | `complexI_fix/data/CFCMM_CIcorrected_v3.json` | **This file is the pre-save payload, not a download of 393/1.** Its workspace wrapper (`info`, `path`, `provenance`) still describes the source object 361/1. `save_template_v3.py` saved `data` from this file after popping `_complexI_fix_v3` and `_complexI_fix`. The read-back checks in `reports/save_v3_result.json` passed: `saved_ref 169876/393/1`, `genome_ref 169876/257/2`, `ci_gpr_genes_after 130`, and identical reaction, compound and biomass digests. Our parse of the file gives `genome_ref 169876/257/2`, 218 modelreactions, 244 compounds, biomasses `bio1` and `bio2`, and a `frxn13726_m0` GPR with **130 genes in 17 protein alternatives and 225 subunits**. The only GPR difference from 281/1 is in `frxn13726_m0` (193 → 130 genes). The `data` dict also carries the non-schema keys `__VERSION__`, `_cfcmm_expansion` and `_complexI_fix_v3`, so loaders must ignore underscore keys. |
| CFCMM 169876/281/1 `CFCMM_expanded_v1_ComplexIcorrected` | `complexI_fix/data/CFCMM_169876_281_1.json` | A true download: wrapper `info[0] = 281`, `genome_ref 169876/257/2`, and a `frxn13726_m0` GPR of 193 genes in 26 alternatives and 432 subunits. |
| CFCMM 169876/258/2 (source) | `complexI_fix/data/CFCMM_258_2.json` (`CFCMM_corrected.json` is the 281/1 pre-save payload) | `frxn13726_m0` GPR: 373 genes in 33 alternatives and 37,317 subunits. This is the Cartesian-product artifact. |

All 218 template reactions are the same in every CFCMM version. **46 of them have no `feature_refs` at all** (gene-less): `ACALDCD_c0 ACtr_c0 CO2tm_m0 CO2tn_g0 H2Otm_c0 HACNHm_m0 O2tm_m0 PIt2r_c0 bio1_m0 bio2_m0 rxn00741_c0 rxn01492_c0 rxn02113_c0 rxn02185_c0 rxn05211_c0 rxn05217_m0 rxn05319_c0 rxn05467_c0 rxn05468_c0 rxn05469_c0 rxn05469_m0 rxn05488_c0 rxn05511_c0 rxn05561_c0 rxn05605_c0 rxn08032_c0 rxn08032_m0 rxn08063_m0 rxn08350_m0 rxn08428_c0 rxn08428_m0 rxn08643_m0 rxn09121_c0 rxn09121_m0 rxn09243_c0 rxn09507_g0 rxn09525_m0 rxn09681_c0 rxn09765_m0 rxn09771_m0 rxn11219_c0 rxn11319_c0 rxn13247_m0 rxn13377_c0 rxn30341_m0 rxn30407_m0`. The other 172 reactions carry GPRs.

Reaction-id suffixes are c0 137, m0 76, g0 2, x0 2 and e0 1. **No reaction is in z0.** The model lists 11 compartments (b0 c0 e0 g0 m0 n0 p0 r0 v0 x0 z0). Three GPR loci (`152522`, `YPL275W`, `YPL276W`) do not resolve to a CG feature; they are known curated dangling references.

Full machine-readable record: `results/object_identity.json`.

---

## 1. What the app runs (Custom template, `gapfill_model=0`)

Source: `kb_fungalmodelingImpl.pm` at `b8d56ce` (Janaka's clone: `core-model-project/data/kb_fungalmodeling/lib/kb_fungalmodeling/kb_fungalmodelingImpl.pm`; local copy: `research/code_repos/janakagithub_kb_fungalmodeling`).

1. **Custom branch (L681–696).** The app reads `custom_model` by name from the job workspace. Its `genome_ref` (the CG, 257/2) becomes `$tmpGenome`.
2. **L724–731.** `GenomeProteomeComparison.blast_proteomes({genome1 = target genome, genome2 = CG})` is called with **no `max_evalue` and no `sub_bbh_percent`**, so the Java defaults apply.
3. **L754–768** (branch `gapfill_model == 0 && template_model ne 'default_temp'`): `fba_tools.propagate_model_to_new_genome({fbamodel_id => custom model, proteincomparison_id, keep_nogene_rxn => 1, minimum_target_flux => 0.1, translation_policy => $params->{translation_policy}})`. Janaka's jobs used `translation_policy = "translate_only"`. All three branches hard-code `keep_nogene_rxn => 1` (L746, L763, L781). `minimum_target_flux` matters only when gapfilling, so it has no effect here.
4. **L1125–1140, the only post-processing for Custom.** `edit_metabolic_model` runs with `reactions_to_remove = <all reactions whose id suffix is z0>`. The CFCMM has 0 z0 reactions, so **this step is a no-op**. Two other rules apply only to `default_temp` (L1107–1121) and therefore not here:
   - removal of gene-less reactions that occur in a source GEM;
   - removal of compartments with fewer than 15 reactions (L984).
5. No gapfilling runs and the biomass is not edited (the biomass block is commented out).

**Ground-truth check.** Every authoritative rebuild satisfies `n_reactions = 46 gene-less + n(GPR reactions kept)`:

| Organism | Gene-less | GPR reactions kept | Total |
|---|---|---|---|
| K. lactis | 46 | 162 | 208 |
| E. gossypii | 46 | 154 | 200 |
| K. phaffii | 46 | 155 | 201 |
| Y. lipolytica | 46 | 157 | 203 |
| S. cerevisiae | 46 | 170 | 216 |

There is no other filtering (section 6).

---

## 2. The BBH computation, exactly

Sources: kbaseapps/GenomeProteomeComparison `f96f629` (2020-05-01; module 0.0.8) `lib/src/genomeproteomecomparison/{BlastProteomes.java,BlastStarter.java}`, and `GenomeProteomeComparison.spec`. The Dockerfile installs **NCBI BLAST+ 2.2.29**.

- **Sequences.** `extractProteome` takes every feature in the Genome `features` list that has a non-empty `protein_translation` (trimmed). Sequences are keyed by feature `id`, so for our genomes the key must be `gene_N`. On the CG side these are the 54,602 protein features of 257/2. CFX features carry their protein.
- **One BLAST run** (BlastStarter L80–88):
  ```
  makeblastdb -dbtype prot -in <CG proteome>
  blastp -query <target proteome> -db <CG proteome> -out … -outfmt 6 -evalue 1e-10
  ```
  The run uses default settings for everything else: BLOSUM62, gap 11/1, word size 3, composition-based stats 2, no SEG, `max_target_seqs` 500 and 1 thread. The e-value is computed against the size of the CG database.

  **The `max_target_seqs` 500 default matters.** `best_c` (below) is taken only over the (target, CG) pairs that BLAST reported, so the emulator must keep the default rather than raise it. BLAST 2.17 applies this cap at a different stage of the search than 2.2.29 did; see section 10.
- **Hits are per HSP, not per protein pair.** `loadData` calls `proteinPair` once for every outfmt-6 line, and each line becomes its own `InnerHit(id1 = target, id2 = CG, score = bitscore)`. HSPs are not aggregated and there is **no coverage or identity filter**. The same object is added to `data1[target]` and to `data2[CG]`.
- **Percent of best score** (BlastProteomes L85–115):
  ```java
  double subBbhPercent = subBbhPercentParam == null ? 90 : subBbhPercentParam;
  ...
  double best1 = l.get(0).getScore();                 // best HSP score of this query (target gene)
  double best2 = getBestScore(h.getId2(), data2);     // best HSP score that this CG gene got from ANY target gene
  h.setPercentOfBestScore(Math.round(h.getScore() * 100.0 / Math.max(best1, best2) + 1e-6));
  for (int pos = l.size() - 1; pos > 0; pos--)
      if (l.get(pos).getPercentOfBestScore() < subBbhPercent) l.remove(pos);
  ```
  "Bidirectional" is derived from this **single** table. A hit scores 100 when `bitscore ≥ 0.995 × max(best score of target gene t, best score of CG gene c)`, after Java `Math.round`. That is a mutual best hit with a 0.5 % tie tolerance. One target gene can therefore hit 100 against several CG genes, and one CG gene against several target genes. This is common in the CG, where HOG orthologs of the same gene from up to 38 taxa sit side by side.
- **`sub_bbh_percent = 90` never affects propagation.** It only prunes the stored hit lists to ≥ 90 %, and index 0 is always kept. `translate_model` reads only the entries equal to 100. **`max_evalue = 1e-10`** is the only threshold that acts.

## 3. How GPRs are translated

Source: fba_tools `FBAModel.pm::translate_model` (kbaseapps/fba_tools master `68247fe`, L2306–2431). It is byte-identical to the release-2.2.1 `b083384` copy at `research/code_repos/fba_tools_FBAModel_b083384.pm`, L2882ff. `functions.pm::func_propagate_model_to_new_genome` clones the template model and calls `translate_model({proteome_comparison, keep_nogene_rxn, translation_policy})`.

1. **Side selection (L2324–2361).** The method counts how many features of the model's genome (the CG, 54,693) occur in genome1 and in genome2 of the comparison. It uses the side with more overlap (here genome2, the CG) as the source. It stops with an error if that fraction is below 0.8 (54,693 / 54,693 passes). After the swap, `$list = proteome2names` (CG ids), `$data = data2` (CG gene → its hits) and `$olist = proteome1names` (target ids).
2. **Translation table (L2362–2371).**
   ```perl
   if ($data->[$i]->[$j]->[2] == 100) {
       push(@{$translate->{$list->[$i]}},$olist->[$data->[$i]->[$j]->[0]]);
   ```
   The result is a map from each CG gene to a list of target genes: all target genes whose hit on that CG gene has percentOfBestScore == 100.
3. **GPR rewrite and KEEP rule (L2372–2412)**, quoted:
   ```perl
   for (my $j=0; $j < @{$prots}; $j++) {                 # OR: protein alternatives
       my $sus = $prots->[$j]->modelReactionProteinSubunits();
       my $keep = 0;
       for (my $k=0; $k < @{$sus}; $k++) {               # AND: subunits
           my $ftrs = $sus->[$k]->features();
           my $newftrs = [];
           for (my $m=0; $m < @{$ftrs}; $m++) {
               $rxnftrs = 1;
               if (defined($translate->{$ftrs->[$m]->id()})) {
                   foreach my $gene (@{$translate->{$ftrs->[$m]->id()}}) {
                       ... push(@{$newftrs},$newftr->_reference());
           } } }
           if (@{$newftrs} > 0) { $keep = 1; $keeprxn = 1; }
           $sus->[$k]->feature_refs($newftrs);            # unmapped subunit -> [] but NOT removed
       }
       if ($keep == 0) { $rxn->removeLinkArrayItem("modelReactionProteins",$prots->[$j]); }
   }
   if (@{$rxn->modelReactionProteins()} == 0 || $keeprxn == 0) {
       if ($rxnftrs == 1 || $args->{keep_nogene_rxn} == 0) { $self->remove("modelreactions",$rxn); }
   }
   ```
   - Each subunit's `feature_refs` is replaced by the union of target genes that the BBH map assigns to its CG genes. Where several CG genes in one subunit map to the same target gene, the gene is pushed once per CG gene. Duplicates are harmless.
   - **A subunit with no mapped gene is kept, with an empty list.** A protein alternative is dropped only if **all** of its subunits are empty.
   - **KEEP: a reaction is kept if at least one subunit of at least one alternative gets at least one target gene.** This is the single-subunit sufficiency of FINAL_REPORT defect (B). Complex stoichiometry is not checked: one BBH into one subunit keeps the whole multi-subunit complex, Complex I included. In SBML or cobra form the empty subunits vanish, so a rebuilt GPR shows only the mapped subunits.
   - `rxnftrs` becomes 1 only when the template reaction has at least one feature in some subunit.
4. Afterwards `genome_ref` is set to `<protcomp ref>;<target genome ref>` and `name` to the target's scientific name. With `translate_only`, no reactions are added for genes outside the GPR (`extend_model_from_features` is skipped).

## 4. Gene-less reactions (`keep_nogene_rxn`)

`keep_nogene_rxn` defaults to 0 in `func_propagate_model_to_new_genome`, but the beta `kb_fungalmodeling` passes **1**. A reaction with `rxnftrs == 0`, meaning no `feature_refs` in any subunit, is therefore **always kept**.

For the CFCMM that is the same 46 reactions in every rebuild, including the two biomass-like modelreactions `bio1_m0` and `bio2_m0`. These are separate from the biomass objects `bio1` and `bio2`. A gene-bearing reaction that gets no BBH is removed, because `rxnftrs == 1`.

The "gene-less reactions are removed if they occur in a source GEM" rule mentioned in `research/synthesis.md` exists only in the `default_temp` branch and does not run for Custom.

## 5. Janaka's "corrected" prediction rule versus the app rule

They are **the same rule**. Defect B (single-subunit sufficiency) was flagged but **not fixed**. Every authoritative rebuild on 281/1, 361/1 and 393/1 ran the unchanged `translate_model`. The corrections were made only in the template: artifact alternatives and non-specific genes were removed from the `frxn13726_m0` GPR.

`complexI_fix/scripts/predicted_rebuild_fba.py` (and `cohort_predicted_fba.py`) states it directly:

> "Propagation rule (established from the Perl app + fba_tools.propagate_model): a reaction is retained iff at least one target gene is placed in a KEPT (genuine) protein-alternative. frxn13726's 7 artifact alternatives are removed in the corrected template, so a target gene that landed ONLY in an artifact alternative no longer anchors the reaction -> reaction dropped."

```python
def predicted_ci_status(md):
    ...
    for p in r["modelReactionProteins"]:
        cx = p.get("complex_ref", "").split("/")[-1]
        feats = set()
        for s in p["modelReactionProteinSubunits"]:
            for fr in s.get("feature_refs", []):
                feats.add(fr.split("/")[-1])
        (in_dropped if cx in DROPPED else in_kept).update(feats)
    return (len(in_kept) > 0, in_kept, in_dropped - in_kept)
```

This prediction works after the fact. It takes a model that was already built and removes the target genes whose only placement was in a removed template alternative. **For a fixed CG** this is exact: the BBH map depends only on the CG proteome and the target proteome, and editing a template GPR changes only which CG genes act as "doorways".

The models Janaka applied it to were not built on that CG. Models 21/13, 27/6, 48/6 and 65/6 came from template 237/3, whose `genome_ref` is the 44,788-feature CG **188857/27/2**. The 281/1 and 393/1 rebuilds use **257/2**. So across the 27/2 → 257/2 change the prediction got the **outcome class** right (CI present or absent, bio1 30 or 22) for all 5 organisms, but **not the GPR contents**. For K. phaffii it predicted 28 genes in genuine CI complexes, while the 281/1 rebuild has 16 CI genes.

### The standing guard is a different rule

Janaka's standing guard (`ci_regression_guard.py`) is a stricter, CI-only cross-check. It is **not** the app's computation. It differs from the app in four ways:

1. It runs **two** BLASTs (CI-GPR genes against the target, then candidates against the full CG) with `-evalue 10 -max_target_seqs 5`.
2. It **sums bitscores over HSPs** for each (query, subject) pair before picking the best hit.
3. It requires an exact mutual best hit, with no 0.5 % tie tolerance.
4. It adds an "ortholog-grade" floor:
   ```python
   EVAL_FLOOR = 1e-10
   COV_FLOOR = 0.50
   ...
   if ev <= EVAL_FLOOR and cov >= COV_FLOOR: bbh_into_ci.append(rec)
   ```
   Here `cov = min(qcov, scov)`.

The 50 % coverage floor is not app behaviour. Janaka justified it with the E. gossypii `AGOS_AEL133CA ↔ CTRG_05824` mutual best hit, but that hit had e = 0.24 and is already excluded by the app's `-evalue 1e-10`. **The emulator must reproduce the app rule** (section 2), not the guard.

For the CI-positive genomes the two still agree on the 393/1 outcome. Y. lipolytica has 13 guard bridges, and its 393/1 rebuild GPR has exactly those 13 target genes.

The decision log's D12 phrase "single best hit per target gene" is shorthand for the same BBH. D13 uses the correct wording: "bidirectional best BLAST hit".

## 6. How Janaka computes bio1 (aerobic, anaerobic, no-carbon)

Sources: `atp_study/scripts/kb_to_cobra.py` and `run_fba.py`, used by `validate_rebuilt.py`, `predicted_rebuild_fba.py` and `cohort_predicted_fba.py`. Vendored copies are in `poplar:/scratch/afreiburger/biot_poplar/vendor_janaka/`, with sha256 sums in `PROVENANCE.txt`.

- **Conversion** (`to_cobra`):
  - Metabolites are the modelcompounds with their ids unchanged.
  - Reaction bounds come from `direction` and `maxforflux`/`maxrevflux` (default 1000): `>` gives (0, maxf), `<` gives (−maxr, 0), and `=` gives (−maxr, maxf).
  - Each biomass object (`bio1`, `bio2`) becomes a reaction with bounds (0, 1000).
  - **Every e0 metabolite gets an exchange** `EX_<cpd>_e0: met <=>` with bounds (0, 1000) by default. Uptake is closed and secretion is open.
- **Objective.** Maximise biomass object **`bio1`** = `H2O[c0] + ATP[c0] → ADP[c0] + Pi[c0] + H+[c0]` (ATP hydrolysis in the cytosol). This is not the gene-less modelreaction `bio1_m0`.
- **`ensure_glucose_transporter`** adds an uptake-only glucose transporter only if no reaction carries both `cpd00027_e0` and `cpd00027_c0`. The CFCMM has `rxn08617_c0`, so it never fires.
- **Media** (`apply_media`). The function first resets every exchange to (0, 1000). Then, for each media compound with an `EX_<cpd>_e0` in the model, it sets `lb = −maxFlux` (uptake cap) and `ub = −minFlux` (secretion cap; minFlux is −100 throughout, so 100).
  - **Aerobic = KBase 169876/91/1 "Carbon-D-Glucose"** (20 compounds). Uptake cap 100 for cpd00149, 00099, 00067, 00063, 00058, 00048, 00034, 00030, 00013, 00009, 00001, 00205, 00254, 00971, 10515, 10516, 11574 and 00244. **O2 cpd00007 is capped at 10 and glucose cpd00027 at 1.**
  - **Anaerobic = KBase 169876/100/5 "Carbon-D-Glucose-anaerobic"** (22 compounds, **no O2**):
    - cap 1: cpd00027 (glucose);
    - cap 5: cpd00009, cpd00013, cpd00048;
    - cap 0: cpd00011 (CO2);
    - cap 100: cpd00001, 00030, 00034, 00058, 00063, 00067, 00099, 00149, 00205, 00254, 00971, 10515, 10516, 11574, 00244, plus cpd00010 (CoA) and cpd00032 (oxaloacetate).
- **No-carbon guard.** Aerobic medium with `EX_cpd00027_e0.lower_bound = 0`. bio1 must be 0.
- **Solver.** The cobra default in Janaka's environment. `atp_study/fba/fba_all_results.json` records cobra 0.32.1 with glpk 5.0 (`glpk_interface`). bio1 is reported rounded to 4 decimals. CI flux is the flux of `frxn13726_m0` at the optimum, which is not unique. The harness was validated against the KBase FBA object 169876/146/3 (model 71/11 on medium 91/1, objective 22).
- **Comparison with our harness.** `kbase_pipeline/atp_harness/biot_model_tools.py` (`atp_yield`, `apply_media`) uses the same objective, a 1 mmol glucose uptake and O2 for the 30/22 classes. Its media come from 251530/93 and 251530/94 rather than 169876/91 and 169876/100, so numbers need re-checking if the two media differ beyond the carbon and O2 caps.

## 7. Ground truth: the 5 platform-rebuild organisms

- Rebuild settings: `kb_fungalmodeling/build_fungal_model` beta `b8d56ce`, `template_model=Custom`, `gapfill_model=0`, `translation_policy=translate_only`.
- FBA: Janaka's `validate_rebuilt.py` on the real rebuilt objects.
- Sources: `complexI_fix/reports/platform_rebuild_results.json` (281/1), `guarantee_v3_results.json` and `remaining_v3_results.json` (393/1), and `manuscript/rebuilt_cohort.json`.
- Per-reaction truth: the SBML exports `manuscript/sbml/<Org>.xml` (281/1 rebuilds) and `<Org>_1bio.xml` (393/1 rebuilds with `bio1_m0`, `bio2_m0` and the `bio2` biomass removed). Copies are in `poplar:/scratch/afreiburger/biot_poplar/inputs/ground_truth/`. Parsed tables: `results/ground_truth_5org.json` and `results/ground_truth_reactions.tsv`.

Within each organism, the 281/1 and 393/1 rebuilds have **identical reaction sets**, so the two templates give the same reaction counts. Only the `frxn13726_m0` gene lists differ.

| Organism (KBase genome) | Rebuild 281/1 | Rebuild 393/1 | Rxns | GPR rxns | Genes 281 / 393 | Complex I | CI genes 281 → 393 | bio1 aerobic / anaerobic / no-C |
|---|---|---|---|---|---|---|---|---|
| K. lactis (169876/7/2, GCF_000002515.2) | 282/1 | 407/1 | 208 | 162 | 356 / 356 | absent | 0 → 0 | 22 / 2 / 0 |
| E. gossypii (169876/10/2, GCF_000091025.4) | 288/1 | 401/1 | 200 | 154 | 336 / 336 | absent | 0 → 0 | 22 / 2 / 0 |
| K. phaffii (169876/9/2, GCF_000027005.1) | 291/1 | 429/1 | 201 | 155 | 517 / 509 | present, flux 8 | 16 → 8 | 30 / 2 / 0 |
| Y. lipolytica (169876/58/2, GCF_000002525.2) | 297/1 | 416/1 | 203 | 157 | 845 / 836 | present, flux 8 | 22 → 13 | 30 / 2 / 0 |
| S. cerevisiae (169876/61/4, GCF_000146045.2) | 294/1 | 413/1 | 216 | 170 | 426 / 426 | absent | 0 → 0 | 22 / 2 / 0 |

Before the 281/1 fix, the models built on the older template gave aerobic bio1 = 30 with CI flux 8 for K. lactis (21/13), E. gossypii (27/6), K. phaffii (48/6) and Y. lipolytica (65/6).

**GPR-bearing template reactions that each rebuild dropped** (the same for 281/1 and 393/1):

- **S. cerevisiae (2):** frxn13726_m0, rxn00083_m0
- **K. lactis (10):** frxn13726_m0, rxn00083_m0, rxn00515_c0, rxn00748_c0, rxn00881_c0, rxn02093_c0, rxn09713_m0, rxn09739_m0, rxn13218_c0, rxn28987_c0
- **E. gossypii (18):** frxn13726_m0, rxn00014_m0, rxn00083_m0, rxn00184_c0, rxn00609_c0, rxn00748_c0, rxn00881_c0, rxn01685_c0, rxn02093_c0, rxn02112_c0, rxn09713_m0, rxn09739_m0, rxn13367_c0 through rxn13371_c0, rxn28987_c0
- **K. phaffii (17):** rxn00515_c0, rxn00748_c0, rxn01116_c0, rxn01685_c0, rxn01987_c0, rxn02093_c0, rxn02112_c0, rxn05745_m0, rxn09399_c0, rxn13216_c0, rxn13217_c0, rxn13367_c0 through rxn13371_c0, rxn28987_c0
- **Y. lipolytica (15):** rxn00515_c0, rxn00748_c0, rxn01685_c0, rxn02093_c0, rxn02112_c0, rxn13215_c0 through rxn13218_c0, rxn13367_c0 through rxn13371_c0, rxn15114_c0

**CI genes in the 393/1 rebuilds:**

- K. phaffii: PAS_chr1-1_0124, PAS_chr1-1_0172, PAS_chr2-1_0456, PAS_chr2-2_0169, PAS_chr3_0585, PAS_chr3_0808, PAS_chr3_1188, PAS_chr4_0120
- Y. lipolytica: YALI0A01419g, A17946g, C21789g, D04939g, D05467g, D10274g, D19030g, D24585g, E31766g, F02123g, F06050g, F17248g, F18359g

**These benchmarks are near-self-comparisons.** All five organisms are CFCMM source genomes, so their own proteins sit in the CG with identical sequences:

| Organism | Proteins identical to a CG feature |
|---|---|
| S. cerevisiae | 6,002 / 6,002 (it is the CG base genome) |
| K. lactis | 1,265 / 5,084 |
| E. gossypii | 1,129 / 4,776 |
| K. phaffii | 1,184 / 5,040 |
| Y. lipolytica | 1,370 / 6,472 |

This tests the emulator's mechanics: the BLAST, the 0.5 % tie rule and the GPR rewrite. It does not test how well BBH transfers to phylogenetically distant targets such as Phanerochaete (Agaricomycete) or Caecomyces (Neocallimastigomycete). Of the 46 proteomes, the closest relatives of our targets are Laccaria bicolor (482 of its 11,367 proteins are identical to a CG feature) and Piromyces finnis (314 of 5,983).

## 8. Emulator specification (for the next step)

```
target.faa (headers = KBase feature ids; gene_N for us)
CG.faa     = protein features of 169876/257/2 (54,602)
blastp -query target.faa -db CG -outfmt 6 -evalue 1e-10          # defaults otherwise
for each outfmt-6 line (HSP): hit(t, c, bits)
best_t[t] = max bits over t's lines;  best_c[c] = max bits over c's lines (all t)
BBH(c -> t) iff round(bits*100/max(best_t[t], best_c[c]) + 1e-6) == 100   # any HSP line of (t, c)
translate[c] = [t ...] in hit order
for rxn in template.modelreactions:
    feats = all feature ids in all subunits
    if not feats: KEEP (keep_nogene_rxn=1); continue
    for alt in rxn.proteins: for su in alt.subunits: su.genes = U translate[c] for c in su
    drop alt if all its subunits are empty
    KEEP rxn iff any alt survives  (single-subunit sufficiency)
remove *_z0 reactions (none in CFCMM)
bio1: section 6 (media 91/1, 100/5, no-carbon guard)
```

**Acceptance.** For each of the 5 benchmark proteomes, the emulator must reproduce:

- the reaction set in `ground_truth_reactions.tsv`;
- the per-reaction gene sets, with `frxn13726_m0` most important;
- bio1 of 22 or 30, then 2 and 0.

Report the agreement as a result. Nothing may be tuned to reach it.

## 9. Inputs staged on poplar (`/scratch/afreiburger/biot_poplar/inputs/`)

| Path | Content | Size, provenance |
|---|---|---|
| `cg/CG_169876_257_2.faa` | 54,602 CG proteins in CG feature order, headers = feature id. Identical to the guard faa. | 32 MB, extracted from `new_CG.json` |
| `cfcmm/CFCMM_169876_393_1_payload.json` | 393/1 payload | 16.6 MB, copied from `CFCMM_CIcorrected_v3.json`; sha256 `fb2060d5…` |
| `cfcmm/CFCMM_169876_281_1.json` | 281/1 download | 16.7 MB, sha256 `7741ec14…` |
| `targets/Phchr4_2.gene_N.faa` | 12,256 proteins | Headers `gene_N jgi_proteinId=<id>` via GFF `ID=gene_N;…;proteinId=`. The 1:1 map is complete. 12,037 terminal `*` stripped; 1 internal `*` kept. |
| `targets/Caecom1.gene_N.faa` | 15,009 proteins | Same treatment. 14,450 terminal `*` stripped; 1 internal `*` kept. |
| `targets/*.proteinId_to_gene.tsv` | proteinId → gene_N maps | Also in `results/` |
| `benchmark/Klactis.faa` | 5,084 proteins | Copied from the 46-proteome set. 100 % id- and sequence-identical to KBase genome JSON 169876/7/2. |
| `benchmark/Kphaffii.faa` | 5,040 proteins | 100 % identical to 169876/9/2 |
| `benchmark/Scerevisiae.faa` | 6,002 proteins | 100 % identical to 169876/61/4 |
| `benchmark/Egossypii.faa` | 4,776 proteins, `AGOS_*` | No genome JSON for 169876/10/2 on disk, so not verified against the rebuild genome. Accession GCF_000091025.4 matches. |
| `benchmark/Ylipolytica.faa` | 6,472 proteins, `YALI0*` | No genome JSON for 169876/58/2 on disk, so not verified. GCF_000002525.2 matches. |
| `reference/Laccaria_bicolor.faa`, `reference/Piromyces_finnis.faa` | Closest relatives of our two targets | From the 46-proteome set |
| `ground_truth/*_281rebuild.xml`, `*_393rebuild_1bio.xml` | SBML of the authoritative rebuilds | Copied from `complexI_fix/manuscript/sbml/` |

Provenance JSONs: `inputs/stage_poplar_inputs.json` and `inputs/targets/stage_target_proteomes.json`; both are also in `results/`.

Source locations of the 46 proteomes: `fungi_biochemistry_recon/data/external/protein_family_genomes/proteomes/`. File names:

- `Kluyveromyces_lactis_NRRL_Y_1140_GCF_000002515_2.faa`
- `Eremothecium_gossypii_ATCC_10895_GCF_000091025_4.faa`
- `Komagataella_phaffii_GS115_GCF_000027005_1.faa`
- `Yarrowia_lipolytica_CLIB122_GCF_000002525_2.faa`
- `Saccharomyces_cerevisiae_S288c_GCF_000146045_2.faa`

KBase genome JSONs on disk: `complexI_fix/data/genome_169876_{7_2,9_2,61_4,5_2}.json` (5_2 is C. glabrata).

## 10. Caveats

- **BLAST version (resolved 2026-11-13: use 2.2.29).** The app image installs BLAST+ 2.2.29; poplar's build is 2.17.0. The emulator now defaults to the official NCBI 2.2.29 x64-linux binary (`/scratch/afreiburger/opt/blast-2.2.29/`, provenance in `PROVENANCE.txt` there).
  - **Measured effect.** With 2.17.0 the 281/1 and 393/1 gate outcomes were already exact, but per-reaction gene sets differed in 12 reactions: 1 gene in K. phaffii, 6 in Y. lipolytica.
  - **Cause, found at HSP level.** 2.17.0 applies the `-evalue 1e-10` cutoff before the composition-based adjustment, and 2.2.29 does not.
    - One case is a pair 2.17 suppresses: `YALI0E05907g ↔ CFX008168` has an adjusted e-value of 1e-17 and is reported only at `-evalue 1e-8`.
    - Others are low-score pairs that 2.17 reports and 2.2.29 does not, with 2.17 e-values from 3e-13 to 7e-11.
    - In one case, 2.2.29 reports a competing hit that pulls `percentOfBestScore` below 100.
  - **Result with 2.2.29.** Every reaction set and every per-reaction gene set matches all 10 rebuilds (5 organisms × 281/1 and 393/1).
  - **Outlook.** On these near-self benchmarks the effect is about 1 % of mapped genes. It will be larger for Phanerochaete and Caecomyces, where more hits sit near 1e-10, so **do not substitute another BLAST version**. The 2.17 run is kept as a sensitivity result in `results/blast217/`.
- **Deployed versions unknown.** We do not know which fba_tools and GenomeProteomeComparison versions KBase ran for the October 2026 rebuilds. The code read here is fba_tools master `68247fe` (2018), identical in `translate_model` to `b083384`, and GenomeProteomeComparison `f96f629` (2020).
- **E. gossypii and Y. lipolytica.** Their KBase genomes (10/2, 58/2) are not on disk. Proteome identity with the rebuild genomes is assumed from the accession.
- **The CG already uses `gene_N` ids.** 3,346 CG features in 257/2 have ids of the form `gene_N`; 3,307 of them carry a protein. They come from JGI-derived source genomes such as Colletotrichum sublineola, Allomyces, Basidiobolus, Gonapodya and Zoophthora; for example, R. irregularis's guard bridge `278289_gene ↔ gene_12182` ends on one. These ids overlap our target ids: **2,713** Phchr4_2 gene_N ids and **2,818** Caecom1 gene_N ids are also CG feature ids.
  - In the real app this is harmless: query and subject are separate maps, and the translated `feature_refs` resolve against the target genome.
  - In the emulator, **keep query (target) and subject (CG) namespaces separate**. Never key hits or GPR genes by bare id across sides. Organism-tag gene ids in any merged table, cobra model or SBML.
- **Dangling GPR loci.** How `features()` handles the 3 dangling GPR loci (`152522`, `YPL275W`, `YPL276W`) is unverified. They cannot be translated either way.
- **Defect A is still present.** 115 of 218 reactions still carry Cartesian-product artifact alternatives (FINAL_REPORT F15). Under single-subunit sufficiency this enlarges the set of "doorway" CG genes for every reaction, not only Complex I.
- **Caecomyces.** The template has a full mitochondrial ETC, and Caecomyces has hydrogenosomes. A false-positive Complex I through 51/24 kDa-like hydrogenosomal homologs remains possible. The v3 purge removed all NDUFV1 (K03942) members and all but 2 NDUFV2 (K03943) members from the CI GPR.
