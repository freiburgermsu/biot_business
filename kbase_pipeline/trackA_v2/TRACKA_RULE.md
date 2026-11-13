# Track A v2: the release `default_temp` propagation rule, as the KBase app runs it

This file records how KBase's **Build Fungal Model** app, release `kb_fungalmodeling` commit `8e62fff663f130b40c7b55ce43b9b0110967ce8a` (module version 1.0.0), builds a draft model when `template_model = 'default_temp'`, `gapfill_model = 0` and `translation_policy = 'translate_only'`. It is the specification that `trackA.py` implements. Every rule is cited to source code, in `reference_sources/` (with `PROVENANCE.txt`), or to a KBase object read without writing.

Track B (`../trackB_v2/PROPAGATION_RULE.md`) covers the beta Custom branch. The release `default_temp` path differs from it in five ways:

- the template, `master_fungal_template_fix`;
- the comparison genome, `FungalTemplate.genome`;
- `keep_nogene_rxn = 0`;
- protein alternatives are kept as stored structure (see section 3);
- a post-processing step that removes compartments and moves z0 reactions to c0.

Recon date: 2026-11-13. Nothing was written to KBase and no KBase job was started.

## 0. Which code and objects the platform run used (from provenance, not assumed)

| Item | Value | Evidence |
|---|---|---|
| App code | kb_fungalmodeling `8e62fff` | `service_ver` in the provenance of 276551/12/1, 16/1 and 17/1; the job's `service_ver` |
| `kbase.yml` | `module-version: 1.0.0` | `reference_sources/kb_fungalmodeling_8e62fff_kbase.yml`. The Impl header still says `$VERSION = '0.0.1'` and `$GIT_COMMIT_HASH = 'c9c4015…'` (L6–8); both are stale SDK stamps. |
| BBH | GenomeProteomeComparison `f96f62941820…` (= f96f629) | subaction in the 276551/12/1 provenance. The Track B sources and BLAST+ 2.2.29 apply. |
| fba_tools | `b083384ac00d4f9d7cb796a664ee3ffd017cf248` (2024-04-17) | subaction in the 276551/16/1 provenance |
| ProteomeComparison | **276551/12/1** `proteinCompPhchr4_2` v1 | `genome1ref 276551/7/1`, **`genome2ref 25992/104/6`**, `max_evalue 1e-10`, `sub_bbh_percent 90`. 11,939 × 96,290 proteins; 5,493 percent==100 entries (5,487 distinct pairs). Version 2 is the Track B comparison, which overwrote the name. |
| Draft | **276551/13/1** `Phchr4_2_draftModel` v1 | `propagate_model_to_new_genome`: `fbamodel_id master_fungal_template_fix`, `keep_nogene_rxn 0`, `translate_only`. 1,303 reactions (157 of them z0) and 9,203 compounds. |
| Final | **276551/15/1** `Phchr4_2_draft_defaulttemp` | `edit_metabolic_model` with 182 `reactions_to_remove` and 71 `reactions_to_add`, both recorded in the provenance. 1,192 reactions, 689 genes, 9,206 compounds. |
| Template model | `master_fungal_template_fix`, latest = **25992/245/2** | 245/1 and 245/2 have identical data. 11,083 reactions, all direction `=`; 2,901 gene-less; z0 1,922; `genome_ref 25992/104/5`. |
| Template genome (BLAST) | `FungalTemplate.genome`, latest = **25992/104/6** | Impl L540 and L659: `$tmpGenome = 'FungalTemplate.genome'` is resolved by name, so the latest version is used. 113,963 features; 108,294 carry a protein; **96,290 unique ids**. All 6,002 repeated ids are S. cerevisiae systematic names (checked by pattern); each occurs exactly 3 times, always with identical sequences. |
| Model genome (feature refs) | **25992/104/5** (the template's `genome_ref`) | All 11,151 GPR genes of the template resolve in 104/5. **907 of them are absent from 104/6**, so they can never be translated. |
| Source GEMs | 13 `i*_KBase` models in ws 25992, latest version by name | Impl L578–581 loads them by name |
| Reaction template for re-adds | `NewKBaseModelTemplates/Fungi` = 12998/5/7 | the model's `template_ref` |
| Biochemistry for re-adds not in the template | `kbase/default` latest = **489/6/15** | KBaseStore.pm L344–347 rewrites `489/6/<n>` to `kbase/default`. The template's own `biochemistry_ref 489/6/13` lacks rxn20162 and rxn34318. |

Impl L575 (`$templateGenomeRefs->{default_temp} = '25992/104'`) is never used: L660 is commented out.

## 1. What the app runs (Impl `build_fungal_model`, default_temp, gapfill 0)

1. **Names (L531–540).** `$template_ws = 'jplfaria:narrative_1510597445008'` (ws 25992). The default template is `['master_fungal_template_fix', 'FungalTemplate.genome', 'FungalTemplate.genome']`, so `$tmpModel = ->[0]` and `$tmpGenome = ->[2]` (L658–659). `$protCompId = 'proteinComp'.genome_ref` (L535) and `$dr_model = genome_ref.'_draftModel'` (L671). The name clash explains why the Track A and Track B jobs each wrote a version of `proteinCompPhchr4_2` and `Phchr4_2_draftModel`.
2. **BBH (L673–681).** `blast_proteomes({genome1 = target, genome2 = FungalTemplate.genome})`. No `max_evalue` and no `sub_bbh_percent` are passed, so the defaults 1e-10 and 90 apply. Section 2 gives the computation.
3. **Propagation (L719–733).** `propagate_model_to_new_genome({fbamodel_id => master_fungal_template_fix, keep_nogene_rxn => 0, translation_policy => 'translate_only', minimum_target_flux 0.1})`. All three release branches pass `keep_nogene_rxn => 0` (L696, L712, L728), where the beta passes 1. `minimum_target_flux` matters only when gapfilling.
4. **Post-processing (L779–1010)**, section 4.
5. **`edit_metabolic_model` (L1051–1067).** `reactions_to_remove => join(',', @removeRxnsArr)` and `reactions_to_add => $addReactionArr`, section 5. The biomass block (L1012–1048) is commented out with `=head`/`=cut`, and no gapfill runs (L1091 needs `gapfill_model == 1`).

## 2. BBH (unchanged from Track B; GPC f96f629)

`extractProteome` (BlastProteomes.java L192–233) builds the proteome:

- It keeps features with a non-empty trimmed `protein_translation`.
- It stable-sorts them by (contig, start, stop) of `location[0]`, with start/stop as defined at L212–218.
- It puts them in a `LinkedHashMap` keyed by feature id (`featuresToProtMap`, L166–174). A repeated id keeps its first position and its last sequence.

`BlastStarter` (L45–88) writes the query (genome1) and DB (genome2) FASTA in that map order. It runs `makeblastdb -dbtype prot` and `blastp -outfmt 6 -evalue 1e-10`. `percentOfBestScore = Math.round(bits*100/max(best_query, best_subject) + 1e-6)` per HSP (L85–115). `data2[template gene]` is sorted by score descending, then percent descending, stable on BLAST line order.

**Checks:**

- Our ordering code reproduces `proteome1names` (11,939) and `proteome2names` (96,290) of 276551/12/1 exactly (`scripts/fetch_genomes_loc.py`, `scripts/fetch_template_genome_db.py`).
- `trackB_v2/propagate.run_blast` (BLAST+ 2.2.29) and `bbh_map` reproduce all **5,487/5,487** percent==100 pairs. The target order in every list is identical.

## 3. Translation: fba_tools b083384 `FBAModel.pm::translate_model` (L2882–2994)

This is the same logic as the Track B citation (68247fe L2306–2431), with these release-specific points:

1. **Side selection (L2888–2936).** The code counts how many feature ids of the model's genome (104/5, 94,138 features) appear in genome1 (276551/7/1) and in genome2 (104/6), counting duplicates in the feature lists. The larger overlap is the source side. Here that is genome2, so `translate{template gene} = [target genes with data2 percent == 100, in data2 order]`. The fraction is ≥ 0.8.
2. **Rewrite (L2949–2982).**
   - Each subunit's `features()` are resolved against 104/5. Each feature contributes every BBH target, so duplicate target refs are kept.
   - **Alternatives are never removed.** `$rxn->removeLinkArrayItem("modelReactionProteins", …)` is a no-op. In `BaseObject.pm` L778–799 it acts only on `_links`, and `modelReactionProteins` is a `child(ModelReactionProtein)` sub-object, not a link (`DB/ModelReaction.pm` L48, `_links` L284–321).
   - So the stored draft keeps every template alternative, with each subunit's `feature_refs` replaced by its translation, which may be `[]`. Track B's `translate_platform` drops all-empty alternatives. That gives the same genes and the same non-empty GPR, but a different stored structure.
   - `modelReactionProteins()` and `modelreactions()` return fresh arrays (`_build_all_objects`, DB/ModelReaction.pm L340–342). Removing a reaction inside the loop (`BaseObject::remove`, L668–690) therefore skips nothing.
3. **Keep rule (L2983–2987).**
   - A reaction is removed when no subunit of any alternative received a gene (`keeprxn == 0`).
   - With `keep_nogene_rxn = 0`, **every gene-less template reaction (2,901) is removed as well**.
   - The draft therefore contains only gene-bearing reactions, each with at least one non-empty subunit. Single-subunit sufficiency is unchanged: one BBH into one subunit keeps the whole complex.
4. **Model fields.**
   - `genome_ref` is set to `<protcomp>;$ref` (L2989). `$ref` starts as `genome2ref` (L2912) but is swapped to `genome1ref` together with the source side (L2922), so it is the target genome. The workspace stores the resolved target ref, 276551/7/1.
   - `name` is the target's `scientific_name`, and `id` is `fbamodel_output_id` (functions.pm L1561).
   - `attributes` is `{auxotrophy:{}, fbas:{}, pathways:{}, gene_count: 11151}`. `initialize_attributes` (FBAModel.pm L568–583) runs when `cloneObject` serializes the source model, so `gene_count` is the template's unique GPR gene count.
5. **Save (`translate_to_localrefs`, FBAModel.pm L3064–3110, called by `serializeToDB` at BaseObject.pm L289–293).** On save, refs are rewritten as follows:

   | Field | Stored form |
   |---|---|
   | `compound_ref` | `~/template/compounds/id/<last>` |
   | `reaction_ref` | `~/template/reactions/id/<base>_<compartment letter>` |
   | `complex_ref` | `~/template/complexes/name/<last>` |
   | feature refs | `~/genome/features/id/<id>` |

   `ModelCompound` `inchikey`/`smiles` are lazy builders (ModelCompound.pm L113–141) over the module's `data/Compounds.json`. When no value exists, Perl returns the false value of the failed condition, so the stored value is `""`.

## 4. Impl post-processing (default_temp)

1. **Source-GEM gene-less filter (L779–911).**
   - For every draft reaction:
     - If it has no `modelReactionProteins`, or no non-empty subunit, and its id or `split('_')[0]` occurs in any of the 13 GEMs, it goes to `uMNOGPRrxns` (L794–807, L862–877).
     - Otherwise, if it is in a GEM, `uMGPRrxns{id}` is set to the `feature_refs` of the **first non-empty subunit of the last alternative that has one** (L821–856). The `last` at L837 leaves only the subunit loop.
   - `$uMcounterHashGPR` is never incremented: every increment is commented out (L847, L853). So `@sortedUmCounterHash` (L888) is empty, the closest-GEM exemption (L897–905) never fires, and every `uMNOGPRrxns` reaction is removed.
   - **With `keep_nogene_rxn = 0`, `uMNOGPRrxns` is empty.** This follows from section 3.3; it was not assumed (emulation output `postprocess.uMNOGPRrxns = []`).
2. **Compartments (L917–971).** The compartment is the last `_` field of the id.
   - e0, c0, m0 and x0 are always kept.
   - Every z0 reaction is removed and queued (L948–953).
   - Any other compartment with **< 15** reactions (`$compt_reaction_count = 15`, L931) is removed whole (L957–961). For Phchr4_2 that removes g0 4, n0 9, p0 3, r0 6 and v0 3.
   - `compt_reaction_hash_mixed{split('_')[0]}` collects the base ids of every kept compartment (L943, L968).
3. **z0 → c0 re-add (L981–1005).** For each z0 reaction in model order whose id matches `/rxn/` (case-sensitive, anywhere in the id):
   - if its base id already exists in a kept compartment, it is not re-added;
   - otherwise it is added as `{add_reaction_id: base, reaction_compartment_id: ['c0'], add_reaction_direction: '<=>', add_reaction_gpr: last path component of uMGPRrxns{z}[0]}`. That is a **single gene**. If the reaction is in no GEM the gene is undef, and the reaction is added gene-less.
   - Phchr4_2: 157 z0, 71 re-added, and all 71 carry a gene.
4. **Hash order.** Perl `keys` order over `$templateId`, `$compartmentRxnHash` and `$uMNOGPRrxns` is random, but no result depends on it: the lists are used as sets, and the re-add order follows model order.

## 5. `edit_metabolic_model` (fba_tools b083384)

- **Parsing (functions.pm L4785–4800).** `reactions_to_remove` is split on `,`.
- **Order (FBAModel.pm L2491–2820).** Removals run first (getObject, then remove). Additions follow (L2690–2800):
  - **Template path.** If the Fungi template has `<id>_c`, the name comes from the template reaction and the direction is the given `'<=>'` (stored literally). `reaction_ref` is `~/template/reactions/id/<id>_c` and `maxforflux`/`maxrevflux` are 1000000. Each reagent becomes model compound `<compcompound id>0`. A missing compound is created as follows:
    - `compound_ref`: `~/template/compounds/<cpd>`, rewritten to `/id/` on save;
    - `name`: the template compound name;
    - `charge` and `maxuptake`: from the compcompound;
    - `formula`: the compcompound formula, falling back to the template compound's (TemplateCompCompound.pm L94–97);
    - compartment: from the compcompound.
  - **Biochemistry path.** Otherwise the reaction comes from `kbase/default` (KBaseStore L344–347):
    - `reaction_ref` is `rxn00000_c`;
    - with single-compartment reagents everything goes to c0; in the multi-compartment case only `c` reagents go to c0;
    - a new compound gets the name `<name>_<comp>`, `maxuptake` 100 and `compound_ref` `~/template/compounds/<cpd or cpd00000>`.
  - **GPR.** `loadGPRFromString(gene)` (ModelReaction.pm L831–893) creates one alternative `{complex_ref "", note "Imported GPR"}` with one subunit `{feature_refs [gene], note "Imported GPR", role "", optionalSubunit 0, triggering 0}`. The gene must be in the target genome's alias hash, otherwise the subunit stays empty.
- **Phchr4_2 result.** 65 template-path and 6 biochemistry-path additions (rxn20162, rxn13344, rxn14119, rxn39060, rxn34318, rxn11747). They create 3 compounds: cpd15204_c0, cpd02746_c0 and cpd02590_c0.

## 6. Gate (all against real platform objects; nothing tuned)

| Check | Input | Result |
|---|---|---|
| G1 translate | platform BBH (12/1) → `translate_release` on 245/2 | identical JSON to **13/1**: 1,303 reactions in the same order, raw GPR structure including empty subunits and duplicate refs, 718 genes, 9,203 compounds, compartments, biomass, model fields |
| G2 post-processing | real 13/1 → `impl_postprocess` + `edit_metabolic_model` | the call equals the 15/1 provenance: 182 removals (same set) and 71 additions (same list and order). Model is identical JSON to **15/1**. |
| G3 BBH + full chain | KBase translations of 276551/7/1 → BLAST+ 2.2.29 → `bbh_map` → G1 → G2 | 5,487/5,487 pairs identical, with the same order. Draft = 13/1, final = 15/1, identical JSON: 1,192 reactions, 689 genes, 0 gene-less, directions `=` 1,121 / `<=>` 71, compartments c0 811 / m0 209 / e0 116 / x0 56, 9,206 compounds. |

| Post-hoc, Caecom1 (the platform build landed during this work) | KBase translations of 276551/10/1 (14,132): Caecom1_full hits for the 14,126 identical sequences plus a separate run for the 6 that differ → full chain | 3,620/3,620 BBH pairs identical to **21/1** (`genome2ref 25992/104/6`), same order. Draft = **22/1** (937 reactions, 413 genes), final = **24/1** (814 reactions, 381 genes, `=` 757 / `<=>` 57, 9,206 compounds), identical JSON. |

"Identical JSON" means equal after one normalization: integral floats are written as ints (Perl/JSON numerics, e.g. −1.0 against −1). It covers every reaction, compound, compartment, biomass and model-level field.

## 7. Caveats

- **Deployed fba_tools.** The run used `release` = b083384, per provenance. The Docker image's `data/Compounds.json` is assumed equal to the git blob (sha256 `02f0d670…`). Every inchikey/smiles value matched, which supports this.
- **BLAST+ 2.2.29 nondeterminism.** See Track B: a few near-threshold HSP lines can change between environments. The BBH map here matched the platform exactly.
- **Latest-version lookups.** Rerunning the app later could change results if the latest versions of `master_fungal_template_fix`, `FungalTemplate.genome`, the 13 GEMs, `NewKBaseModelTemplates/Fungi` or `kbase/default` change. All of them date from 2018–2020.
