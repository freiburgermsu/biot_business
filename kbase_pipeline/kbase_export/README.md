# kbase_export: curated cobra model → KBaseFBA.FBAModel (plus an edit_metabolic_model alternative)

This component answers the round-1 review finding (atp_harness, major): **"There is no way to take the curated models back to KBase."** The curated models are cobra JSON with rewritten ids. Their quarantines are (0,0) bounds, and the curated directions and the CFCMM graft are invisible to `gapfill_metabolic_model` and `run_flux_balance_analysis`.

`export_fbamodel.py` turns a curated cobra model, plus the KBase FBAModel it was loaded from, into a **`KBaseFBA.FBAModel` data dict ready for `Workspace.save_objects`**. It also writes the same edits as **fba_tools `edit_metabolic_model` parameters**, for use when a full save is not wanted.

All KBase access is **read-only**:
- `get_objects2` (full objects, or `included` paths only for the template and genome ids)
- `get_type_info`
- `get_object_info3`

Nothing is saved to KBase, no job is submitted, and the token is never printed. Reads are cached in `cache/` (gitignored).

## Usage

```bash
PY=~/Documents/py_venv/bin/python
cd kbase_pipeline/kbase_export
$PY export_fbamodel.py <cobra.json> <source_ref> <out.json> [--model-id ID] [--name NAME] \
      [--quarantine remove|zero_bounds] [--provenance-tsv LOG.tsv ...] [--no-genome-check]
$PY validate_export.py <cobra.json> <source_ref> <out.json> [--atp phchr|caecom|default|none] [--media-json M.json ...]
bash run_all.sh        # the 4 fixture-derived models below + selftest + summary (~3.5 min with Gurobi)
```

`<source_ref>` is the FBAModel the curated model was built from: 255060/31/1 for Phch4_2 and 255060/34/1 for Caesom1. For the new Track A genomes/models, pass the new model ref. The exporter takes `genome_ref`, `template_ref`, compartments, biomass composition fields, compound and reaction records and complex-based proteins from that object.

`--provenance-tsv` is optional and repeatable. It accepts any curation log with a `reaction` (or `id`) column: the atp_harness direction/audit/graft/greedy/Hfix logs, the hydrogenosome S2/S3 logs and the gapfill tables. It only annotates the sidecars with the reason for each change.

Library use:

```python
import export_fbamodel as ex
out, rep, stem = ex.export_file("../atp_harness/results/Phch4_2_curated_grafted_Hfix.json", "255060/31/1",
                                "out/Phch4_2.fbamodel.json")
# then, OUTSIDE this pipeline and only when you decide to save (this repo never does):
# ws.save_objects({"workspace": "<your ws>", "objects": [{"type": "KBaseFBA.FBAModel", "name": out["id"], "data": out}]})
```

## Outputs (`out/<stem>.*`)

| file | content |
|---|---|
| `<stem>.json` | FBAModel `data` dict (gitignored: about 5.7 MB) |
| `<stem>.removed_reactions.tsv` | Reactions at (0,0) removed from the export, with KBase id, cobra id, source direction, reason (notes + provenance logs), GPR and equation |
| `<stem>.changes.tsv` | Every difference from the source object (`direction_changed`, `stoichiometry_changed`, `gpr_changed`, `reaction_added`, `compound_added`, `compound_*_changed`, `biomass_added`/`_changed`). It also lists every curated property the FBAModel cannot carry (`exchange_bounds_not_exported`, `biomass_bounds_not_exportable`, `drain_bound_not_exportable`, `bounds_note`) |
| `<stem>.edit_metabolic_model.tsv` | The same edits as rows, keyed by the fba_tools parameter names |
| `<stem>.edit_metabolic_model_params.json` | `EditMetabolicModelParams`, without `workspace`/`fbamodel_id`/`fbamodel_output_id`, with `_comment` and `_limitations` keys. **Drop the `_`-prefixed keys before passing the dict to the fba_tools client.** Tracked: re-included by `kbase_export/.gitignore` |
| `<stem>.export_summary.json` | Counts (tracked) |
| `results/<label>_validation.json`, `_roundtrip_diffs.tsv`, `_atp_matrix_compare.tsv`, `_biomass_compare.tsv` | Validation of each export |
| `results/validation_summary.tsv`, `results/selftest.tsv` | Summary (4 models) and self-tests (22/22) |

## Mapping rules and the evidence for each

Sources read: cobrakbase `FBAModelBuilder` / `ModelReaction` / `ModelCompound` (`~/Documents/cobrakbase`); fba_tools master (`FBA.pm` createJobDirectory, `FBAModel.pm` edit_metabolic_model, `ModelReaction.pm` loadGPRFromString, `functions.pm`, `DB/FBAModel.pm`), fetched into the session scratchpad as data; the `KBaseFBA.FBAModel-15.0` typespec (`get_type_info`).

**Builder reuse.** cobrakbase's `ModelReaction._to_json` expects a cobrakbase `FBAModel` with `groups` and a `KBaseGenome`. It derives `reaction_ref` as `id[:-1]` (so `frxn13726_m`, which is not in the template) and writes `maxforflux`/`maxrevflux` from cobra bounds (see the bounds rule below for why that is wrong for fba_tools). The exporter therefore **patches the source object record by record**: unchanged fields, complexes and roles survive. It **reuses cobrakbase for everything it reads**: `_build_rxn_id`, `build_cpd_id`, `_get_gpr`/`_get_gpr_string`, `_get_reaction_constraints` (self-test 1), and `FBAModelBuilder` for the round trip.

- **KBase ids restored.**
  - Reactions: `notes['kbase_id']` when present, else the inverse of the full `load_kbase_model` rewrite. That rewrite strips the `R-`/`R_` prefix, turns `-` into `__DASH__`, applies md5 shortening above 120 characters and replaces bad characters with `_`. The inverse map is bijective on 255060/31/1 (2144 ids) and agrees with every curated `kbase_id` note (self-test).
  - Compounds: cobrakbase strips `M-`/`M_` (1717 of the 9209 compounds, e.g. `c140car-c_c0` → `M-c140car-c_c0`). This is inverted from `metabolites_remap`.
  - New ids (e.g. `frxn13726_m0`, `DEXEXO_DP2_e0`, `glucan_unit_e0`) are checked to round-trip unchanged.
- **direction from bounds.**
  - `>` if lb ≥ 0 < ub; `<` if lb < 0 ≥ ub; `=` if lb < 0 < ub.
  - When both bounds have the default magnitude (0 or |b| ≥ 1000), `maxforflux = maxrevflux = 1000000`. This is the sentinel the drafts use on all 2144/1780 reactions. fba_tools `FBA.pm` then uses `direction` with its default flux, and cobrakbase reads `direction` → ±1000.
  - Any other bound is written explicitly on **both** sides, because fba_tools writes an explicit bound `(-maxrevflux, maxforflux)` whenever either one is not 1000000. If only one side were explicit, its `maxrevflux == 1000000` branch would reset the lower bound to `-defaultMaxFlux` even for `>`.
  - The two curated `(0, 999999)` reactions per model (`rxn00077_m0`, `rxn00634_c0` / `rxn00077_c0`) are written as default `>`. They are logged as `bounds_note` and count as "normalised" in the round trip.
- **(0,0) reactions are REMOVED** (default) and listed in `removed_reactions.tsv`. `--quarantine zero_bounds` keeps them as `maxforflux = maxrevflux = 0` instead. fba_tools turns that into an explicit (0,0) bound (the `!= 1000000` branch). KBase itself stores this form: `frxn35348_m0` in 251530/107/1 has direction `?` and 0/0. Removal is the default because it is unambiguous for every consumer. **However, `gapfill_metabolic_model` can re-add a removed reaction that is in the template.** Check gapfill output against `removed_reactions.tsv`, or use `zero_bounds`.
- **Boundaries.**
  - `EX_*` is not FBAModel content: KBase and cobrakbase create one per e0 compound, and the media sets its bounds. Non-default curated EX bounds are listed as `exchange_bounds_not_exported`, so put them in a KBase Media.
  - `SK_`/`DM_` go to the typespec field **`drain_list` {cpd: [lb, ub]}**, which cobrakbase reads (ub > 0 → SK_ (0, ub); lb < 0 → DM_ (lb, 0); a (0,0) sink → none). **fba_tools' Perl `FBAModel` has no `drain_list` attribute.** It ignores the field (Moose without StrictConstructor) and would drop it on re-save, so on KBase the drains follow fba_tools' own biomass handling.
  - One-sided template reactions such as `rxn13782/3/4_c0` (` --> cpd17041/2/3`, protein/DNA/RNA synthesis) are ordinary modelreactions and are exported as such.
- **Biomass.**
  - Any `bio*` reaction (or one with `biomass_*` notes) that is not a source modelreaction goes to `biomasses`. `biomass_c0` and `biomass-SC5-notrace_c0` stay modelreactions, as in the source.
  - The source record is kept and `biomasscompounds` is rebuilt only if it changed.
  - New variants (`bio1_nosterol`, `bio1_ergosterol`) clone bio1's composition fields (dna/rna/protein/…; required by the typespec).
  - Biomass bounds cannot be stored: the curated `bio1` at (0,0) in the gapfilled Caecom1 model is logged as `biomass_bounds_not_exportable`. Choose the objective per FBA run.
- **New reactions** (graft, hydrogenosome, extracellular, gapfill) carry full stoichiometry in `modelReactionReagents`.
  - `reaction_ref` is `~/template/reactions/id/<base>_<cmp letter>` when that id is in the model's template (`NewKBaseModelTemplates/Fungi` → 12998/5/7). Otherwise it is `~/template/reactions/id/rxn00000_<letter>`, the convention the source already uses for 1413 custom reactions. (Correction, round-2 review: fba_tools `edit_metabolic_model` itself always writes `rxn00000_c`, whatever the compartment. Neither `rxn00000_*` nor `cpd00000` exists in template 12998/5/7, so these refs dangle exactly as the 1413 inherited ones do; the typespec check exempts them by design.)
  - `modelcompartment_ref` comes from the id suffix. `probability` comes from `ms_probability` or is 0.
  - All non-id cobra notes go into `string_attributes` as `curation_<key>`; for example `gpr_status`, `source`, `graft_role`, `quarantined_by` and `gapfill`.
- **New compounds** (e.g. H2/ferredoxin in m0, `glucan_unit_e0`, `ca_unit_SACA_e0`, `ca_unit_GFCA_e0`) get the curated formula and charge. `compound_ref` is `~/template/compounds/id/<base>` when the template has it, else `cpd00000` (the fba_tools rule). Non-integer pseudo-polymer formulas such as `C10.9H14.9O7.45` are passed through as strings (logged).
- **GPRs.**
  - When the curated GPR is logically equal to the source GPR, the source `modelReactionProteins` are kept **verbatim** (complex_ref, roles).
  - Otherwise the GPR is rebuilt in fba_tools `loadGPRFromString` layout: one protein per OR term of the absorbed DNF, one subunit per gene, `feature_refs ['~/genome/features/id/<gene>']`.
  - Gene ids are checked against the genome's feature, cds, mrna and non-coding ids (read with `included` paths). 0 are missing in all 4 exports.
- **Top level.** Everything else is copied from the source: `genome_ref`, `template_ref(s)`, `source`, `source_id`, `type`, `attributes`, `gapfillings`, `__VERSION__`, …. `id`/`name` come from `--model-id`/`--name`. Lists are sorted by id, so the export is deterministic (self-test: identical md5).

## edit_metabolic_model alternative

Use this when you would rather edit the existing KBase object than save a new one. The params JSON and the TSV follow fba_tools `FBAModel.pm::edit_metabolic_model` exactly:
- `reactions_to_remove` is a comma-separated string (`functions.pm` splits it on `,`, although the spec says list).
- `reactions_to_change` gives `change_reaction_id` + `change_reaction_direction` (`>`, `<`, `=`) and/or `change_reaction_gpr`.
- `reactions_to_add` gives id, compartment, name, direction and GPR. The UI has no equation field, so each new reaction's stoichiometry is given as `edit_compound_stoichiometry` rows. For template-backed ids, fba_tools loads the template reagents first, and the rows overwrite them and zero the ones absent from the curated reaction. For ids that are not in the template but match fba_tools' unanchored `/rxn\d+/` and exist in the template's biochemistry (489/6/13), fba_tools pre-loads the **biochemistry** reagents as `<cpd>_<biochem compartment><index>` (e.g. `rxn08173` added in m0 gets `cpd00002_c0` … `cpd00067_p0`); the rows zero those too (round-2 fix, see Review notes).
- `compounds_to_add`/`compounds_to_change` and the biomass sections follow the same parameter names.

**Validated locally:** `selftest.py` applies the params to the source object with a Python re-implementation of that Perl logic (template branch and biochemistry fallback). The result equals the full export in direction, stoichiometry and GPR for all reactions:
- Phch4_2 Hfix: 2124 reactions; 8 added (5 biochemistry-preloaded), 677 changed, 28 removed, 68 stoichiometry rows.
- Phch4_2 extracellular B: 2204 reactions; 91 added (69 template-backed, 7 biochemistry-preloaded), 754 changed, 116 stoichiometry rows, 12 compounds added.
- Caecom1_hydrogenosome: 1774 reactions; 26 added (9 template-backed, 14 biochemistry-preloaded), 547 changed, 105 stoichiometry rows, 5 compounds added (biomass variants not simulated; see below).

A negative control drops the biochemistry zero rows and confirms the simulation then disagrees on 3/5, 5/7 and 14/14 of those reactions.

This route cannot express:
- explicit (non-default) bounds;
- `drain_list`;
- biomass variants exactly: `biomasses_to_add` builds a biomass from the TEMPLATE biomass under an id fba_tools assigns (expected `bioN`), and template compounds missing from the curated variant cannot be zeroed offline;
- deleting the orphan modelcompounds that fba_tools creates while pre-loading template/biochemistry reagents (e.g. `cpd00067_p0` for `rxn08173_m0`). The zero rows take them out of the reactions, but the compound records stay in the edited object.

Each params JSON lists these in `_limitations`. Prefer the full save for every model: all four params files contain biochemistry-preloaded adds, and Caecom1 also has biomass variants.

## Validation (actual numbers, `run_all.sh`, 2026-11-12)

Models:
1. `atp_harness/results/Phch4_2_curated_grafted_Hfix.json` on 255060/31/1
2. `hydrogenosome_cc/results/Caecom1_hydrogenosome.json` on 255060/34/1
3. Secondary: `hydrogenosome_cc/results/Caecom1_hydrogenosome_gapfilled_bio1_ergosterol.json`
4. Secondary: `extracellular_gapfill_pc/models/Phch4_2_gapfilled_B_malt_minimal.json`. This model exercises the pseudo-compounds and the template-backed gapfilled reactions.

| model | exported rxns | removed (0,0) | added rxns | direction changes | stoich changes | GPR changes | new compounds | biomasses |
|---|---|---|---|---|---|---|---|---|
| Phch4_2_curated_grafted_Hfix | 2124 | 28 | 8 (CFCMM graft) | 677 | 11 (quinone merge, Hfix) | 0 | 0 | bio1 |
| Caecom1_hydrogenosome | 1774 | 32 | 26 | 546 | 0 | 2 | 5 | bio1, bio1_ergosterol, bio1_nosterol |
| Caecom1 …gapfilled_bio1_ergosterol | 1835 | 34 | 89 | 545 | 0 | 2 | 11 | same 3 |
| Phch4_2_gapfilled_B_malt_minimal | 2204 | 31 | 91 | 753 | 11 | 1 | 12 (incl. glucan_unit, ca_unit_SACA/GFCA) | bio1 |

**(1) Round trip.** Each export was rebuilt with cobrakbase through `biot_model_tools.load_kbase_model` (the same id rewrite as every pipeline model).

All 4 models agree on:
- 0 missing or extra reactions;
- 0 bound mismatches;
- 0 stoichiometry mismatches;
- 0 GPR logic mismatches;
- 0 biomass mismatches;
- 0 drain mismatches;
- 0 formula, charge or compartment mismatches;
- identical EX_ id sets.

Expected differences:
- 2 bounds per model normalised from 999999 to 1000.
- GPR strings that differ only in term order: 0 / 8 / 8 / 9.
- EX bounds, which are media.

**(2) ATP matrix.** The matrix (`bt.run_atp_matrix`) is identical on the curated and round-tripped models in every condition:
- Phch4_2 models: 4 ETC variants × 5 conditions = 20. Hfix values: 30 / 22 / 12 / 4 glucose aerobic, 2 anaerobic, 0 without carbon, acetate 0 (`substrate_not_catabolized`).
- Caecom1 models: the 5 hydrogenosome_cc conditions.

**Growth** is identical in 17/17 checks:
- Phch4_2 B: 1.85912 on `media/out/MaltExtract_aerobic.json` and 1.40279 on `04B_minimal_medium.json`. These equal extracellular_gapfill_pc's `run_meta.json` values (1.859124 / 1.402786).
- Caecom1 gapfilled: 0.0558366 for bio1_ergosterol and bio1_nosterol with the model's stored bounds.

**(3) Typespec** (`KBaseFBA.FBAModel-15.0`; `jsonschema.Draft4Validator` against `get_type_info()['json_schema']`; KIDL schemas are draft-04 style). All 4 exports pass:
- 0 schema errors;
- all required top-level and nested fields present;
- 0 None/NaN values;
- 0 duplicate ids;
- 0 dangling intra-object `~/` references (reagent, biomass and drain compounds; compound and reaction compartments);
- 0 feature refs missing from the genome;
- `genome_ref` resolves (`get_object_info3`): 255060/12/1 and 255060/3/1, both `KBaseGenomes.Genome-11.1`;
- `template_ref` `NewKBaseModelTemplates/Fungi` resolves to 12998/5/7.

The negative controls in `selftest.py` show that the checks fail when they should. A missing `direction`, a string charge, a dangling compound ref, a doubled coefficient, a flipped direction and an erased GPR are each detected.

## Limits and open points

- **Inherited `reaction_ref`s not in the template**: 229 (Phch4_2) and 138 (Caecom1) source reactions point to template ids that 12998/5/7 does not contain (e.g. `rxn01652_m`). There are also 1413 `rxn00000_*` refs, which is the KBase custom-reaction convention. These come unchanged from the KBase-saved drafts, which were built from `master_fungal_template_fix` 25992/245/2 while `template_ref` names `NewKBaseModelTemplates/Fungi`. The exporter does not change them. If fba_tools dereferences one, for example under `make_model_rxns_reversible` in gapfilling, the drafts would fail the same way.
- **Not verified on KBase**: no save and no fba_tools run were made (by rule). Everything above is local. fba_tools behaviour is inferred from its source code: bounds from `direction` + 1000000 sentinels, `drain_list` ignored, edit semantics. Before relying on a full save in narrative 276551, save one export, run `run_flux_balance_analysis` on the ATP-test medium, and compare it with `results/*_atp_matrix_compare.tsv`. That is a user action.
- **fba_tools defaultMaxFlux** (not 1000) applies to the sentinel reactions on KBase. Yields per carbon are unaffected while carbon uptake is bounded.
- **Biomass ids** are kept as in the curated model (`bio1_nosterol`, `bio1_ergosterol`). Whether fba_tools `target_reaction` finds a biomass whose id is not `bioN` was not verified. If it does not, renumber them to `bio2`/`bio3` before saving; the export is otherwise unchanged.
- Biomass bounds, EX bounds and cobra-only state (objective, solver) are not carried. They are listed in `changes.tsv`.
- cobra notes on new compounds go to `string_attributes` as `curation_*`; on existing records they are merged into `string_attributes`.
- **ATP or growth agreement here is a fidelity check, not a benchmark result.** No constraint was changed by this component.

## Files

| file | role |
|---|---|
| `export_fbamodel.py` | Library + CLI (export, sidecars, edit params) |
| `validate_export.py` | Round trip, ATP matrix, growth, typespec checks |
| `fetch_typespec.py` | Caches `get_type_info('KBaseFBA.FBAModel')` (read-only) |
| `selftest.py` | 22 self-tests including negative controls and the edit-route simulation (3 models) |
| `summarize.py` | `results/validation_summary.tsv` |
| `run_all.sh` | Everything above on the 4 fixture-derived models |

## Review notes

### Round 2 adversarial verification (2026-11-12)

Re-ran `run_all.sh`: the 4 FBAModel exports, all sidecars and all result TSVs were byte-identical to the builder's run (md5 of the exports unchanged). An independent checker that does not use cobrakbase was run on all 4 exports. It parsed the dicts with fba_tools `FBA.pm` bound semantics (fetched from kbaseapps/fba_tools master) and found:
- 0 bound, stoichiometry or GPR mismatches against the curated models, and 0 compound formula, charge or compartment mismatches (9209 to 9221 compounds; the source's `*` formula counts as none);
- removed_reactions.tsv equal to the curated (0,0) set;
- every feature ref present as a `gene` ID in the JGI GFF3;
- closed-system ATP/NADH/NADPH regeneration of 0 in every compartment;
- glucose ATP 30 / 2 / 0 for Phch4_2 (aerobic / anaerobic / no carbon) and 4 / 4 / 0 for Caecom1, identical curated vs export.

**Fixed (clear-cut bug, edit route only; the full FBAModel export is unchanged):**
- **What was wrong:** `edit_metabolic_model_params` zeroed only template-preloaded reagents. fba_tools `FBAModel.pm` `edit_metabolic_model` (reactions_to_add) falls back to `$self->template()->biochemistry()->getObject("reactions", $id)` when `<base>_<letter>` is not in the template and the id matches the unanchored `/rxn\d+/`. It then pre-loads the biochemistry reagents with id `<cpd>_<biochem compartment><index>` and creates any missing modelcompound.
- **Effect:** the edit route would have given 5 (Hfix), 7 (B) and 14 (Caecom1) added reactions wrong stoichiometry on KBase. For example, the grafted ATP synthase `rxn08173_m0` would have kept c0 ATP/ADP/Pi/H2O next to the m0 ones, plus an orphan `cpd00067_p0`.
- **Why the old test missed it:** `selftest.apply_edits` modelled only the template branch, so "equals the full export" was not backed for these reactions.
- **Fix:**
  - `template_index` now also reads the template's `biochemistry_ref` reactions (read-only, cached).
  - `fba_tools_preloaded_reagents` reproduces both pre-load branches, and zero rows are emitted for all pre-loaded reagents that are absent from the curated reaction.
  - Orphan compounds and repeated reagents go into `_limitations`.
  - The self-test simulation models the biochemistry branch, now covers Caecom1 too, and has a negative control.
- **Result:** 22/22 self-tests pass.

**Judgment calls, not changed:**
- The README previously called `rxn00000_<letter>` "the fba_tools rule". fba_tools writes `rxn00000_c`. This is corrected above; the export keeps the per-compartment form the drafts use.
- `bounds_to_kbase` writes a negative `maxrevflux` for forced flux (lb > 0). No reaction in the 4 models uses it (0 `explicit_bounds`/`forced_flux` rows), so this branch is untested on KBase.
- The H+ and charge imbalances are inherited and identical in curated and exported models, so they are not exporter defects:
  - free H+ production/consumption in a closed system (c0/m0/e0/...);
  - 714 / 559 / 593 / 765 element- or charge-unbalanced reactions (using the formulas in the exported compounds), e.g. charge-only imbalances in the draft ATP synthases `R-ATPS_c0` and `R-ATPSYN-...`.
- The new extracellular pseudo-reactions are H- or charge-unbalanced as written (`DEXENDO_DP4_e0` H+4, `DEXEXO_DP2_e0` H-2, `CADEAC_*` charge 1.8/2.45). This is for extracellular_gapfill_pc to review.

### End-to-end rerun edits (top-level `run_all.sh`, 2026-11-12)
- Step 3 (`Caecom1_hydrogenosome_gapfilled_bio1_ergosterol`) now runs only if its input exists, like step 4. Its input
  comes from the round-1 `hydrogenosome_cc/scripts/gapfill_cc.py`, which is superseded and no longer regenerated, so a
  run from empty outputs stopped at this step under `set -e`.
- New step 5 exports and validates the **round-2 final models**, which are the current deliverables:
  `extracellular_gapfill_pc/models/Phch4_2_pc_final.json` (on 255060/31/1; media MaltExtract_aerobic and
  MaltExtract_aerobic_gapfill; provenance from `results/pc_chain/*` change logs) and
  `hydrogenosome_cc/results/Caecom1_cc_final_bio1_nosterol.json` (on 255060/34/1; MaltExtract_anaerobic and
  MaltExtract_anaerobic_gapfill; provenance from the atp_harness and CC_* logs). Each runs only if its model exists.
- `selftest.py` skips the B-model checks when `Phch4_2_gapfilled_B_malt_minimal.json` (legacy, not regenerated) is absent.
- `selftest.py`: the edit-route simulation of the gapfilled + extracellular P. chrysosporium case now uses
  `Phch4_2_pc_final` (round 2) instead of the legacy `Phch4_2_gapfilled_B_malt_minimal`, which nothing regenerates. With
  the legacy model absent the check FAILED ("input missing") and stopped `run_all.sh`.

### Integration export round (2026-11-19): full-gene final models for narrative 276551
New options; their defaults leave every earlier export byte-identical, and `selftest.py` passes 22/22:
- `source_ref` may be a **local FBAModel file**. Use `--source-label` for the Track A v2 full drafts.
- `--zero-biomass remove` leaves a (0,0) biomass out of the export.
- `--template-ref 12998/5/7` pins `template_ref` and `template_refs`.
- `--keep-biomass ID [--rename-biomass bio1]` keeps a single biomass, so each Caecom1 C2 variant gets its own object whose objective is fba_tools' default `bio1`. The removed biomasses are listed in `<stem>.biomass_selection.tsv`.
- `--gpr-layout as_curated` makes rebuilt proteins keep logically redundant AND clauses, so every curated gene appears. Example: the P2 F1Fo GPR of `rxn08173_m0`. Logic and min/max expression scores are unchanged.
- The model actually exported is written to `<stem>.curated_input.json` for validation.
- A renamed biomass carries its new `name` into the export.

The drivers, the validation (round trip, typespec, chain-native ATP matrix and growth, KBase Media semantics), the Media and expression staging files and the `save_objects` payloads are in `../integration/export/`. Start from `SAVE_PLAN.md` there. Nothing was saved to KBase.

## Offline validation (2026-11-19, `integration/run_full.sh`)
`validate_export.typespec_check(..., genome_info=None)` takes an optional cached `get_object_info3` record for `genome_ref`.
- **Behaviour.** If `genome_info` is given, the live read-only call is skipped. `integration/export/validate_exports.py` passes the record cached by `kbase_readonly_checks.py` (`checks/kbase_readonly_checks.json`), so the export validation also runs on poplar, where there is no token. The `genome_ref_type` / `genome_ref_name` values are unchanged.
- **Default.** Without `genome_info`, the behaviour is as before.

