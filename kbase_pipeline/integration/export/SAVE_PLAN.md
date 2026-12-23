# Save plan: narrative 276551 (workspace id 276551)

> **2026-12-23: the v4 save is DONE.** Eight objects were saved with `save_payloads.py` and read back byte-identical:
> Media `MaltExtract_aerobic` **276551/32/2** and `KirkDefined_aerobic` **49/2** (thiamine cap 0.02), FBAModel
> `Phchr4_2_pc_full_final` **42/3** (v4: r-14-hm blocked + 4 KEGG-reaction gene links), the four Caecom1 variants
> **43/2, 44/2, 45/2, 46/2** and the new recommended variant `Caecom1_cc_full_final_bio1_tetrahymanol_hemin` **50/1**.
> Record: `save_results.json`; functional re-check of the saved objects: `results/verify_saved.json`. The sections below
> describe the earlier, already-completed saves.
>
> **Caecom1 is built by `v2/` only.** On 2026-12-23 the superseded v1 Caecom1 **payload files** were deleted from
> `payloads/` and their rows removed from `payloads/payload_manifest.json` and `out/build_manifest.json`, and
> `build_exports.py` now skips the v1 Caecom1 jobs unless `BIOT_EXPORT_CC_V1=1`, so a plain run cannot rebuild v1 content
> over the current objects. The v1 `out/Caecom1_*` sidecar tables are kept for reference; they are no longer in either
> manifest.

Everything in this folder was prepared and validated locally. **Nothing has been saved to KBase and no job was run.**
The only KBase calls were read-only: `get_type_info`, `get_object_info3`, `list_objects`, `get_workspace_info`, and the cached `get_objects2` reads of the template and genome feature ids. The orchestrator does the saves.

**Rerun 2026-11-19 (`integration/run_full.sh`, see `../RESULTS_FULL.md` section 1).** Everything in this folder (`inputs/`, `out/`, `media/`, `staging/`, `results/`, `payloads/`) was regenerated on poplar from empty outputs, twice (seeds 0 and 4242), with byte-identical results.
- **What changed against the previous version of this plan:**
  - The Phchr4_2 curated input md5 changed through the relative `source_file` note.
  - Its `meta.curated_input_md5` and payload md5 changed accordingly.
  - `staging/expression_manifest.json` now reports the 818 exported genes. The earlier file reported 814, because it was built before the final export.
- **What did not change:** every other payload, and every validation number.

## v4 save (2026-12-23): DONE - thiamine decision, gene links, and the five Caecom1 variants

The user's decisions of 2026-12-23 (`../pc/README.md` "Version 4"; `../cc/README.md` "Version 3"). Built with
`build_exports.py --org Phchr4_2`, `build_media.py`, `validate_exports.py --org Phchr4_2`,
`build_payloads.py --only Phchr4_2_pc_full_final,MaltExtract_aerobic,KirkDefined_aerobic` and, for Caecom1, the `v2/`
scripts (now reading `cc/results_v3` and `cc/models_v3`). Saved with
`save_payloads.py <name>=<expected live ref> ... --execute`, which refuses to write unless every payload md5 matches its
manifest and every name still resolves to the version it is replacing.

| object | type | saved as | payload md5 | bytes | saved (UTC) |
|---|---|---|---|---|---|
| MaltExtract_aerobic | KBaseBiochem.Media-4.2 | **276551/32/2** | eff9a0a287e558a6735a5af3dcdda3d7 | 8,920 | 2026-12-23T17:18:31+0000 |
| KirkDefined_aerobic | KBaseBiochem.Media-4.2 | **276551/49/2** | 9932988fc03e2c7df245eebd7edeb9bf | 3,738 | 2026-12-23T17:18:33+0000 |
| Phchr4_2_pc_full_final | KBaseFBA.FBAModel-15.0 | **276551/42/3** | 84d7d51dcce938f3ee7933edaf341b04 | 5,369,045 | 2026-12-23T17:18:35+0000 |
| Caecom1_cc_full_final_bio1_nosterol_noheme | KBaseFBA.FBAModel-15.0 | **276551/43/2** | e97fdefee74ddf72cee6400cab14e89f | 2,415,797 | 2026-12-23T17:18:37+0000 |
| Caecom1_cc_full_final_bio1_nosterol_hemin | KBaseFBA.FBAModel-15.0 | **276551/44/2** | 3eb8713a5fc79002ee82d0e15ead3c12 | 2,414,709 | 2026-12-23T17:18:39+0000 |
| Caecom1_cc_full_final_bio1_ergosterol_noheme | KBaseFBA.FBAModel-15.0 | **276551/45/2** | ddf766d2b5ec005cf354fda99c82ae46 | 2,415,981 | 2026-12-23T17:18:40+0000 |
| Caecom1_cc_full_final_bio1_ergosterol_hemin | KBaseFBA.FBAModel-15.0 | **276551/46/2** | 450c656771eab435c86694aa68143001 | 2,414,820 | 2026-12-23T17:18:42+0000 |
| Caecom1_cc_full_final_bio1_tetrahymanol_hemin | KBaseFBA.FBAModel-15.0 | **276551/50/1** | 338af37248ea7c798804d1ddf7a441d7 | 2,415,630 | 2026-12-23T17:18:44+0000 |

- **Every object was read back from the workspace and is byte-identical to the payload** (`save_payloads.py` prints this
  per object; record in `save_results.json` with a `version_note` each).
- **Functional re-check of what the workspace now holds** (`results/verify_saved.json`, written by `verify_saved.py`,
  read-only): Phchr4_2 42/3 on Media 32/2 and 49/2 gives 1.597009 and 1.200411 h-1, **0 on both media without thiamine**,
  30 ATP per glucose on ATP_glc_aerobic, the 4 new gene links present and r-14-hm absent; the five Caecom1 objects give
  0.450543-0.453057 h-1 and 4.0 ATP per glucose anaerobically, each with its gene_1119 link.
- **Users must select Media 32/2 / 49/2**, not version 1: with the old caps the v4 model grows at 0.00428 / 0.216245 h-1.
- Curated inputs: Phchr4_2 md5 **1b9258fbf70214243f2bca1c5efdc51d** (v3 input kept as
  `inputs/superseded/Phchr4_2_pc_full_final_v3_unsaved.json`); Caecom1 from `cc/models_v3/`.

## v3 save (2026-11-24): Phchr4_2 version 3 (KOfam EC-exact GPRs)

Phchr4_2 v3 (`../pc/README.md`, section "Version 3") = v2 + GPRs on 9 previously gene-less gapfilled reactions (KOfam EC-exact rule, task T3); reactions, bounds and stoichiometry are those of v2, and every ATP / growth / scenario value is unchanged. Exported, validated and packed locally on 2026-11-24 with `build_exports.py --org Phchr4_2`, `validate_exports.py --org Phchr4_2`, `build_payloads.py --only Phchr4_2_pc_full_final`; every other payload is unchanged. Nothing was saved and no job was run.

| object | type | action | payload md5 | payload bytes | local checks |
|---|---|---|---|---|---|
| Phchr4_2_pc_full_final | KBaseFBA.FBAModel-15.0 | NEVER SAVED: superseded by v4, which became 276551/42/3 on 2026-12-23 | 0fb20a1bb6da17b45c4f186a2d26982c | 5,367,781 | round trip PASS (stoichiometry / bounds / formula / charge / GPR-logic mismatches 0), typespec PASS (jsonschema errors 0, 833 feature refs all in 276551/7/1), ATP matrix 24/24 identical (CI glucose 30), s9 scenario grid 48/48 identical and equal to `pc/results_v3`, KBase-Media checks 8/8 equal |

- Curated input `inputs/Phchr4_2_pc_full_final.json`: md5 **75c10763e8d966988b3d932e6b8c166b** (poplar `pc_v3a`, PYTHONHASHSEED 0; `pc_v3b`, 4242, identical). v2 input kept as `inputs/superseded/Phchr4_2_pc_full_final_v2_276551_42_2.json` (e692364f5eb9c248eadd481315cecb7b).
- Export `out/Phchr4_2_pc_full_final.fbamodel.json`: md5 05057622c22f1c47ade271a908612766, 1,328 reactions (35 (0,0) removed), 9,221 compounds, **833 features** (v2: 822; +11 genes from the new GPRs). Rebuilding gives the same export and payload md5 (`../pc/diagnostics/v3/export_logs/md5_first.txt`, `md5_second.txt`).
- `payloads/payload_manifest.json` still reports `name_exists_in_ws_276551 = false` (cached 2026-11-19 listing); the object exists as 276551/42/2, so the save creates version 3.
- No Media and no Caecom1 object changes: the v3 scan of every gene-less reaction in the 5 Caecom1 v2 models found no further EC-exact gene (`../cc/README.md`, v3 completeness check), so the Caecom1 v2 payloads in `v2/payloads/` stand as they are.
- After saving (a KBase job, user decision): `run_flux_balance_analysis` on Phchr4_2_pc_full_final with media ATP_glc_aerobic and target rxn00062_c0 should give 30, as for v2.

## v2 save (2026-11-20): Phchr4_2 version 2 + one new Media

Phchr4_2 v2 (`../pc/README.md`, section "Version 2"; decisions D1–D3) was exported, validated and packed by the scripts of this folder, run locally on 2026-11-20 with `--org Phchr4_2` / `--only`, so **every other payload and every Caecom1 file is unchanged**. Nothing was saved and no job was run.

| object | type | action | payload md5 | payload bytes | local checks |
|---|---|---|---|---|---|
| Phchr4_2_pc_full_final | KBaseFBA.FBAModel-15.0 | save under the same name: **becomes 276551/42/2** (v1 = 276551/42/1, saved 2026-11-19) | 432d2c3b8f86d78033ac15540cedfa84 | 5,361,420 | round trip PASS (formula / charge / bounds / GPR logic mismatches 0), typespec PASS (jsonschema errors 0, 822 feature refs all in 276551/7/1), ATP matrix 24/24 identical (CI glucose 30), s9 scenario grid 48/48 identical and equal to `results_v2`, KBase-Media checks 8/8 equal |
| KirkDefined_aerobic | KBaseBiochem.Media-4.2 | new | b97e3fbab4a3abf32dd6750eec1f3311 | 3,732 | 21 compounds, all in Biochemistry 489/6/15; KBase <-> cobra bounds equal the chain JSON; same values as the staging TSV `media/out/KirkDefined_aerobic.tsv` (md5 1b20ca0535adba381ca6484ae7df7dec) |

- Curated input `inputs/Phchr4_2_pc_full_final.json`: md5 **e692364f5eb9c248eadd481315cecb7b** (poplar `pc_v2c`, PYTHONHASHSEED 0; the PYTHONHASHSEED 4242 run `pc_v2d` gives the same md5). v1 input kept as `inputs/superseded/Phchr4_2_pc_full_final_v1_276551_42_1.json` (471866fe03ee10de2ef4439369b1c9cc).
- Export `out/Phchr4_2_pc_full_final.fbamodel.json`: md5 e8569e3bbe8183a59fde86f065bd45c0, 1,328 reactions (35 (0,0) reactions removed), 9,221 compounds, 822 features. Rebuilding gives the same export and payload md5.
- The exporter writes the cobra model's formula where it differs from the Track A draft record (`out/*.changes.tsv`, 7 `compound_formula_changed`): cpd00155 (glycogen) c0/e0/v0/z0 C24H42O21 -> C6H10O5; M-GLC_c0, M-GLCe_e0, M-dglc-e_e0 null -> C6H12O6. bio1 carries 1.430104 cpd00155_c0.
- `payloads/payload_manifest.json` reports `name_exists_in_ws_276551 = false` for both, because `checks/kbase_readonly_checks.json` is the 2026-11-19 listing, taken before the v1 save. Phchr4_2_pc_full_final exists (276551/42/1, `save_results.json`); saving the payload creates version 2. KirkDefined_aerobic is new.
- `media/media_manifest.json` gains the KirkDefined_aerobic row; the 15 existing `media/*.media.json` are byte-identical.
- Not rebuilt: `staging/` (the expression matrix is already imported as 276551/47/1; `expression_manifest.json` still reports the 818 genes of the v1 export, the v2 export has 822).
- After saving (a KBase job, so a user decision): `run_flux_balance_analysis` on Phchr4_2_pc_full_final with media ATP_glc_aerobic and target rxn00062_c0 should give 30. The local round trip on the KirkDefined_aerobic Media dict gives bio1 = 1.199399 (KBase's FBA defaults for sinks and drains may differ).

## 1. What to save

There are 20 Workspace objects, saved with `Workspace.save_objects`, and 1 staging import.

- None of the 20 names exists in ws 276551 today. The listing (2026-11-19) holds 16 objects; see `checks/kbase_readonly_checks.json`.
- The user's permission on ws 276551 is `a` (admin).
- Each payload file is the **complete `save_objects` params dict**:

```python
{"id": 276551, "objects": [{"type": ..., "name": ..., "data": ..., "meta": ..., "provenance": [...]}]}
```

Pass it to `save_objects` unchanged:

```python
import json, os, cobrakbase                    # or any Workspace client; the token stays local
ws = cobrakbase.KBaseAPI(open(os.path.expanduser("~/.kbase/token")).read().strip()).ws_client
for name in ORDER:                             # ORDER = the "name" column of sections 1a then 1b, top to bottom
    p = f"kbase_pipeline/integration/export/payloads/{name}.save_objects.json"
    info = ws.save_objects(json.load(open(p)))[0]
    print(name, f"{info[6]}/{info[0]}/{info[4]}", info[2], info[9])
```

Before saving, the orchestrator should confirm that each payload's md5 matches the table. `payloads/payload_manifest.json` lists the same values.

**Save order.** Media first, then the models. The models do not reference the Media objects, so the order only matters for convenience: the Media should exist before anyone runs FBA.

### 1a. KBaseBiochem.Media-4.2 (15 objects)

All compound refs are `489/6/15/compounds/id/<cpd>`. 489/6/15 is the current default Biochemistry, which is what a TSV import would stamp. Every id was checked against the 489/6/15 compound list.

| name | use | n cpd | data bytes | payload bytes | payload md5 |
|---|---|---|---|---|---|
| MaltExtract_aerobic | simulation (Phchr4_2) | 57 | 8,334 | 8,912 | c74083acdb05c2cb220779f42d95ebaf |
| MaltExtract_anaerobic | simulation (Caecom1 nosterol_noheme) | 57 | 8,336 | 8,920 | 0c0c8d49ad14017a599a3b8b6c2a83cf |
| MaltExtract_aerobic_gapfill | gapfill only (Phchr4_2) | 57 | 8,287 | 8,883 | 7609d1104e516a9dc48d7a591a0cb350 |
| MaltExtract_anaerobic_gapfill | gapfill only (Caecom1 nosterol_noheme) | 57 | 8,289 | 8,891 | a428cb8029d14ba2f5064fff393d03c4 |
| MaltExtract_anaerobic_ergosterol | simulation, Caecom1 ergosterol_noheme | 58 | 8,508 | 9,296 | f2ba261d842b362d5589a69edd6d3661 |
| MaltExtract_anaerobic_hemin | simulation, Caecom1 nosterol_hemin | 58 | 8,487 | 9,260 | 1e2dd4442cdeba904bae301cb7a6d3ea |
| MaltExtract_anaerobic_ergosterol_hemin | simulation, Caecom1 ergosterol_hemin | 59 | 8,659 | 9,562 | 55bec5fe09343663938b8e8cf991aebb |
| MaltExtract_anaerobic_gapfill_ergosterol | gapfill only, Caecom1 ergosterol_noheme | 58 | 8,461 | 9,267 | 7dafbc2924337970ab1cf424692dff11 |
| MaltExtract_anaerobic_gapfill_hemin | gapfill only, Caecom1 nosterol_hemin | 58 | 8,440 | 9,231 | c5b711b5cb4f624e68df7862f85c0f2f |
| MaltExtract_anaerobic_gapfill_ergosterol_hemin | gapfill only, Caecom1 ergosterol_hemin | 59 | 8,612 | 9,533 | 7032c2a551579f32f6755e6642d0f601 |
| ATP_glc_aerobic | ATP test | 11 | 1,707 | 2,269 | e2d40ca1e24cf95aaae8afe7cc4a0a7f |
| ATP_glc_anaerobic | ATP test | 11 | 1,712 | 2,280 | 14094b9213d25bd99197bf7b8351954a |
| ATP_nocarbon | ATP test (aerobic on purpose) | 10 | 1,562 | 2,115 | 2b84eea123dc413994c32bc8efe1a1bf |
| ATP_acetate_aerobic | ATP test | 11 | 1,717 | 2,291 | 10c470e3dfe76847ffd5a2377d24f115 |
| ATP_acetate_anaerobic | ATP test | 11 | 1,722 | 2,302 | 528edd13c07b17c4c7c2cc2e94b65920 |

**Alternative route for Media: staging import.** Run `kb_uploadmethods.import_tsv_excel_as_media_from_staging` with `staging_file_subdir_path=<file>` and `media_name=<name>`. Use exactly the names above.
- The 9 standard media use `kbase_pipeline/media/out/<name>.tsv`.
- The 6 Caecom1 supplement media use `media/<name>.tsv` here.

That route stores the same numbers (`build_media.py` checks `same_values_as_staging_tsv`). The `save_objects` payloads remain the primary route, because they also carry `isAerobic`, `source`, `meta` and provenance.

### 1b. KBaseFBA.FBAModel-15.0 (5 objects)

| name | genome_ref | reactions | removed (0,0) | compounds | features (gene_N) | data bytes | payload bytes | payload md5 |
|---|---|---|---|---|---|---|---|---|
| Phchr4_2_pc_full_final | 276551/7/1 | 1,310 | 34 | 9,221 | 818 | 5,333,713 | 5,334,754 | 6210cd331e9307a7f50e13d4b992e78e |
| Caecom1_cc_full_final_bio1_nosterol_noheme | 276551/10/1 | 957 | 30 (+4 biomasses) | 1,646 | 546 | 2,341,031 | 2,342,179 | c96b5a120a5d5e1b1e10f5143d4d6f66 |
| Caecom1_cc_full_final_bio1_nosterol_hemin | 276551/10/1 | 957 | 30 (+4 biomasses) | 1,646 | 546 | 2,341,147 | 2,342,291 | c261ac3b384faa6b47f504c4c1684f2d |
| Caecom1_cc_full_final_bio1_ergosterol_noheme | 276551/10/1 | 955 | 30 (+4 biomasses) | 1,645 | 546 | 2,339,178 | 2,340,334 | 933e45a856e31e64bf7d031aa0770e6b |
| Caecom1_cc_full_final_bio1_ergosterol_hemin | 276551/10/1 | 956 | 30 (+4 biomasses) | 1,646 | 546 | 2,340,486 | 2,341,638 | c4340bcb315dda42b3aca120c1ea87cb |

All payloads are in `payloads/<name>.save_objects.json`.

For every model:
- `template_ref` and `template_refs` are `12998/5/7`. `NewKBaseModelTemplates/Fungi` resolves to that version (`get_object_info3`, 2026-11-19).
- `data.id` and `data.name` equal the object name.
- `meta` holds the organism, genome and template refs, the md5 of the curated input, the number of removed reactions, the local validation result and the biomass objective.
- `provenance[0].input_ws_objects` is `[genome_ref, "12998/5/7"]`.

### 1c. Staging import: expression matrix (Phchr4_2)

1. Upload `staging/Phchr4_2_expression_log2tpmlike.tsv` to the user's staging area. It is byte-identical to `expression/out/`: md5 023cec1bc567fda2965c4f46458813c3, 545,063 bytes.
2. Run `kb_uploadmethods.import_tsv_as_expression_matrix_from_staging` with:

| param | value |
|---|---|
| `staging_file_subdir_path` | `Phchr4_2_expression_log2tpmlike.tsv` |
| `matrix_name` | `Phchr4_2_expression_log2tpmlike` |
| `genome_ref` | `276551/7/1` |
| `data_type` | `log2_level` |
| `data_scale` | `1.0` |
| `fill_missing_values` | `0` |
| `workspace_name` | the name of ws 276551 (`freiburgermsu:narrative_1794513658420`) |

**Contents.**
- Rows: 11,811 DESeq2 `gene_N` ids, all of them `features[].id` of 276551/7/1. The importer drops unmatched rows silently; there are 0.
- Columns: `blank SACA GFCA cellulose`.
- 0 missing values; range 0 to 15.38.
- The value is log2(TPM-like + 1). TPM-like is the DESeq2 GLM-fitted group mean (replicate weights 5:4:5:5), divided by transcript length, with one global scaling across all 4 conditions (expression/README section 1).
- The chain's E-Flux and GIMME read the linear file `expression/out/Phchr4_2_expression_tpmlike_linear.tsv`. This log2 file equals log2(linear + 1) to within 7.4e-6, which is the 6-decimal rounding.
- 445 genome features are absent from the DESeq2 table.
- Of the 818 genes in the exported model, 1 has no expression value (gene_4502).

**Caveats.**
- `data_type` and `data_scale` are only stored; no value is transformed.
- The app sits in the NMS "inactive" category, so it may be missing from the app panel.
- fba_tools 2.2.1 very likely applies no expression data in `run_flux_balance_analysis` (expression/README section 2). E-Flux and GIMME stay local (`integration/pc` s9).
- The import is a KBase write. It is listed here for the orchestrator; it was not run.

**Alternative (secondary record).** `expression/out/Phchr4_2_expression_tpmlike_linear.tsv` with `data_type=untransformed`, `data_scale=1.0`. These are the same values on the linear scale, as used by the chain.

## 2. What is in each FBAModel and how it was built

`build_exports.py` calls `kbase_export/export_fbamodel.py`, extended this round.

**Curated inputs.**
- Phchr4_2: `inputs/Phchr4_2_pc_full_final.json`, md5 471866fe03ee10de2ef4439369b1c9cc. This is the round-3 model with the cysteine fix (growth 0.612993), regenerated by `../run_full.sh` (poplar `full_run3`; `full_run4` is identical).
  - It equals the earlier input (poplar `verify6`, md5 f7bdfd2b71e3177b1006bafe36135c94) except for the model-level `source_file` note, which is now a relative path.
  - The superseded round-2 copy was moved to `inputs/superseded/`.
- Caecom1: `../cc/models/Caecom1_cc_full_final_<variant>.json`. Each is md5-identical to poplar `cc/results/models/`:

| variant | md5 |
|---|---|
| nosterol_noheme | db88cca8… |
| nosterol_hemin | 19348874… |
| ergosterol_noheme | 13b4da8f… |
| ergosterol_hemin | 56d7015d… |

**Source record.** The Track A v2 full-gene drafts `trackA_v2/results/full/<org>_full.fbamodel.json` supply genome_ref, compartments, compound records, KBase ids and complex-based proteins. They are the drafts the chains loaded: 1,195 and 830 reactions. They differ from the platform objects 276551/15/1 and 24/1 (1,192 and 814 reactions), which were built from KBase translations, not from the JGI full proteome.

**Directions.**
- `direction`, `maxforflux` and `maxrevflux` come from the curated bounds.
- Default bounds get the 1000000 sentinel.
- 3 Phchr4_2 bounds of 999999 (`H2Otm_c0`, `rxn00077_m0`, `rxn00634_c0`) and 2 per Caecom1 model are written as the default and logged as `bounds_note`.
- Changed directions relative to the draft: 588 (Phchr4_2) and 440 (Caecom1).

**(0,0) reactions are removed.** Each model has a sidecar listing them with the curation reason: `out/<name>.fbamodel.removed_reactions.tsv`.
- Phchr4_2: 34, including the quarantined native ETC duplicates, closed quinone reactions and rxn38902/38903.
- Caecom1: 30 per variant, including blocked respiration, namespace mis-mappings and rxn38902/38903.
- **`gapfill_metabolic_model` can re-add a removed reaction that is in the template. Check any KBase gapfill output against these sidecars.**

**Biomass (Caecom1, C2).**
- Each variant object keeps only that variant's biomass, renamed **`bio1`**. Its name is, for example, `bio1_ergosterol_hemin (C2 biomass variant; exported as bio1)`.
- Why: fba_tools defaults `target_reaction` to `bio1` in every app (functions.pm L65, L767, L898, L1164, …), and each variant model was gapfilled for its own biomass only.
- The original `bio1` is (0,0) in the chain models and is removed; it would be open on KBase, where biomasses carry no bounds. The other three variant biomasses are removed too. All are listed in `out/<name>.fbamodel.biomass_selection.tsv`.
- **Alternative**, if the original ids are wanted: `util_build_fba` finds a biomass with `getObject("biomasses", target_reaction)` for any id (functions.pm L282-296). So `target_reaction=bio1_ergosterol_hemin` would also work. Re-run `build_exports.py` without the rename to get that.
- The biomass composition fields (dna/rna/protein/…) are copied from the draft's bio1 record. They are descriptive only.

**GPRs.**
- When the curated GPR is logically equal to the draft's, the draft proteins are kept verbatim.
- Otherwise each GPR is rebuilt in fba_tools `loadGPRFromString` layout, with `gpr_layout="as_curated"` (new this round). That layout keeps logically redundant AND clauses, so every curated gene appears. Example: the F1Fo `rxn08173_m0` keeps its 8-gene clause next to `gene_3270 and gene_4834 and gene_9868` and `gene_8653`. The default "absorbed" layout dropped gene_1505, 3713, 5033 and 818.
- Every feature ref is `~/genome/features/id/gene_N` and is present in `features[]` of the genome. Phchr4_2 has 818 refs; each Caecom1 model has 546.
- The genes left out are exactly those that sit only on removed (0,0) reactions. Phchr4_2 has 10: gene_10838, 11938, 12242, 2581, 465, 4707, 6689, 8372, 9359, 9472. Caecom1 has 6: gene_1346, 2208, 2984, 414, 5678, 6478.

**Compounds.**
- All curated compounds are exported, including custom draft species (`M-…`) and the pseudo-polymers `glucan_unit_e0`, `ca_unit_SACA_e0` and `ca_unit_GFCA_e0`. Their non-integer formulas are passed through as strings, and their `compound_ref` is `cpd00000`.
- Phchr4_2 adds 15 compounds over the draft. It also keeps the draft's 9,206-compound convention: 7,213 compounds are in no reaction, as in the platform drafts. Pruning them was not done, because the task asks to include custom and pseudo compounds.
- Caecom1 had its compounds pruned in the chain: 1,645-1,646 compounds, 21 added (H2, Fd, heme e0, …).

**Not FBAModel content.**
- EX_ bounds are Media; see section 1a.
- `drain_list` holds `{cpd02701_c0, cpd03091_c0, cpd11416_c0: [0,1000]}`. cobrakbase reads it; fba_tools ignores it.
- The objective and biomass bounds are not stored.
- All of these are listed in `out/<name>.fbamodel.changes.tsv`.

## 3. Validation: every object PASSES

Files: `results/<name>_validation.json`, `_atp_matrix.tsv`, `_s9_scenarios.tsv` (Phchr4_2), `_growth.tsv` (Caecom1), `_kbase_media_checks.tsv`, `_roundtrip_diffs.tsv`, and `results/validation_summary_<org>.json`.

**Round trip.** Each model was rebuilt with cobrakbase through `biot_model_tools.load_kbase_model`, the loader every chain model came from.
- Missing or extra reactions, bound mismatches, stoichiometry mismatches, GPR-logic mismatches, biomass mismatches, drain mismatches, formula / charge / compartment mismatches: all 0.
- Expected differences:
  - GPR strings that differ only in term order (57 Phchr4_2, 18 Caecom1);
  - the 999999 → 1000 normalisations;
  - EX bounds, which belong to the Media.

**Typespec.**
- `jsonschema.Draft4Validator` against `get_type_info` gives 0 errors: `KBaseFBA.FBAModel-15.0` and `KBaseBiochem.Media-4.2`, re-fetched 2026-11-19.
- 0 None/NaN values, 0 duplicate ids, 0 dangling intra-object `~/` refs.
- 0 feature refs outside `features[]` of the genome.
- `genome_ref` resolves to a `KBaseGenomes.Genome-11.1` (Phchr4_2, Caecom1).
- Inherited from the draft: 211 (Phchr4_2) and 126 (Caecom1) `reaction_ref`s that are not in 12998/5/7, plus the `rxn00000_*` custom-reaction convention. Every new reaction or compound ref resolves or uses the custom convention.

**ATP matrix, identical on curated vs round-tripped model and equal to the chain's own tables.**
- Phchr4_2 (`pc_steps.matrix`, 24 cells, equal to `results_round3/s9_atp_matrix.tsv`):
  - glucose aerobic, CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO: 30 / 22 / 13.5 / 5.5;
  - glucose anaerobic 2; no carbon 0 (aerobic and anaerobic);
  - acetate 8 / 5 / 2 / 0; acetate anaerobic 0.
- Caecom1 (`cc_audits.stage_row` + s10 yield, 10 quantities per variant, equal to the s8 rows of `CCF_stage_table.tsv`):
  - glucose anaerobic 4.0; glucose with O2 offered 4.0;
  - no carbon 0 / 0; acetate 0;
  - ATP, GTP, PPi and reduced products from nothing: 0.

**Growth and scenarios, identical and equal to the chain tables.**
- Phchr4_2: the full s9 grid, 48 cells (2 media × {bio1, ATP non-growth, ATP with gas not limiting} × acetate on/off × 4 conditions), equals `s9_pfba_scenarios.tsv`:
  - growth 0.612993 on MaltExtract_aerobic and 0.711416 on the gapfill medium;
  - non-growth ATP with gas not limiting: blank 312.72, cellulose 612.72, GFCA 756.72, SACA 808.72.
- Caecom1, each variant with its supplements: 0.454549 on the simulation medium, both blank and +cellulose. On the gapfill medium:

| variant | growth on gapfill medium |
|---|---|
| nosterol_noheme | 0.471746 |
| nosterol_hemin | 0.471718 |
| ergosterol_noheme | 0.468601 |
| ergosterol_hemin | 0.471330 |

- The unmodified chain model (original variant id), the export input (`bio1`) and the round trip all agree.

**Media dicts under KBase semantics, on the round-tripped model.** Rule: EX lb = -maxFlux, ub = -minFlux; unlisted compounds get no uptake.
- MaltExtract growth equals the chain values, including all 6 Caecom1 supplement media. Their excretion cap is 100, against 1000 in the chain; growth is unchanged.
- Maximum c0 ATP hydrolysis on the ATP-test Media:
  - Phchr4_2: glc aerobic 30, glc anaerobic 2, no carbon 0, acetate aerobic 8, acetate anaerobic 0;
  - Caecom1: glc anaerobic 4, glc aerobic 4, no carbon 0, acetate anaerobic 0.
- These are the numbers `run_flux_balance_analysis` should return with target ATP hydrolysis, given the defaultMaxFlux caveat below.

**Media round trip.** `build_media.py` gives, for every medium:
- KBase (min, max) → cobra bounds equal the chain JSON exactly;
- the values equal the staging TSV and the round-2 `.kbase_media.json`;
- the round-2 files differ only in compound_ref: 489/6/5 there, 489/6/15 here.

**Determinism.** Two full rebuilds (`build_exports`, `build_media`, `build_payloads`) gave byte-identical exports and payloads (`checks/md5_run1.txt` and `checks/md5_run2.txt`).

**Exporter regression.** `kbase_export/selftest.py` passes 22/22.

## 4. Things the orchestrator or user must know

**C2 choice.** All four Caecom1 variants are saved, and the user chooses the primary one. Pair each model with its own media:

| model | simulation medium | gapfill medium |
|---|---|---|
| nosterol_noheme | MaltExtract_anaerobic | MaltExtract_anaerobic_gapfill |
| nosterol_hemin | MaltExtract_anaerobic_hemin | MaltExtract_anaerobic_gapfill_hemin |
| ergosterol_noheme | MaltExtract_anaerobic_ergosterol | MaltExtract_anaerobic_gapfill_ergosterol |
| ergosterol_hemin | MaltExtract_anaerobic_ergosterol_hemin | MaltExtract_anaerobic_gapfill_ergosterol_hemin |

**Supplement values.**
- Uptake ≤ 1 (maxFlux 1), as in the chain (`cc_full_lib.SUPPLEMENTS`); excretion ≤ 100.
- Concentration 0.001 mM is a **PLACEHOLDER**; only dFBA reads it.
- Heme cpd00028 stands for hemin; the DB has no hemin compound.

**Gapfill vs simulation media.**
- Report growth only on the simulation media.
- The `_gapfill` media are only for `gapfill_metabolic_model` (`media_id`; leave `media_supplement_list` empty; media/README).

**Scenario substrates cannot be KBase Media.** The s9 cellulose, GFCA and SACA scenarios open `EX_glucan_unit_e0` / `EX_ca_unit_GFCA_e0` / `EX_ca_unit_SACA_e0` at -10 (PLACEHOLDER supply). These are pseudo-compounds that are not in the Biochemistry, so a Media object cannot carry them. On KBase use `custom_bound_list` in `run_flux_balance_analysis`, or reproduce locally. The DS values (SACA 2.45, GFCA 1.8) are placeholders inside the model's `CADEAC_*` stoichiometry.

**fba_tools differences, inferred from source code; nothing was run on KBase.**
- defaultMaxFlux, not 1000, applies to the sentinel reactions. Yields per carbon are unaffected while uptake is bounded.
- `drain_list` is ignored. Without the two non-biomass sinks `SK_cpd02701_c0` and `SK_cpd03091_c0` (only `SK_cpd11416_c0` open), Phchr4_2 growth is unchanged: 0.612993 on MaltExtract_aerobic and 0.711416 on MaltExtract_aerobic_gapfill, on both the curated and the round-tripped model (`checks/pc_kbase_sinks_check.tsv`). The Caecom1 checks already close all sinks except the biomass sink.
- Biomass output is handled by fba_tools itself.

To confirm after saving (a KBase job, so a user decision): run `run_flux_balance_analysis` on `Phchr4_2_pc_full_final` with media `ATP_glc_aerobic` and target `rxn00062_c0`, and compare with 30.

**Template tokens.** `rxn13782_c0`, `rxn13783_c0` and `rxn13784_c0` (` --> cpd17041/2/3`, the protein/DNA/RNA tokens of the Fungi template) are exported as ordinary modelreactions. bio1 consumes the amino acids and nucleotides directly, so they add no material.

**Inherited attribute.** `attributes.gene_count` is 11151 in both models. It is copied from the draft record (kb_fungalmodeling) and is not the organism's gene count.

**Model content issues are open; they are not export defects.** See integration/pc/README "Round-3 adversarial verification" and integration/cc/README:
- The Phchr4_2 AOX rows (13.5 / 5.5) depend on the rxn00499_c0 GPR, gene_10045 (K00467).
- Phchr4_2 still needs 8 amino acids from the medium.
- The glycogen C24 convention creates carbon (14.7 % at the optimum).
- Caecom1 has gene-less gapfilled reactions that have rank-1 KOfam genes.
- Caecom1 cannot synthesise cysteine.

## 5. Rebuild

The whole pipeline, both chains plus this folder, is rebuilt on poplar by `../run_full.sh` (`sync`, `start <tag>`, `pull <tag>`). The steps below rebuild only the export, locally.

```bash
PY=~/Documents/py_venv/bin/python; cd kbase_pipeline/integration/export
$PY -I kbase_readonly_checks.py          # read-only: type info, object info, ws 276551 listing
$PY -I build_exports.py                  # FBAModel dicts + sidecars -> out/
$PY -I build_media.py                    # Media dicts (+ 6 supplement staging TSVs) -> media/
$PY -I build_expression.py               # staging/ expression TSV + checks
$PY -I validate_exports.py --org Phchr4_2 && $PY -I validate_exports.py --org Caecom1   # ~25 s + ~45 s, local Gurobi
$PY -I build_payloads.py                 # payloads/ + payload_manifest.json
```

Large files are gitignored and are rebuilt byte-identically: `out/*.json`, `payloads/*.save_objects.json`, `inputs/*.json` and `staging/*.tsv`.
