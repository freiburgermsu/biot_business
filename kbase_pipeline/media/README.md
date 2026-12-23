# Media definitions (pipeline key: `media`)

This folder defines the growth and test media for the KBase P. chrysosporium (Phchr4_2) and C. churrovis (Caecom1) pipeline. Each medium comes as:
- a **KBase-importable TSV**, for the app `kb_uploadmethods/import_tsv_excel_as_media_from_staging`;
- a **local JSON** for cobra / cobrakbase / dFBA.

All KBase access was read-only. Nothing was saved to KBase and no jobs were submitted.

> **Two kinds of malt-extract medium. Pick the right one.**
> - **Gapfilling** (KBase `gapfill_metabolic_model`, local `MSGapfill`): use **`MaltExtract_aerobic_gapfill`** (P. chrysosporium) or **`MaltExtract_anaerobic_gapfill`** (C. churrovis).
> - **Everything that reports a number** (growth, fluxes, yields, expression-constrained FBA, dFBA, validation): use **`MaltExtract_aerobic`** or **`MaltExtract_anaerobic`**.
> - **ATP QC**: use the `ATP_*` media only.
>
> The full table is in [Which medium each pipeline step uses](#which-medium-each-pipeline-step-uses).

## Run
```bash
set -o pipefail   # so that a failed check_media.py assertion is not masked by the sed in the pipe below
PY=~/Documents/py_venv/bin/python; cd scripts
$PY fetch_kbase_fixtures.py        # read-only: caches 251530/93/2, 251530/94/7, 255060/31/1, 255060/34/1 -> ../kbase_cache/
$PY fetch_kbase_biochem_ids.py     # read-only: ids/names/formulas of KBase Biochemistry 489/6 (current) and 489/6/5
$PY build_media.py                 # -> ../out/*.tsv, *.json, *.kbase_media.json, media_build_meta.json
$PY check_media.py | sed -n '/^{/,$p' > ../out/checks/check_media_stdout.json   # -> ../out/checks/*  (needs the two fetch steps first)
$PY test_media_utils.py            # applies every medium to BOTH fixture drafts; EX bounds, gapfill-vs-simulation diff, sign convention
$PY probe_gapfill_media.py         # optional outcome probe on the round-1 gapfilled models of sibling components (skips missing ones)
```
`build_media.py` options:
- `--glc-cap 10`: the glucose-equivalent cap.
- `--carbon-basis carbohydrate|all_organic`: the default is `carbohydrate`.
- `--strict-profile`: leaves out the Co2+ addition.
- `--gapfill-open-max 1`: the maxFlux of the opened compounds in the `*_gapfill` media. The default is 1; see [Gapfill media](#gapfill-media-maltextract__gapfill).
- `--profile <csv>` and `--outdir <dir>`.

`check_media.py --outdir <dir>` checks a build written with `build_media.py --outdir <dir>`. The default is `../out`.

## Inputs
- `P_chrysosporium/Additonal_info/media_concentration_profile.csv`, read with pandas `comment='#'`. The default path is now resolved relative to `scripts/` (`../../../P_chrysosporium/...`), and `media_build_meta.json` stores it relative to `media/`.
- ModelSEED DB `~/Documents/ModelSEEDDatabase/Biochemistry/compound_*.tsv` (git `5389554a`), parsed with the csv module.
- Cached KBase objects listed above.

## Outputs (`out/`)
| Medium | Use | Compounds | What it is |
|---|---|---|---|
| `MaltExtract_aerobic` | simulation | 57 | CSV profile, monomers. Organics are capped at k × conc. O2 is open (±100). |
| `MaltExtract_anaerobic` | simulation | 57 | Same, but O2 min 0 / max 0, with its concentration set to 0 (the CSV's 0.25 mM is the air-equilibrated value). CO2 is open (±100). |
| `MaltExtract_aerobic_gapfill` | **gapfill** | 57 | Identical to `MaltExtract_aerobic`, except that maxFlux of the 9 CSV `vitamin`-subcategory compounds (7 B vitamins, myo-inositol, choline) is **1** instead of k × conc. |
| `MaltExtract_anaerobic_gapfill` | **gapfill** | 57 | Identical to `MaltExtract_anaerobic`, with the same 9 compounds at maxFlux 1. |
| `ATP_glc_aerobic` | atp_test | 11 | FSP237 open set + glucose (0..1) + O2 (uptake 0..100) |
| `ATP_glc_anaerobic` | atp_test | 11 | FSP237 open set + glucose (0..1) + O2 0/0 |
| `ATP_nocarbon` | atp_test | 10 | FSP237 open set + O2 (uptake 0..100), no carbon. **Aerobic on purpose**, because it is the stricter test for energy loops. Expected ATP = 0. |
| `ATP_acetate_aerobic` / `_anaerobic` | atp_test | 11 | FSP237 open set + acetate cpd00029 (0..1). O2 as above. CFCMM reference: 8.25 / 0 ATP. |

FSP237 open set: H2O cpd00001, Pi cpd00009, CO2 cpd00011, H+ cpd00067, NH3/NH4+ cpd00013, sulfate cpd00048, Fe2+ cpd10515, Na+ cpd00971 and K+ cpd00205, all at minFlux -100 / maxFlux 100.

Each medium has these files:
- **`<name>.tsv`**, for KBase import. The columns are `compounds, name, formula, concentration, minFlux, maxFlux`, with no comment lines. Only `compounds`, `concentration`, `minFlux` and `maxFlux` are read. `name` and `formula` are the ModelSEED values and are ignored by the importer. See **FORMAT.md** for the evidence (fba_tools b083384 source, with line numbers).
- **`<name>.json`**, in the form `{cpd: {min, max, conc_mM, ex_lb, ex_ub, name}}`.
  - `min`/`max` are KBase minFlux/maxFlux, which **count uptake as positive**. They match the TSV.
  - `ex_lb`/`ex_ub` are the cobra bounds of `EX_<cpd>_e0`, which count **uptake as negative**. They are derived by cobrakbase's own `Media.get_media_constraints` (lb = -maxFlux).
  - Apply them with `scripts/media_utils.apply_media(model, media)`. Every other EX_ gets lb 0 / ub 1000, the same as the KBase default (uptake 0, excretion allowed).
- **`<name>.kbase_media.json`**: the KBaseBiochem.Media-shaped data dict.
- **`media_build_meta.json`**: the scale factor, carbon totals, the dextrin split, and every entry with its role, CSV subcategory and source.
  - It also records each medium's `use` (`simulation`, `gapfill` or `atp_test`) and the `media_use` text.
  - Each gapfill medium also has its `simulation_counterpart` and an `opened` block: the opened compounds, both caps, their carbon atoms, and the maximum carbon they can supply.
- **`checks/`**: see below.

## Defined medium `KirkDefined_aerobic` (v2, 2026-11-20)
Built by `scripts/build_defined_media.py` (it does not touch the files above or `media_build_meta.json`; its own meta is `out/defined_media_build_meta.json`). Use: **simulation** and prototrophy tests (the Phchr4_2 chain v2 amino-acid pass, `integration/pc`); not a gapfill medium.
```bash
cd scripts; BIOT_MSDB_DIR=../../atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry ~/Documents/py_venv/bin/python -I build_defined_media.py
```
- **Thiamine cap (v4, 2026-12-23): 0.02 mmol/gDW/h, an ASSUMPTION.** See "Thiamine cap" below.
- **Source.** Kirk TK, Schultz E, Connors WJ, Lorenz LF, Zeikus JG (1978) Influence of culture parameters on lignin metabolism by *Phanerochaete chrysosporium*. Arch Microbiol 117:277–285, doi:10.1007/BF00738547: a chemically defined glucose / ammonium tartrate / mineral-salts medium supports growth; "thiamine was the only vitamin required"; the nitrogen source is not critical. Salts and trace elements as transcribed (citing Kirk et al. 1978) in the HCLN recipe of PMC11921375 (2025); thiamine·HCl 1 mg/L as in PMC9077766.
- **Composition (21 compounds).** D-glucose 28 mM; NH4+ 2.4 mM (1.2 mM ammonium tartrate; tartrate not offered); KH2PO4 1.470 mM; Mg2+ 0.215 mM; sulfate 0.220 mM; Ca2+ 0.0908 mM; Cl- 0.199 mM; Na+ 0.0172 mM; Fe2+ and Fe3+ 0.36 µM each; Mn2+ 2.96 µM; Zn2+ 0.62 µM; Cu2+ 0.040 µM; Co2+ 0.65 µM; molybdate 0.049 µM; thiamine 2.96 µM; O2, CO2, H2O, H+ (pH 4.5). Not offered: tartrate, the 2,2-dimethylsuccinate buffer, nitrilotriacetate, B, Al, every amino acid and every other vitamin.
- **Bounds.** As `build_media.py`: inorganics, O2, CO2, H2O and H+ at -100 / +100; glucose and thiamine capped at k x conc with k = 10 glc-eq/gDW/h / 28 mM = 0.357 L/gDW/h (glucose 10, thiamine 0.00106 mmol/gDW/h). Fe3+ is offered with Fe2+ because FeSO4 autoxidises in aerated medium and the Fungi-template bio1 needs both.
- **Checks.** The TSV is re-parsed as the KBase importer would and compared with the JSON (21/21 rows). Exported as a KBase Media object by `integration/export/build_media.py`.

## Thiamine cap (v4, 2026-12-23)

**What changed.** In the two *P. chrysosporium* SIMULATION media, `MaltExtract_aerobic` and `KirkDefined_aerobic`, the
thiamine (cpd00305) maxFlux is **0.02 mmol/gDW/h** instead of the concentration-derived k x conc (2.09568e-05 and
0.00105892). `build_media.py` (`THIAMINE_CAP`) and `build_defined_media.py` apply it. Nothing else changed: every other
compound, both gapfill media (thiamine already 1) and both **anaerobic** media (*C. churrovis*, still 2.09568e-05) are
untouched.

**Why.** v4 blocks the mis-mapped `r-14-hm_c0`, which was the model's only de novo thiamine route (`integration/pc/README.md`,
"Version 4"), so *P. chrysosporium* now has to take thiamine up, as its genome and Kirk et al. 1978 say. At the
concentration-derived caps the model then grows at only 0.00428 h-1 on malt extract and 0.216245 on the defined medium,
although the fungus grows on both media. The cap is the smallest round number that lifts that artificial limit.

**It is an assumption, not a measured uptake rate**, and it does not fix the real problem: the Fungi-template biomass
asks for **0.004897 mmol TPP/gDW** (about 2.1 mg/gDW), which enters bio1 as a generic cofactor-class share, not as a
measurement. Published yeast thiamine content is 24-161 nmol/gDW (e.g. Rocchi et al. 2022: 55.7-71.8), i.e. **30-200x
less**, and *E. coli* iJO1366 uses 0.000223 mmol/gDW. The cap compensates for that inflated coefficient; lowering the
coefficient to a measured value would be the better fix and would make the old caps non-limiting on the defined medium.

**Checks** (`integration/pc/results_v4`, and the independent checks of 2026-12-23): thiamine uptake equals
0.004897 x growth in every scenario (pFBA and FVA at the optimum), so the cap never binds and thiamine is never used as a
nutrient or a carbon source; growth is identical at caps of 0.01, 0.02, 0.1 and 1.0. The margin is about 12 % in the
fastest scenario (malt extract + SACA, 3.582684 h-1, uptake 0.017544), so **re-check the cap if the substrate supply or
the DS placeholders rise**.

**Consequence for KBase:** the saved Media objects are `MaltExtract_aerobic` **276551/32/2** and `KirkDefined_aerobic`
**276551/49/2**. Version 1 of each still carries the old cap, so an FBA run against 32/1 or 49/1 with the v4 model
(276551/42/3) gives the 0.00428 / 0.216245 artefact. Select the **new versions**.

## Which medium each pipeline step uses
The rule is simple:
- A step that **adds reactions**, or that only asks "can it grow at all?" before a gapfill, uses a **gapfill** medium.
- A step that **reports a number** (growth rate, flux, yield, a ranking of conditions) uses a **simulation** medium.
- ATP QC uses only the `ATP_*` media.

| Pipeline step (synthesis.md) | Who runs it | Medium |
|---|---|---|
| Step 3/4 media and exchange audit | `media/scripts/check_media.py` | All media. The exchange audit is structural, so both media give the same answer. |
| Pre-gapfill "can it grow / which precursor is blocked" probes | e.g. `hydrogenosome_cc/build_cc_model.py` S6 | **Gapfill** medium (`*_gapfill`). With the simulation medium, a vitamin that has an import route still looks blocked at any growth rate above its ceiling (as low as 1.4e-4 h⁻¹). |
| **Step 6 gapfilling**, KBase `fba_tools/gapfill_metabolic_model` | narrative 276551 | **`MaltExtract_aerobic_gapfill`** (P. chrysosporium) or **`MaltExtract_anaerobic_gapfill`** (C. churrovis) as `media_id`. Leave `media_supplement_list` empty (see the KBase section below). |
| **Step 6 gapfilling**, local `modelseedpy` `MSGapfill` | `extracellular_gapfill_pc`, `hydrogenosome_cc` | The same two gapfill media (`out/*_gapfill.json`). |
| Growth check right after gapfilling | gapfill components | **Simulation** medium. The FBA object that KBase saves with the gapfill was solved on the gapfill medium, so its growth value is **not** the prediction. Re-run FBA on the simulation medium. |
| Step 7 expression-constrained FBA | `expression`, gapfill components | Simulation medium. |
| Step 8 FBA, pFBA, FVA, product profiles | all | Simulation medium. |
| Step 8/10 ATP QC | `atp_harness` and others | `ATP_*` media only. KBase's `atp_production_check=1` inside the gapfill app uses its own ATP media and is not affected by this choice. |
| Step 9 dFBA | dFBA step | Simulation medium. Use the `conc_mM` values, which are identical in both media. |
| Step 10 validation and benchmarks | all | Simulation medium. |

**The round-1 components still gapfill on the simulation media.** I do not own these files and did not edit them:
- `extracellular_gapfill_pc/scripts/run_pipeline.py` lines 240 and 283 (stage 4A) use `MaltExtract_aerobic`.
- `hydrogenosome_cc/scripts/gapfill_cc.py` line 169 uses `MaltExtract_anaerobic`.

Both should switch their gapfill stage to the `*_gapfill` medium and keep the simulation medium for every growth number they report. Round 1 already shows the symptom this is meant to prevent: the extracellular_gapfill_pc results say "both final models synthesise thiamine de novo". Its stage-A model was also limited by folate and niacin import. I did not re-run a gapfill here, so whether the gapfill medium actually removes the de novo thiamine route is untested; it belongs to the gapfill components.

## Gapfill media (`MaltExtract_*_gapfill`)
**What changes.** Only the maxFlux (uptake) of the 9 compounds that the CSV puts in subcategory `vitamin` changes. They go from k × conc to **1 mmol/gDW/h**:

| cpd | Compound | Simulation maxFlux (k × conc) | Gapfill maxFlux | bio1 demand (mmol/gDW) | μ ceiling if only imported: simulation → gapfill (h⁻¹) |
|---|---|---|---|---|---|
| cpd00305 | thiamin | 2.09568e-05 (simulation media: **0.02 since v4**, see "Thiamine cap") | 1 | 0.0049 (TPP) | 0.0043 → 204 |
| cpd00220 | riboflavin | 4.92447e-06 | 1 | 0.0098 (riboflavin + FAD) | 0.0005 → 102 |
| cpd00218 | niacin | 0.000751629 | 1 | 0.0098 (NAD + NADP) | 0.077 → 102 |
| cpd00644 | pantothenate | 4.22097e-05 | 1 | 0.0098 (CoA + ACP) | 0.0043 → 102 |
| cpd00263 | pyridoxol | 5.47986e-05 | 1 | 0.0049 (PLP) | 0.011 → 204 |
| cpd00393 | folate | 2.09568e-06 | 1 | 0.0147 (THF, 10-fTHF, 5-mTHF) | 0.00014 → **68** |
| cpd00104 | biotin | 3.77666e-07 | 1 | not in bio1 | n/a |
| cpd00121 | myo-inositol | 0.00154028 | 1 | not in bio1 | n/a |
| cpd00098 | choline | 0.000533175 | 1 | not in bio1 | n/a |

The demands and ceilings come from `out/checks/vitamin_ceiling.tsv`. Both fixture drafts give the same numbers, because both carry the generic Fungi-template `bio1` at 0.0049 mmol/gDW per cofactor.

**What does not change.**
- The compound list and order, every concentration and every minFlux are unchanged.
- Every other maxFlux is unchanged: carbohydrates and amino acids stay at k × conc, and inorganics, O2 and CO2 stay as they are.
- `build_media.py` asserts this, `check_media.py` re-checks it on the TSVs as KBase would parse them (`gapfill_vs_simulation.tsv`), and `test_media_utils.py` re-checks it on the cobra exchange bounds of both drafts.

**Why these 9 compounds, and why they count as the "vitamins and trace organics".**
- They are exactly the CSV's `vitamin` subcategory, and they are all the organics in the profile below 5 µM.
- Their k × conc caps (3.8e-7 to 1.5e-3) are 3 to 5 orders of magnitude below the `bio1` cofactor demand × the gapfill target.
- They are also at or below the LP feasibility tolerance (biotin 3.8e-7 and folate 2.1e-6, against Gurobi's 1e-6).
- Biotin, myo-inositol and choline are not in the current `bio1`, so opening them changes nothing for this biomass. They are opened anyway because they are trace organics of the medium, and a curated biomass with biotin-dependent carboxylases, PI or PC would need them.

**Why the amino acids stay capped.**
- With k × conc caps, the lowest amino-acid ceiling under import alone is glycine at **0.429 h⁻¹**, then Ala 0.471 and Cys 0.559 (`aa_ceiling.tsv`, both drafts).
- That is at least **4.3 ×** the KBase gapfill default `minimum_target_flux` of 0.1, so the caps do not force amino-acid biosynthesis at the default target.
- De novo amino-acid synthesis is also expected in free-living fungi. If a component raises the target above about 0.43 h⁻¹, the extra biosynthesis the gapfiller adds is defensible, not an artifact of the caps.

**Why maxFlux = 1.**
1. *Large enough.* The largest demand per vitamin is folate's 0.0147 mmol/gDW. At maxFlux 1, the import-only growth ceiling is at least 1/0.0147 = **68 h⁻¹**.
   - That is **680.7 ×** the fba_tools gapfill default `minimum_target_flux` = 0.1 (functions.pm line 925, release b083384), and far above any fungal growth rate.
   - So vitamin supply can never be what forces the gapfiller to add biosynthesis.
2. *Not larger than needed.* These compounds are organic C and N sources, not just cofactor precursors.
   - At maxFlux 1, the 9 can supply up to **92 C-mmol/gDW/h (15.3 glc-eq)**, compared with **0.0176 C-mmol** in the simulation medium.
   - For scale, the carbohydrates supply 60 C-mmol (10 glc-eq), and the simulation total organic cap is 78.5 C-mmol (13.09 glc-eq).
   - The KBase open default of 100 would allow 9,200 C-mmol.
   - 1 is the smallest value the task allowed. The smallest value that still clears the 0.1 target is 0.0015 (0.0147 × 0.1).
   - `--gapfill-open-max` changes the value, and every number in `media_build_meta.json` follows it. A lower value, such as 0.1 (ceiling 6.8 h⁻¹, which is still 68 × the target), would cut the side-nutrient effect below by a factor of 10.
3. The value was not chosen against any growth or benchmark number.

**The side effect of opening them (measured by `probe_gapfill_media.py`).** This is an outcome check only: no step used it to set a value.

| Round-1 gapfilled model (owner) | Simulation medium μ | Gapfill medium μ | Gapfill medium, carbohydrate and amino-acid uptake closed |
|---|---|---|---|
| `Phch4_2_gapfilled_A_maltextract` (extracellular_gapfill_pc) | 0.5605 | 0.7029 | 0 |
| `Phch4_2_gapfilled_B_malt_minimal` (extracellular_gapfill_pc) | 1.8591 | 1.9054 | 0 |
| `Caecom1 ... gapfilled_bio1_nosterol` (hydrogenosome_cc) | 0.05508 | 0.05547 | 0 |
| `Caecom1 ... gapfilled_bio1_ergosterol` (+ ergosterol uptake 1) | 0.05584 | 0.05625 | 0 |

- **No model can grow on the opened compounds alone.** The rightmost column is 0 in all four.
- **Model A is limited by vitamin import in the simulation medium.** Opening folate alone raises μ from 0.5605 to 0.7029, and niacin alone to 0.6605 (rows `simulation+open:<cpd>`). This is the round-1 report's "folate/niacin import bind".
- **Thiamine is not used beyond the cofactor demand in the simulation media** (v4 check, 2026-12-23): uptake equals 0.004897 x growth in every scenario.
- **In the gapfill medium, vitamins are used beyond the cofactor demand** (`gapfill_media_probe_fva.tsv`, FVA at 99.9 % of the optimum). In model B, thiamin uptake is **0.128-0.302** against a TPP demand of 0.0093 at μ = 1.905, and niacin uptake is up to 0.217 against 0.0187. They are being used as nutrients.
- **That is why the gapfill medium must never be used for reported growth.** It also means a gapfill on it could, in principle, pick a catabolic route for an opened compound. The gapfill components should audit added reactions that consume an opened compound for anything other than cofactor synthesis.

**What the gapfill medium does not do.** It removes the *forcing*, not the *possibility*.
- If a vitamin has no import route (for example Phch4_2 thiamin e0, which has no path into the cell in `exchange_check.tsv`), the gapfiller still chooses the cheaper of "add a transporter" and "add a biosynthesis pathway".
- Gene-supported transporters therefore still need to be added first, as extracellular_gapfill_pc did with NCS1 for thiamin.
- Added reactions should still be audited against the vitamin-biosynthesis pathways of a putatively auxotrophic organism. P. chrysosporium is thiamine-requiring according to background knowledge, which was not verified here.

## KBase-format implications of the gapfill media
These points come from reading the source of fba_tools release 2.2.1 (`b083384`). The reference copies are in `src/fba_tools_b083384_files/` and the scratchpad `research/code_repos/fba_tools_{FBA,FBAModel}_b083384.pm`. Nothing was executed on KBase.
1. **Two more Media objects, same importer, same format.**
   - `out/MaltExtract_aerobic_gapfill.tsv` and `out/MaltExtract_anaerobic_gapfill.tsv` have the same 6 columns, no comment lines and 57 rows each. Import each with `import_tsv_excel_as_media_from_staging`.
   - The app's `media_name` becomes the object name: `tsv_file_to_media` passes it as `media_id` (fba_toolsImpl.pm line 4563), and `func_import_media` copies that into the Media `id`, `name` and `source_id` (functions.pm lines 5418-5446).
   - **Use exactly `MaltExtract_aerobic_gapfill` and `MaltExtract_anaerobic_gapfill`** so that every downstream record shows which medium was used.
   - The value 1 is written as `1`, which Perl `0+` reads as 1. The importer emulation in `check_media.py` parses all 282 rows of the 9 TSVs with no defaults used.
   - Importing is a KBase write. It needs the user's approval and was not done.
2. **In KBase a medium is a separate object, never part of the model.**
   - Gapfilling records the medium only as provenance: `FBAModel.add_gapfilling` stores `media_ref` = the gapfill medium in `gapfillings[]` (FBAModel.pm lines 1855-1864).
   - The gapfilled FBAModel carries no bounds from the gapfill medium. Any later FBA uses whatever medium is passed to it, so the only risk is choosing the wrong medium downstream. Hence the table above.
3. **The FBA object saved by `gapfill_metabolic_model` was solved on the gapfill medium.**
   - It is `<model>.gf.N` (functions.pm lines 979-1003: `$params->{media} = $media`, `fba_output_id = <output>.gf.N`).
   - Its objective value and the growth in the app report are gapfill-medium numbers. For the prediction, run `run_flux_balance_analysis` with the simulation Media object.
4. **Do not use `media_supplement_list` as a substitute for a gapfill medium.**
   - Each supplement ID is resolved with `FBAModel::searchForCompound`, which **defaults a bare `cpdXXXXX` to the c0 compartment** (FBAModel.pm lines 2086-2092; functions.pm lines 343-348).
   - It is then appended to a temporary copy of the medium with the **MediaCompound defaults maxFlux 100 / minFlux -100** (FBA.pm lines 1680-1697; MediaCompound.pm lines 25-26).
   - The medium-table writer turns any compound reference with a compartment suffix into a **drain on that compound**: `cpdXXXXX_c0[c]:-100:100` in "exchange species" (FBA.pm lines 1898-1912 and 2135-2143). A bare ID therefore feeds the cytosol directly, which hides missing transporters, at 100 rather than 1.
   - The in-place `maxFlux = 100` branch at FBA.pm line 1690 compares a Biochemistry `compound_ref` with a model-compound reference, so in practice it never fires.
   - The temporary medium is not what `gapfillings[].media_ref` records, so the supplements would also be missing from the gapfill provenance.
   - `custom_bound_list` could set bounds per compound, but a separate Media object is explicit, reviewable and recorded as provenance.
5. **The concentration column does not matter for gapfilling.**
   - `thermodynamic_constraints` defaults to 0 (functions.pm line 900), so the concentration column (mM; unit unverified, see the round-1 review) is not used.
   - The gapfill media keep the simulation concentrations unchanged, so a dFBA can never pick up a different initial condition from them.
6. **The ATP check is unaffected.** `atp_production_check` defaults to 1 (functions.pm line 928) and uses its own ATP-test media, not ours. `minimum_target_flux` defaults to 0.1 (line 925), which is the reference growth rate used in the justification above.
7. **The local `.kbase_media.json` files are not what KBase stores.** Like the existing ones, the two new files use `compound_ref 489/6/5/...` and `type: custom`. A KBase import stamps the current default Biochemistry (489/6/15) instead.

## How the malt-extract fluxes were set (static FBA)
- **Organic nutrients** (carbohydrates, amino acids and vitamins) get `maxFlux = k × conc_mM` and `minFlux = -100`, so excretion is allowed.
  - k is chosen so that the carbohydrate glucose-equivalents add up to **10 mmol glc-eq/gDW/h**. Glucose-equivalents are counted as carbon atoms / 6.
  - The carbohydrate glc-eq is 27.008 mM, so **k = 0.370261 L/gDW/h**.
- **Consequence:** amino acids add a further **3.083** glc-eq. The total organic carbon cap is therefore **13.086 glc-eq = 78.5 C-mmol/gDW/h**, not 10.
  - Use `--carbon-basis all_organic` if 10 should be the total-carbon cap. That gives k = 10/35.343 = 0.283.
- **Open at ±100:** H2O, H+, CO2, HCO3-, K+, Na+, Mg2+, Ca2+, NH4+, Pi, sulfate, Cl-, Fe2+, Fe3+, Mn2+, Zn2+, Cu2+, molybdate and the added Co2+.
- **O2:** ±100 in the aerobic medium, 0/0 in the anaerobic one.
- **`concentration`** holds the CSV mM value for dFBA. Water is 55,500 mM, and H+ is 0.00316 mM (pH 5.5).
- The carbohydrate uptake caps (mmol/gDW/h) are:

| Compound | Uptake cap |
|---|---|
| maltose | 2.588 |
| maltotriose | 0.507 |
| maltotetraose | 0.0949 |
| maltopentaose | 0.0728 |
| maltohexaose | 0.220 |
| glucose | 0.945 |
| sucrose | 0.0996 |
| fructose | 0.0944 |

## Assumptions (all flagged)
1. **Glu/Gln pool (1.927 mM) and Asp/Asn pool (0.630 mM)** are each split **50:50 by moles**: 0.9635 mM Glu + 0.9635 mM Gln, and 0.315 mM Asp + 0.315 mM Asn. The split reflects the unresolved deamidation stated in the CSV. It was not measured.
2. **Iron:** both **Fe2+ cpd10515 and Fe3+ cpd10516** are included and open. Their concentrations are 50:50 (0.0003355 mM each). Justification: the Fungi-template `bio1` of both drafts consumes *both* species at 0.0049 mmol/gDW, and the oxidation state at pH 5.5 is not resolved in the CSV. Because both are open, the split only affects the dFBA concentration column.
3. **Higher dextrins** (DP4-10, average DP6, 0.93 mM, which is 5.58 mM glc-eq) were expanded as follows.
   - The mole distribution over DP4..DP10 was taken as truncated geometric, p(k) ∝ r^(k-4) with r = 0.7678, which fixes the number-average DP at 6. The mole fractions are DP4 0.276, DP5 0.212, DP6 0.162, DP7 0.125, DP8 0.096, DP9 0.074 and DP10 0.056.
   - DP4 and DP5 were kept as **maltotetraose cpd01399 at 0.2563 mM** and **maltopentaose cpd15495 at 0.1968 mM**.
   - DP6 to DP10 were lumped into **maltohexaose cpd01329 at 0.5952 mM**, conserving glucose-equivalents. ModelSEED has no DP7-10 species.
   - Glucose-equivalents are conserved exactly at 5.580 mM (asserted in code). The molecule count rises from 0.93 to 1.048 mM.
   - The mass basis (0.92 g/L ÷ 162.14) would give 5.674 mM glc-eq. The CSV's 0.93 × 6 basis is used instead.
   - The geometric shape is an assumption, not data.
4. **Co2+ cpd00149 was added** although it is not in the CSV. It is open, at a nominal **1e-5 mM placeholder concentration** (not measured). Reason: `bio1` in both drafts requires Co2+ (0.0049 mmol/gDW), so a CSV-only medium could never support biomass. `--strict-profile` removes it. Ni2+ was not added, because `bio1` does not need it.
5. **H+ cpd00067 was added**, open. Its concentration comes from pH 5.5.
6. **Water and H+ are not counted as limiting.** HCO3- (cpd00242) is treated as inorganic and open.
7. **The same k is applied to the vitamins, as the task specifies.** Their caps then fall between 3.8e-7 and 1.5e-3 mmol/gDW/h. If a model must *import* a vitamin, growth is capped at the ceilings below (`checks/vitamin_ceiling.tsv`; `bio1` carries each cofactor at 0.0049 mmol/gDW, the generic template value).

| Vitamin | μ ceiling (h⁻¹) |
|---|---|
| folate | 0.00014 |
| riboflavin | 0.0005 |
| thiamine | 0.0043 |
| pantothenate | 0.0043 |
| pyridoxine | 0.011 |
| niacin | 0.077 |

   P. chrysosporium is thiamine-requiring (Kirk et al. 1978; its genome has no THI5/NMT1 and no ThiC). A near-zero growth result on malt extract is a vitamin-cap artifact of the inflated template TPP coefficient: **v4 therefore caps thiamine at 0.02 mmol/gDW/h in the two aerobic simulation media** (see "Thiamine cap"). The other vitamin caps are unchanged, so the ceilings in this table still apply to them.

   **For gapfilling, these caps are not used.** The `*_gapfill` media open these compounds to maxFlux 1 (see [Gapfill media](#gapfill-media-maltextract__gapfill)), so gapfilling is not forced to add de novo vitamin biosynthesis. The simulation media keep k × conc.
8. **ATP media:** the open bound is 100 (KBase convention), not FSP237's 1000; nothing binds when carbon uptake is 1. The carbon source has min 0 (no excretion), as in FSP237. Aerobic O2 is uptake-only (0..100), and anaerobic O2 is 0/0.
9. **Ion forms** are as ModelSEED stores them.
   - "NH3" cpd00013 is stored as NH4+ (H4N, charge +1).
   - "H2CO3" cpd00242 is stored as HCO3- (CHO3, charge -1).
   - cpd00121 has the primary name "L-Inositol", but its InChIKey CDAISMWEOUEBRE-GPIVLXJGSA-N and its aliases identify **myo-inositol**, so the ID is correct.

## Checks (`out/checks/`, from actual runs)
- **TSV round-trip** (`tsv_parse_check.tsv`): a Python emulation of the Perl importer parsed **282/282 rows** across the 9 TSVs (168 before the two gapfill media were added), all matching the JSON. No defaults were used.
- **Gapfill vs simulation** (`gapfill_vs_simulation.tsv`, new): both pairs have 57/57 rows in the same order, with identical concentration and minFlux.
  - maxFlux differs in exactly **9** rows, which are exactly the CSV `vitamin` rows, all at 1. Otherwise the check fails.
  - The maximum carbon from the opened compounds is 0.0176 C-mmol/gDW/h in the simulation medium and **92** C-mmol/gDW/h (15.33 glc-eq) in the gapfill medium.
- **Import-only growth ceilings.**
  - `vitamin_ceiling.tsv` now has `uptake_cap_gapfill`, `mu_ceiling_gapfill_per_h` and `gapfill_ceiling_over_kbase_min_target`. The minimum is folate: 0.000143 h⁻¹ in the simulation medium and 68.07 h⁻¹ in the gapfill medium, which is 680.7 × the 0.1 target.
  - `aa_ceiling.tsv` (new) gives the same ceiling for the bio1 amino acids, which are unchanged between the two media. The minimum is glycine at 0.4294 h⁻¹, 4.29 × the target.
- **`biomass_coverage.tsv`** now has columns for all four malt media. Before, the hardcoded header would have silently dropped the gapfill columns. Inorganic coverage is identical in all four.
- **Outcome probe** (`gapfill_media_probe.tsv` and `gapfill_media_probe_fva.tsv`, from `probe_gapfill_media.py`): see the table in the gapfill section. Rows are skipped when a sibling model file is absent.
- **`check_media_stdout.json`** is now pure JSON: the library and solver banner lines are stripped by the `sed` in the Run block. Its content is the same as `checks_summary.json`.
- **ModelSEED sanity** (`modelseed_sanity.tsv`): all **58 unique compounds** exist, and none is obsolete.
  - Formulas: **45 match exactly**, 13 differ only in protonation (ModelSEED stores the pH-7 microspecies: Glu, Gln, Asp, Asn, Lys, Arg, acetate, biotin, niacin, riboflavin, thiamin, folate, pantothenate) and **0 mismatch**.
  - All 58 IDs also exist in KBase Biochemistry 489/6/15 and 489/6/5. The importer would silently write `cpd00000` for an unknown ID.
- **Exchanges in the fixture drafts** (`exchange_check.tsv`, cobrakbase-loaded). Adding the gapfill media changed only the `media` column of this file and of `modelseed_sanity.tsv`, which now list the new media names. The compound set (58) and every other column and summary entry are unchanged. Both 255060/31/1 Phch4_2 and 255060/34/1 Caesom1 have 687 EX_ reactions, one for every e0 species. 132 of those species have custom IDs.
  - **Missing EX (no e0 species), the same in both:** Mn2+ cpd00030, Zn2+ cpd00034, Co2+ cpd00149, molybdate cpd11574, maltopentaose cpd15495 and maltohexaose cpd01329. KBase FBA ignores these media entries silently.
  - Mn2+, Zn2+ and Co2+ are **bio1 precursors**, so neither draft can make biomass until gapfilling adds their transporters.
  - DP5+DP6 carry 1.69 of the 10 glc-eq.
  - **EX present but the e0 species is a dead end (no other reaction):**
    - Phch4_2: acetate, Ca2+, Mg2+, Fe3+.
    - Caesom1: Cu2+, Ca2+, Cl-, Mg2+, thiamin, Fe3+.
    - Ca2+, Mg2+ and Fe3+ (and Cu2+ and Cl- in Caesom1) are also bio1 precursors.
  - **EX present and connected, but no graph path into the cell:**
    - Phch4_2 thiamin: only extracellular TPP/TMP phosphatases touch it.
    - Caesom1 acetate: only an extracellular chitin deacetylase touches it.
    - **Consequence: `ATP_acetate_*` cannot test anything on either draft until an acetate transporter exists.**
  - **Maltotriose and maltotetraose** reach the cell only through the reversible extracellular transglucosylation `rxn30612_e0` (maltose + maltotriose <=> glucose + maltotetraose). This is not a net hydrolysis.
    - DP3-DP6 therefore make up **35.9% of the carbohydrate cap (3.59 of 10 glc-eq)**, and these drafts have no real route for it.
    - The custom GH13/GH15/GH31 reactions in synthesis step 5 are needed.
  - **Custom-ID synonyms that the cpd-based media will not feed**, for example:
    - glucose: `M-dglc-e_e0`, `M-DGLCe_e0`, `M-DGLC-e_e0`, `M-m765_e0`;
    - fructose: `M-dfru-e_e0`, `M-00127_e0`;
    - ammonium: `M-NH4-e_e0`, `M-AMMONIUM-...`, `M-AMMONIA-...`;
    - thiamine: `M-s-1364_e0`;
    - Fe2+: `M-m907_e0`;
    - HCO3: `M-HCO3-e_e0`.
    - The full list is in the `custom_e0_synonyms` column.
- **ATP media vs CFCMM public media** (`atp_media_vs_cfcmm.tsv`).
  - **93/2 (aerobic glucose):**
    - 10 compounds are in 93/2 only: Mn2+, Zn2+, Cu2+, Ca2+, Cl-, Co2+, Ni2+, Mg2+, Fe3+ and molybdate. All are irrelevant to an ATP-hydrolysis objective.
    - **93/2 has no CO2 row.** This is harmless in KBase, where excretion is open by default, but it means CO2 cannot be taken up.
    - Glucose bounds: 93/2 has minFlux -0.1, ours 0. O2: 93/2 has ±100, ours is uptake-only.
  - **94/7 (anaerobic glucose):**
    - The same 10 trace ions, plus **CoA cpd00010 and oxaloacetate cpd00032**, are in 94/7 only.
    - CoA has no e0 species in either draft, so it is inert.
    - **OAA does have an e0 species and an EX_ in both drafts**, but it is a dead end (0 other reactions), so it is inert *today*. It would become a free carbon or redox source as soon as gapfilling or curation adds an OAA transporter. Leaving it out, as we do, is the safer choice for an ATP test.
    - Ours lists O2 explicitly as 0/0.

## Caveats
- **Concentrations are estimates.** The CSV states 10-30% lot variation and literature-typical composition for malt extract and peptone.
- **Uptake ∝ concentration is a heuristic** for static FBA. For dFBA use `conc_mM` with uptake kinetics instead.
- **The fixture models are old, ungapfilled drafts**, so their exchange results show structure only. Repeat `check_media.py` on the new drafts: edit `MODELS` and `fetch_kbase_fixtures.py`.
- **The C. churrovis anaerobic medium keeps the Fungi biomass**, which needs sterols that require O2. See synthesis.md step 4. That is a biomass decision, not a media one.

## Change log
### Round 2: gapfill media (task `gapfill_media`)
This round answers the round-1 review's major item: the k-scaled vitamin caps would force gapfilling to add de novo vitamin biosynthesis.

| File | Change | Reason |
|---|---|---|
| `scripts/build_media.py` | Added `MaltExtract_aerobic_gapfill` and `MaltExtract_anaerobic_gapfill`, built by the same `build_malt()` with `gapfill_open_max`. Only the CSV `vitamin`-subcategory rows' maxFlux changes. Build-time assertions check that nothing else differs. | Review: separate gapfill media, simulation media kept for simulation only. |
| `scripts/build_media.py` | Added `--gapfill-open-max` (default 1, must be > 0) and the constants `GAPFILL_OPEN_SUBCATEGORY`, `GAPFILL_OPEN_MAX`, `FBA_TOOLS_GAPFILL_MIN_TARGET = 0.1` and `USE`. | The value must be explicit, justified and changeable. |
| `scripts/build_media.py` | `media_build_meta.json` now has per-medium `use`, the `media_use` text, a `subcategory` on each entry, and for gapfill media `simulation_counterpart` and `opened` (caps, carbon atoms, maximum carbon). | Records which step uses which medium, and the carbon side effect. |
| `scripts/build_media.py` | `PROFILE_CSV` is now resolved relative to `scripts/`, not as an absolute `/home/...` path. `generated_by` and `profile_csv` in the meta are relative. | Rule: scripts must run via relative paths. |
| `scripts/check_media.py` | Added the gapfill media to `MEDIA`; added `MALT_MEDIA`, `GAPFILL_PAIRS` and the `check_gapfill_vs_simulation()` check (`gapfill_vs_simulation.tsv`). | Verify "identical except" on what KBase actually parses. |
| `scripts/check_media.py` | `vitamin_ceiling.tsv` gained gapfill columns; added `aa_ceiling.tsv`; the `biomass_coverage.tsv` header now covers all malt media; added summary keys. | Justify the value 1, and justify keeping the amino acids capped. Fix a header that would silently drop the new columns. |
| `scripts/check_media.py` | Added `--outdir` (review minor item). The profile path in the meta is resolved relative to `media/`. | An `--outdir` build could not be checked before. |
| `scripts/test_media_utils.py` | Now loops over both fixture drafts (`cm.MODELS`; review minor item), and checks on the cobra exchange bounds that each gapfill medium differs from its simulation medium only in the opened compounds' uptake bound. | Test coverage for C. churrovis and for the new media. |
| `scripts/probe_gapfill_media.py` (new) | Optional outcome probe on the round-1 gapfilled models. | Reports actual numbers for the effect and side effect of the gapfill media. Not used to set anything. |
| `out/` | Two new TSVs (tracked), JSON and `.kbase_media.json` files (ignored), and new check files. **Every existing medium file is byte-identical to round 1.** Only `media_build_meta.json` and the check files changed. | The simulation media must not change. |
| `out/checks/check_media_stdout.json` | Now pure JSON (the same content as `checks_summary.json`), written through `sed -n '/^{/,$p'`. | The round-1 file started with library and solver banner lines, including a Gurobi LicenseID line, so it was not valid JSON. |
| `README.md` | Added the medium-selection box, "Which medium each pipeline step uses", "Gapfill media", "KBase-format implications", the updated checks, and this log. | Task requirement. |

Not done in this round, because it is out of scope and would change the simulation media: the review's minor items on NH4+ scaling, anaerobic redox trace-metal caps, organic excretion at -100 vs -1000, the `489/6/5` ref in `.kbase_media.json`, and the dFBA gas-transfer note.

### End-to-end rerun (top-level `../run_all.sh`, 2026-11-13)
- `scripts/msdb.py`: `MSDB_DIR` honours `BIOT_MSDB_DIR`, and `msdb_git_rev()` reads `REVISION` from a pinned snapshot
  when one is present. `../run_all.sh` points every component at a snapshot of the DB TSVs at `5389554a` (see the
  top-level script header), because the shared checkout changed branch during a run. Consequence for `out/`: the
  `modelseed_db` string in `media_build_meta.json` and `checks/checks_summary.json` (and the stdout copy) now shows the
  snapshot path. The revision `5389554a Fri Oct 30 16:45:50 2026 -0500` is the same, so every medium is byte-identical.
- `probe_gapfill_media.py` is not part of `run_all.sh` (it probes only round-1 sibling models). Its two `checks/gapfill_media_probe*.tsv`
  files are kept from the earlier run as round-1 records.

### v2 (2026-11-20): defined medium
- `scripts/build_defined_media.py` (new) writes `out/KirkDefined_aerobic.{tsv,json,kbase_media.json}` and `out/defined_media_build_meta.json`. Every existing file in `out/` is unchanged.

