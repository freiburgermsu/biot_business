# Media definitions (pipeline key: `media`)

This folder defines the growth and test media for the KBase P. chrysosporium (Phchr4_2) and C. churrovis (Caecom1) pipeline. Each medium comes as:
- a **KBase-importable TSV**, for the app `kb_uploadmethods/import_tsv_excel_as_media_from_staging`;
- a **local JSON** for cobra / cobrakbase / dFBA.

All KBase access was read-only. Nothing was saved to KBase and no jobs were submitted.

## Run
```bash
PY=~/Documents/py_venv/bin/python; cd scripts
$PY fetch_kbase_fixtures.py        # read-only: caches 251530/93/2, 251530/94/7, 255060/31/1, 255060/34/1 -> ../kbase_cache/
$PY fetch_kbase_biochem_ids.py     # read-only: ids/names/formulas of KBase Biochemistry 489/6 (current) and 489/6/5
$PY build_media.py                 # -> ../out/*.tsv, *.json, *.kbase_media.json, media_build_meta.json
$PY check_media.py                 # -> ../out/checks/*  (needs the two fetch steps first)
$PY test_media_utils.py            # applies every medium to 255060/31/1 and checks the EX bounds and the sign convention
```
`build_media.py` options:
- `--glc-cap 10`: the glucose-equivalent cap.
- `--carbon-basis carbohydrate|all_organic`: the default is `carbohydrate`.
- `--strict-profile`: leaves out the Co2+ addition.
- `--profile <csv>` and `--outdir <dir>`.

## Inputs
- `P_chrysosporium/Additonal_info/media_concentration_profile.csv`, read with pandas `comment='#'`.
- ModelSEED DB `~/Documents/ModelSEEDDatabase/Biochemistry/compound_*.tsv` (git `5389554a`), parsed with the csv module.
- Cached KBase objects listed above.

## Outputs (`out/`)
| Medium | Compounds | What it is |
|---|---|---|
| `MaltExtract_aerobic` | 57 | CSV profile, monomers. O2 is open (±100). |
| `MaltExtract_anaerobic` | 57 | Same, but O2 min 0 / max 0, with its concentration set to 0 (the CSV's 0.25 mM is the air-equilibrated value). CO2 is open (±100). |
| `ATP_glc_aerobic` | 11 | FSP237 open set + glucose (0..1) + O2 (uptake 0..100) |
| `ATP_glc_anaerobic` | 11 | FSP237 open set + glucose (0..1) + O2 0/0 |
| `ATP_nocarbon` | 10 | FSP237 open set + O2 (uptake 0..100), no carbon. **Aerobic on purpose**, because it is the stricter test for energy loops. Expected ATP = 0. |
| `ATP_acetate_aerobic` / `_anaerobic` | 11 | FSP237 open set + acetate cpd00029 (0..1). O2 as above. CFCMM reference: 8.25 / 0 ATP. |

FSP237 open set: H2O cpd00001, Pi cpd00009, CO2 cpd00011, H+ cpd00067, NH3/NH4+ cpd00013, sulfate cpd00048, Fe2+ cpd10515, Na+ cpd00971 and K+ cpd00205, all at minFlux -100 / maxFlux 100.

Each medium has these files:
- **`<name>.tsv`**, for KBase import. The columns are `compounds, name, formula, concentration, minFlux, maxFlux`, with no comment lines. Only `compounds`, `concentration`, `minFlux` and `maxFlux` are read. `name` and `formula` are the ModelSEED values and are ignored by the importer. See **FORMAT.md** for the evidence (fba_tools b083384 source, with line numbers).
- **`<name>.json`**, in the form `{cpd: {min, max, conc_mM, ex_lb, ex_ub, name}}`.
  - `min`/`max` are KBase minFlux/maxFlux, which **count uptake as positive**. They match the TSV.
  - `ex_lb`/`ex_ub` are the cobra bounds of `EX_<cpd>_e0`, which count **uptake as negative**. They are derived by cobrakbase's own `Media.get_media_constraints` (lb = -maxFlux).
  - Apply them with `scripts/media_utils.apply_media(model, media)`. Every other EX_ gets lb 0 / ub 1000, the same as the KBase default (uptake 0, excretion allowed).
- **`<name>.kbase_media.json`**: the KBaseBiochem.Media-shaped data dict.
- **`media_build_meta.json`**: the scale factor, carbon totals, the dextrin split, and every entry with its role and source.
- **`checks/`**: see below.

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

   P. chrysosporium is generally described as thiamine-requiring (background knowledge, *unverified* here). A near-zero growth result on malt extract may therefore be a vitamin-cap artifact. For sensitivity runs, consider opening the vitamins or lowering the template cofactor coefficients.
8. **ATP media:** the open bound is 100 (KBase convention), not FSP237's 1000; nothing binds when carbon uptake is 1. The carbon source has min 0 (no excretion), as in FSP237. Aerobic O2 is uptake-only (0..100), and anaerobic O2 is 0/0.
9. **Ion forms** are as ModelSEED stores them.
   - "NH3" cpd00013 is stored as NH4+ (H4N, charge +1).
   - "H2CO3" cpd00242 is stored as HCO3- (CHO3, charge -1).
   - cpd00121 has the primary name "L-Inositol", but its InChIKey CDAISMWEOUEBRE-GPIVLXJGSA-N and its aliases identify **myo-inositol**, so the ID is correct.

## Checks (`out/checks/`, from actual runs)
- **TSV round-trip** (`tsv_parse_check.tsv`): a Python emulation of the Perl importer parsed **168/168 rows** across the 7 TSVs, all matching the JSON. No defaults were used.
- **ModelSEED sanity** (`modelseed_sanity.tsv`): all **58 unique compounds** exist, and none is obsolete.
  - Formulas: **45 match exactly**, 13 differ only in protonation (ModelSEED stores the pH-7 microspecies: Glu, Gln, Asp, Asn, Lys, Arg, acetate, biotin, niacin, riboflavin, thiamin, folate, pantothenate) and **0 mismatch**.
  - All 58 IDs also exist in KBase Biochemistry 489/6/15 and 489/6/5. The importer would silently write `cpd00000` for an unknown ID.
- **Exchanges in the fixture drafts** (`exchange_check.tsv`, cobrakbase-loaded). Both 255060/31/1 Phch4_2 and 255060/34/1 Caesom1 have 687 EX_ reactions, one for every e0 species. 132 of those species have custom IDs.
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
