# hydrogenosome_cc: C. churrovis hydrogenosome module (Caecom1, KBase `default_temp` draft)

This folder adds a hydrogenosome to the *C. churrovis* draft model, following synthesis.md section 3, Decision (b). The hydrogenosome is compartment **m0**, as in iNlan20_KBase1. The module also blocks aerobic respiration, adds two anaerobic biomass variants, runs the ATP-yield test and the fermentation-product tests, and runs a local, read-only ModelSEEDpy gapfill.

**KBase access is read-only.** The token is read inside `biot_model_tools._kbase_api()` and is never printed. Nothing is saved to KBase and no job is submitted. Nothing in the repo is modified.

## Run

```bash
bash run_all.sh            # about 3 min with Gurobi; or run each step:
cd scripts; PY=~/Documents/py_venv/bin/python
$PY fetch_fixtures.py      # caches 255060/34/1, 25992/306/1, 12998/5/7 and 251530/2/2 into ../cache (read-only)
$PY build_cc_model.py      # stages S0-S6 -> ../results/Caecom1_hydrogenosome.json and the S*_ tables
$PY gapfill_cc.py          # MSGapfill on MaltExtract_anaerobic, both biomass variants -> ../results/G_*
$PY compare_inlan20.py     # the same ATP test on iNlan20_KBase1 -> ../results/R_iNlan20_reference_atp.tsv
$PY selftest.py            # 25 checks -> ../results/selftest.tsv (25/25 pass after the review fixes)
```

Options for `build_cc_model.py`:
- `--base <cobra.json>`: another curated model.
- `--rebuild <ws/obj/ver>`: re-runs atp_harness stage C (direction restoration and audits) on a raw KBase draft first. Use this for the new Track A draft.
- `--strict-evidence`: GPRs come only from energy_markers.
- `--ppdk`: adds PPDK.

Library use:

```python
import hydrogenosome as hy
ev, table = hy.load_gene_evidence()
log_block = hy.block_aerobic_respiration(model)
log_add = hy.add_hydrogenosome(model, ev)
hy.make_biomass_variants(model)
```

## Inputs

- **Base model:** `pipeline/atp_harness/results/Caesom1_curated.json`. This is fixture 255060/34/1 after atp_harness direction restoration and 4 audit fixes; it gives 0 ATP in every test. The raw draft is useless as a baseline because all of its directions are reversible and every condition gives 1000 ATP.
- **Gene evidence:**
  - `pipeline/cazyme_gating/energy_markers_Caecom1.tsv` (rows with `is_positive=True`).
  - Supplement, flagged per reaction: KBase DomainAnnotation 255060/29/1 (`cazyme_gating/cache/domain_Caecom1.json`; Pfam, CDD, COG and PRK hits). It is used only for roles that the marker scan did not cover: PEPCK, MDH, D-LDH, fumarase and PPDK.
- **Stoichiometry:** `~/Documents/ModelSEEDDatabase/Biochemistry/reaction_*.tsv` and `compound_*.tsv` (git 5389554a), read with the csv module.
- **Media:** `pipeline/media/out/MaltExtract_anaerobic.json`. The ATP-test medium follows the CFCMM convention in `atp_harness/biot_model_tools.py`.
- **Gapfill pool:** NewKBaseModelTemplates/Fungi 12998/5/7. **Reference model:** iNlan20_KBase1 25992/306/1.

## Outputs (`results/`)

| file | content |
|---|---|
| `Caecom1_hydrogenosome.json` | ATP-ready model (cobra JSON). It contains bio1 (unchanged), `bio1_nosterol` and `bio1_ergosterol`. Every edit is recorded in `reaction.notes`. |
| `Caecom1_hydrogenosome_gapfilled_bio1_{nosterol,ergosterol}.json` | The same model plus the local gapfill solution for each biomass variant |
| `gene_evidence_Caecom1.tsv/.json` | GPR per role, its source and confidence, and absence checks (pyruvate kinase, PDH E1β/E2, ACK, PTA, ATP-PEPCK, class I fumarase) |
| `S1_blocked_respiration.tsv` | Every blocked or constrained reaction, with its rule and justification |
| `S2_hydrogenosome_edit_log.tsv` | Every added or updated reaction: DB id, `is_obsolete`, DB reversibility, chosen bounds and why, H+ re-balance, GPR status |
| `S3_audit_log.tsv` | Energy-cycle and redox-sink audit fixes made after the module was added |
| `S4_biomass_variants.tsv` | The two biomass variants: what was removed and what was replaced |
| `atp_matrix.tsv`, `atp_energy_fluxes_final.tsv` | ATP matrix after every stage (S0–S4) |
| `S5_product_profile_maxATP_summary.tsv`, `S5_product_profile_maxATP_fva.tsv` | Products at maximum ATP, with pFBA and FVA at 100 % and 50 % of max ATP, for 11 knockout scenarios |
| `S5_module_reactions_and_fluxes.tsv` | Module reactions, bounds, GPR and flux at maximum ATP |
| `S5_unbalanced_reactions_in_maxATP_flux.tsv` | Diagnostic: element-unbalanced reactions (model formulas) that carry flux |
| `S6_growth_pregapfill.tsv`, `S6_precursor_producibility_pregapfill.tsv` | Growth and the demand test for each biomass component before gapfilling |
| `G_gapfill_blacklist.tsv`, `G_gapfill_summary.tsv`, `G_<variant>_gapfilled_reactions.tsv`, `G_<variant>_atp_matrix.tsv`, `G_<variant>_growth_product_profile.tsv` | Gapfill results |
| `R_iNlan20_reference_atp.tsv` | The reference model put through the same ATP test |
| `selftest.tsv`, `run_all_review.log`, `build_meta.json` | Checks, the log of the last full `run_all.sh` (review rerun) and metadata. `run_build.log`, `run_gapfill.log`, `run_inlan20.log`, `run_selftest.log` are STALE logs of the builder's manual pre-review run (run_all.sh does not write them). |

## What was done

### Task 2. Respiration blocked: 33 reactions (`S1_blocked_respiration.tsv`; 31 before the review fix)

| rule | n | justification (short) |
|---|---|---|
| `mito_F1Fo_ATP_synthase` | 4 | The rxn08173-type F-type synthases across m0: `ATPSYN-RXN…MIT`, `r-0246_m0`, `r0122_m0` and `r0128_m0`. Caecom1 has F1 α/β/γ but no OSCP. F0 a/b are mitochondrially encoded. There is no Δp source. |
| `respiratory_quinone_pool` | 18 | Every NAD(P)H:Q, FADH2:Q, succinate:Q, formate:Q, glucose:Q (PQQ) and spermidine:Q reaction in m0 and in the bacterial-type c0. Caecom1 has no CIII, CIV or AOX genes and 0 of the 4 Complex I core subunits (energy_markers). Ubiquinol-8 biosynthesis is exempt. |
| `cytochrome_c` | 4 | D-lactate:cyt c (`rxn00146_m0`, `D-LACDcm_c0`), NADPH:cyt c (`NCP1_m0`), and a lumped cytochrome c synthesis (`RXN2T-78-L2R_c0`). There is no cytochrome c gene. |
| justified, non-respiratory | 7 | **Review fix:** `FNADH_c0` (custom NAD(+) [m63, no formula] -> NADH with no electron donor) and `rxn38903_c0` (ChlamyCyc NTPase mis-mapping ATP -> dGDP, an isomer trick that, with the reversible ribonucleotide reductase `r-12-hm_c0`, makes reduced thioredoxin/NADPH from ATP). Both CREATE electrons; see 'Review fixes' below. `rxn00154_m0` PDH: no E1β and no E2 (PRK09212/COG0022/COG0508/PF00198 = 0), and the GPR gene_839 is an E3-like flavoprotein. `rxn34265_c0`: cytosolic PFOR with no GPR. `rxn31087_m0`: SCS duplicate. `r0576_c0`: unbalanced PLP synthase (N +1, O −4, H −6). `rxn00147_m0`: reverse direction forbidden, because PPS is irreversible (DB `>`). |

- O2-dependent **biosynthetic** reactions (33 in the base model, 24 of them in c0) are not blocked. They cannot carry flux at O2 = 0.
- The plasma-membrane and vacuolar H+-ATPases were already hydrolysis-only after atp_harness.
- None of the six bacterial ETC ids (`rxn10122` and the others) is in this draft. They are blacklisted in the gapfill.

### Task 1. Hydrogenosome set (`scripts/hydrogenosome.py`, `S2_hydrogenosome_edit_log.tsv`)

25 reactions were added and 4 existing ones updated: `rxn00285_m0`, `rxn00161_m0`, `rxn00543_c0` and `rxn30674_m0`. Every ModelSEED ID was checked against the DB: all have `is_obsolete=0`, and the compound IDs come from the DB. Ferredoxin uses cpd11620/cpd11621 and H2 uses cpd11640.

**H+ coefficients are re-balanced to the model's own formulas.** The KBase objects use an older protonation; for example, NADH is C21H27 there and C21H26 in the DB. Re-balanced reactions:

| reaction | H+ change |
|---|---|
| rxn16350 | 4→3 H+ (matches iNlan20) |
| rxn00159_m0 | −1 |
| rxn00247 | −1 |
| rxn00305 | −2 |
| rxn00248 | −1 |
| rxn00171 | −1 |
| rxn00500 | −1 |
| rxn00284 | −1 |

After re-balancing, every added reaction is element-balanced (`selftest`).

| role | id (bounds in DB orientation) | GPR source |
|---|---|---|
| PFOR, oxidative direction only | `rxn05938_m0` (−1000, 0) | gene_10504 (marker; a 4,431-aa gene model) |
| PFL, pyruvate → formate only | `rxn00157_m0`, `rxn00157_c0` (−1000, 0) | (32 PFL genes) AND (3 PFL-AE genes) |
| [FeFe]-hydrogenase, Fd → H2 | `rxn05759_m0` (0, 1000) | gene_12921 |
| bifurcating hydrogenase, H2-evolving | `rxn16350_m0` (−1000, 0) | gene_12921 AND gene_15205 AND gene_7306 (an inference: orphan NuoF/NuoE homologs) |
| ASCT | `rxn25164_m0` (=) | gene_6719 (Ach1 family) |
| SCS (ADP), the ATP-forming step | `rxn00285_m0` (=) | (gene_3139 or gene_6874) AND gene_5864 |
| malic enzyme NAD / NADP, decarboxylating | `rxn00159_m0` / `rxn00161_m0` (0, 1000) | gene_5291, gene_6307, gene_12257 |
| PEPCK, ATP (as listed in synthesis.md) | `rxn00247_c0` (=) | **no_gene_evidence**: 0 ATP-PEPCK genes |
| PEPCK, GTP (added) | `rxn00305_c0` (=) | 4 GTP-PEPCK genes (cd00819); DomainAnnotation supplement |
| MDH, cytosolic | `rxn00248_c0` (=) | gene_8579, gene_9746, gene_11949 (PRK05086); supplement |
| ADHE | `rxn00171_c0` + `rxn00543_c0` (=) | gene_1740, gene_27389 |
| D-LDH | `rxn00500_c0` (=) | 4 genes (PRK08410, "D-lactate dehydrogenase"); supplement |
| fumarase | existing `rxn30674_m0` (= rxn00799) | gene_1426 (class II, COG1027); supplement |
| fumarate reductase **placeholder** | `rxn00284_m0` (NADH + fumarate → succinate; −1000, 0) | gene_7807 or gene_10964 or (gene_6751 and gene_2680); low confidence |

Transport and exchange reactions all carry `no_gene_evidence`:
- **c0↔m0:** acetate/H+ `rxn05488_m0`, succinate/H+ `rxn05654_m0`, formate/H+ `rxn05559_m0`, H2 `rxn08691_m0`, uncoupled ADP/ATP `rxn29240_c0`, Pi `rxn09121_c0`, H+ diffusion `rxn08730_m0`. Malate, pyruvate and CO2 routes already existed in the draft.
- **e0↔c0:** formate `rxn05559_c0`, acetate `rxn05488_c0`, D-lactate `rxn08350_c0`, H2 `rxn08691_c0`, H2O `rxn05319_c0`. Ethanol and succinate routes already existed.
- **Exchange:** `EX_cpd11640_e0` (H2) is new. The others already existed.

Three of these additions were not in the task list. Each was found by a failing test:
- **The draft has no H2O transport e0↔c0.** Fermentation needs 2 H2O per glucose. Without the transport, the max-ATP solution used the unbalanced `r0576_c0` as a hidden water source.
- **H+ diffusion c0↔m0.** The hydrogenases consume 2–3 m0 H+ per H2. Without it, the model sourced m0 protons from the H-unbalanced `rxn09753_m0`. No proton pump or ATP synthase is left in m0, so this cannot make ATP.
- **GTP-PEPCK** (rxn00305).

### Task 3. Biomass variants (`S4_biomass_variants.tsv`). This is a choice for the user.

- **(i) `bio1_nosterol`:** the 5 sterols are removed: ergosterol, lanosterol, fecosterol, zymosterol and episterol, each 0.0144855 mmol/gDW.
- **(ii) `bio1_ergosterol`:** the 5 sterols are replaced by ergosterol at their summed molar coefficient (0.0724 mmol/gDW). Ergosterol is taken up through `EX_cpd01170_e0` and `rxn09646_c0`. The AUS1 reaction `rxn09684` is `is_obsolete=1`; `rxn09646` is its non-obsolete link. **Ergosterol is not in the malt-extract profile, so this variant needs a supplement.** The gapfill opened it at 1 mmol/gDW/h, and 0.004 mmol/gDW/h was used.
- **Both variants also drop ubiquinone-8** (cpd15560, 0.0049 mmol/gDW). Its biosynthesis is O2-dependent and it has no role without a respiratory chain. After the full-template extension it was the only remaining non-producible component apart from bookkeeping tokens.
- *Background knowledge, unverified:* anaerobic gut fungi make tetrahymanol (an O2-independent squalene–tetrahymanol cyclase) instead of ergosterol. It is not modelled. A possible variant (iii) would replace the sterols with tetrahymanol if a cyclase gene is found.
- Unsaturated fatty acids: this bio1 has no lipid or fatty-acid term, so nothing needed removing.

## Results (actual numbers)

### ATP matrix (CFCMM convention: carbon uptake = 1; `atp_matrix.tsv`)

| stage | glucose anaerobic | glucose, O2 offered | no carbon (anaerobic / aerobic) | acetate anaerobic |
|---|---|---|---|---|
| S0 curated base | 0 | 0 | 0 / 0 | 0 |
| S1 respiration blocked | 0 | 0 | 0 / 0 | 0 |
| S2 module added, before audits | 1000 | 1000 | 1000 / 1000 | 998 before the review fix; now reported 0 with status `unbounded(capped)` (ATP 1000 with no acetate consumed; harness quirk) |
| **S3 final** (1 audit fix) | **4.0** | **4.0** (no O2 taken up) | **0 / 0** | 0 |
| gapfilled models (both variants) | 4.0 | 4.0 | 0 / 0 | 0 |

- **S2 artifact:** the reversed mitochondrial NADH kinase `POS5-2_m0` (ADP + NADP → ATP + NAD) became ATP-from-nothing once the new ADP/ATP and Pi carriers let m0 ATP reach c0. The S3 audit forbade the reverse direction.
- **Redox-sink audit:** H2 export was closed while it ran, because H2 evolution is a legitimate electron sink. With H2 export left open in an earlier run, the audit "fixed" 6 reactions on the hydrogenase route and the yield dropped to 2 (malate secretion).
- **The final 4 is the top of the synthesis estimate of 2–4**:
  - 2 ATP from PGK plus PEPCK (replacing the absent pyruvate kinase), minus hexokinase and PFK.
  - 2 ATP from SCS on the acetate branch.
  - Products: glucose → 2 acetate + 2 CO2 + 4 H2.

### Knockout sensitivity at max ATP, glucose anaerobic (`S5_product_profile_maxATP_summary.tsv`)

| scenario | ATP/glc | products per glucose (pFBA) |
|---|---|---|
| full module | 4 | H2 4, acetate 2, CO2 2 |
| PFOR off (PFL only) | 3 | formate 1, acetate 1, succinate 1; CO2 uptake 1 |
| PFL off | 4 | as the full module |
| bifurcating hydrogenase off | 3 | H2 1, acetate 1, succinate 1 |
| all hydrogenases off | 3 | formate 1, acetate 1, succinate 1 |
| FRD placeholder off / D-LDH off / ADHE off | 4 | as the full module |
| ASCT off / SCS off | 2 | no hydrogenosomal products; malate secreted |
| both PEPCKs off | **0** | — (no pyruvate kinase; PEP is a dead end) |
| `--ppdk` option (tested inline) | 4 (4 with PEPCK off) | no-carbon stays 0 |

FVA at 50 % of max ATP for the full module allows, per glucose: D-lactate ≤ 0.67, ethanol ≤ 0.67, succinate ≤ 1.33, formate ≤ 1.33 and H2 ≤ 4. (Before the review fix the file gave H2 ≤ 6 and formate ≤ 2; those extra 2 H2 / 0.67 formate were made from ATP-bought electrons via `FNADH_c0`/`rxn38903_c0`, not from glucose. The earlier README text 'succinate ≤ 1.2' never matched the file's 1.3333.)

### Growth (`G_gapfill_summary.tsv`)

| | bio1_nosterol | bio1_ergosterol |
|---|---|---|
| growth before gapfill (h⁻¹) | 0 | 0 |
| new reactions / reversed | 67 / 1 (review rerun; 66 / 1 before) | 66 / 1 (review rerun; 67 / 1 before) |
| growth after gapfill on MaltExtract_anaerobic (h⁻¹) | **0.0551** | **0.0558** (+ ergosterol supplement) |
| ATP test after gapfill | 4 / 0 (safe) | 4 / 0 (safe) |

**Why growth is zero before gapfill:** many biomass components cannot be produced (`S6_precursor_producibility_pregapfill.tsv`): 56 of 68 for bio1, 50 of 62 for `bio1_nosterol` and 50 of 63 for `bio1_ergosterol`. The causes:
- missing transporters (Mn, Zn and Co have no e0 species, and many amino acids have no uptake route);
- cofactor routes (riboflavin, CoA, heme, siroheme, NAD);
- the template pseudo-reactions `rxn13782/3/4` (protein, DNA and RNA tokens), which are absent from the draft.

**Gapfill blacklist (1,324 base ids):** 1,113 O2-containing template reactions, 141 quinone, 29 cytochrome c and 10 H+-coupled ATP synthase reactions, plus the 34 reactions curated here.

**What the gapfill added (all gene-less):**
- 3 metal exchanges plus transporters for metals and amino acids.
- Riboflavin, CoA and heme steps, including the fumarate-dependent protoporphyrinogen oxidase `rxn09180`.
- Siroheme.
- NAD-dependent DHODH `rxn01361`, replacing the O2-dependent `rxn01360` of the draft.
- The protein, DNA and RNA token reactions.
- No reaction in m0.
- The two variants' solutions differ by a few reactions. An unchanged rerun reproduced the builder's solutions exactly; after the review fix (2 extra S1 blocks) the nosterol solution gained `rxn00856_c0` (reversed putrescine aminotransferase) and the ergosterol solution swapped `rxn00306_c0`/`rxn00856_c0` for `rxn00520_c0` (alternative MILP optima). Growth is unchanged to 4 decimals.

**Products at maximum growth, nosterol variant (mmol/gDW/h; `G_bio1_nosterol_growth_product_profile.tsv`):**

| product | pFBA | FVA at 100 % growth | FVA max at 90 % growth |
|---|---|---|---|
| acetate | 1.75 | fixed | — |
| H2 | 3.36 | 3.36–3.43 | — |
| formate | 0.11 | 0.03–0.11 | 0.51 |
| CO2 | 1.58 | — | — |
| ethanol | 0 | — | 0.16 |
| D-lactate | 0 | — | 0.16 |
| succinate | 0 | — | 0.42 |

**Growth is carbon-limited.**
- Only glucose (0.945) and the glucose half of sucrose (0.0996) are used. Doubling the carbohydrate caps doubles growth.
- Maltose (cap 2.59), maltotriose and the dextrins **cannot be used**: the draft has no maltose or dextrin uptake or hydrolysis. That depends on the CAZyme reactions of synthesis step 5.
- The fructose from sucrose is secreted unused.

### Comparison with known anaerobic-gut-fungus products

Known products are H2, formate, acetate, lactate, ethanol, succinate and CO2.
- The model **can** make all six. FVA at sub-maximal ATP or growth gives non-zero ranges for every one of them.
- Yield-optimal FBA chooses only acetate + H2 (or formate) + CO2. Lactate, ethanol and succinate are ATP-inferior routes, here even more so because there is no pyruvate kinase.
- Matching measured profiles, where formate, lactate and ethanol are typically large, needs extra constraints. Examples: hydrogenase or PFOR capacity, enzyme cost, or measured exchange ratios. That PFL rather than PFOR dominates in Neocallimastigomycota hydrogenosomes is background knowledge (unverified here). The "PFOR off" scenario (3 ATP; formate, acetate, succinate) represents it.

### Reference: iNlan20_KBase1 in the same test (`R_iNlan20_reference_atp.tsv`)

| iNlan20 variant | glucose anaerobic | no carbon |
|---|---|---|
| as stored | 7.27 | 2.27 (reversible `NGAM_c0` ±2.27) |
| NGAM closed | 5.0 (reverse PPS `rxn00147_c0` + adenylate kinase = 2 ATP per PEP) | 0 |
| PPS forward-only | **3.0** (formate 1, acetate 1, ethanol 0.5, succinate 0.5, H2 0.5) | 0 |

`rxn08173_m0` and `CMPL1h_m0` carry no flux in this test. iNlan20 is not an ATP benchmark as stored.

## Assumptions (flagged)

- **Base model:** the old fixture (255060/34/1, curated by atp_harness) stands in for the queued Caecom1 genome. Gene IDs are assumed identical, and the GPR genes were checked against the 2017 GFF (selftest).
- **Compartment:** m0 = hydrogenosome. The draft's other m0 (mitochondrial) reactions, including TCA steps with homology GPRs, are kept unless they are respiratory or listed above.
- **Directions are physiological choices, not DB `?`:** PFOR oxidative, PFL formate-forming, both hydrogenases H2-evolving, malic enzyme decarboxylating, the FRD placeholder fumarate-reducing. PEPCK, MDH, ADHE, D-LDH, ASCT and SCS are reversible.
- **GPRs:**
  - Primary source: Pfam/COG markers in energy_markers.
  - Supplement: KBase DomainAnnotation, for PEPCK-GTP, MDH, D-LDH and fumarase. It is flagged per reaction in `notes['gene_evidence_source']`.
  - The bifurcating-hydrogenase subunit assignment is an inference.
  - Transporters and the ATP-PEPCK carry no GPR (`no_gene_evidence`).
  - The synthesis route (BLAST against Neolan1, then iNlan20 `G_` IDs) was **not** used.
- **Fumarate reductase:** `rxn00284` (NADH, non-electrogenic) is a placeholder for the rhodoquinone FRD. It cannot yield ATP.
- **Pyruvate kinase absence:** no PK hit (cd00288/PRK05826/TIGR01064/COG0469/PF00224/PF02887), and the draft has no PK reaction. No JGI product name says pyruvate kinase. PPDK has 5 genes. The draft maps one of them (gene_15484) to PPS `rxn00147`. PPDK `rxn00151_c0` is optional (`--ppdk`).
- **H+ and H2O:** H+ diffuses freely c0↔m0 (`rxn08730_m0`) and H2O diffuses e0↔c0 (`rxn05319_c0`). With no proton pump or ATP synthase left in m0, H+ coupling cannot make ATP. Five c0 reactions (GAPDH, PFK, PGK and two others) remain H-unbalanced in the model's formulas (`S5_unbalanced_reactions_in_maxATP_flux.tsv`). They are not ATP-relevant, because H+ is exchanged freely.
- **Ergosterol** for variant (ii) is an assumed supplement (not in the malt-extract CSV). Its uptake bound is 1 mmol/gDW/h.
- **Gapfill:**
  - Local ModelSEEDpy (dev, c2e31a0) `MSGapfill`; `binary_check=False`, `prefilter=False`, `minimum_obj` 0.01.
  - This is not KBase `gapfill_metabolic_model`. The KBase app would also need a manual ATP-safe check.
  - All gapfilled reactions are gene-less. The CFCMM evidence rule was **not** applied reaction by reaction.


## Review fixes (independent reviewer, 2026-11-12)

1. **Electron creation (fixed).** New selftest: no carbon, ATP hydrolysis allowed in reverse up to 10 (free ATP), maximise export of H2 / formate / acetate / ethanol / succinate / D-lactate. Before the fix the final model AND both gapfilled models exported **10 H2 or 10 formate (from CO2) with no carbon source**: electrons/H atoms were created at the cost of ATP. Two inherited draft routes, both invisible to the element-balance checks:
   - `FNADH_c0`: `m63_c0` (NAD(+), no formula) -> NADH; closed by `U101_c0` (NADP -> Pi + m63) and NAD kinase `rxn00077_c0`. atp_harness already blocks it in Phch4_2, but not in Caesom1 (no respiration there, so it never made ATP).
   - `rxn38903_c0`: ATP + H2O -> dGDP + Pi (DB mis-mapping; ATP and dGTP are formula isomers) + reversible RNR `r-12-hm_c0` + thioredoxin reductase `r-1024_c0` -> NADPH, then NADH via reversed NADH kinase `rxn00078_c0`.
   The S3 redox-sink audit cannot see an electron *source* whose only sink is H2 (H2 export is closed during that audit). The ATP matrix (4/4/0/0/0) and growth (0.0551/0.0558) are unchanged because these routes cost ATP, but sub-optimal FVA ranges were inflated (50 % max ATP: H2 6 -> 4, formate 2 -> 1.33). Both reactions are now in `EXTRA_BLOCKS` (S1), so they also enter the gapfill blacklist (rxn38903) / are checked not to be re-opened (FNADH, selftest). The 90 %-growth product ranges did not change.
2. **Silent loss of the bifurcating-hydrogenase GPR (fixed).** During this review the upstream `cazyme_gating/energy_markers_Caecom1.tsv` was regenerated (its own review) and the orphan 51/24 kDa rows became `standalone_NuoF/E-like`, `is_positive=False`. `load_gene_evidence` used only `is_positive` rows, so `rxn16350_m0` silently became `no_gene_evidence` (build and the 19 old checks still passed). `load_gene_evidence` now also accepts these two markers when classified `standalone_NuoF/E-like`, and a new selftest fails if any core enzyme (PFOR, PFL, both hydrogenases, ASCT, SCS, ME, GTP-PEPCK) has no GPR.
3. **Not fixed (judgment calls):** reversible pyruvate decarboxylase `rxn13394_c0` (+ `rxn13211_c0`) lets c0 acetaldehyde + CO2 -> pyruvate (moves only the FRD-off formate range 0.5 -> 0 and the PEPCK-off 0-ATP products when made forward-only); gapfilled `rxf00009_c0` is H −4 (NADPH + precorrin-2 -> NADP + sirohydrochlorin, wrong cofactor direction) and `rxn09532_c0` H +2; charge is not meaningful in this model (NAD, NADH, NADP, NADPH and both ferredoxins all carry charge +1), so 'element-balanced' means C/H/N/O/P/S only; the S2 acetate row reports yield 0 with status `unbounded(capped)` (the harness divides by 0 consumed substrate).

## Issues and caveats

- **Suspicious gapfilled NAD route.** NAD is made through a reversed meta-cleavage and aminomuconate path to quinolinate: `rxn00540`, `rxn02948` (reversed), `rxn02743` (reversed), `rxn02989` (reversed), then `rxn02155`. This is very likely non-physiological, an artifact of blacklisting every O2-containing reaction. Nicotinate salvage (niacin is in the medium) should be preferred: blacklist these four and check for a nicotinate transporter plus NAPRT.
- **PFOR evidence is weak.** gene_10504 is a 4,431-aa gene model. Literature (unverified here) puts PFL, not PFOR, in gut-fungal hydrogenosomes. With PFOR on, the maximum-ATP solution is pure acetate + H2.
- **The bifurcating-hydrogenase GPR is an inference.** Without it, the model gives 3 ATP and secretes succinate.
- **Pre-audit cycles.** After S2 the model gave ATP-from-nothing (1000) until `POS5-2_m0` was constrained. Any future addition of m0 nucleotide or Pi carriers must be followed by a rerun of the audits.
- **Draft defects fixed in the module:**
  - No water transport.
  - No m0 ADP/ATP or Pi carrier.
  - No acetate, formate, D-lactate or H2 transport to e0.
  - An N-unbalanced PLP synthase (`r0576_c0`).
- **`rxn09753_m0` is inert only because H+ diffuses freely.** It is H-unbalanced (fumarate + FADH2 → FAD + succinate + H+), reversible, with GPR gene_3204 or gene_6751. Together with `rxn00288_m0` it forms a proton-creating cycle. It carried 6 flux as the hidden m0 H+ source before `rxn08730_m0` was added. If the H+ uniport is ever removed, block it or H-rebalance it.
- **Cross-step flag: water transport in the other drafts.**
  - Checked on `atp_harness/results/Phch4_2_curated_grafted_Hfix.json`: Phch4_2 has only a c0→e0 water **export**. That is `RTRANS-RXN2T-218-L2R…PM-FUNGI_e0`, bounds (0, 1000); its KBase direction was '=', so the curation made it irreversible. Water cannot be imported, so any net water-consuming anaerobic or dFBA flux in Phch4_2 will be distorted.
  - `r0576_c0` is not in Phch4_2.
  - The queued Track A drafts are unchecked. Check `_transports_between(model, 'cpd00001', 'c0', 'e0')` and look for element-unbalanced reactions in the max-ATP flux (`S5_unbalanced_reactions_in_maxATP_flux.tsv` shows how) on every draft.
- **Draft defects not fixed:**
  - No maltose, maltotriose or dextrin route (CAZyme step 5 is required; growth is currently on glucose + sucrose only).
  - Fructose is not used.
  - 5 c0 H-imbalances.
- **Small pFBA artifacts.** Residual fluxes of about 4e-4 (formate, succinate) in the max-ATP table come from pFBA at 99.99 % of the optimum, and a 0.2-flux H-unbalanced c0 loop (`rxn00511`/`rxn00317`) appears in the pFBA solution. Neither changes the yield (4 = the stoichiometric maximum).
- **Gapfill solutions are not unique.** Reruns and the two variants differ by a few reactions. Growth was 0.0551 h⁻¹ (nosterol) and 0.0558 h⁻¹ (ergosterol) after the final fixes; before the water and H+ fixes it was about 0.029 h⁻¹.
- **ATP-test scope.** Every result uses the CFCMM ATP-test medium (carbon fixed at 1; base ions open). The "aerobic" row offers O2 only to confirm that it is irrelevant: no O2 is consumed.
- **Nothing was written to KBase.** Importing the module would need `edit_metabolic_model` or a code cell with user approval.
