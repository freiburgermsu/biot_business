# extracellular_gapfill_pc: extracellular CAZyme reactions, medium connection, ATP-safe gapfill and SACA/GFCA scenarios (*P. chrysosporium*)

This step takes the P. chrysosporium fixture draft 255060/31/1 'Phch4_2' (default_temp, gene_N ids, the same as the queued genome). It starts from the **curated, CFCMM-ETC-grafted, H-fixed model written by `atp_harness`** (`atp_harness/results/Phch4_2_curated_grafted_Hfix.json`) and then does five things:

1. Adds secretion-gated extracellular CAZyme reactions, including a parameterised cellulose-acetate deacetylation.
2. Connects the malt-extract medium.
3. Re-runs the ATP matrix.
4. Gapfills locally with ModelSEEDpy `MSGapfill` against the Fungi template 12998/5/7, with ATP-safe and carbon-safe acceptance.
5. Simulates blank / +cellulose / +GFCA / +SACA with FBA, an enzyme-capacity layer and E-Flux.

Nothing was written to KBase and no job was submitted. Every KBase read goes through the upstream caches (read-only, `biot_model_tools`), and the token is never printed. Upstream deliverables and the repo were only read.

## Run

```bash
PY=~/Documents/py_venv/bin/python
cd scripts
$PY run_pipeline.py              # all stages, ~5 min with Gurobi; rewrites ../results and ../models
$PY test_extracellular.py        # 16 self-tests -> ../results/selftest.tsv (16/16 pass; test 7 added by review)
# options: --base noHfix | --aa9-mode oxidative | --ds SACA=2.45,GFCA=1.8 | --min-growth 0.1
#          --skip-stage-b | --no-acetate-transport
```

Library use:

```python
from extracellular import add_extracellular_reactions, DEFAULT_DS
rep = add_extracellular_reactions(model, "cazyme_gating/reaction_group_genes_Phchr4_2.tsv",
                                  {"SACA": 2.45, "GFCA": 1.8})   # DS values are PLACEHOLDERS
```

The function signature is `add_extracellular_reactions(model, gating_table, ds_by_substrate, aa9_mode="or", include_extensions=True)`. `gating_table` can be a path or a DataFrame, so the same call works for Caecom1 with its own table.

## Files

| file | content |
|---|---|
| `scripts/common.py` | Paths, ModelSEED DB loader (csv module), element/charge balance, base-model loader, ATP-matrix wrappers. |
| `scripts/extracellular.py` | **Task 1.** `add_extracellular_reactions`, gene selection and fallback, balance report. |
| `scripts/media_connect.py` | **Task 2.** Medium uptake-route audit, `ensure_exchanges`, evidence-gated transporters. |
| `scripts/carbon_audit.py` | Fixes class-pool ("isa") bridges and computes a network-consistent carbon residual (added after a defect was found; see below). |
| `scripts/atp_safe_gapfill.py` | **Tasks 3–4.** Blacklist, MSGapfill wrapper (curated directions protected), ATP/carbon-safe bisection loop, integration. |
| `scripts/simulate.py` | **Task 5.** FBA + pFBA + FVA, enzyme-capacity layer, E-Flux (expression deliverable `gpr_expression.run_eflux`). |
| `scripts/run_pipeline.py` | Orchestration. |
| `scripts/test_extracellular.py` | Self-tests. |
| `models/Phch4_2_stage3_extracellular_transport.json` | After tasks 1–2, before gapfill (cobra JSON). |
| `models/Phch4_2_gapfilled_A_maltextract.json` | **Task-literal result**: gapfilled on MaltExtract_aerobic only. |
| `models/Phch4_2_gapfilled_B_malt_minimal.json` | **Final model**: A plus prototrophy gapfill on a defined glucose medium (extension, see 4B). |
| `results/00_*` | Auxiliary biomass closed; class-pool bridges fixed (78); polymer-formula units. |
| `results/01_extracellular_reactions.tsv`, `01_gating_summary.tsv` | Reactions, GPRs, evidence tier, **mass/charge balance**. |
| `results/02_*` | Medium routes before and after; transporters added (with gene evidence); gapfill candidates. |
| `results/03_04_atp_matrix_by_stage.tsv` | 4 ETC variants × 5 conditions at 5 stages. |
| `results/03_04_atp_substrates.tsv`, `03_04_deacetylation_atp_check.tsv` | Pseudo-substrate ATP yields; deacetylation check. |
| `results/04_gapfill_blacklist.tsv` | 538 blacklisted template reactions with reasons. |
| `results/04A_*`, `results/04B_*` | Gapfilled reactions (ID, name, compartment, direction, `fungal_evidence`), rounds, rejected reactions with provenance, bisection log. |
| `results/04_growth_limiting_exchanges_blank.tsv`, `04_nutrient_requirement_checks.tsv` | Growth limitation and essentiality per model. |
| `results/05_*` | FBA, FVA, capacity caps and scenarios, E-Flux (condition- and global-normalised). |
| `results/run_meta.json`, `run_log.txt`, `selftest.tsv` | Run metadata (DS, caps, ModelSEED DB rev, timings). |

## Independent review corrections (2026-11-12)

An adversarial re-run reproduced every number below exactly. It also found the problems listed here. One clear-cut bug was fixed in code; the rest are reported, not fixed. Evidence scripts are in `../review_extracellular_gapfill_pc/`.

1. **Fixed: carbon-creating cellulose route.**
   - The draft's gene-linked `RXN-2043_e0` turns one `Cellulose` cpd11746 unit (C6) into one `Cellodextrins` cpd26683 (C24).
   - Before this step, the cellobiose it leads to only reached a custom, formula-less glucose, so the route was dead. Adding `BGLU_e0` (cellobiose → cpd00027) connected it to real glucose.
   - In the delivered model B, cpd11746 gave **120 ATP** (4× glucose, C balance −18) and cellotriose gave **630 ATP** (C balance −108). Both also gave ATP anaerobically.
   - `extracellular.close_carbon_creating_polymer_reactions` now closes any carbon-unbalanced reaction touching cpd11746 or cpd26683 in e0, which is only `RXN-2043_e0`. The closure is logged in `results/01_closed_draft_carbon_creating.tsv` and covered by self-test 7.
   - The reported scenarios use `glucan_unit_e0` and are unchanged. But any KBase medium containing cpd11746 "Cellulose" would have hit this route.
   - The ATP acceptance suite only tests glucose, acetate and no carbon, so it could not catch this. A per-exchange ATP-per-carbon scan is needed.
2. **Acetate catabolism runs only through non-fungal routes.** Knocking out either reaction below gives acetate ATP = 0 (not catabolised).
   - `rxn34265_c0` is the reverse of pyruvate synthase / PFOR. It is gene-less, `is_obsolete=1` in the ModelSEED DB, and Fd-dependent: acetyl-CoA + CO2 + Fd_red → pyruvate. It is how cytosolic acetyl-CoA reaches the mitochondrion, because the model has no carnitine O-acetyltransferase (rxn01726 is in the template but not in the model) and no isocitrate lyase.
   - The gapfilled `rxn00551_c0` (PPi-PFK) cycles with FBPase as a surrogate pyrophosphatase. The model has no cytosolic PPase (rxn00001_c is in the template).
   - **So the "co-feeding synergy" in §3 is an artifact, not biochemistry.** Glucose + 1 acetate gives 40 ATP (expected 30 + 8 = 38), and glucan + 2.45 acetate gives 52.6 (= 9.2 ATP per acetate, above the CFCMM cap of 8.25).
   - With a cytosolic PPase plus carnitine acetyltransferase (c0/m0) added, and rxn34265/rxn00551 blocked, yields are exactly additive: 38 and 49.6 (= 30 + 2.45 × 8). Acetate with Complex I knocked out rises from 4.2 to 5.0.
   - With PPase and CAT added but rxn34265 kept, glucose rises to **32**. The reverse PFOR is a latent transhydrogenase (NADPH c0 → NADH m0) ATP artifact.
3. **The "−0.25 = rxn05488 H+ symport cost" explanation in §3 is wrong.** Removing the H+ from rxn05488 leaves acetate at 8.0. H+ also moves freely between e0 and c0 through the draft's riboflavin uniport `riboexp_e0` plus the riboflavin/H+ symport `r-1488_e0`, so plasma-membrane H+ coupling costs nothing in this model.
4. **Growth depends on three non-fungal reactions** (each knockout gives μ = 0 on malt).
   - bio1 needs oxidised Q8 in c0, but UQ8 synthesis yields ubiquinol-8, and the Q6 mitochondrial chain cannot oxidise it.
   - The only Q8H2 oxidant left is the chain NO synthase `rxn00399` → NO dioxygenase `rxn03990` → draft nitrate reductase → bacterial nitrite reductase `rxn13647`.
   - The fix belongs in bio1 (Q8 → Q6, or a Q8H2 oxidation link).
5. Smaller points:
   - The fractional `ca_unit` formulas fail SBML fbc validation.
   - `rxn10474` (Co2+ CorA) is `is_obsolete=1`.
   - 21 of 43 Stage-A and 4 of 19 Stage-B gapfilled reactions are H/charge-unbalanced under DB formulas (template protonation).
   - gene_6514 is not significant for SACA vs blank (padj = 1.0); gene_7427 is GH12, not AA9.
   - The NGAM (ATP maintenance) is 0: `rxn00062_c0` has lb = 0.
   - The saved JSON stores 687 open uptake exchanges, so always apply a medium first.

## 0. Base model, and two defects in the draft found here

- **ETC graft.** The graft is taken from `atp_harness` as its saved model; it was not re-grafted here. Loaded as-is, the model reproduces the benchmarks: glucose aerobic **30 / 22 / 12 / 4** (CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO), **2** anaerobic, **0** with no carbon (`03_04_atp_matrix_by_stage.tsv`, stage `00_base_as_loaded`).
- **Auxiliary biomass reactions.** `biomass_c0` and `biomass__DASH__SC5__DASH__notrace_c0` are stored reversible (−1000, 1000). Reversed, `biomass_c0` makes 48 ATP from 48 ADP + 48 Pi. Both are set to (0, 0). The atp_harness closed them only inside its ATP test.
- **Class-pool ("isa") bridges create carbon. This is a new finding.**
  - The draft contains yeast-GEM-style class reactions stored reversible, for example `GABA ⇌ fatty acid (s-0666) ⇌ tetracosanoate`, `Decanoate ⇌ short-chain fatty acid`, `GTP ⇌ PPi + RNA ⇌ UTP` and an Acyl-CoA class with members C21–C47.
  - Through the formula-less class species, a C4 acid becomes a C24 acid and UTP (C9) becomes GTP (C10).
  - Before the fix, a growth solution on the Stage-B model reached **1.88 h⁻¹ by creating carbon**.
  - `carbon_audit.fix_class_pool_bridges` makes **78** bridges one-way (member → class, the yeast-GEM convention). It only does this for formula-less species whose 1:1 partners have at least 2 different carbon counts, ignoring H2O, H+, PPi and Pi. Same-carbon custom aliases are untouched.
  - Fixes per class species: Acyl-CoA `cpd11611_r0` 35; Carboxylic acid `cpd00049_r0` 12; fatty acid `s-0666_e0` 12 and `s-0668_m0` 12; RNA `cpd11613_m0` 3 and `cpd11613_c0` 2; short-chain fatty acid `s-1307_c0` 2.
  - **Sensitivity on the final model B**, reverting one group at a time (malt growth / carbon residual):

    | reverted group | growth | carbon residual |
    |---|---|---|
    | none (all fixes applied) | 1.8591 | +0.046 |
    | Acyl-CoA or Carboxylic acid | 1.8591 | +0.046 (neutral) |
    | fatty-acid pools | 1.876 | **−0.611** |
    | RNA pool | 1.8606 | **−0.164** |
    | all groups | 1.8775 | −0.823 |

    So the fatty-acid and RNA pools are the carbon-creating ones; the two r0 classes are fixed but have no effect.
  - The ATP matrix is unchanged by the fix.
  - Hidden gap this exposed: the Stage-A draft had been making a nucleotide through the RNA pool, which gapfill now fills properly.
- **Polymer formula mismatch. This is bookkeeping, not carbon creation.**
  - Glycogen cpd00155 is C24H42O21 and mannan C18, but every network reaction treats them as one hexose unit.
  - Carbon bookkeeping therefore counts polymers per monomer unit (`POLYMER_UNIT_C`).
  - Consequence for yields: bio1 contains 0.348 mmol of "glycogen" supplied as glucose units. Its carbon is **28.17 mmol C per unit of bio1** (34.43 if glycogen is counted as C24), so the bio1 "gram" is light. Growth rates per unit carbon are inflated by roughly 20–30% compared with a mass-consistent biomass.
- **Carbon residual QC.** Every growth simulation reports C_in − C_out − μ·C(bio1). All final runs are between **+0.03 and +0.10 mmol C gDW⁻¹ h⁻¹**. A positive value means carbon left in exports with no formula; no run is negative.

## 1. Extracellular reactions (task 1): `results/01_extracellular_reactions.tsv`

All reactions are in e0 and irreversible in the hydrolytic direction. **All 14 are element- and charge-balanced under ModelSEED DB formulas and charges** (git `5389554a`).

- **Model formulas versus DB.** Under the KBase object's own formulas, `DEXEXO_DP2` and `DEXENDO_DP4/5/6` show an H imbalance. The cause is that the draft stores maltose as C12H24O11 (the DB has C12H22O11). That is a formula error in the draft, not in these reactions.
- **Charges.** The draft stores charge 1 for almost every compound, so its charges are unusable.

| reaction | stoichiometry | GPR (gate_pass = secreted) |
|---|---|---|
| `DEXEXO_DP{2,3,4,5,6}_e0` | DPn + (n−1) H2O → n glucose | 6 genes: GH15 ×1, GH31 ×5. GH31 may include ER glucosidase II. DP2/DP3 are extensions beyond the brief. |
| `DEXENDO_DP{4,5,6}_e0` | DP4 + H2O → 2 maltose; DP5 + H2O → maltose + maltotriose; DP6 + 2 H2O → 3 maltose | gene_7375 (GH13_32) |
| `CELLULASE_e0` | 2 glucan_unit + H2O → cellobiose | 27 genes: GH5_5 ×2, GH6, GH7 ×7, GH12 ×2, GH45 (gene_4671 is JGI-only, possibly expansin-like), **OR 14 AA9** |
| `BGLU_e0` | cellobiose + H2O → 2 glucose | 4 GH3; no secreted GH1 |
| `CADEAC_<sub>_e0` | ca_unit_<sub> + DS H2O → glucan_unit + DS acetate⁻ + DS H⁺ | 6 genes: CE1 ×2, CE16 ×4. No CE4 passes the gate and Phchr4_2 has no CE5. |

**Pseudo-compounds:**
- `glucan_unit_e0` is C6H10O5 with charge 0, one glucose equivalent.
- `ca_unit_<sub>_e0` is C(6+2DS)H(10+2DS)O(5+DS) with charge 0. This gives C10.9H14.9O7.45 for SACA and C9.6H13.6O6.8 for GFCA.
- Each has an `EX_` reaction (0..1000, so no uptake unless a scenario opens it). EX_ reactions were also added for maltopentaose and maltohexaose, which the draft lacked.

**DS values: SACA = 2.45 and GFCA = 1.8 are PLACEHOLDERS, not data.** They are written into the reaction and metabolite notes and into `run_meta.json`. Pass the collaborator's values with `--ds`.

**AA9 (LPMO).**
- Default `aa9_mode="or"`: the 14 AA9 genes are OR-ed into the cellulase GPR, and **LPMO's O2 and reductant need is not represented**.
- `--aa9-mode oxidative` instead adds `LPMO_CDH_e0`: 2 glucan_unit + O2 + cellobiose → 2 cellobiono-1,5-lactone (cpd00801) + H2O, with GPR (AA9) and (AA3_1 CDH gene_7349). This is balanced and self-tested, but it is not used in the reported runs.

**Fallback.** If a family set has no secreted gene, the GPR falls back to rule-included strict or JGI genes and is flagged `no_secretion_evidence`. This is tested, but it was not triggered for Phchr4_2.

**Existing draft reactions.**
- The draft already has gene-linked e0 hydrolases: maltose `r0451_e0` and cellobiose `r0241_e0`, `r0202_e0`, `r0448_e0`. They produce custom-namespace glucose (`dglc-e_e0`), which cpd-based media and transport do not use.
- The draft has no cellobiose transporter, so no intracellular GH1 reaction was added.

## 2. Medium connection (task 2): `results/02_*`

**Before this step.** Classes over the 57 MaltExtract_aerobic compounds:

| class | count |
|---|---|
| gene-linked uptake | 32 |
| gene-less uptake | 6 (O2, CO2, sucrose, riboflavin, folate, HCO3⁻) |
| reached through e0 hydrolysis | 5 (DP3–DP6, now via `DEXEXO`/`DEXENDO`) |
| no route | 10 |
| no e0 species | 4 (Mn, Zn, Co, molybdate) |

H2O has no uptake transporter (only export), which is harmless.

**Added:**
- e0 species and EX_ for Mn2+, Zn2+, molybdate and Co2+.
- **9 transporters, each only where the genome has family-level gene evidence** (KBase DomainAnnotation Pfam/COG on gene_N, cross-checked against the JGI product name) **and** the reaction matches a Fungi-template or ModelSEED-DB entry (stoichiometry verified):

| compound | reaction | genes (evidence) |
|---|---|---|
| Mn2+ | rxn05618 (H+ symport) | gene_12173, gene_5883 (Nramp PF01566/COG1914) |
| Fe2+ | rxn08473 (H+ symport) | same Nramp genes |
| Zn2+ | rxn09390 (uniport) | 6 ZIP genes (PF02535/COG0428) |
| Fe3+ | rxn05292 (uniport) | gene_11355 (FTR1 PF03239) |
| Mg2+ | rxn05616 (uniport) | 4 CorA genes (PF01544) |
| Co2+ | rxn10474 (uniport) | same CorA genes |
| Cu2+ | rxn05212 (uniport) | 4 Ctr genes (PF04145) |
| thiamin | rxn09657 (H+ symport) | 4 NCS1 genes named "…thiamine…" (gene_6256 and gene_11259 have COG1457 as best COG; gene_2886 and gene_8921 have COG1953 as best COG, so their substrate is more ambiguous) |
| acetate (not in the medium; it is the deacetylation product) | rxn05488 (H+ symport) | gene_4201 FUN34 (PF01184/COG1584) |

The family-to-substrate map is background knowledge. Location ambiguity remains: CorA includes mitochondrial MRS2, and ZIP/Nramp are multi-metal.

**Left as gapfill candidates** (no specific evidence): Ca2+ (only 2 generic PF00520 channels), molybdate, Na+, pyridoxol, biotin and choline. Gapfill then added **rxn05514 (Ca2+/H+ antiporter) run as Ca2+ uptake**, with no fungal uptake evidence (flagged).

**After this step:** every medium compound has an e0 species and an EX_. 40 have gene-linked uptake, 6 gene-less, 5 via e0 hydrolysis, and 6 still have no route: thiamin is reached, and the 6 candidates above.

## 3. ATP matrix after the extracellular reactions (task 3)

Unchanged at every stage: **30 / 22 / 12 / 4 aerobic glucose, 2 anaerobic, 0 no-carbon**, for all four ETC variants (`03_04_atp_matrix_by_stage.tsv`).

**Per glucose equivalent** (`03_04_atp_substrates.tsv`): maltose, maltotriose, maltohexaose, cellobiose and glucan_unit all give **30.0** aerobic; glucan_unit gives **2.0** anaerobic.

**Deacetylation generates no ATP** (`03_04_deacetylation_atp_check.tsv`). The check is ATP(ca_unit) − ATP(1 glucan_unit + up to DS acetate co-fed) ≤ 0.
- Before gapfill: ca_unit = glucan = 30 / 2, and acetate is not catabolised. This pass is **structural only**: the acetate cannot be used, so "glucan + up to DS acetate" is just glucan. The informative rows are after gapfill.
- After gapfill (acetate catabolised):

| | ATP(ca_unit) | ATP(co-fed) | difference |
|---|---|---|---|
| SACA | 52.6 | 52.6 | 0 |
| GFCA | 47.2 | 47.2 | 0 |

- The naive check, glucan + DS × ATP(acetate fed alone) = 30 + DS × 8.0, comes out +3.0 and +2.8 lower than ATP(ca_unit). That is co-feeding synergy: acetate fed alone needs an anaplerotic and gluconeogenic detour (FBPase rxn00549, G3P phosphatase rxn00610 in the pFBA route). It is not ATP made by deacetylation. **[Review: the synergy itself is an artifact of the reverse-PFOR acetyl shuttle and the PPi-PFK pyrophosphatase surrogate; with fungal routes it disappears (49.6 = 30 + 2.45 × 8). See the review corrections, item 2.]**

**Acetate after gapfill:** **8.0 / 4.2 / 2.0 / 0** aerobic and 0 anaerobic. These are all ≤ the CFCMM values 8.25 / 5.25 / 2.25 / 0.
- ~~The −0.25 for CI equals the 1 H+ that the rxn05488 symport costs per acetate (0.25 ATP at 4 H+/ATP).~~ **[Review: falsified. A uniport version still gives 8.0; see the review corrections, item 3.]**
- The larger noCI deficit (4.2 vs 5.25) was **not explained**. It is below the cap, so it is not an artifact flag. **[Review: it comes from the NADPH-consuming reverse-PFOR route; with a carnitine shuttle it is 5.0.]**

## 4. Local gapfilling (task 4)

### Method

| item | setting |
|---|---|
| tool | ModelSEEDpy dev (`~/Documents/ModelSEEDpy`, branch `atp-safe-and-drain-fixes`), `MSGapfill` |
| template | Fungi template 12998/5/7 via `MSTemplateBuilder.from_dict`: 9,892 reactions, all with GapfillDirection '=' |
| target | `bio1` |
| minimum objective | 0.1 h⁻¹ |
| binary check | `binary_check=True` (Gurobi MILP) |
| solution bounds | gapfilled reactions are added in the gapfilled direction only, with 1000 bounds |

**Curated directions are protected.** MSGapfill's template extension re-opens every existing model reaction with lb or ub equal to 0, because every template reaction is '='. That would undo the atp_harness curation. The re-openings are reverted before solving: **491 in Stage A, 534 in Stage B**. Gapfill can therefore only add reactions.

**Blacklist: 538 unique template reactions (`04_gapfill_blacklist.tsv`).** A reaction can have several reasons, so the counts overlap:

| reason | reactions |
|---|---|
| obsolete in the ModelSEED DB | 224 |
| DB status MI/EMPTY (mass-imbalanced), e.g. rxn05296 "Protein synthesis (B. subtilis)" | 146 |
| not in the DB and a reagent has no formula | 108 |
| not in the DB and unbalanced under template formulas | 47 |
| cytosolic proton-pumping respiration (H+ c↔e plus quinone, cyt c, O2, NAD(P)H, FAD or ferredoxin) | 34 |
| the 6 listed bacterial ETC ids (rxn10122/10806/10042/10113/13726/06108) | 6 |
| H+-translocating ATPase/synthase in c | 4 |

Without the MI filter, gapfill picked rxn05296 reversed. Together with the draft's "aa-tRNA → Protein" reactions, that created free amino acids (growth 1.79).

**ATP- and carbon-safe acceptance.** Every solution is added to a copy of the model and must pass all of the following:
- ATP yield ≤ the pre-gapfill baseline for glucose aerobic (CI and noCI), glucose anaerobic, no-carbon aerobic and anaerobic;
- acetate ≤ 8.25;
- bio1 = 0 with no carbon input;
- carbon residual of the gapfill-medium growth solution ≥ −0.05.

Offenders are isolated by recursive bisection (each half is added on top of the already-accepted set), blocked in the offending direction in the gapfill model, and gapfill is re-run.

### Stage 4A: MaltExtract_aerobic (as specified)

- **43 reactions added** (`04A_gapfilled_reactions.tsv`): 41 in c0, 1 c0/m0 (`rxf11229_m0`) and 1 c0/e0 (`rxn05514_c0`). All are new, none reversed, all in the gapfilled direction only.
- **3 rounds; 3 rejections:**
  - `rxn00570_c0` reversed (hydroxylamine + O2 direction, which would generate O2/redox);
  - `rxn02504_c0` (dihydroneopterin aldolase, legitimate folate biosynthesis);
  - `rxn03978_c0` (NH3:cyt c oxidoreductase).
- None of the three still violates when re-added alone on top of the final model. They were rejected only in combination with other candidates of that round, so these are collateral rejections. Blocking rxn02504 keeps folate import-dependent.
- **Growth on MaltExtract_aerobic: 0.5605 h⁻¹** (carbon residual +0.04).
- **ATP matrix after gapfill: 30 / 22 / 12 / 4, 2, 0**; acetate 8.0 / 4.2 / 2.0 / 0.

**Stage 4A is not carbon-limited.**
- Growth is identical in every scenario.
- The binding constraints are tryptophan, niacin and folate import, each with reduced cost −35.
- Lys, Ile, Phe, Tyr, Arg, His and Trp are **essential** (`04_nutrient_requirement_checks.tsv`). Gapfilling on a medium that contains every amino acid never needs their biosynthesis.

**Suspect additions** (column `fungal_evidence`):
- bacterial ubiquinone-8 route: rxn03393, rxn03394, rxn03395, rxn03893, plus rxn13477. They are needed only because the template bio1 demands **Q8 (cpd15560) in c0**, which is a biomass-composition caveat.
- nitrite reductase (Q8) rxn13647;
- animal-type NO synthase rxn00399 and NO dioxygenase rxn03990;
- Ca2+/H+ antiporter reversed (rxn05514);
- the massless KBase flags rxn13782/13783/13784 (protein/DNA/RNA), which bio1 requires;
- every other reaction is `not_checked`.

No gapfilled reaction has a GPR, and the grafted ETC is still `pending_trackB_gpr`. The cazyme_gating deliverable already names candidate genes (AOX gene_8346; Complex I nuclear core gene_6268/5920/4747/511; NDH-2 gene_7573/10405/8453/1556; SDH gene_2507/7347/9373; F1 α/β/γ/OSCP). They were **not** attached here because that is out of scope; `biot_model_tools.graft_cfcmm_etc(gene_map=...)` is the hook.

### Stage 4B: prototrophy gapfill on a defined medium (EXTENSION; final model)

**Why.** Without it, no carbon scenario can change growth. The medium is Kirk-type: glucose 10, NH4+, salts and trace metals, and thiamine 0.01 (`04B_minimal_medium.json`). Its composition is an **assumption from background knowledge** and is not in the brief.

**Result:**
- 4 rounds; **19 reactions added**: Lys (homoaconitate route), Phe/Tyr, His, Arg, Ile/Val, chorismate and others.
- 7 rejections (`04B_gapfill_rejected.tsv`); none still violates alone on top of the final model. They failed only together with other candidates of their round, which makes the ATP-safe filter order-dependent: a different candidate ordering could have rejected different reactions.
- **Growth: 1.859 h⁻¹ on MaltExtract_aerobic, 1.403 h⁻¹ on the defined medium.** Carbon residual +0.05.
- **ATP matrix unchanged: 30 / 22 / 12 / 4, 2, 0**; acetate 8.0 / 4.2 / 2.0 / 0.
- Growth is now carbon-limited: the binding exchanges are the malto-oligosaccharides, then trace vitamins.
- No amino acid is essential.

**Plausibility flag.** Carbon conversion is about 67% of the carbon taken up into biomass (52.4 of 78.5 mmol C). That is about 0.80 gDW per g glucose-equivalent per bio1 unit, or about 0.6 g/g after correcting for the light bio1. This is at the top of what is plausible for aerobic fungi.

**Thiamine.** The model grows without thiamine, so TPP is synthesised de novo. This contradicts the reported thiamine requirement of P. chrysosporium (background knowledge, not verified).

**Fallback not needed.** MSGapfill worked with the legacy template, after the blacklist and the direction protection, so the planned cobra-MILP fallback was not used.

## 5. Scenarios (task 5): `results/05_*`

**Setup.**
- Substrate supply is **PLACEHOLDER**: 10 anhydroglucose units (= 10 glc-eq) per gDW per h for each substrate, the same as the malt carbohydrate cap.
- The malt medium is unchanged.
- Fluxes below are pFBA at the FBA optimum (mmol gDW⁻¹ h⁻¹).
- FVA (99.9%) shows that cellulase and deacetylation are fixed at these values (for example cellulase in [4.985, 5]).

**Static FBA, final model B:**

| condition | μ (h⁻¹) | cellulase (cellobiose) | deacetylation | acetate secreted | μ without acetate uptake | acetate secreted without uptake |
|---|---|---|---|---|---|---|
| blank | 1.859 | 0 | 0 | 0 | 1.859 | 0 |
| +cellulose | 3.266 | 5.0 | 0 | 0 | 3.266 | 0 |
| +GFCA (DS 1.8) | 4.050 | 5.0 | 10 | 0 (consumed) | 3.266 | 18.0 |
| +SACA (DS 2.45) | 4.282 | 5.0 | 10 | 0 (consumed) | 3.266 | 24.5 |

In model A every condition gives μ = 0.5605, because growth is amino-acid- and vitamin-limited; SACA without acetate uptake secretes 3.4 acetate.

**What plain FBA says.** It does **not** reproduce the data (SACA ≈ blank, GFCA ≈ cellulose). With no kinetic or accessibility limit, every acetylated unit is fully deacetylated and hydrolysed.
- CA is therefore never worse than cellulose.
- If acetate can be taken up, more acetyl groups mean more carbon and energy, so SACA > GFCA > cellulose.
- Without acetate uptake all three are identical, and only acetate secretion differs (24.5 vs 18.0, i.e. the DS ratio).

**Enzyme-capacity layer** (`05_capacity_*`). Only the extracellular reactions are capped:

  cap_r(cond) = 10 × E_r(cond) / max over conditions of E_r

- E_r is the GPR value: the maximum over the OR-ed genes of the linear TPM-like expression.
- Deacetylation is capped in **acetyl groups** (DS·v ≤ cap), so a higher DS costs more esterase turnover per glucan unit.

The expression data change the picture:
- **SACA induces the CE esterases.** gene_6514 is 81 → 377; gene_2190, gene_7027 and gene_7903 are significantly up (padj 0.012 / 0.005 / 0.002). The AA9 gene_555 goes 31 → 747 (padj 0.001) and gene_7427 27 → 309.
- **GFCA represses them.** gene_6514 is 81 → 8.8 and gene_4994 → 0.

Resulting esterase caps (acetyl/gDW/h) and cellulase caps (glc-eq):

| | blank | cellulose | GFCA | SACA |
|---|---|---|---|---|
| esterase cap | 2.15 | 0.78 | **0.31** | **10** |
| cellulase cap | 3.0 | 6.8 | 10 | 7.6 |

Growth under the capacity layer:

| | blank | +cellulose | +GFCA | +SACA |
|---|---|---|---|---|
| μ, model B | 1.859 | 2.810 | **1.899** | **2.894** |
| μ, model B without acetate uptake | 1.859 | 2.810 | 1.883 | 2.433 |

**E-Flux.** Every GPR-scored internal reaction is capped, on the linear TPM-like scale; vmax sweeps 100 / 1000 / 10000. The results depend strongly on vmax and normalisation.

Model B, vmax 10000, μ (h⁻¹):

| normalisation | blank | +cellulose | +GFCA | +SACA |
|---|---|---|---|---|
| condition (deliverable default) | 1.85 | 2.72 | 1.08 | 4.20 |
| global (all conditions share the max) | 1.46 | 2.38 | 1.08 | 2.71 |

- At vmax 1000 the condition-normalised values are 1.29 / 0.45 / 0.18 / 1.56: a single hugely induced gene in the cellulose and GFCA conditions shrinks every other cap.
- GFCA is limited by the **deacetylation cap** in every expression layer.

**Answer: do SACA and GFCA differ, and why?**
- **Plain FBA:** no, except through acetate. SACA ≥ GFCA ≥ cellulose with acetate uptake; identical without it. This is the opposite of the data's direction.
- **Expression-constrained (capacity or E-Flux):** yes, but **GFCA comes out ≈ blank and SACA ≈ cellulose, the reverse of the transcriptome-level phenotype.**
  - The esterase genes are induced by SACA and repressed by GFCA.
  - The model also assumes that every unit must be fully deacetylated before any cellulase can act.
  - So esterase expression decides the outcome.
  - There is also circularity: the expression is the fungus's response to the substrate, not an independent capacity.
- **The constraint most likely to discriminate is substrate accessibility as a function of DS, not esterase capacity.** For example:
  - cellulases act only on unsubstituted runs, so the accessible fraction is about (1 − DS/3)^k under random substitution: 6.4% vs 0.6% of units fully unsubstituted at DS 1.8 vs 2.45;
  - or esterase kcat falls steeply with DS on the insoluble polymer.
- Either needs measured data: real DS, the substitution pattern, released acetate and glucose, and CE activity on CA. Neither was implemented; both are recommended next steps.

## Assumptions (flagged)
- The fixture 255060/31/1 stands in for the queued Phchr4_2 draft, with the same gene_N ids. The base is the atp_harness **H-fixed** model; its 3 H+-coefficient edits and 5 direction constraints are inherited (`--base noHfix` is available).
- **PLACEHOLDERS:** DS (SACA 2.45, GFCA 1.8); substrate cap 10 glc-eq gDW⁻¹ h⁻¹; capacity reference 10. The malt uptake caps come from the media deliverable's k = 0.370.
- Extracellular reactions: lumped stoichiometry; DP2/DP3 hydrolysis and GH9/GH48 are extensions; cellulose-acetate activity of CE1/CE16 is an inference; complete deacetylation is required before hydrolysis.
- AA9's O2 need is not modelled in the default mode.
- The transporter family-to-substrate map is background knowledge. The acetate transporter (FUN34 family, which also contains ammonium exporters) is added by default; scenarios are reported without it as well.
- Stage 4B's minimal medium (Kirk-type with thiamine) is a background-knowledge assumption; Stage 4A is the task-literal gapfill.
- The class-pool fix assumes the yeast-GEM member → class convention. Polymer species are counted per monomer unit in carbon bookkeeping only; formulas are not edited.
- The ATP tests use the CFCMM convention medium; acetate-uptake acceptance is capped at 8.25 (CFCMM).

## Issues / not done
- **Stage 4A growth is not carbon-limited** (amino-acid auxotrophies from rich-medium gapfill). Stage 4B fixes this, but it is an extension beyond the brief.
- **Gapfilled reactions have no GPRs.** 12 of the 43 Stage-A additions are flagged in `fungal_evidence`: the bacterial UQ8 route (5), nitrite reductase (Q8), NO synthase and NO dioxygenase, the Ca2+/H+ antiporter used as uptake, and 3 massless KBase flags. The other 31 Stage-A and all 19 Stage-B additions are `not_checked`; no fungal-evidence review was done. The template bio1 requires Q8 in c0 and glycogen as C24. Biomass composition should be revisited (synthesis step 9).
- **Rejected reactions include legitimate biosynthesis** (rxn02504 dihydroneopterin aldolase in A; rxn01188 in B). They are rejected because they expose latent cycles in combination with other candidates. The bisection is greedy and not provably minimal.
- **The model synthesises thiamine de novo** (vs the reported auxotrophy). Folate stays import-limited in model A.
- **Biomass yield is high** (bio1 is light by about 20–30% because of glycogen-unit bookkeeping).
- **Unexplained acetate deficit with Complex I knocked out:** 4.2 vs CFCMM 5.25.
- **rxn05514_c0** (Ca2+/H+ antiporter run as Ca2+ uptake, exporting H+) is the only gene-less H+-coupled transporter that gapfill introduced. It passed every ATP test.
- **Fe2+ and Fe3+ are each essential** (`04_nutrient_requirement_checks.tsv`). That is because the template bio1 consumes both iron species separately (media deliverable note), not because a transporter is missing.
- **The strict LP "maximum carbon creation" test** is dominated by polymer-formula bookkeeping (mannan and starch exports), so it was not used as an acceptance criterion. The per-solution carbon residual was used instead.
- **E-Flux results are very sensitive** to vmax and normalisation, and E-Flux leaves gapfilled and grafted reactions unconstrained because they have no GPR.
- Nothing was imported to KBase. The final model is local JSON only.
