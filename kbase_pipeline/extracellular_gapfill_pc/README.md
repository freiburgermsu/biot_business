# extracellular_gapfill_pc: extracellular CAZyme reactions, medium connection, ATP-safe gapfill and SACA/GFCA scenarios (*P. chrysosporium*)

This step takes the P. chrysosporium fixture draft 255060/31/1 'Phch4_2' (default_temp, gene_N ids, the same as the queued genome). **Round 2 (current): see the pc_chain section below; it rebuilds everything from the raw fixture without the greedy fit.** Round 1 started from the **curated, CFCMM-ETC-grafted, H-fixed model written by `atp_harness`** (`atp_harness/results/Phch4_2_curated_grafted_Hfix.json`) and then does five things:

1. Adds secretion-gated extracellular CAZyme reactions, including a parameterised cellulose-acetate deacetylation.
2. Connects the malt-extract medium.
3. Re-runs the ATP matrix.
4. Gapfills locally with ModelSEEDpy `MSGapfill` against the Fungi template 12998/5/7, with ATP-safe and carbon-safe acceptance.
5. Simulates blank / +cellulose / +GFCA / +SACA with FBA, an enzyme-capacity layer and E-Flux.

Nothing was written to KBase and no job was submitted. Every KBase read goes through the upstream caches (read-only, `biot_model_tools`), and the token is never printed. Upstream deliverables and the repo were only read.

## Round 2 (2026-11-12): the sequential P. chrysosporium fix chain (`pc_chain`) — CURRENT

Round 2 replaces the round-1 flow below. The round-1 sections are kept as history; their numbers came from the greedy fit and the old gapfill.

**What changed and why.**
- The base model is no longer the greedy-fitted `Phch4_2_curated_grafted_Hfix.json`. It is rebuilt from the raw fixture with no benchmark-targeted step.
- Bio1 now uses ubiquinone-6 in m0.
- Acetate runs only through gene-supported fungal routes.
- Gapfilling ran once, on the vitamin-open gapfill medium, with stronger acceptance tests.
- The extracellular reactions now use the mechanism-split GPRs.
- The scenarios use the shared E-Flux normaliser.

Every step is logged with its evidence, and nothing was written to KBase.

### Run

```bash
cd kbase_pipeline
~/Documents/py_venv/bin/python pc_pipeline.py                  # a0 .. h, about 15 min with Gurobi
~/Documents/py_venv/bin/python pc_pipeline.py --from-stage d   # resume from models/pc_c.json
~/Documents/py_venv/bin/python pc_pipeline.py --to-stage c --ds SACA=2.45,GFCA=1.8 --min-growth 0.1 --skip-fva
cd extracellular_gapfill_pc/scripts && ~/Documents/py_venv/bin/python test_extracellular.py   # 26/26 pass
```

**Code.**
- `../pc_pipeline.py` orchestrates the stages.
- `scripts/pc_steps.py` holds the stage functions.
- Library functions are in `../atp_harness/biot_model_tools.py` (round-2 section).

**Outputs.**
- Per-stage evidence tables: `results/pc_chain/<stage>_*.tsv`.
- Stage table: `results/stage_table.tsv`.
- Run metadata: `results/pc_chain/pc_run_meta.json`.
- Models: `models/pc_<stage>.json`. The final model is `models/Phch4_2_pc_final.json` (cobra JSON).
- `models/` is gitignored, so re-run the pipeline to regenerate the models.

**Determinism.**
- Reactions are sorted (`model_from_dict(model_to_dict(m, sort=True))`), and Gurobi runs single-thread with the dual simplex and a fixed seed (`biot_model_tools.make_deterministic`).
- Every stage starts from `bt.sort_model(m)`, so a resumed run (`--from-stage`, model read from JSON) solves the same LPs as a full run. Without this, pFBA split ties between CBH_e0 and EG_e0, which have identical stoichiometry, differently.
- With the final code, two full a0→h runs (runs 2 and 3) gave identical bounds, stoichiometry and GPRs for every stage model (a0 to g: 2,843 to 2,909 reactions) and an identical `stage_table.tsv`.
  - 47 of 49 result TSVs were byte-identical.
  - The 2 others differ only in a timing column (`d3_gapfill_rounds.tsv`) and in the order inside one list string (`d0_media_routes_after.tsv`; now sorted in `media_connect.py`).
- A resume from f (`--from-stage f`) reproduced all 49 TSVs and the stage table byte for byte.
- Run 1, made before the per-stage canonicalisation, differed in one a1 audit pick: rxn00536_c0 (DB '=') instead of rxn02358_c0 (DB '<', the higher-evidence pick now made). Every ATP value was identical.
- Cosmetic byte differences found along the way are fixed: graft-log row order from set iteration, signed zero, and int vs float bounds in logs.
- Verifier rerun (2026-11-12): models a0–c, e, g and `Phch4_2_pc_final.json` and every TSV except the timing column were byte-identical. But `pc_d.json`/`pc_f.json` differed in **gene order** between every pair of runs (3 runs, from gene index 699 on). The content was identical. Cause: cobra's `Reaction.update_genes_from_gpr` creates genes by iterating a `set` of gene ids, so the order depends on the per-process string-hash seed. Fix: `pc_pipeline.py` now saves every stage model and the final model with `save_json_model(..., sort=True)`. The `d0_media_routes_after.tsv` difference listed above came from the committed file predating the sort in `media_connect.py`, not from live nondeterminism; a rerun of the current code regenerates it in sorted order.

### Stage table (`results/stage_table.tsv`): ATP per carbon source, CFCMM ATP-test medium

Labels:
- **validated**: no benchmark-targeted step and all 6 glucose targets reproduced.
- **independent, NOT reproduced**: no benchmark-targeted step.
- **benchmark-informed, un-fitted**: the a2 candidate constraints came from the round-1 greedy fit, which targeted the CFCMM values. Each was kept only with independent evidence.
- **fitted**: diagnostic only.

| stage | glc CI (30) | glc noCI (22) | glc AOX+CIII-KO (12) | glc noCI+AOX+CIII-KO (4) | glc anaer (2) | no C (0) | acetate CI / noCI (8.25 / 5.25) | label |
|---|---|---|---|---|---|---|---|---|
| round-1 Hfix (quoted, not re-run) | 30 | 22 | 12 | 4 | 2 | 0 | 8.25 / 5.25 (test-only module) | fitted |
| a0 graft + audits | 32 | 26 | 16 | 11 | 2.42 | 0 | 0 / 0 (no route) | independent, NOT reproduced (1/6) |
| a1 + global m0 H+ bookkeeping | 31 | 25 | 16 | 11 | 2.42 | 0 | 0 / 0 | independent, NOT reproduced (1/6) |
| a2_diag_fitted (DIAGNOSTIC: + the dropped round-1 constraints) | 30 | 22 | 12 | 4 | 2 | 0 | 0 / 0 | fitted (6/6) |
| a2 + round-1 constraints that have evidence | 30 | 22 | 13.5 | 8 | 2 | 0 | 0 / 0 | benchmark-informed (4/6) |
| b quinone | 30 | 22 | 13.5 | 8 | 2 | 0 | 0 / 0 | benchmark-informed (4/6) |
| c acetate routes | 30 | 22 | 13.5 | 8 | 2 | 0 | **8.0 / 5.0** | benchmark-informed (4/6) |
| d gapfill | 30 | 22 | 13.5 | 8 | 2 | 0 | 8.0 / 5.0 | benchmark-informed (4/6) |
| f extracellular (final) | 30 | 22 | 13.5 | 8 | 2 | 0 | 8.0 / 5.0 | benchmark-informed (4/6) |

- Acetate anaerobic is 0 at every stage, and no-carbon ATP is 0 in every ETC variant at every stage.
- With AOX added and Complex III knocked out, the acetate yields at stages c–f are 2.0 (with CI) and 0 (no CI).

**The un-fitted glucose matrix does not reproduce the CFCMM AOX rows.** The whole difference comes from the gene-linked Cyb2-type L-lactate:cytochrome c oxidoreductase `rxn00145_m0` (gene_7290, PF01070 FMN-dependent dehydrogenase). It moves cytosolic NADH electrons through lactate to cyt c, which bypasses Complex III.
- Closing it, as a diagnostic only, gives exactly 12.0 / 4.0.
- In the noCI + AOX case the shuttle also runs the pyruvate/H+ carrier `r-1482_m0` in its matrix-export direction.
- Round 1 blocked rxn00145 only to hit 12. Its "elementally unbalanced" justification was a formula artifact: the cyt c formulas carry R groups, and the reaction is DB-balanced. So the block is dropped.
- Open question: whether Cyb2 has IMS/m0 localisation in P. chrysosporium, and whether MPC can export.

### (a) The un-fitted ATP baseline

- **a0.** Built from the raw 255060/31/1 with `restore_directions`, the 3 audits (19 fixes before the graft), the CFCMM ETC graft (9 added, 25 quarantined, 30 quinone renames) and the audits again (9 fixes). There is no greedy step.
- **a1.** `rebalance_h_compartment(m0)` H-rebalances **18** single-compartment m0 reactions that are unbalanced only in H under the model's own formulas.
  - It is not route-selected. It covers all 3 round-1 Hfix H edits (rxn00616_m0, rxn00097_m0, rxn12212_m0) plus the 15 that the review listed.
  - Three multi-compartment reactions are only listed (`a1_m0_H_rebalance.tsv`).
  - The DB-formula H balance is reported beside each one. Model formulas are used because the KBase objects follow one older protonation convention; mixing in DB formulas breaks the NAD(H)/FADH2 bookkeeping, as round 1 showed.
  - The post-edit audits then made 6 fixes. Five were NAD(P)H shuttle picks.
  - The sixth came from the new **PPi-energy audit** (`audit_ppi_energy`: a free PPi source must not make ATP). It forbade `rxn00380_c0` ADP-sulfurylase forward, which the ModelSEED DB marks `<`. With the DB-allowed reverse of ATP-sulfurylase rxn00379, that direction formed ADP + PPi → ATP + Pi.
  - This is the mechanism behind round 1's noCI over-yield, which the greedy step had "fixed" by blocking rxn00379 against its DB direction.
- **a2.** Each of the 6 round-1 fitted direction constraints was re-evaluated against independent evidence only (`a2_round1_constraint_evidence.tsv`):

| constraint (round-1 origin) | evidence | decision |
|---|---|---|
| rxn00690_c0 formyl-THF synthetase, ATP-forming reverse forbidden (greedy, anaerobic) | ModelSEED DB `>` forbids exactly that direction | **keep** (the review's physiological objection, formate overflow, is noted; the DB is the stated evidence rule) |
| rxn34265_c0 PFOR forward forbidden (greedy, CI) | ferredoxin-dependent, no GPR, no PF01558/PF01855/PF17147/PF10371 gene in Phchr4_2, DB is_obsolete=1 | **keep**; fully blocked in (c) |
| rxn00379_c0 ATP sulfurylase, ATP-forming direction forbidden (greedy, noCI) | DB `<` ALLOWS only the forbidden (ATP-forming) direction | **drop**; the real artifact is rxn00380 (see a1) |
| rxn00145_m0 Cyb2 forward forbidden (greedy, AOX) | DB `?`, gene_7290, DB-balanced; cyt c formulas carry R groups | **drop** |
| r-1182_m0 malate/citrate antiport forward forbidden (greedy, noCI+AOX) | formula-less custom citrate pool (s-0507/s-0509), gene_11678 ('mitochondrial tricarboxylate transporter'); cannot be balanced | **drop**; the custom pool is flagged |
| rxn00506_m0 reverse forbidden (Hfix acetate greedy) | DB `>` | **keep** |

**Result.**
- Glucose: 30 / 22 / 13.5 / 8 aerobic, 2 anaerobic, 0 without carbon.
- The independent stages a0 and a1 reproduce only the no-carbon target, so none is labelled "validated".
- The a2-based rows match 4/6 targets. They are "benchmark-informed", not validated, because the candidate set came from a benchmark-targeted search.
- `greedy_overyield_fix` now runs only behind `run_atp_tests.py --greedy`, as a diagnostic.

### (b) Quinone strategy: one ubiquinone-6 pool in m0

**Change.** bio1's oxidised ubiquinone-8 in c0 (cpd15560_c0, 0.0049 mmol/gDW) is replaced by ubiquinone-6 in m0 (cpd15290_m0), with the same molar coefficient.

**Justification.**
- The draft already has a gene-linked yeast-type Coq pathway in m0 that ends at ubiquinol-6:
  - `r-0571_m0`: gene_2447 COQ7 or gene_3575 COQ3;
  - rxn03224 / rxn03390 / rxn03391 / rxn03392_m0;
  - COQ4 is gene_6669 and COQ6-like is gene_3974 in the genome.
- The grafted CFCMM chain (CI/CII/CIII/AOX) re-oxidises ubiquinol-6 in m0.
- The c0 ubiquinone-8 route of the Fungi template is gene-less and bacterial (octaprenyl, UbiD/H/G type).

**Reactions closed (7, `b_quinone_changes.tsv`).**
- Quinone reactions that are C-unbalanced under model formulas, i.e. chain-length mismatches: rxn06942_m0 (octaprenyl precursor ⇌ Q6), rxn13083_m0 (FADH2 + Q9 → Q6H2), and the c0 Q6 → generic-QH2 dead-end reactions rxn38877_c0 and RXN2T-505_c0.
- Three `_m0`-labelled SDH duplicates that reduce c0 quinones (gene_2507). The SDH function stays with rxn09417_m0 / rxn38995_m0 / rxn06109_m0 (Q6, m0).

**Outcome.** Gapfill (d) no longer adds NO synthase rxn00399, NO dioxygenase rxn03990 or the Q8 nitrite reductase rxn13647. These are also blacklisted.

**Caveats.**
- **P. chrysosporium's native ubiquinone chain length (Q9/Q10 is typical of basidiomycetes) is NOT verified here.** Q6 is used because the grafted CFCMM chain and the draft's gene-linked Coq reactions use it.
- The choice does not change ETC stoichiometry: CI 4 H+, CIII 4, CIV 4 per O2, ATP synthase 4 H+ + 1 for the ADP/ATP carrier, as in CFCMM.
- bio1 mass changes by about 0.07 % (C39 vs C49 per 0.0049 mmol).

### (c) Acetate routes (all with Phchr4_2 DomainAnnotation 255060/27/1 evidence; `c_acetate_route_changes.tsv`, `c_gene_evidence_pfam.tsv`)

| change | reaction | genes / evidence |
|---|---|---|
| blocked (0,0) | rxn34265_c0 PFOR | no GPR; no PFOR Pfam; DB obsolete |
| added | rxn00001_c0 inorganic pyrophosphatase (DB `>`) | **gene_6149** (PF00719, 203 bits; JGI 'inorganic diphosphatase'); H+ adjusted to the model's protonation convention |
| added | rxn01726_c0 and rxn01726_m0 carnitine acetyltransferase (DB `=`) | **gene_3307** (PF00755 + JGI 'carnitine acetyl transferase'). The other PF00755 genes (gene_5354, 7929, 9610, 9614) are named ChoActase/COT/CPT and already carry the long-chain acyl-carnitine reactions, so they are not used |
| kept (exists) | r-1171_m0 carnitine/acetylcarnitine antiporter c0↔m0 | draft GPR gene_5649 (JGI 'hypothetical'); **gene_3243** (PF00153, JGI 'carnitine/acyl carnitine carrier', CRC1-like) is reported, not added |
| GPR extended | rxn00175_c0 acetyl-CoA synthetase | draft gene_9961 (PF00501, JGI 'hypothetical') **or gene_12334** (PF00501, JGI 'acetyl-coenzyme a synthetase'). PF16177 (ACAS_N) is not in this DomainAnnotation, so ACS is resolved by name |
| added | rxn05488_c0 acetate/H+ symport | gene_4201 (FUN34, PF01184/COG1584), as in round 1 |
| removed from the gapfill pool | rxn00551 PPi-PFK | the only PF00365 gene (gene_9707) is the ATP-PFK |

**Post-edit audit.**
- The CAT shuttle exposed one ATP-from-nothing cycle: ATP-citrate lyase's custom namespace duplicate `r-2008_c0`, run in reverse, plus a custom OAA/H+ carrier.
- The standard audit broke it at `r-1444_m0`: matrix H+ export, category "non-respiratory H+ export from the matrix".

**Result: acetate 8.0 / 5.0 / 2.0 / 0 aerobic (CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO), 0 anaerobic**, matching the review's counterfactual (8.0, noCI 5.0).
- Co-feeding is additive: ca_unit SACA = 49.6 = 30 + 2.45 × 8.0, and GFCA = 44.4 = 30 + 1.8 × 8.0.
- The round-1 "synergy" (52.6 / 47.2) is gone, and the joint co-feeding screen reports 0 excess.

### (d) ATP-safe gapfill, run once on MaltExtract_aerobic_gapfill

**Pre-gapfill fixes (d0).**
- The 78 class-pool bridges are made one-way, as in round 1.
- RXN-2043_e0 (cellulose C6 → cellodextrin C24, the round-1 review fix) is closed before the gapfill.
- Two reactions that the ModelSEED DB itself marks mass-imbalanced in carbon, and that are C-unbalanced in the model with no macromolecule species, are closed: **rxn05941_c0** (H2O ⇌ N-acetylglucosamine) and **rxn13146_c0** (N-acetylputrescine oxidase, +1 C per turn). The second was the carbon source behind the anaerobic negative-C-balance rows of the scan.
- The 8 evidence transporters of round 1 are added.

**Gapfill set-up.**
- MSGapfill with the Fungi template 12998/5/7, target bio1 ≥ 0.1, curated directions protected (493 re-openings reverted).
- Blacklist (`d2_gapfill_blacklist.tsv`): the round-1 rules plus `pc_extra`:
  - rxn00399 (no PF02898), rxn03990 (no flavohemoglobin domain architecture: only a lone PF00042 globin, gene_10653, at 42 bits), rxn13647, rxn00551 and rxn34265;
  - every Q8 / menaquinone template reaction;
  - every template reaction that is carbon-unbalanced under template formulas.
- Acceptance: the round-1 ATP checks plus two **joint screens** run over all carbon exchanges at once.
  - ATP above an electron-based ceiling: P/O(NADH_m0) of the network itself = 3.0, i.e. 1.5 ATP per electron, + 0.5 ATP per C + 1 per P.
  - Carbon created, with CO2 included.
  - After acceptance, a **per-exchange ATP-per-carbon gate** runs over 968 exchange × O2 rows: flag ATP/C > 5.5, or a negative C balance.

**Result.**
- 1 round, **31 reactions added, 0 rejected**, and 0 new scan violations (0 before, 0 after).
- Growth on the gapfill medium is 0.7114 h⁻¹ (C residual +0.13).
- Evidence class under the CFCMM rule (`d3_gapfilled_reactions.tsv`):
  - E1: the same reaction is gene-linked in the draft in another compartment. 1 reaction: rxn03224_c0 (gene-linked in m0).
  - E2: the Fungi template links the reaction to a functional role/complex. 24 reactions.
  - E0: no evidence (template 'gapfilling' type). 6 reactions: rxf00176_c0, rxf00245_m0, rxf10913_m0, rxn04680_c0, rxn07337_c0, rxn10003_c0.
- Specific flags:
  - rxn05514_c0 (Ca2+/H+ antiporter used as Ca2+ uptake);
  - rxn13477_c0: hexaprenyl-diphosphate synthase (EC 2.5.1.83; FPP + 3 IPP → C30, the COQ1-type Q6 side chain feeding rxn03894_c0). It was mislabelled 'octaprenyl (UQ8)' until the verifier fix below. It is consistent with the stage-b Q6 pool but has no GPR, although PF00348 polyprenyl-synthetase genes exist (gene_8477 FPPS, gene_7083, gene_6250);
  - rxn06023_c0 (ACP R-group, DB mass-imbalanced);
  - the three massless KBase macromolecule flags rxn13782/3/4, which bio1 requires;
  - 10 of the 31 are H-unbalanced under DB formulas (template protonation).
- No gapfilled reaction has a GPR.

**The vitamin-open gapfill leaves the model auxotrophic (`d5_*`).**
- No B-vitamin or amino-acid biosynthesis was added, because the gapfill medium supplies them.
- On the **simulation** medium MaltExtract_aerobic, growth is **1.43e-4 h⁻¹**, which is the folate import ceiling.
- Essential nutrients there: Lys, Ile, Phe, Tyr, Arg, His, Trp, riboflavin, niacin, pantothenate, folate, plus the salts.
- P. chrysosporium grows on a defined glucose/NH4+/thiamine medium. This is background knowledge, not verified here: it is prototrophic for these.
- A prototrophy gapfill (round-1 stage 4B, defined medium) is needed. It was not run, because this task specified one gapfill. This is the main open issue for (g).

### (e) Acceptance audits on the final model (`e*_`, repeated after (f) as `f_audit_*`)

| audit | result |
|---|---|
| ATP from nothing in every compartment with ATP/ADP/Pi (c0, e0, g0, m0, n0, r0, v0, x0, z0) × aerobic/anaerobic × H+ exchange open/closed (36 tests) | **all 0** |
| redox creation, no carbon: drains of NADH/NADPH/ubiquinol-6/-8/QH2/FADH2 in every compartment, plus H2 and formate export; × aerobic/anaerobic × CO2 open/closed (96 tests) | **all 0** |
| per-exchange ATP/C scan (972 rows after f, 247 catabolised) | **0 violations**; maximum 5.5 ATP/C (glycerol, ethanol; ceilings 22.5 / 19.0). Glucose, maltose and xylose give 5.0 |
| joint co-feeding ATP screen, aerobic / anaerobic | 0 / 0 |
| joint carbon-creation screen (CO2 counted) | 0 / 0 |
| bio1 with no carbon | 0 |

### (f) Mechanism-split extracellular reactions (`f_extracellular_reactions.tsv`; all 14 element- and charge-balanced under DB formulas)

GPRs equal the cazyme_gating `gpr_recommended` strings exactly (self-test). No AA9 gene appears in any hydrolysis GPR.

| reaction | stoichiometry | GPR |
|---|---|---|
| `CBH_e0` | 2 glucan_unit + H2O → cellobiose | CBH, 8 genes (GH6, GH7) |
| `EG_e0` | 2 glucan_unit + H2O → cellobiose (endo-cleavage lumped to its main soluble product) | EG, 5 genes (GH5_5, GH12, GH45) |
| `BGL_e0` | cellobiose + H2O → 2 glucose | BGL, 3 genes (GH3; gene_10423 'beta-xylosidase' excluded) |
| `LPMO_CDH_e0` | 2 glucan_unit + O2 + cellobiose → 2 cellobiono-1,5-lactone + H2O | (14 AA9) **and** (CDH gene_7349) |
| `DEXEXO_DP2..6_e0` / `DEXENDO_DP4..6_e0` | as in round 1 | GH15 + GH31, 5 genes (gene_7072 GANAB excluded) / GH13_32 gene_7375 |
| `CADEAC_<sub>_e0` | ca_unit + DS H2O → glucan_unit + DS acetate + DS H+ | CE1 + CE16, 6 genes. **DS = PARAMETER; SACA 2.45 / GFCA 1.8 are PLACEHOLDERS** |

**LPMO representation.**
- LPMO is a Cu monooxygenase. One cleavage uses O2 + 2 e- and gives a C1-oxidised (aldonolactone) end.
- The 2 e- are taken from CDH oxidising cellobiose. CDH is the native extracellular LPMO partner, and gene_7349 is secreted.
- Using one coupled reaction keeps the electron pair balanced without inventing an extracellular electron-carrier species. Ascorbate is not a fungal secreted reductant.
- The lactone is exported. In FBA this reaction only costs carbon and O2, so its flux is 0. LPMO's real benefit, new chain ends and accessibility, is kinetic and belongs to the dFBA.

**Checks.**
- Per glucose equivalent: glucan_unit, cellobiose, maltose, maltotriose and maltohexaose each give 30 aerobic; glucan gives 2 anaerobic.
- Deacetylation makes no ATP: ATP(ca_unit) − ATP(glucan + DS acetate co-fed) = 0 aerobic and anaerobic.

### (g) Scenarios (`g1_pfba_scenarios.tsv`, `g2_eflux_shared_pfba_agreement.tsv`, `g3_eflux_shared_fva_agreement.tsv`)

Set-up:
- Substrate supply is 10 glc-eq/gDW/h (PLACEHOLDER), and DS values are PLACEHOLDERS.
- E-Flux uses ONE shared normaliser N = 17,587.7 (tr-pi_e0 in GFCA, 4,940 pooled reaction × condition weights). The caps are `gx.eflux_bounds(norm='shared')`.
- Agreement metrics come from `gx.agreement_metrics`, using pFBA at every vmax and FVA at vmax 1000, with blank as the reference.

| readout | blank | +cellulose | +GFCA | +SACA |
|---|---|---|---|---|
| **pFBA growth, simulation medium (specified)** | 1.43e-4 | 1.43e-4 | 1.43e-4 | 1.43e-4 (folate-limited; uninformative) |
| pFBA growth, SENSITIVITY: vitamins at gapfill level | 0.7114 | 0.7114 | 0.7114 | 0.7114 (Arg/amino-acid-limited) |
| E-Flux (shared) vmax 1000, vitamin sensitivity | 0.2367 | 0.2206 | 0.1767 | 0.2267 |
| max non-growth ATP, simulation medium (O2/CO2 capped at 100) | 324.5 | 507.8 | 507.8 | 507.8 (O2-limited) |
| max non-growth ATP, gas/water exchange not limiting, with acetate uptake | 324.5 | 624.5 (+300) | 768.5 (+444) | 820.5 (+496) |
| same, without acetate uptake | 324.5 | 624.5 | 624.5 | 624.5 |

**SACA vs GFCA after the acetate fix: SACA ≥ GFCA ≥ cellulose persists.**
- **This is the stoichiometric result.** Each acetyl group is extra carbon worth 8.0 ATP, and the acetyl groups are now exactly additive and no longer inflated: +496 vs +444 = 10 × 2.45 × 8 vs 10 × 1.8 × 8.
- Without acetate uptake, all three substrates are identical.
- The growth layers cannot show it, because they are limited by vitamins and amino acids (see d).

**What the transcriptome implies.**
- The transcriptome (SACA ≈ blank with 17 DE genes; GFCA ≈ cellulose) implies a **missing DS-dependent accessibility constraint**: deacetylation is rate-limiting on the insoluble ester. This is kinetic, not stoichiometric.
- It belongs in the dFBA step and needs the collaborator's DS values. A sketch, NOT fitted and NOT implemented:

  v_CADEAC,s(t) ≤ k_cat,eff(DS_s) · E_CE(cond, t),  with E_CE = Σ_{g ∈ CE GPR} TPM-like_g (or the shared E-Flux cap), and k_cat,eff decreasing in DS (for example k0 · (1 − DS/3)^n for random substitution);
  v_CBH + v_EG ≤ k_cel · E_cel(cond, t) · f_acc(DS_residual,s(t)),  with f_acc = fraction of unsubstituted runs long enough for a cellulase;
  d DS_residual,s/dt = −v_CADEAC,s · DS_s / [CA_s].

  Data needed: measured DS and substitution pattern, released acetate and glucose time courses, and CE activity on CA.

**E-Flux and agreement (vitamin sensitivity, vmax 1000).**
- GFCA has the lowest growth. CADEAC_GFCA sits at its expression cap (0.656): the CE genes are repressed in GFCA.
- The other differences come from condition-specific caps on central metabolism, not from the substrate. The expression is the fungus's response, so this is partly circular.
- vmax is a free scale and was swept (100 / 1000 / 10000), not fitted:
  - at 100, all conditions are below 0.03 h⁻¹;
  - at 10000, all are 0.7114 (caps not binding).
- Spearman(score, |v|) over all scored reactions is 0.02–0.18 under pFBA (all rows). Spearman(score, max|v|) under FVA is 0.11–0.25.

### (h) Direction QC

`biot_model_tools.direction_report(fbamodel_obj)` (CLI: `../atp_harness/direction_qc.py <refs>`, exit status 2 when a model is flagged) counts the stored `direction` field.

| model | stored directions | flag |
|---|---|---|
| 255060/31/1 | 2,036 '=' + 108 '<=>' | ALL_REVERSIBLE |
| 255060/34/1 | 1,679 '=' + 101 '<=>' | ALL_REVERSIBLE |
| 25992/245/2 | 11,083 '=' | ALL_REVERSIBLE |
| 251530/2/2 (CFCMM) | 102 '>', 16 '<', 100 '=' | ok |

Run it in step-2 QC on every new Track A draft (`results/pc_chain/h_direction_report.tsv`).

### Code changes in round 2 (this component)
| file | change | reason |
|---|---|---|
| `scripts/pc_steps.py` (new) | stage functions a0–h, evidence helpers (Pfam/JGI), `post_audit`, `close_db_mass_imbalanced`, `evidence_class`, scenario sensitivities | the task's sequential fix chain |
| `../pc_pipeline.py` (new, top level) | orchestration, per-stage models, stage table, resume (`--from-stage`) | one runnable entry point |
| `scripts/extracellular.py` | new `add_mechanism_reactions` (per-mechanism GPRs from `reaction_mechanism_gprs/genes_<org>.tsv`); `add_extracellular_reactions` default `aa9_mode` changed 'or' → 'oxidative' | the cazyme_gating round-2 action item: AA9 must not be an OR-member of a hydrolysis GPR |
| `scripts/atp_safe_gapfill.py` | `build_blacklist(pc_extra=True)` (NO synthase/dioxygenase, Q8 nitrite reductase, PPi-PFK, PFOR, every Q8/MK8 reaction, carbon-unbalanced template reactions); `SCREEN` joint co-feeding/carbon screens in `atp_profile`/`atp_violations` | review: acetate synergy and carbon-creating polymer routes escaped the round-1 acceptance tests |
| `scripts/media_connect.py` | reactions iterated in sorted order | reproducible route strings |
| `scripts/carbon_audit.py` | `OLIGOMER_EXACT = {cpd26683}`: 'Cellodextrins' counted by formula (C24), not as one C6 unit | the name rule 'dextrin' produced false carbon-creation flags |
| `scripts/test_extracellular.py` | 10 new tests (mechanism GPRs, no AA9 in hydrolysis GPRs, GANAB/beta-xylosidase exclusions, DS parameter, electron count, direction_report, H rebalance) | 26/26 pass |
| `scripts/run_pipeline.py` | `--aa9-mode` default 'or' → 'oxidative'; docstring marks it as legacy | Its default base `Hfix` is FITTED and is regenerated only by `run_atp_tests.py --greedy`. `pc_steps` imports only helper functions from it |
| `scripts/common.py` | `BASE_MODEL_JSON['pc_final']` added; `Hfix` labelled FITTED | |
| `scripts/simulate.py` | unchanged (round-1 legacy) | `pc_steps.stage_g` uses the shared-normaliser E-Flux API (`gx.eflux_bounds(norm='shared')` + `agreement_metrics`) instead of `simulate.run_eflux` |

### Independent verification of round 2 (adversarial verifier, 2026-11-12)
Fixes applied (clear-cut; re-run with `pc_pipeline.py --from-stage d`; the stage table and all result TSVs were unchanged apart from the label below and timings):
| file | fix | reason |
|---|---|---|
| `../pc_pipeline.py` | stage and final models saved with `sort=True` | gene order in `pc_d.json`/`pc_f.json` was hash-seed dependent (see Determinism) |
| `scripts/run_pipeline.py` `classify_gapfilled` | rxn13477 label 'octaprenyl-diphosphate synthase (UQ8)' → 'hexaprenyl-diphosphate synthase (EC 2.5.1.83 ...)' | ModelSEED DB rxn13477 = FPP + 3 IPP → all-trans-hexaprenyl diphosphate (cpd00906), EC 2.5.1.83; in the final model it feeds the Q6 route (rxn03894_c0) |

Checks run independently of this component's audit code (scripts outside the repo; numbers from `models/Phch4_2_pc_final.json`, Gurobi):
- Energy or electrons from nothing: 248 tests (11 compartments × ATP/GTP/UTP/CTP/PPi/ATP→AMP/NADH/NADPH/FADH2/Q6H2/Q8H2/ferrocyt c/acetyl-CoA drains where present × O2 on/off × H+ exchange open/closed), all 0. Also 0 with every carbon-free exchange open for uptake.
- ATP matrix re-implemented: glucose 30/22 (CI/noCI), anaerobic 2/2, acetate 8/5, anaerobic acetate 0. The AOX rows are 13.5/8 with Cyb2 open and 12/4 with rxn00145_m0 closed.
- Carbon creation: max net C out with every non-polymer carbon exchange open (≤1 each) = 0, aerobic and anaerobic, and 0 for glucan_unit/ca_unit alone. Polymer exchanges whose formula is not the reaction unit (glycogen cpd00155 C24 vs 1:1 r0441_e0, cellulose cpd11746 C6H10O52) make formula-based carbon sums meaningless; use polymer units.
- No O2 creation without O2 uptake (max O2 export 0), although 31 oxidases/oxygenases are stored reversible. r0205_c0 (cellobionolactone ⇌ O2 + cellobiose, gene_3172) is mass-unbalanced (O +2, H +2) and dead only because no lactone importer exists.
- Every GPR gene of the final model (750) is a gene ID of Phchr4_2_GeneCatalog_20210419.gff3. AA9 genes appear only in LPMO_CDH_e0 (and in the closed draft reaction RXN-2043_e0).
- KBase export: `kbase_export/export_fbamodel.py` + `validate_export.py` on the final model pass. There are 0 stoichiometry, bounds, GPR-logic, formula or charge mismatches, and the 20/20 ATP-matrix conditions are identical. bio1 max is identical on MaltExtract_aerobic_gapfill (0.7114) and MaltExtract_aerobic (1.43e-4). The report shows 11 GPR-string-only differences and 224 dangling template refs inherited from the source. So a KBase round-trip exporter **does** exist for this model.

Findings NOT fixed (judgment calls; see the verifier report):
- **Acetyl-carnitine carrier lacks gene evidence.** The GPR of r-1171_m0 is gene_5649. In 255060/27/1 that gene carries PF02469/COG2335/SMART00554 (a fasciclin domain), not PF00153. The PF00153 'carnitine/acyl carnitine carrier' gene_3243 is not attached. With r-1171_m0 closed, acetate still gives 8.0, carried by the gene-less uniports r-1358_m0 (carnitine) and r-1432_m0 (acetylcarnitine).
- **The DB-direction rule is applied only to benchmark-selected candidates.** In this model, 92 open reactions (83 gene-linked) allow a DB-forbidden direction. The glucose optimum runs GAPDH rxn00781 and SucCoA synthetase rxn31087 against DB '<'. Applying DB directions to all of them gives glucose aerobic 17 and anaerobic 0. rxn00690_c0 is kept on DB '>' alone, and relaxing it gives glucose anaerobic 2.348 (not 2). rxn00506_m0 changes no matrix value.
- **Lactate redox shuttle.** NAD-L-LDH rxn00499_c0 (gene_10045), lactate carrier r-1379_m0 (gene_8144, JGI 'carboxylic acid transporter', probably plasma membrane), Cyb2 rxn00145_m0 and the gene-less pyruvate carrier r-1482_m0 move cytosolic NADH electrons to cyt c. They run 12 times per glucose in noCI+AOX+CIII-KO.
- **Cytosolic donors to the m0 Q6 pool.** r-0363_c0 (spermidine:Q6, GPR gene_288 = deoxyhypusine synthase) can carry flux 0–2 at the glucose ATP optimum. With NDE rxn09524_m0 closed, it substitutes for NDE together with the gene-less polyamine oxidase rxn01401_c0 run in reverse (DB '>'). r-0477_c0 (gene-less formate:Q6) is open but carries no flux. Stage b only closes `_m0` reactions that use c0 quinones, not `_c0` reactions that reduce m0 quinones.
- **Q6 biosynthesis crosses compartments.** The gapfill added c0 copies (rxn03894_c0, rxn03224_c0 next to the open gene-linked rxn03224_m0, rxn04680_c0) plus gene-less transports (r-1114_m0, r-1120_m0, rxf10913_m0). Flux 0.0035 at μ = 0.71, so the ATP yield is unaffected.

### Assumptions (round 2, flagged)
- The fixture 255060/31/1 stands in for the queued draft (same gene_N ids).
- The direction rules, audits and DB-direction evidence are heuristics; every pick is logged. Which picks the audits make depends on solver ties, which are now made deterministic by sorting and Gurobi settings.
- Evidence classes E1/E2 approximate the CFCMM rule. The template's role/complex links are not organism-specific gene evidence.
- The carbon-closure rule (d0) relies on the ModelSEED DB status field. Macromolecule and class species are excluded on purpose, so 139 reactions with formula-placeholder species stay open (listed by the scan logic, not closed).
- No NGAM/ATPM was set: rxn00062_c0 has lb 0, as in round 1 (review item).
- PLACEHOLDERS: DS values, the substrate supply of 10 glc-eq/gDW/h, and the E-Flux vmax.


---

# Round 1 (history; superseded by the pc_chain section above)

## Run

```bash
PY=~/Documents/py_venv/bin/python
cd scripts
$PY run_pipeline.py              # ROUND-1 flow (legacy; superseded by ../../pc_pipeline.py); ~5 min with Gurobi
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

The function signature is `add_extracellular_reactions(model, gating_table, ds_by_substrate, aa9_mode="oxidative", include_extensions=True)` (round 2: the default was "or" in round 1; the round-1 results below used "or"). `gating_table` can be a path or a DataFrame, so the same call works for Caecom1 with its own table.

## Files

| file | content |
|---|---|
| `scripts/common.py` | Paths, ModelSEED DB loader (csv module), element/charge balance, base-model loader, ATP-matrix wrappers. |
| `scripts/extracellular.py` | **Task 1.** `add_extracellular_reactions`, gene selection and fallback, balance report. |
| `scripts/media_connect.py` | **Task 2.** Medium uptake-route audit, `ensure_exchanges`, evidence-gated transporters. |
| `scripts/media_connect.py` | reactions iterated in sorted order | reproducible route strings |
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

- **ModelSEED DB pin (2026-11-13, top-level `run_all.sh`).** `MSDB_DIR` now honours the environment variable
  `BIOT_MSDB_DIR`; the default (the live checkout `~/Documents/ModelSEEDDatabase/Biochemistry`) is unchanged. `../run_all.sh`
  sets it to a read-only snapshot of the DB TSVs at commit `5389554a` (branch `ferredoxin-one-electron`), made with
  `git archive` into `atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry/` (gitignored, with a `REVISION` file).
  Reason: the shared checkout switched branches at 00:25 during a pipeline run. That halved the PFOR ferredoxin
  coefficient in the DB, and a run reading the live checkout produced different C. churrovis results (glucose ATP
  4.0 -> 3.33; gapfill-medium growth 0.0516 -> 0.0446).
- **Rerun from empty outputs (2026-11-13):** `pc_pipeline.py` output (every `results/pc_chain/*` file, `stage_table.tsv`
  and the stage models) was byte-identical to the previous state, apart from timing fields (`d3_gapfill_rounds.tsv`
  `seconds`, `pc_run_meta.json`). The legacy round-1 `run_pipeline.py` outputs (`results/00_*`-`05_*`, `run_meta.json`,
  `04B_minimal_medium.json`, `models/Phch4_2_gapfilled_*`) are not regenerated by `run_all.sh`. They were restored from
  the backup as round-1 records.
  `common.msdb_git_rev()` reads the revision from the snapshot's `REVISION` file when one is present, because the snapshot has no `.git` directory.

## Integration round (2026-11-13, `../integration/pc/pc_full.py`)
`scripts/media_connect.py` gained two environment switches. Both defaults keep the round-2 behaviour, and `scripts/test_extracellular.py` passes 26/26.
- **`BIOT_TPM_ANNO`** overrides the absolute path of the JGI product-name CSV. On poplar the default path does not exist, and `_jgi_names()` silently returned `{}`, which would have emptied the CAT/ACS/NCS1 name evidence.
- **`BIOT_DOMAIN_SOURCE=full`** makes `_domain_hits()` (and so `pc_steps.pfam_hits`/`gene_evidence`) read `full_annotation/pfam_kofam/results`:
  - every Pfam-35 GA domain (`dom_score`) and every rpsblast COG hit, on all 12,256 JGI genes;
  - this replaces the KBase DomainAnnotation 255060/27/1, which stores one best Pfam per gene and misses untranslated genes;
  - the integration chain uses this switch.
- The `pc_steps` stage functions are imported by `pc_full.py` but not called verbatim. Their hard-coded fixture ids, for example rxn34265_c0 and the absent gene-less uniports, are guarded there.
