# KBase fungal pipeline: current results (round 2, 2026-11-13)

Every number below was read from the files that `bash run_all.sh` wrote in a run from empty outputs on 2026-11-13
(Gurobi for the chains, GLPK for the expression fixture). That run used fixture models (255060/31/1 Phch4_2,
255060/34/1 Caesom1, both ALL_REVERSIBLE drafts) until the new KBase genomes and models arrive. Nothing was written
to KBase and no job was submitted.

- Re-run: `bash run_all.sh` from `kbase_pipeline/` (about 45 min; per-step logs in `logs/`). Steps run in this order:
  precheck, media, expression, cazyme, atp, pc, cc, export. To run some steps only: `bash run_all.sh pc cc export`.
- Reproducibility: see [Rerun check](#rerun-check-from-empty-outputs) at the end.

Labels:
- **validated**: no step used the benchmark as a target.
- **fitted**: a benchmark-targeted step chose the constraints.
- **benchmark-informed**: the candidates came from a fitted search and were kept only with independent evidence. A reviewer disputes this label for P. chrysosporium (see below).

---

## Phanerochaete chrysosporium (Phchr4_2, aerobic): `pc_pipeline.py`

### Stage table: ATP matrix after each stage
Values are mol ATP per mol substrate. The CFCMM targets are in brackets. Source: `extracellular_gapfill_pc/results/stage_table.tsv`
(per-stage matrices in `results/pc_chain/<stage>_atp_matrix.tsv`).

| stage | glc aer CI [30] | noCI [22] | AOX+CIII-KO [12] | noCI+AOX+CIII-KO [4] | glc anaer [2] | no carbon [0] | acetate aer CI / noCI / AOX / noCI+AOX [8.25/5.25/2.25/0] | label |
|---|---|---|---|---|---|---|---|---|
| a0 graft + audits | 32 | 26 | 16 | 11 | 2.417 | 0 | 0 / 0 / 0 / 0 | independent, 1/6 targets |
| **a1** + global m0 H+ bookkeeping | **31** | **25** | **16** | **11** | **2.417** | 0 | 0 / 0 / 0 / 0 | **independent (the only un-fitted baseline)**, 1/6 |
| a2 + round-1 constraints that have evidence | 30 | 22 | 13.5 | 8 | 2 | 0 | 0 | benchmark-informed (disputed), 4/6 |
| a2_diag_fitted (diagnostic, not used) | 30 | 22 | 12 | 4 | 2 | 0 | 0 | **fitted**, 6/6 |
| b quinone (one Q6 pool in m0) | 30 | 22 | 13.5 | 8 | 2 | 0 | 0 | as a2 |
| c acetate route (gene evidence) | 30 | 22 | 13.5 | 8 | 2 | 0 | 8 / 5 / 2 / 0 (anaer 0) | as a2 |
| d gapfill once | 30 | 22 | 13.5 | 8 | 2 | 0 | 8 / 5 / 2 / 0 | as a2 |
| f extracellular mechanisms | 30 | 22 | 13.5 | 8 | 2 | 0 | 8 / 5 / 2 / 0 | as a2 |

What the a2 row depends on:
- The a2 constraints (3 changes) are rxn00690_c0 (DB '>'), rxn34265 (Fd route, no PFOR gene) and rxn00506_m0 (DB '>').
- The reviewer's objection: the glucose anaerobic value of 2 rests only on the ModelSEED-DB direction of rxn00690_c0 (FTHFS). Applied to every reaction, the same DB field gives glucose aerobic 17 and anaerobic 0. Treat a2 onward as closer to **fitted** and a1 as the only independent baseline.
- AOX rows 13.5/8 vs 12/4: the gap is a lactate redox shuttle: LDH rxn00499_c0, carrier r-1379_m0, Cyb2 rxn00145_m0 (gene_7290), and pyruvate return via r-1482_m0. Closing rxn00145_m0 gives exactly 12/4. This was not done, because the localisation is unverified.

### ATP harness: un-fitted vs fitted (`atp_harness/results/`)
- **CFCMM 251530/2/2 validation** (`A_validation_cfcmm.tsv`): reproduces 30 / 22 / 12 / 4 / 2 / 0 / 8.25 / 0 (9/9 targets). The S11-derived template gives the same values.
- **FITTED Hfix** (`run_atp_tests.py --greedy`, `E_Phch4_2_Hfix_matrix.tsv`): 30 / 22 / 12 / 4 / 2 / 0. Acetate gives 8.25 / 5.25 / 2.25 / 0 only with the test-only CFCMM acetate module.
  - The greedy picks are **order-dependent**. With the fixtures loaded in canonical order (round 2) it now picks ADH3_m0, r-0328_m0 and rxn00429_c0, where round 1 picked rxn00690_c0, rxn34265_c0, rxn00379_c0 and r-1182_m0, and it reaches the same values. So the fitted constraint set is not unique.
  - Hfix is used only by legacy tests and exports. The round-2 chain does not use it.
- **Un-fitted harness default** (`run_atp_tests.py` without `--greedy`): not run by `run_all.sh`, because the two stage-E paths are exclusive. The pc_chain builder reported that it gives the same 31/25/16/11 as pc stage a1. Stage a1 is the un-fitted baseline in this run.

### Stage d: gapfill (one ATP-safe MSGapfill on `MaltExtract_aerobic_gapfill`)
Source: `results/pc_chain/d3_gapfilled_reactions.tsv`.
- 31 reactions were added and 0 rejected.
- Evidence classes: 1 E1 (same reaction gene-linked in the draft), 24 E2 (template role-linked only, not organism gene evidence), 6 E0 (no evidence).
  - E1: rxn03224_c0 (gene-linked as rxn03224_m0).
  - E0: rxf00176_c0, rxf00245_m0, rxf10913_m0, rxn04680_c0, rxn07337_c0, rxn10003_c0.
- Flags:
  - rxn05514_c0 is a Ca2+/H+ antiporter used for Ca uptake.
  - rxn13477_c0 is the hexaprenyl-PP synthase. It has no GPR, although PF00348 genes exist.
  - rxn06023_c0 is the ACP R-group reaction (DB mass-imbalanced).
  - 10 reactions are H-unbalanced under DB formulas.
  - Heme steps rxn00224_c0 and rxn02304_c0 were added. They are E2 and O2-dependent, which is fine for an aerobe.
- No vitamin or amino-acid biosynthesis was added (see open issue P1).

### Stage e: acceptance audits (`results/pc_chain/e0_audit_summary.json`, `e1`-`e3`)
- ATP from nothing: 0 in all 9 compartments, both aerobic and anaerobic, with H+ open and closed.
- Redox creation: 0 in all 96 tests.
- ATP-per-carbon scan: 966 rows, 0 violations, 0 flags above 5.5.
- Joint co-feeding screens: ATP excess and carbon excess are both 0.
- Growth without carbon is 0.
- Growth: 0.000143 h-1 on the simulation medium (folate-limited), 0.7114 h-1 on the gapfill medium.

### Stage f: extracellular layer (`results/pc_chain/f_extracellular_reactions.tsv`)
The layer has 14 reactions: CBH, EG, BGL, LPMO_CDH (14 AA9 AND CDH gene_7349), dextrin exo DP2-6 and endo DP4-6, and
CADEAC_SACA / CADEAC_GFCA. The GPRs are `gpr_recommended` from `cazyme_gating/reaction_mechanism_gprs_Phchr4_2.tsv`
(recommended genes: CBH 8, EG 5, BGL 3, LPMO 14, CDH 1, dextrin 6, CE 6). DS = 2.45 (SACA) and 1.8 (GFCA) are **PLACEHOLDERS**.

### Stage g: scenarios. SACA vs GFCA (`results/pc_chain/g1_pfba_scenarios.tsv`, `g2_*`, `g3_*`)
Substrate supply is 10 glc-eq/gDW/h, a PLACEHOLDER.

| readout (medium) | blank | SACA | GFCA | cellulose |
|---|---|---|---|---|
| growth, simulation medium (h-1) | 0.000143 | 0.000143 | 0.000143 | 0.000143 |
| growth, vitamins at gapfill level (SENSITIVITY) | 0.7114 | 0.7114 | 0.7114 | 0.7114 |
| max non-growth ATP, with acetate uptake | 324.5 | 507.8 | 507.8 | 507.8 |
| max non-growth ATP, gas exchange not limiting, with acetate uptake | 324.5 | **820.5** | **768.5** | 624.5 |
| same, acetate uptake off | 324.5 | 624.5 | 624.5 | 624.5 |
| E-Flux (shared N = 17,587.7), vmax 1000, vitamin sensitivity: growth (h-1) | 0.237 | 0.227 | 0.177 | 0.221 |

How to read the table:
- Growth does not separate the conditions. It is vitamin-capped at 0.000143 (folate import ceiling) and amino-acid-capped at 0.7114.
- The only stoichiometric SACA ≥ GFCA signal is the energetic readout with acetate uptake. It comes from the higher DS, so more acetate is released (SACA +496, GFCA +444 over blank; both +300 without acetate uptake). It scales with the placeholder DS.
- The E-Flux ordering is driven by expression caps and is partly circular. vmax is not fitted: at vmax 10000 all four conditions grow at 0.7114.
- Expression vs flux agreement is weak: pFBA Spearman(score, |v|) over all scored reactions is 0.02-0.18.

### Stage h: direction QC (`results/pc_chain/h_direction_report.tsv`)
255060/31/1, 255060/34/1 and 25992/245/2 are ALL_REVERSIBLE (every stored direction is '=' or '<=>'). The CFCMM (251530/2/2) has 102 '>', 16 '<' and 100 '='.

---

## Caecomyces churrovis (Caecom1, anaerobic, hydrogenosome): `hydrogenosome_cc/run_all.sh`

> **CRITICAL, OPEN (round-2 verifier). Do not use any Cc growth, scenario or max-growth carbon number below.**
> The "anaerobic" model makes O2 internally. Two reactions run in reverse:
> - thioredoxin peroxidase r-0590_c0 / r-1023_n0 turns water into H2O2;
> - rxn01401_c0 (DB '>', GPR gene_4399, which is a deoxyhypusine synthase) turns H2O2 into O2.
>
> That O2 feeds HEM13 rxn02303_c0, the only route to heme. With 11 O2/H2O2 reactions made forward-only, growth is 0 on
> both media. The genome lacks ALAD, PBGD, UROS, UROD and PPO. **Decision needed from the user:** how heme enters the
> anaerobic biomass: (a) drop heme from biomass, (b) supply hemin in the medium, or (c) allow the template HemN rxn04704
> (weak support, gene_1545). After that, re-gapfill. Details are in `hydrogenosome_cc/README.md` (Independent verification).

### Stage table (`hydrogenosome_cc/results/CC_stage_table.tsv`)
| stage | reactions (open) | ATP glc anaer | ATP glc + O2 offered | no carbon (an/aer) | max ATP/GTP/PPi from nothing | growth bio1_nosterol, simulation / gapfill medium |
|---|---|---|---|---|---|---|
| R0 pinned atp_harness Caesom1_curated | 2471 (2471) | 0 | 0 | 0 / 0 | **1000 / 1000 / 750 (m0)** | - |
| R0 + stage-A blocks only | 2471 (2465) | 0 | 0 | 0 / 0 | 0 / 0 / 0 | - |
| S4 build_cc_model output | 2500 (2468) | 4 | 4 | 0 / 0 | 0 | 0 / 0 |
| A audit fixes | 2500 (2462) | 4 | 4 | 0 / 0 | 0 | 0 / 0 |
| B directions | 2500 (2461) | 4 | 4 | 0 / 0 | 0 | 0 / 0 |
| C gapfilled (both biomass variants) | 2557 (2518) | 4 | 4 | 0 / 0 | 0 | 0.000143 / 0.0516 |
| E + CAZyme layer | 2567 (2527) | 4 | 4 | 0 / 0 | 0 | 0.000143 / 0.415 |
| (reference) round-1 gapfilled bio1_nosterol | 2567 (2528) | 4 | 4 | 0 / 0 | 0 | 0.0551 / 0.0555, but 0.349 C-mmol/gDW/h created by the glycogen-branching leak |

### ATP: what is fitted and what is not
- Glucose anaerobic gives **4.0 ATP**, from 4 H2 + 2 acetate + 2 CO2 with a carbon balance of 0. No step targeted this value, so it is **validated, but only conditionally**: it depends on the inferred bifurcating-hydrogenase subunit assignment. Without that hydrogenase the yield is 3.0 (`CC_D_acceptance.tsv`).
- PEPCK sensitivity (`CC_B_pepck_sensitivity.tsv`):

  | case | ATP |
  |---|---|
  | gluconeogenic-only PEPCK | 0 |
  | both PEPCK off | 0 |
  | carboxylating-only GTP-PEPCK | 4 |
  | ATP-PEPCK re-opened | 4 |
  | NDK off | 4 |
  | no bifurcating hydrogenase | 3 |

- Acceptance (`CC_D_acceptance.tsv`), both variants:
  - ATP, GTP and PPi from nothing: 0 in all 92 tests.
  - Electron creation: 0.
  - Growth on inorganic ions only: 0.
  - ATP-per-carbon scan over 514 C-containing exchanges: maximum 0.667 (glucose).
- Carbon leak: the template glycogen branching rxn09399 was repaired. The C-unbalanced residual at maximum growth is now 0.00201 C-mmol/gDW/h.

### Stage c: gapfill (once, on `MaltExtract_anaerobic_gapfill`; `CC_C_bio1_{nosterol,ergosterol}_gapfilled_reactions.tsv`)
- 57 reactions per variant, the same set for both variants and on a repeat run.
- Evidence classes:
  - 31 enzymatic, no gene evidence
  - 18 transporters, no gene
  - 3 exchanges (Mn2+, Zn2+, Co2+)
  - 2 domain-EC matches (rxn00100_c0, rxn00910_c0)
  - 3 template tokens (protein, DNA, RNA)
- No m0 reaction, no reversal of a model reaction, and no vitamin de novo pathway was added.
- The heme route is gapfilled without genes: rxn00029 (ALAD), rxn00060 (PBGD), rxn02264 (UROS), rxn02288 (UROD), rxn09180 (PPO), rxn00224 (FECH). The verifier found that 13 of the gene-less additions are each essential to the internal-O2 route (see the critical box).
- Folate pathway completion was evaluated and rejected (`CC_C2_folate_completion_check.tsv`): gene_2300 is TrpE-type, and TIGR00553 pabB has 0 hits.

### Stage e: scenarios on `MaltExtract_anaerobic` (`CC_E_scenarios.tsv`, `CC_E_scenario_product_fva.tsv`). Unusable until the O2 artefact is fixed
| scenario (bio1_nosterol) | growth (h-1) | FVA max H2 at 90% growth | FVA max acetate at 90% growth |
|---|---|---|---|
| blank | 0.000143 | 4.18 | 2.09 |
| + dextrin layer | 0.000143 | 39.22 | 19.61 |
| + cellulose (10 glc-eq PLACEHOLDER), dextrin off | 0.000143 | 44.18 | 22.09 |
| + cellulose + dextrin | 0.000143 | 79.22 | 39.61 |
| DIAGNOSTIC, vitamins at 1: blank / + dextrin / + cellulose | 0.0516 / 0.415 / 0.415 | - | - |

- Growth is folate-capped at 0.000143. The diagnostic rows are capped by L-cysteine import (no cysteine synthesis).
- CAZyme GPRs:
  - CELLULASE_e0 = (13 CBH dockerin genes) AND (26 EG dockerin genes).
  - BGLU_e0: 13 genes.
  - DEXEXO: 2 genes.
  - No LPMO or CDH, which is not applicable to an anaerobe.

---

## Shared components
- **media** (`media/out/`): 9 media. The `*_gapfill` media are identical to the simulation media except that 9 vitamin-subcategory compounds have maxFlux 1.
  - Simulation-medium import-only ceilings: folate 1.43e-4 and riboflavin 5.0e-4 h-1 (`checks/vitamin_ceiling.tsv`). These cap every growth number above.
- **expression** (`expression/out/`):
  - Shared E-Flux normaliser N = 17,587.7 (tr-pi_e0, GFCA).
  - Fixture E-Flux objective at vmax 100: blank 18.39, SACA 18.14, GFCA 30.70, cellulose 30.87.
  - Unit tests: 17/17. This is a code test on the fixture only.
- **cazyme_gating** (`reaction_mechanism_gprs_<org>.tsv`, `intermediate/s06_summary.json`): per-mechanism GPRs (counts above). Caecom1 has 85 secreted mechanism genes (80 recommended). The dockerin-carrying secreted genes are CBH 13, EG 26, BGL 1 and CE 5.
- **kbase_export** (`kbase_export/results/validation_summary.tsv`): every export round-trips with 0 mismatches. That covers stoichiometry, bounds, GPR logic, biomass, formula and charge, plus identical ATP matrices and growth.
  - Phch4_2_pc_final: 2169 reactions, 65 added, ATP 20/20 conditions identical. Growth 0.000143 on MaltExtract_aerobic and 0.7114 on the gapfill medium.
  - Caecom1_cc_final_bio1_nosterol: 1821 reactions, 79 added. Growth 0.000143 and 0.0516.
  - Self-tests: 22/22.
  - The full FBAModel save is recommended. Nothing has been saved to KBase.

## Open issues (most important first)
1. **Cc internal O2 / heme (critical).** See the box above. Every Cc growth, scenario and max-growth carbon number waits on the heme decision and a re-gapfill.
2. **P1. Vitamin-capped growth in both organisms.** On the simulation media both models grow at 0.000143 h-1 (folate import ceiling). Gapfilling on the vitamin-open medium added no vitamin biosynthesis. Fix options:
   - open thiamine only (P. chrysosporium most likely needs only thiamine; background knowledge, unverified);
   - run a prototrophy gapfill on a defined medium;
   - for C. churrovis, get collaborator data on folate, riboflavin and cysteine auxotrophy.
3. **Pc acetyl-carnitine carrier.** The gene behind r-1171_m0 (gene_5649) is a fasciclin-domain protein, not a carrier. The real PF00153 carrier is gene_3243. When r-1171_m0 is closed, the gene-less uniports r-1358_m0 and r-1432_m0 carry the flux. Acetate 8/5/2 is therefore not gene-supported (task requirement not met).
4. **Pc benchmark labelling.** a2 onward should be treated as fitted (see stage table). The anaerobic value of 2 rests on DB-only rxn00690_c0.
5. **Pc latent artefacts.** Cytosolic spermidine and formate donors feed the m0 Q6 pool (r-0363_c0 with a wrong GPR, r-0477_c0 gene-less). Polyamine oxidase rxn01401_c0 is reversible against DB '>'. 31 oxidases are stored reversible. r0205_c0 is O/H-unbalanced. These are the same reaction classes behind the Cc O2 artefact. They create nothing in the Pc audits today.
6. **DS, substrate supply, vmax.** These are placeholders. SACA vs GFCA discrimination needs a DS-dependent accessibility/kinetic term in dFBA, with collaborator DS, CE activity and release data.
7. **Gapfill evidence.** No Pc gapfill reaction has an organism-gene GPR (E2 = template role only). For Cc, 49 of 57 are gene-less.
8. **ModelSEED DB branch dependence.** All round-2 numbers use the local ModelSEED DB at `5389554a`, branch
   `ferredoxin-one-electron` (ferredoxin counted at one electron per unit, Fd coefficients doubled in 43 reactions).
   - It is not the DB that KBase uses. In a run that accidentally read another branch (the shared checkout switched mid-run), C. churrovis gave glucose ATP 3.33 instead of 4.0 and gapfill-medium growth 0.0446 instead of 0.0516. P. chrysosporium was unaffected.
   - `run_all.sh` now pins the snapshot (`MSDB_REV`). Whether to keep this branch is a user decision.
9. **KBase actions needing the user.** Importing the 2 gapfill media TSVs into narrative 276551, and any FBAModel save, are KBase writes. They were not done.

## Decisions the user may override
| decision | where | alternative |
|---|---|---|
| Gapfill media open 9 vitamins at maxFlux 1 | `media/scripts/build_media.py --gapfill-open-max` | 0.1, or thiamine only |
| a2 keeps rxn00690_c0 / rxn00506_m0 on DB '>' and rxn34265 on Fd/no-PFOR evidence | `pc_steps.py` stage a2 | report a1 only (un-fitted) |
| Cyb2 rxn00145_m0 left open (AOX rows 13.5/8) | pc stage a2 | close it -> 12/4 (unverified localisation) |
| One Q6 pool in m0, bio1 Q8[c0] -> Q6[m0] | pc stage b | native chain length unverified (Q9/Q10 typical) |
| CBH and EG as separate parallel reactions; LPMO+CDH as one coupled reaction | `extracellular.py` | single cellulase reaction |
| Cc CELLULASE_e0 = dockerin CBH AND dockerin EG (cellulosome) | `cc_cazy.py` | free-secreted OR-list |
| Cc ATP-PEPCK blocked, GTP-PEPCK reversible; PFOR/PFL kept | `cc_curation.py` | carboxylating-only GTP-PEPCK (same 4.0) |
| Cc minimum_obj 0.01, ergosterol supplement 1 mmol/gDW/h | `cc_gapfill.py` | KBase default 0.1 |
| DS SACA 2.45 / GFCA 1.8, substrate 10 glc-eq | `pc_pipeline.py --ds` | collaborator values |
| run_all.sh runs `run_atp_tests.py --greedy` (FITTED Hfix kept for legacy tests/exports) | `run_all.sh` | drop the legacy consumers |

## Rerun check from empty outputs
**Procedure.** All generated outputs (346 files) were moved to `../.rerun_backup_round2/` (outside `kbase_pipeline`):
`out/`, `results/`, `models/`, `intermediate/` and the 12 top-level cazyme TSVs. `run_all.sh` was then run three times
from empty outputs, with clear-cut fixes between runs. Comparison rules:
- byte-identical where the output should be deterministic;
- otherwise canonical (cobra JSON sorted by id), then numeric tolerance 1e-6;
- timing fields, row order and number formatting are classified separately.

The comparison script was a scratch tool and is not in the repo.

**Result: the final tree vs the backup.** The final tree is the run-3 outputs (2688 s, exit 0), plus the restored round-1 records, plus the re-run export step. Counts over 367 files:

| status | files |
|---|---|
| identical | 282 |
| canonical-identical | 3 |
| row-order only | 3 |
| number-format/order only | 4 |
| timing-only | 6 |
| differ | 40 (atp_harness 23, kbase_export 9, hydrogenosome_cc 3, media 3, cazyme 2) |
| only in the rerun | 21 (new round-2 exports, `Phch4_2_curated_grafted_greedy_FITTED.json`, `atp_harness/results/selftest.tsv`, two cazyme stdout files) |
| only in the backup | 8 (gitignored hand-made `*.log` files) |

Every difference has a known cause:

| difference | cause | kind |
|---|---|---|
| `cazyme_gating/intermediate/s03_phobius_log.json` and `run_all_log.txt` | `run_utc` timestamp | timing |
| `expression/out/fixture_test_report.json`, `pc_chain/d3_gapfill_rounds.tsv`, `pc_chain/pc_run_meta.json`, `CC_C_gapfill_rounds.tsv`, `CC_C_gapfill_summary.tsv` | seconds columns | timing |
| `atp_harness/results/*` (most files) | Regenerated with the round-2 code (canonical fixture order, `sort=True`). The previous files were the round-1 run. The FITTED greedy now picks other reactions (ADH3_m0, r-0328_m0, rxn00429_c0) for the same 30/22/12/4/2. Reported pFBA routes differ. ATP values are identical. | code change (finding: the fitted set is not unique) |
| `kbase_export/out/Phch4_2_curated_grafted_Hfix.*`, `kbase_export/results/selftest.tsv`, `validation_summary.tsv` | Consequence of the new Hfix model: 675 instead of 677 direction changes. Plus the new round-2 exports (Phch4_2_pc_final, Caecom1_cc_final_bio1_nosterol). | downstream of the line above |
| `media/out/media_build_meta.json`, `checks/checks_summary.json`, `checks/check_media_stdout.json` | The `modelseed_db` string now names the pinned snapshot path. Same revision 5389554a; all media byte-identical. | path |
| `hydrogenosome_cc/results/build_meta.json`, `CC_meta.json` | `upstream_md5_now` of `atp_harness/results/Caesom1_curated.json`. Its content is identical to the pinned base by canonical comparison. | downstream of the atp regeneration |
| `hydrogenosome_cc/results/R_iNlan20_reference_atp.tsv` | One pFBA route at the 4th decimal (tied optimum); fixed with `sort_model`. ATP values are unchanged. | nondeterminism, fixed |
| `CC_C_round1_db_direction_check.tsv` | Empty in run 1, because it read a round-1 record that nothing regenerates. Path fixed; restored. | path, fixed |
| round-1 records (`extracellular_gapfill_pc/results/00_*`-`05_*`, `models/Phch4_2_gapfilled_*`, `hydrogenosome_cc/results/G_*`, `Caecom1_hydrogenosome_gapfilled_*.json`, `media/out/checks/gapfill_media_probe*.tsv`, `expression/out/fixture_egc_diagnostic.json`) | Not produced by any round-2 step. Restored from the backup after the comparison. The `kbase_export` legacy exports were then re-run on them: the C. churrovis round-1 export is identical, and the B model differs only in provenance notes. | not regenerated |

**Fixes made during the rerun (each documented in its component README):**
1. `atp_harness/run_atp_tests.py`: model saves use `sort=True`, and stage A loads the CFCMM in canonical order. After the fix, two runs are byte-identical (36/36 files).
2. `hydrogenosome_cc`: `compare_inlan20` uses a sorted model, and `cc_chain` reads the round-1 gapfill lists from `cache/round1_models/`.
3. `cazyme_gating/run_all.sh` tees the two tracked stdout files.
4. `kbase_export`: legacy step 3 is conditional, round-2 final exports were added, and the self-test now uses `Phch4_2_pc_final`.
5. **ModelSEED DB pin.** Run 2 read the shared `~/Documents/ModelSEEDDatabase` checkout. Another session switched its branch at 00:25, mid-run, which changed the C. churrovis results (ATP 3.33, growth 0.0446). Every component now reads a `git archive` snapshot at `5389554a` through `BIOT_MSDB_DIR`.

**Determinism.**
- Run 3 vs run 1: every P. chrysosporium chain output, media, expression, cazyme and C. churrovis chain output is byte-identical, apart from timing fields and the fixes listed above.
- Run 3 vs run 2: the atp_harness results are byte-identical.
- Caveat: the C. churrovis chain has only one clean run with the final code (run 3). Run 1 and the backup ran the earlier code and were byte-identical to each other. Run 2 was contaminated by the ModelSEED DB branch switch.
- Self-tests in run 3:

  | component | pass |
  |---|---|
  | media | 0 failures |
  | expression unit tests | 17/17 |
  | atp_harness | 15/15 |
  | extracellular_gapfill_pc | 26/26 |
  | hydrogenosome_cc | 39/39 |
  | kbase_export | 22/22 |
