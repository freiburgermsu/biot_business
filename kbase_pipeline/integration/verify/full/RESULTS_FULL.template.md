# Full-gene pipeline: results (Phchr4_2 and Caecom1), 2026-11-19

Phanerochaete chrysosporium (Phchr4_2) and Caecomyces churrovis (Caecom1) were simulated in malt-extract media. Both models start from the full-gene Track A v2 drafts, which carry the full JGI gene content. The whole pipeline was re-run on poplar by `integration/run_full.sh`, from empty outputs, twice. Every number below is read from that run's output files by `verify/full/summarize_full.py`, then composed into this file by `verify/full/compose_results.py`.

- **Nothing was saved to KBase and no KBase job was run.** The token never left this machine. No git commit was made.
- **The ATP matrices are un-fitted.** No step targets a benchmark value. `greedy_overyield_fix` is never called.
- **CFCMM values appear only as labels** in the column headers of the stage table, e.g. `glc_aer_CI(30)`. No step uses them as targets.

## 0. Numbers first

| quantity | Phchr4_2 (aerobic white rot) | Caecom1 (anaerobic, hydrogenosomes) |
|---|---|---|
| draft (Track A v2 full gene) | 1,195 reactions / 689 genes, all stored reversible | 830 reactions / 387 genes, all stored reversible |
| final model | 1,342 internal reactions, 828 genes | 1,690–1,692 reactions, 552 genes (per C2 variant) |
| glucose ATP per glucose, un-fitted | aerobic, by respiratory configuration: CI 30 / noCI 22 / AOX+CIII-KO 13.5 / noCI+AOX+CIII-KO 5.5; anaerobic 2 | anaerobic 4.0 (4 H2 + 2 acetate + 2 CO2); 4.0 with O2 offered (no respiration) |
| acetate ATP, un-fitted | aerobic, by configuration: CI 8 / noCI 5 / AOX 2 / noCI+AOX 0; anaerobic 0 | anaerobic 0 |
| ATP from no carbon | 0 | 0 |
| acceptance audits at the final stage | ATP from nothing 0/36; electron creation 0/96; O2/H2O2 creation with O2 closed 0/30; ATP per carbon 0 of 972 rows | ATP / GTP / PPi from nothing 0; reductant drains 0/48; O2 and H2O2 creation with O2 closed 0; DB-direction violations 0; ATP per carbon at most 0.667 |
| growth, simulation medium (h-1) | 0.612993 (L-Trp / niacin import-limited) | 0.454549 in all 4 C2 variants |
| growth, vitamin-open gapfill medium (h-1) | 0.711416 | 0.471746 / 0.471718 / 0.468601 / 0.471330 (nosterol_noheme / nosterol_hemin / ergosterol_noheme / ergosterol_hemin) |
| gapfill size | s6 33 reactions (vitamin-open medium), s7 2 (simulation medium) | per variant, s7 / s8: 67 / 19, 67 / 19, 64 / 20, 67 / 18 |
| determinism | 2 full runs, seeds 0 and 4242: byte-identical except timing fields and the run directory in the meta files (section 1) | same |
| KBase save payloads | 1 FBAModel + 15 Media; all PASS round trip, typespec and numeric checks | 4 FBAModels, one per C2 variant; all PASS |

Notes on the table:
- The Caecom1 final-model counts include exchanges.
- The Phchr4_2 AOX rows (13.5 / 5.5) depend on a disputed gene assignment. See decision D3.

## 1. How it was run, and reproduction

### run_full.sh

`integration/run_full.sh` has these subcommands:
- `sync`, `start <tag> [seed]`, `poll <tag>` and `pull <tag>` run locally.
- `run <tag> [seed]` and `export <tag> [seed]` run on poplar.

**Inputs.** `sync` mirrors code and the validated inputs to `poplar:/scratch/afreiburger/biot_poplar/integration/code/`. No credentials and no dotfiles are copied.
- The Track A v2 full drafts.
- The Track B v2 tables: `etc_gpr_map`, the platform-vs-v3 Complex I comparison, `hydrogenosome_gpr_evidence`.
- The full_annotation dbcan and Pfam/KOfam tables.
- `media/out` and `expression/out`.
- The pinned ModelSEED snapshot `atp_harness/cache/ModelSEEDDatabase_5389554a`.
- The cached public objects 251530/2/2, 251530/107/1 and 12998/5/7.
- The cached read-only KBase results: `kbase_export/cache/` (type info, genome feature ids, template) and `export/checks/kbase_readonly_checks.json`.

**Run directory.** `run` freezes a copy of the mirror into `integration/<tag>/` and deletes every generated output from it. It then runs, in dependency order:

1. **P4 evidence.** `pc/crc1_rbh.py` finds the reciprocal best hit of CRC1 from the existing Track A and Track B BLAST tables. BLAST itself is a validated input and is not re-run.
2. **V1 KEGG module table.** `pc/make_kegg_module_table.py`, offline, from `inputs/kegg_raw/` (fetched 2026-11-13).
3. **Both chains, concurrently.**
   - 3a: `pc/pc_full.py` s0–s9, into `pc/results_round3` and `pc/models`. Gurobi Threads 8.
   - 3b: `cc/cc_full.py` s0–s10, into `cc/results`. 1 thread.
4. **Pc post hoc.** `pc/posthoc.py` adds the KOfam-EC annotation of the gapfill and the V1 case table.
5. **Hand-off.** The Pc final model goes to `export/inputs/`. The Cc models go to `cc/models/`.
6. **Export.** `build_exports`, `build_media`, `build_expression`, then `validate_exports --org Phchr4_2` and `--org Caecom1`, then `build_payloads`.
   - `kbase_readonly_checks.py` needs the token, so it is not run on poplar. Its cached read-only result is an input.
7. **Manifest.** `logs/output_md5.txt`.

Wall time is about 32 min for the chains, which run concurrently, plus about 2.5 min for the export.

### Backup (outputs moved aside before the reruns)

`poplar:/scratch/afreiburger/biot_poplar/integration_backup/` holds:
- `moved/pc_round2_superseded/` and `moved/cc/`: the former default output dirs `integration/pc` and `integration/cc`, moved out.
- `local_repo/`: a checksummed copy of every generated output in the repo:
  - `pc/results`, `pc/results_round3`, `pc/inputs/{crc1,kegg}`;
  - `cc/results`, `cc/models`;
  - `export/{inputs,out,media,staging,results,payloads,checks}`.
- `reference/kbase_pipeline/integration/`: the reference set in run layout. The Pc models come from poplar `verify6/pc/models`, the round-3 model the export was built from. Cc results come from the moved `cc/results`. Everything else comes from the repo.

### Comparisons

`verify/full/compare_full.py` assigns each file one of these classes:
- **byte-identical**, or else
- **numeric**: same shape, and every differing cell is within 1e-6;
- **BBH pairs**: for the BLAST-derived `crc1_rbh_evidence.tsv`, the (table, query) → best gene / RBH gene / back-hit pairs.

Anything else is reported with its key paths or columns.

**Final runs from empty outputs with the final script: `full_run3` (PYTHONHASHSEED 0) vs `full_run4` (4242).**

{{CMP: cmp_run3_vs_run4.tsv}}

The frozen inputs of `full_run3` and `full_run4` (`logs_<tag>/input_md5.txt`, every file in the run tree before step 1) are identical. `full_run1` differs from them only in `run_full.sh`, `validate_exports.py` and the added `kbase_export/fetch_typespec.py`.

**`full_run3` vs the backup reference** (the deliverables before this rerun):

{{CMP: cmp_ref_vs_run3.tsv}}

**First pair, `full_run1` (seed 0) vs `full_run2` (seed 4242).** Same chain code. The export step was re-run after the fixes below with `run_full.sh export`:

{{CMP: cmp_run1_vs_run2.tsv}}

**What differs, and why.**
- **Timing.** Every remaining difference between two runs is a timing field (`seconds`, `build_s`, `runtime_s`, `started`) or the absolute run directory recorded in `pc_full_meta.json` / `CCF_meta.json` (`msdb`). These are run metadata by design, so they were left alone.
- **Models and scenario tables.** All 11 Pc and 15 Cc models, every stage table, every scenario table and all 20 save payloads are byte-identical between the two seeds. This includes the Cc `CCF_s10_scenarios.tsv` `flux_rxn00543_c0` cell, which flipped in an earlier round; it did not flip here.
- **Against the reference.** The run differs only in:
  - the Pc model `source_file` note (fix 1 below), and its consequences: the export input md5, the Phchr4_2 FBAModel payload `meta.curated_input_md5` and the payload md5;
  - a stale value in the reference `export/staging/expression_manifest.json` (`exported_fbamodel_genes` 814 → 818);
  - files in the reference that are not chain outputs.

  Every model reaction, bound, stoichiometry, GPR, stage-table cell, gapfill list and scenario value reproduces exactly. So do all 4 Cc and all 15 Media payloads.

**Fixes made in this task** (clear-cut, needed for determinism or for running on poplar):

1. **Run-directory-dependent models** (`integration/pc/pc_full.py`, `stage_s0`). `biot_model_tools.load_fbamodel_file` stores the absolute path of the draft in `notes["source_file"]`. So every Pc stage model, and the export payload meta through its md5, depended on the directory the chain ran in (verify6 vs verify6b differed only in this note). `stage_s0` now records the path relative to `kbase_pipeline/`. Nothing reads this note. The new Pc export input md5 is 471866fe03ee10de2ef4439369b1c9cc (was f7bdfd2b71e3177b1006bafe36135c94).
2. **Export validation on a host without a token** (`kbase_export/validate_export.py`, `integration/export/validate_exports.py`). `typespec_check` made a live `get_object_info3` call for `genome_ref`. It now takes an optional `genome_info`. `validate_exports.py` passes the cached read-only result from `export/checks/kbase_readonly_checks.json`, which gives the same `genome_ref_type` and `genome_ref_name` values.
3. **Sync list and runner fixes.** `run_full.sh` itself:
   - `sync` adds `posthoc.py`, `make_kegg_module_table.py`, the export scripts, all `kbase_export/*.py` and their caches.
   - `start` no longer keeps the ssh channel open.
   - Stage models are copied to `cc/models/`.
   - `pull` keeps verifier tables that are not chain outputs.
   - The first runs failed at step 6 for these reasons, so the export step was re-run with `export <tag>`, and then run3/run4 were run end to end.

## 2. Phchr4_2 (P. chrysosporium)

### 2.1 Stage table (un-fitted ATP matrix and all-compartment audits after every stage)

{{TABLE: Phchr4_2 stage table}}

**Reading the matrix.**
- s2 grafts the CFCMM ETC with the P1–P3 GPRs.
- s1 already makes Cyb2 rxn00145_m0 forward-only, through the `etc_redox_rule` branch for substrate:cyt c oxidoreductases (`s1_direction_log.tsv`).
- s3 adds the quinone pool, acetate routes, P4 and the MPC rxf10424_m0 (gene_5568 AND gene_8085, import only). This takes glucose CI/noCI to 30/22 and makes acetate appear.
- From s3 on, the matrix does not move.

**Diagnostic rows** (labelled; not carried forward):
- `s8_diag_cyb2_closed` gives 30 / 22 / 12 / 4. The AOX rows 13.5 / 5.5 come from lactate electrons reaching cyt c through Cyb2. They rest on rxn00499_c0, whose only gene, gene_10045, is KOfam K00467 lactate 2-monooxygenase, not an NAD-L-LDH. The round-3 what-if without rxn00499_c0 gives 12 / 4 with growth unchanged. This is decision D3.
- The only non-whitelisted DB-direction violation is the CFCMM-grafted SDH rxn09417_m0 (decision D4).

### 2.2 ETC GPR evidence (P1–P4)

**P2 provenance: the propagated v3 GPRs are contaminated.** The Track B v3 GPRs are 77 % (Pc) / 90 % (Cc) CFX-contaminated. The column `propagated n genes` below is that contaminated v3 GPR. Every P2 GPR therefore uses `gpr_ko_supported` from `trackB_v2/results/etc_gpr_map_Phchr4_2.tsv`, not the propagated column.

{{TABLE: Phchr4_2 ETC GPR evidence}}

**P1: Complex I.**
- The GPR is a strict AND over the 26 KOfam Complex I subunit genes: the 24 canonical ones plus NDUFA12 gene_1065 and NDUFA13 gene_513. There is no OR.
- It is labelled a partial complex: the mitochondrially encoded ND1–6 and ND4L cannot appear in a nuclear proteome.
- Evidence classes:

  | class | genes |
  |---|---|
  | KO + BBH in the V5 platform build | 11 |
  | KO + BBH in V5 and v3 | 9 |
  | KO only | 6 |

  `platform_v5_vs_v3_complexI_Phchr4_2.tsv` lists 13 genuine subunits that v3 lost. 11 of them are in the GPR, including NDUFV1 gene_8762, NDUFV2 gene_2403, NDUFS1 gene_11300 and NDUFS8 gene_511. The other 2, gene_3719 and gene_5703, have Pfam support only and no Complex I KO.
- Pfam-only gene_3719 and gene_5703 are excluded.
- **Expression consequence:** under min-over-AND, the least-expressed subunit sets the Complex I score.
- gene_5683 (K03955) carries a DUAL_ROLE flag: it is also the mitochondrial acyl-carrier protein.

**P3: AOX.** frxn16346_m0 is irreversible, with the 251530/107/1 stoichiometry and GPR gene_8346 (K17893). The GPR is set after `graft_cfcmm_etc`.

**P4: acetyl-carnitine carrier.** gene_5649 is the reciprocal best hit of S. cerevisiae CRC1 (YOR100C) in both the Track A table (vs FungalTemplate 25992/104/6) and the Track B table (vs CG 169876/257/2): 258 bits, next gene gene_5253 at 134. gene_3243's best S288c hit is YMC1. The BBH pairs reproduce exactly in every run (section 1).

### 2.3 V1 vitamins

{{TABLE: Phchr4_2 V1 vitamin cases}}

### 2.4 Gapfill lists with evidence classes

**Evidence classes.**

| class | meaning |
|---|---|
| E0 | no evidence |
| E1 | the same reaction is gene-linked in another compartment of the draft |
| E2 | the template role is linked |

**`post-hoc KOfam-EC genes`** are Phchr4_2 genes whose assigned KOfam KO has the reaction's EC. They are reported only; they are not in the GPR.

{{TABLE: Phchr4_2 s6 gapfill}}

{{TABLE: Phchr4_2 s7 gapfill}}

### 2.5 X1 extracellular reactions

{{TABLE: Phchr4_2 X1 extracellular reactions}}

**Mechanisms.**
- No AA9 gene appears in any hydrolysis GPR. AA9 exists only as `LPMO_CDH_e0`, which consumes O2 and cellobiose as reductant (`aa9_mode='oxidative'`).
- Deacetylation keeps DS as a parameter: SACA 2.45 and GFCA 1.8 are **PLACEHOLDERS**.

### 2.6 Scenarios, including SACA vs GFCA

{{TABLE: Phchr4_2 s9 scenarios}}

**SACA vs GFCA, stoichiometrically.**
- **Growth does not separate the conditions.** Growth is 0.612993 in blank, cellulose, GFCA and SACA, because it is limited by L-Trp/niacin import (section 2.8), not by carbon or energy.
- **Maximum non-growth ATP with gas not limiting separates them only through acetate.**
  - With acetate uptake: blank 312.72, cellulose 612.72, GFCA 756.72, SACA 808.72.
  - Without acetate use: all three substrates give 612.72.
- **The gap is exactly the placeholder DS.** SACA − GFCA = 52 = 10 units × (2.45 − 1.8) acetyl per unit × 8 ATP per acetate. It is therefore a direct function of the placeholder DS.
- **Accessibility is not modelled here.** DS-dependent enzymatic accessibility, which would make highly substituted SACA behave like the blank, is a kinetic effect. It belongs in dFBA with the collaborator's DS values.

### 2.7 Expression (E1): E-Flux with a shared normaliser, GIMME, pFBA/FVA agreement

Expression is the reconstructed matrix over all genes. Every model gene with a DESeq2 value is scored; of the 818 exported genes, only gene_4502 has none.

{{TABLE: Phchr4_2 E1: shared-normaliser E-Flux}}

{{TABLE: Phchr4_2 E1: E-Flux FVA agreement}}

{{TABLE: Phchr4_2 E1: GIMME}}

**What the expression results show.**
- **GIMME agrees with the transcriptome.** Inconsistency scores: SACA 13.11 against blank 16.45, and GFCA 2.76 against cellulose 1.56. So SACA ≈ blank and GFCA ≈ cellulose, the same pattern as the DESeq2 contrasts.
- **E-Flux at vmax 10,000** gives blank 0.613, SACA 0.613, GFCA 0.595 and cellulose 0.470.
- **Agreement between flux and expression is weak.** Spearman(score, |flux|) over all scored reactions is 0.04–0.17 in pFBA.
- **FVA at vmax 1,000** gives the same picture: Spearman 0.06–0.17 against the maximum |flux|, and about 65 % of high-score reactions are blocked in every condition.
- **Both methods are partly circular.** Expression constrains the flux they are then compared with, so this is pattern agreement, not validation.

### 2.8 Acceptance audits (s8)

{{TABLE: Phchr4_2 s8 acceptance audits}}

## 3. Caecom1 (C. churrovis)

### 3.1 Stage table (un-fitted)

{{TABLE: Caecom1 stage table}}

**C1, the O2 artefact.**
- **s0, the draft as built:** O2 and H2O2 production with O2 closed is 1000. Glucose ATP and no-carbon ATP are unbounded.
- **s1:** global ModelSEED-DB direction enforcement, with a documented whitelist, takes O2/H2O2 production to 0. The whitelist covers rxn00781 GAPDH, rxn00288 SDH/FRD, rxn00616 G3PDH, rxn01225 guanine deaminase and rxn34008 sulfite reductase. Enforcement is H2O-tolerant and runs on every reaction, not only gapfilled ones; it is logged in `CCF_s1_db_direction_enforcement.tsv`, 43 rows. The oxidant rule sets the direction of 12 more reactions (`CCF_s1_oxidant_rule.tsv`).
- **Every later stage** keeps every audit at 0.

### 3.2 C2 biomass variants: sterol x heme

{{TABLE: Caecom1 C2 biomass variants}}

**The user chooses the primary variant.**
- All four grow 0.454549 h-1 on the simulation medium.
- On the gapfill medium they differ in the 3rd decimal.
- Ergosterol and heme are supplied at uptake ≤ 1; the uptake bound is an assumption.
- The tetrahymanol note stays background knowledge. It is unverified.

### 3.3 C3 hydrogenosome module and the blocked respiration

**Module rules.**
- PEPCK is the GTP-type, with 4 K01596 genes.
- There is no pyruvate kinase and no PPDK.
- Caecom1 has no KOfam CIII, CIV, F1Fo, AOX or SDH KO.
- **Complex I is not KO-free.** Its only CI-subunit KO is K03943 (NDUFV2-type 24 kDa) on gene_7306. That gene is used as the NuoE/HndA-type subunit of the bifurcating hydrogenase GPR (D12), not as a respiratory complex.
- The respiration copies propagated from contaminated templates are therefore blocked at s2, including the gene_7306 NADH:Q copy.
- The task brief says "no CI/CIII/CIV KOs". For CI this is not quite true, because of gene_7306.

{{TABLE: Caecom1 C3 hydrogenosome module GPRs}}

{{TABLE: Caecom1 C3 respiration copies}}

{{TABLE: Caecom1 anaerobic glucose ATP yield sensitivities}}

### 3.4 V1 vitamins

{{TABLE: Caecom1 V1 vitamin cases per variant}}

**Vitamins with no Caecom1 gene** are candidate auxotrophies for the collaborator to test:
- folate (pabB / pabC);
- riboflavin (RibB / RibD deaminase / RibE);
- pantothenate (bacterial panD);
- the thiamine pyrimidine and thiazole syntheses (no THI4 / THI5 / ThiC).

The case label ignores gene-less steps for which Caecom1 does have rank-1 KOfam genes (open issue O5).

### 3.5 Gapfill lists with evidence classes

{{TABLE: Caecom1 s7/s8 gapfill}}

### 3.6 X1 extracellular reactions

{{TABLE: Caecom1 X1 extracellular reactions}}

**Cellulase.**
- `CELLULASE_e0` = CBH AND EG. This departs from `gpr_recommended` per mechanism (decision D10).
- 5 truncated-model genes join the GPRs as family-only members flagged `truncated_model`.
- No AA9 gene is present.

### 3.7 Scenarios

{{TABLE: Caecom1 s10 scenarios}}

{{TABLE: Caecom1 s10 product FVA}}

{{TABLE: Caecom1 max-ATP product spectrum}}

### 3.8 Acceptance audits (s9)

{{TABLE: Caecom1 s9 acceptance}}

## 4. SAVE_PLAN summary (KBase export; nothing saved)

There are 20 `save_objects` payloads for ws 276551:
- 5 `KBaseFBA.FBAModel-15.0`;
- 15 `KBaseBiochem.Media-4.2`;
- 1 staging import of the Phchr4_2 expression matrix.

No object name exists in the workspace. The plan is `integration/export/SAVE_PLAN.md`: Media first, then models, with each payload's md5 checked before saving. Its Phchr4_2 model row and curated-input md5 were updated to this rerun.

{{TABLE: Export validation}}

{{TABLE: Save payloads}}

**Expression import.** `staging/Phchr4_2_expression_log2tpmlike.tsv` (md5 023cec1bc567fda2965c4f46458813c3), with 11,811 rows, log2_level, genome 276551/7/1. 818 genes are in the exported Phchr4_2 model, and 1 of them (gene_4502) has no expression value.

## 5. Decisions the user may override

| id | decision (where) | alternative |
|---|---|---|
| D1 | P1 Complex I = strict AND over 26 KOfam subunit genes (24 canonical + NDUFA12 gene_1065, NDUFA13 gene_513), partial complex; Pfam-only genes excluded (`pc_full.py` s2) | core-7 AND (reported as an expression sensitivity); include Pfam-only genes |
| D2 | P2 uses `gpr_ko_supported` verbatim (keeps `or gene_8653`; SDH lacks SDHC/SDHD gene_9373/gene_3819; CIV lacks COX4/5a/6b/7; cyt c gene_6694 as an AND member of CIII and CIV); Pi carrier from KOfam K15102 (gene_3900 or gene_8036) | define CII–CV from KOfam as P1 does |
| D3 | AOX rows 13.5 / 5.5 kept: rxn00499_c0 (NAD-L-LDH) carries gene_10045, which KOfam calls K00467 lactate 2-monooxygenase | drop gene_10045 from rxn00499_c0 or block it: rows become 12 / 4, growth unchanged |
| D4 | rxn09417_m0 (SDH, grafted from CFCMM) stays reversible against DB '>' | whitelist with justification, or restrict to '>' |
| D5 | MPC rxf10424_m0 (gene_5568 AND gene_8085) import-only plus Cyb2 rxn00145_m0 forward-only (closes a 750-ATP latent loop) | none recommended (Cyb2 reversible brings the loop back) |
| D6 | DB-direction whitelist: shared rxn00781, rxn00288, rxn00616, rxn01225, rxn34008, rxn31087, rxn03063, rxn01022; Pc-only rxn00379 (ATP sulfurylase APS-forming, gene-gated) | extend or shrink with biochemical justification |
| D7 | Pc cysteine route: s-0888_c0 → cpd00424_c0, m252_c0 → cpd00239_c0, MET17 rxn00952_c0 (gene_2824 or gene_7816) added | none (gene-supported namespace repair) |
| D8 | V1 gene support from KOfam plus the offline KEGG module snapshot of 2026-11-13. Cytosolic copies are added when the template has only `_c`; `localisation_duplicate` copies are flagged | compartment-specific additions or transporters |
| D9 | Glycogen kept as C24H42O21 in bio1 (template convention) | rebalance glycogen synthesis to 4 glucosyl units, or rescale bio1 |
| D10 | Cc `CELLULASE_e0` = CBH AND EG (cellulosome-aware) | separate CBH_e0 / EG_e0 per `gpr_recommended` |
| D11 | Cc s8 gene-less vitamin completion on the simulation medium (minimum growth 0.01) | report the s7 models (vitamin-auxotrophic, 0.000143 h-1) |
| D12 | Cc bifurcating hydrogenase GPR gene_12921 AND gene_15205 AND gene_7306 (inference; it makes the yield 4 rather than 3) | drop it (3.0 ATP/glc) |
| D13 | Cc CO2 diffusion m0↔c0↔e0 added gene-less; heme supplied as cpd00028; supplements at uptake −1 | collaborator medium |
| D14 | Cc primary C2 variant: **user's choice** (all four exported) | – |
| D15 | DS SACA 2.45 / GFCA 1.8, substrate 10 glc-eq/gDW/h, E-Flux vmax: **PLACEHOLDERS** (swept, not fitted) | collaborator DS and supply |
| D16 | Export: each Caecom1 variant keeps only its biomass, renamed `bio1`; `template_ref` pinned to 12998/5/7; Pc compounds not pruned (7,213 orphans kept, as in the draft) | keep variant ids; prune orphans |
| D17 | run_full: export validation uses the cached read-only `kbase_readonly_checks.json` for genome object info; the Pc model `source_file` note is relative | refresh `kbase_readonly_checks.py` locally (token) before saving |

## 6. Open issues (most important first)

- **O1. Phchr4_2 needs 8 amino acids from the medium:** Pro, Lys, Ile, Phe, Tyr, Arg, His and Trp. Growth is L-Trp/niacin import-limited (reduced cost −38.27).
  - Pro, Lys, Ile, His and Tyr cannot be made even by the all-reversible draft.
  - Trp, Phe and Arg can be made only through reversed reactions, which s1 forbids.
  - Next step: a gene-supported amino-acid pass, i.e. the V1/F4 module method applied to amino-acid modules.
- **O2. AOX rows and rxn00499_c0 (D3).** The 13.5 / 5.5 configuration rows rest on a mis-assigned GPR.
- **O3. Glycogen carbon (D9).** Counting the C24 formula as written creates 3.81 of 25.96 C-mmol/gDW/h (14.7 %) at the Pc optimum. The chain's residual (0.0241) counts glycogen as one unit. Growth is unaffected; C and CO2 yields are.
- **O4. Gene-less steps left on Pc vitamin and precursor routes**, with no KOfam gene for their EC:
  - rxn00333_c0 and rxn00979_c0 (folate);
  - rxn05039_c0 (riboflavin);
  - rxn02989_c0 (NAD, spontaneous);
  - rxn05104_c0 (spermidine).

  7 E0 reactions remain in the s6 gapfill. CoA from pantothenate still uses gene-less PanK rxn12510_c0 and PPAT rxn02175_c0 (no KOfam gene for EC 2.7.1.33 or 2.7.7.3), although the V1 case says "gene-supported".
- **O5. 17 gapfilled gene-less Cc reactions carry flux although a rank-1 KOfam gene exists for their EC.** Examples:
  - KARI gene_2920, ALS gene_13851/gene_13095 and DHAD gene_1766 on the pantothenate precursor route;
  - GAR synthetase gene_6229;
  - citrate synthase gene_680.

  9 Pc gapfill reactions are in the same situation and are reported post hoc. Port the Pc F4 module additions to Cc and re-derive the vitamin cases.
- **O6. Caecom1 cannot make cysteine from sulfate.** There are no sulfate-assimilation genes, and growth without Cys/cystine/GSH is 0. Cc spermidine uses the gene-less homospermidine route, because MTA has no sink in an anaerobe.
- **O7. Caecom1 H+ bookkeeping.** H-imbalanced draft r0275_c0 together with rxn00288_m0 releases a free H+ in c0. This is a mass-balance defect only; every energy audit is 0.
- **O8. Localisation is unresolved.** These copies exist without resolution:
  - c0 copies of mitochondrial enzymes: glycine cleavage, MTHFD, SHMT;
  - flagged `localisation_duplicate` copies: FOL1, KPHMT, NADK;
  - Cc c0 copies of m0 steps: Fol1 rxn02504_c0, SCS rxn00306_c0.
- **O9. Minor model items (one-line choices).**
  - Pc rxn09566_c0 acts as an extra catalase and carries no flux.
  - Pc rxn01360_c0 uses the O2/H2O2 DHODH form, although gene_4072 is the quinone-type K00254.
  - 7,213 orphan Pc metabolites.
  - The Cc JSONs keep objective `bio1` with bounds (0, 0); callers must set the variant objective.
- **O10. Media and placeholders.** Whether C. churrovis grows in malt extract is an open collaborator question. DS, substrate supply and vmax are placeholders. E-Flux and GIMME are partly circular.
- **O11. KBase.** Nothing is saved.
  - After saving (a user decision), `run_flux_balance_analysis` on Phchr4_2_pc_full_final with ATP_glc_aerobic and target rxn00062_c0 should give 30.
  - `gapfill_metabolic_model` can re-add the removed (0,0) reactions; check them against `out/*.removed_reactions.tsv`.
  - The expression importer is in the NMS "inactive" category.
- **O12. Run hygiene.**
  - The meta files record wall time and the absolute run directory, so they never match byte for byte.
  - `run_pc_full.sh sync` and `cc/sync_poplar.sh` re-create empty `integration/pc` and `integration/cc` dirs on poplar.
  - The round-1 fitted path (`run_atp_tests.py --greedy` on the 255060 fixtures) is outside this pipeline and was not re-run.

## Files

- **Runner:** `integration/run_full.sh`.
- **Comparison and report scripts:** `integration/verify/full/{compare_full.py, summarize_full.py, compose_results.py, RESULTS_FULL.template.md}`.
- **Comparison tables:** `integration/verify/full/cmp_*.tsv`.
- **Per-run logs and md5 manifests:** `integration/verify/full/logs_<tag>/`.
- **Run directories on poplar:** `poplar:/scratch/afreiburger/biot_poplar/integration/full_run{1,2,3,4}/`.
- **Backup on poplar:** `poplar:/scratch/afreiburger/biot_poplar/integration_backup/`.
- **Repository outputs, pulled from `full_run3`:**
  - `integration/pc/results_round3/`;
  - `integration/cc/{results,models}/`;
  - `integration/export/{inputs,out,media,staging,results,payloads}/`.
