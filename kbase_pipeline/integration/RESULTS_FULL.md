# Full-gene pipeline: results (Phchr4_2 and Caecom1), 2026-11-19

Phanerochaete chrysosporium (Phchr4_2) and Caecomyces churrovis (Caecom1) were simulated in malt-extract media. Both models start from the full-gene Track A v2 drafts, which carry the full JGI gene content. The whole pipeline was re-run on poplar by `integration/run_full.sh`, from empty outputs, twice. Every number below is read from that run's output files by `verify/full/summarize_full.py`, then composed into this file by `verify/full/compose_results.py`.

- **Nothing was saved to KBase and no KBase job was run.** The token never left this machine. No git commit was made.
- **The ATP matrices are un-fitted.** No step targets a benchmark value. `greedy_overyield_fix` is never called.
- **CFCMM values appear only as labels** in the column headers of the stage table, e.g. `glc_aer_CI(30)`. No step uses them as targets.

> **2026-12-23: both organisms are now at a newer version and are SAVED in KBase.** Phchr4_2 **v4 = 276551/42/3**
> (thiamine is now required: the mis-mapped r-14-hm is blocked, and the thiamine cap in the two aerobic media is 0.02;
> plus 4 KEGG-reaction gene links) - see `pc/README.md` "Version 4". Caecom1 **v3 = 276551/43/2, 44/2, 45/2, 46/2 and the
> new 50/1** (`bio1_tetrahymanol_hemin`, recommended) - see `cc/README.md` "Version 3". Media `MaltExtract_aerobic`
> **32/2** and `KirkDefined_aerobic` **49/2**. Save record: `export/SAVE_PLAN.md` ("v4 save"), `export/save_results.json`,
> `export/results/verify_saved.json`. What-if runs for the unanswered collaborator questions: `hypotheticals/README.md`.
> **Every Phchr4_2 and Caecom1 number in this file is v1 and is superseded.**
>
> **Phchr4_2 version 2 (2026-11-20).** The Phchr4_2 numbers in this file are v1 (saved in KBase as 276551/42/1). The user's decisions on the round-3 items are implemented in v2: D1 (gene_10045 dropped, rxn00499_c0 removed: AOX rows 12 / 4), D2 (glycogen = one glucosyl unit C6H10O5 everywhere, bio1 1.430104 mmol/gDW at constant mass: strict carbon creation 0) and D3 (A1 amino-acid pass: prototrophic for all 20 amino acids on the defined medium `KirkDefined_aerobic`). See `pc/README.md`, section "Version 2"; results in `pc/results_v2/`; the new FBAModel payload (object `Phchr4_2_pc_full_final`, to become version 2) and the `KirkDefined_aerobic` Media payload in `export/payloads/`. Section 5 decisions D3 and D9 and section 6 open issues O1–O3 are resolved there for Phchr4_2; Caecom1 is unchanged.

> **Phchr4_2 version 3 (2026-11-24).** v3 = v2 + KOfam EC-exact GPRs on 9 previously gene-less gapfilled reactions (sterol, mevalonate, heme, ubiquinone and acetoacetate steps; task T3); no reaction, bound or flux value changes (s0–s6 models byte-identical to v2). Payload `Phchr4_2_pc_full_final` -> 276551/42/3 (md5 0fb20a1bb6da17b45c4f186a2d26982c). Also reported there: T1 (gene_10045 / rxn02228_c0 is a dead-end reaction; the user's rule does not call for removal; kept) and T2 (the model's de novo thiamine comes from the mis-mapped RNR reaction r-14-hm_c0; the genome lacks THI5/NMT1 and ThiC; report only). See `pc/README.md`, section "Version 3", and `../reports/gene_mapping_status.md` (gene-reaction mapping status of both organisms). Caecom1 v2 is complete under the same rule.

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

`cmp_run3_vs_run4.tsv`: DIFF 7, IDENTICAL 334 (of 341 files).

| file | status | cause |
|---|---|---|
| cc/results/CCF_meta.json | DIFF | wall-clock timing; absolute path of the run directory in the run metadata |
| cc/results/CCF_s7_s8_gapfill_rounds.tsv | DIFF | wall-clock timing |
| cc/results/CCF_s7_s8_gapfill_summary.tsv | DIFF | wall-clock timing |
| cc/results/CCF_stage_table.tsv | DIFF | wall-clock timing |
| pc/results_round3/pc_full_meta.json | DIFF | wall-clock timing; absolute path of the run directory in the run metadata |
| pc/results_round3/s6_gapfill_rounds.tsv | DIFF | wall-clock timing |
| pc/results_round3/s7_gapfill_rounds.tsv | DIFF | wall-clock timing |

BLAST-dependent step (P4 CRC1 RBH): BBH pairs IDENTICAL: trackA YOR100C -> gene_5649 (RBH: gene_5649, 258.0 vs next 134.0 bits); trackA YPR058W -> gene_5253 (RBH: gene_5253, 249.0 vs next 166.0 bits); trackA YBR104W -> gene_5253 (RBH: no, 231.0 vs next 154.0 bits); trackB YOR100C -> gene_5649 (RBH: gene_5649, 258.0 vs next 134.0 bits); trackB YPR058W -> gene_5253 (RBH: gene_5253, 249.0 vs next 166.0 bits); trackB YBR104W -> gene_5253 (RBH: no, 231.0 vs next 154.0 bits).

The frozen inputs of `full_run3` and `full_run4` (`logs_<tag>/input_md5.txt`, every file in the run tree before step 1) are identical. `full_run1` differs from them only in `run_full.sh`, `validate_exports.py` and the added `kbase_export/fetch_typespec.py`.

**`full_run3` vs the backup reference** (the deliverables before this rerun):

`cmp_ref_vs_run3.tsv`: DIFF 24, IDENTICAL 317, ONLY_A 4 (of 345 files).

| file | status | cause |
|---|---|---|
| cc/results/CCF_meta.json | DIFF | wall-clock timing; absolute path of the run directory in the run metadata |
| cc/results/CCF_s7_s8_gapfill_rounds.tsv | DIFF | wall-clock timing |
| cc/results/CCF_s7_s8_gapfill_summary.tsv | DIFF | wall-clock timing |
| cc/results/CCF_stage_table.tsv | DIFF | wall-clock timing |
| cc/results/CCF_verifier2_o2_open_check.tsv | ONLY_A | verifier table in the reference, not a chain output |
| cc/results/CCF_verifier2_spermidine_route.tsv | ONLY_A | verifier table in the reference, not a chain output |
| export/inputs/Phchr4_2_pc_full_final.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| export/inputs/superseded/Phchr4_2_pc_full_final_round2.json | ONLY_A | superseded round-2 copy kept in the reference |
| export/out/Phchr4_2_pc_full_final.fbamodel.curated_input.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| export/out/build_manifest.json | DIFF | md5 of the Pc export input, which changed only by the `source_file` note (fix 1) |
| export/payloads/Phchr4_2_pc_full_final.save_objects.json | DIFF | md5 of the Pc export input, which changed only by the `source_file` note (fix 1) |
| export/payloads/payload_manifest.json | DIFF | payload md5 of Phchr4_2_pc_full_final, follows from the `curated_input_md5` in its meta (fix 1) |
| export/staging/expression_manifest.json | DIFF | stale reference: the export round built staging/ (13:49, 814 genes) before its final `gpr_layout='as_curated'` export (13:56, 818 genes); the rerun builds them in order |
| pc/models/Phchr4_2_pc_full_final.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s0.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s1.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s2.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s3.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s4.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s5.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s6.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s7.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s8.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/models/pc_full_s9.json | DIFF | Pc model note `source_file`: now relative to kbase_pipeline/ (run_full determinism fix 1); the reference stored the absolute verify6 path |
| pc/results_round3/pc_full_meta.json | DIFF | wall-clock timing; absolute path of the run directory in the run metadata |
| pc/results_round3/run.log | ONLY_A | pulled log in the reference, not a chain output |
| pc/results_round3/s6_gapfill_rounds.tsv | DIFF | wall-clock timing |
| pc/results_round3/s7_gapfill_rounds.tsv | DIFF | wall-clock timing |

BLAST-dependent step (P4 CRC1 RBH): BBH pairs IDENTICAL: trackA YOR100C -> gene_5649 (RBH: gene_5649, 258.0 vs next 134.0 bits); trackA YPR058W -> gene_5253 (RBH: gene_5253, 249.0 vs next 166.0 bits); trackA YBR104W -> gene_5253 (RBH: no, 231.0 vs next 154.0 bits); trackB YOR100C -> gene_5649 (RBH: gene_5649, 258.0 vs next 134.0 bits); trackB YPR058W -> gene_5253 (RBH: gene_5253, 249.0 vs next 166.0 bits); trackB YBR104W -> gene_5253 (RBH: no, 231.0 vs next 154.0 bits).

**First pair, `full_run1` (seed 0) vs `full_run2` (seed 4242).** Same chain code. The export step was re-run after the fixes below with `run_full.sh export`:

`cmp_run1_vs_run2.tsv`: DIFF 7, IDENTICAL 323 (of 330 files).

| file | status | cause |
|---|---|---|
| cc/results/CCF_meta.json | DIFF | wall-clock timing; absolute path of the run directory in the run metadata |
| cc/results/CCF_s7_s8_gapfill_rounds.tsv | DIFF | wall-clock timing |
| cc/results/CCF_s7_s8_gapfill_summary.tsv | DIFF | wall-clock timing |
| cc/results/CCF_stage_table.tsv | DIFF | wall-clock timing |
| pc/results_round3/pc_full_meta.json | DIFF | wall-clock timing; absolute path of the run directory in the run metadata |
| pc/results_round3/s6_gapfill_rounds.tsv | DIFF | wall-clock timing |
| pc/results_round3/s7_gapfill_rounds.tsv | DIFF | wall-clock timing |

BLAST-dependent step (P4 CRC1 RBH): BBH pairs IDENTICAL: trackA YOR100C -> gene_5649 (RBH: gene_5649, 258.0 vs next 134.0 bits); trackA YPR058W -> gene_5253 (RBH: gene_5253, 249.0 vs next 166.0 bits); trackA YBR104W -> gene_5253 (RBH: no, 231.0 vs next 154.0 bits); trackB YOR100C -> gene_5649 (RBH: gene_5649, 258.0 vs next 134.0 bits); trackB YPR058W -> gene_5253 (RBH: gene_5253, 249.0 vs next 166.0 bits); trackB YBR104W -> gene_5253 (RBH: no, 231.0 vs next 154.0 bits).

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

**Phchr4_2 stage table (un-fitted; column headers of the file carry the CFCMM values only as labels)**
| stage | glc CI | glc noCI | glc AOX+CIII-KO | glc noCI+AOX+CIII-KO | glc anaer | no C | ac CI | ac noCI | ac AOX | ac noCI+AOX | ac anaer | changes | rxns | genes | open gene-less | ATP from nothing fail | e- creation fail | O2/H2O2 fail | DB-dir viol. | oxidant-forming open |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| s0 | 1000 | 1000 | 1000 | 1000 | 1000 | 1000 | 0 | 0 | 0 | 0 | 0 | 0 | 1196 | 689 | 0 | 12/36 | 36/96 | 6/30 | 224 | 81 |
| s1 | 2 | 2 | 2 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 625 | 1199 | 691 | 2 | 0/36 | 0/96 | 0/30 | 0 | 0 |
| s2a_graft | 28.5 | 21 | 13.5 | 5.5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 37 | 1211 | 709 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s2 | 28.5 | 21 | 13.5 | 5.5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 85 | 1211 | 709 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s2_diag_cyb2_closed | 27 | 21 | 9 | 3 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1211 | 709 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s2_diag_round2_a2 | 28.5 | 21 | 13.5 | 5.5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1211 | 709 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s3 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 12 | 1215 | 714 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s4 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 76 | 1288 | 776 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s5 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 14 | 1302 | 808 | 5 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s6 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 33 | 1340 | 828 | 35 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s7 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 2 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s8 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 0 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s8_diag_cyb2_closed | 30 | 22 | 12 | 4 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 0 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s8_diag_mpc_kofam_cyb2_forward | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 0 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s8_diag_mpc_kofam_cyb2_reversible | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 0 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s8_diag_round2_a2 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 0 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |
| s9 | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 | 5 | 2 | 0 | 0 | 0 | 1342 | 828 | 37 | 0/36 | 0/96 | 0/30 | 1 | 0 |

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

**Phchr4_2 ETC GPR evidence (P1/P2/P3/P4)**
| reaction | role | rule | propagated n genes | KO-supported n genes | GPR used |
|---|---|---|---|---|---|
| frxn13726_m0 | Complex I | P1: KOfam CI subunit KOs on the full proteome (all_ko); trackB gpr/gpr | 9 | 9 | gene_147 and gene_495 and gene_511 and gene_513 and gene_645 and gene_806 and gene_922 and gene_1065 and gene_2403 and gene_4747 and gene_5197 and gen |
| frxn35348_m0 | Complex III | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 24 | 6 | (gene_11254 and gene_2252 and gene_3622 and gene_5436 and gene_6694 and gene_938) |
| rxn35347_m0 | Complex IV | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 4 | 3 | (gene_5767 and gene_6694 and gene_9635) |
| rxn08173_m0 | F1Fo ATP synthase | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 88 | 8 | (gene_1505 and gene_3270 and gene_3713 and gene_4834 and gene_5033 and gene_818 and gene_8653 and gene_9868) or (gene_3270 and gene_4834 and gene_8653 |
| rxn09780_c0 | ADP/ATP carrier (H+-coupled) | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 2 | 1 | gene_5612 |
| rxn09523_m0 | internal NADH dehydrogenase (NDI1) | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 10 | 1 | gene_7573 |
| rxn09524_m0 | external NADH dehydrogenase (NDE) | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 10 | 1 | gene_7573 |
| rxn09417_m0 | succinate dehydrogenase (Complex II) | P2: trackB_v2 etc_gpr_map gpr_ko_supported (propagated 'gpr' column NO | 19 | 2 | (gene_2507 and gene_7347) |
| rxn09121_c0 | Pi transport c0<->m0 | KOfam K15102 (assigned: gene_3900, gene_8036); etc_gpr_map gpr_ko_supp | 0 | 0 | gene_3900 or gene_8036 |
| frxn16346_m0 | alternative oxidase (AOX) | P3: KOfam K17893 (gene_8346); set AFTER graft_cfcmm_etc (add_aox ignor | 1 | 1 | gene_8346 |

P1 Complex I genes (s2_P1_complexI_genes.tsv, 31 rows): evidence classes KO+BBH_v5_platform 11, KO+BBH_v5_platform+BBH_v3 9, KO_only 6
| gene | KO | subunit | evidence | core7 | flag |
|---|---|---|---|---|---|
| gene_147 | K03963 | NADH dehydrogenase (ubiquinone) 1 beta subcomplex subunit 7 | KO+BBH_v5_platform+BBH_v3 |  |  |
| gene_495 | K03965 | NADH dehydrogenase (ubiquinone) 1 beta subcomplex subunit 9 | KO_only |  |  |
| gene_511 | K03941 | NADH dehydrogenase (ubiquinone) Fe-S protein 8 [EC:7.1.1.2] | KO+BBH_v5_platform | NDUFS8 (TYKY) |  |
| gene_513 | K11353 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 1 | KO+BBH_v5_platform |  | KO in KEGG M00146 but absent from the trackB canonical CI KO list (24-gene count) |
| gene_645 | K03952 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 8 | KO+BBH_v5_platform+BBH_v3 |  |  |
| gene_806 | K03948 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 4 | KO_only |  |  |
| gene_922 | K03945 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 1 | KO+BBH_v5_platform |  |  |
| gene_1065 | K11352 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 1 | KO+BBH_v5_platform |  | KO in KEGG M00146 but absent from the trackB canonical CI KO list (24-gene count) |
| gene_2403 | K03943 | NADH dehydrogenase (ubiquinone) flavoprotein 2 [EC:7.1.1.2] | KO+BBH_v5_platform | NDUFV2 (24 kDa) |  |
| gene_4747 | K03940 | NADH dehydrogenase (ubiquinone) Fe-S protein 7 [EC:7.1.1.2] | KO+BBH_v5_platform+BBH_v3 | NDUFS7 (PSST) |  |
| gene_5197 | K03959 | NADH dehydrogenase (ubiquinone) 1 beta subcomplex subunit 3 | KO_only |  |  |
| gene_5509 | K03949 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 5 | KO_only |  |  |
| gene_5556 | K03939 | NADH dehydrogenase (ubiquinone) Fe-S protein 6 | KO+BBH_v5_platform |  |  |
| gene_5618 | K03956 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 1 | KO+BBH_v5_platform |  |  |
| gene_5683 | K03955 | NADH dehydrogenase (ubiquinone) 1 alpha/beta subcomplex 1, a | KO_only |  | DUAL_ROLE: mitochondrial acyl-carrier protein (K02078 rank 1) - also fatty-acid/lipoate synthesis |
| gene_5920 | K03936 | NADH dehydrogenase (ubiquinone) Fe-S protein 3 [EC:7.1.1.2] | KO+BBH_v5_platform+BBH_v3 | NDUFS3 (30 kDa) |  |
| gene_6268 | K03935 | NADH dehydrogenase (ubiquinone) Fe-S protein 2 [EC:7.1.1.2] | KO+BBH_v5_platform+BBH_v3 | NDUFS2 (49 kDa) |  |
| gene_7599 | K03946 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 2 | KO+BBH_v5_platform+BBH_v3 |  |  |
| gene_7693 | K03953 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 9 | KO+BBH_v5_platform |  |  |
| gene_8096 | K03937 | NADH dehydrogenase (ubiquinone) Fe-S protein 4 | KO+BBH_v5_platform+BBH_v3 |  |  |
| gene_8762 | K03942 | NADH dehydrogenase (ubiquinone) flavoprotein 1 [EC:7.1.1.2] | KO+BBH_v5_platform | NDUFV1 (51 kDa) |  |
| gene_8901 | K03938 | NADH dehydrogenase (ubiquinone) Fe-S protein 5 | KO+BBH_v5_platform |  |  |
| gene_9484 | K03966 | NADH dehydrogenase (ubiquinone) 1 beta subcomplex subunit 10 | KO+BBH_v5_platform+BBH_v3 |  |  |
| gene_9673 | K03964 | NADH dehydrogenase (ubiquinone) 1 beta subcomplex subunit 8 | KO_only |  |  |
| gene_11300 | K03934 | NADH dehydrogenase (ubiquinone) Fe-S protein 1 [EC:7.1.1.2] | KO+BBH_v5_platform | NDUFS1 (75 kDa) |  |
| gene_11791 | K03950 | NADH dehydrogenase (ubiquinone) 1 alpha subcomplex subunit 6 | KO+BBH_v5_platform+BBH_v3 |  |  |
| gene_11230 |  | large subunit ribosomal protein L43 | EXCLUDED:no_CI_KO_no_CI_Pfam |  | not in the GPR (rule: KOfam CI subunit KO required) |
| gene_11938 |  |  | EXCLUDED:no_CI_KO_no_CI_Pfam |  | not in the GPR (rule: KOfam CI subunit KO required) |
| gene_3719 |  |  | EXCLUDED:Pfam_only |  | not in the GPR (rule: KOfam CI subunit KO required) |
| gene_4707 |  |  | EXCLUDED:no_CI_KO_no_CI_Pfam |  | not in the GPR (rule: KOfam CI subunit KO required) |
| gene_5703 |  |  | EXCLUDED:Pfam_only |  | not in the GPR (rule: KOfam CI subunit KO required) |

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

**Phchr4_2 V1 vitamin cases (final model, simulation medium)**
| vitamin | in bio1 | max de novo | s4 gene-supported essential | gapfilled essential s6/s7 | gapfilled reactions | case |
|---|---|---|---|---|---|---|
| folate | True | 0.0313 | 6 | 2/0 | rxn00333_c0(s6);rxn00979_c0(s6) | de novo needs 2 gapfilled reaction(s), all gene-less in the model GPR; 0 with post-hoc evidence only (-) |
| thiamine | True | 5.7496 | 0 | 0/0 | - | de novo via draft reactions (genes already propagated) |
| riboflavin | True | 3.2373 | 4 | 0/1 | rxn05039_c0(s7) | de novo needs 1 gapfilled reaction(s), all gene-less in the model GPR; 0 with post-hoc evidence only (-) |
| pantothenate_CoA | True | 6.1256 | 1 | 0/0 | - | de novo via gene-supported reactions added in s4 (propagation gap closed; genes in the model GPRs) |
| pyridoxal | True | 7.4458 | 0 | 0/0 | - | de novo via draft reactions (genes already propagated) |
| biotin | False | 0 | 0 | 0/0 | - | uptake only (no de novo route in the final model) |
| nicotinate_NAD | True | 0.0313 | 6 | 0/1 | rxn02989_c0(s7) | de novo needs 1 gapfilled reaction(s), all gene-less in the model GPR; 0 with post-hoc evidence only (-) |
| polyamine_spermidine(bio1 precursor) | True | 0.809 | 3 | 1/0 | rxn05104_c0(s6) | de novo needs 1 gapfilled reaction(s), all gene-less in the model GPR; 0 with post-hoc evidence only (-) |

s4 added 73 gene-supported V1 reactions ([('nicotinate_NAD', 16), ('pantothenate_CoA', 16), ('folate', 13), ('thiamine', 7), ('purine_IMP_GTP', 6), ('pyridoxal', 6), ('polyamine_spermidine', 5), ('biotin', 2), ('riboflavin', 2)]).

KOs giving gene support to the s4 additions (s4_V1_vitamin_reactions_added.tsv `kos`):

- biotin (2): K01942(6.3.4.10), K19562(M00123)
- folate (11): K00281(1.4.4.2), K00287(1.5.1.3), K00295(1.5.1.15), K00382(1.8.1.4), K00600(2.1.2.1), K00601(2.1.2.2), K00605(2.1.2.10), K01113(M00126), K01934(6.3.3.2), K13939(M00126), K13950(map00790_pABA)
- nicotinate_NAD (19): K00452(M00912), K00486(M00912), K00763(6.3.4.21), K00767(M00115), K00858(map00760_NADK), K01078(3.1.3.2), K01426(3.5.1.4), K01556(M00912), K01950(M00115), K03426(3.6.1.22), K03743(3.5.1.42), K03783(2.4.2.1), K06210(2.7.7.1), K06210(M00115), K07130(M00912), K08281(3.5.1.19), K14394(3.1.3.2), K19386(map00760_NADK), K19785(2.7.7.1)
- pantothenate_CoA (17): K00128(M00913), K00606(M00119), K00859(M00120), K00997(2.7.8.7), K01580(4.1.1.15), K01598(M00120), K01652(2.2.1.6), K01653(2.2.1.6), K01687(4.2.1.9), K01692(4.2.1.17), K01895(6.2.1.1), K01904(6.2.1.12), K01922(M00120), K05605(3.1.2.4), K06016(3.5.1.6), K07513(2.3.1.16), K10775(4.3.1.24)
- polyamine_spermidine (5): K00772(M00034), K00797(M00034), K00838(M00034), K01480(M00133), K08966(M00034)
- purine_IMP_GTP (6): K00088(M00050), K00942(M00050), K01588(M00048), K01589(M00048), K01923(M00048), K01951(M00050)
- pyridoxal (4): K00275(1.4.3.5), K00831(M00124), K00868(2.7.1.35), K05275(1.1.1.65)
- riboflavin (2): K00953(M00911), K02858(M00125)
- thiamine (8): K00788(M00899), K00877(3.5.99.2), K00878(M00899), K00941(M00899), K00949(2.7.6.2), K01078(3.1.3.2), K04487(2.8.1.7), K14394(3.1.3.2)

Essential medium components of the final model on the simulation medium (s7_nutrient_requirements_simulation_medium.tsv): O2, L-Proline, L-Lysine, L-Isoleucine, L-Phenylalanine, L-Tyrosine, L-Arginine, L-Histidine, L-Tryptophan, K+, Mg, Ca2+, Phosphate, Sulfate, Cl-, Fe+2, Fe+3, Mn2+, Zn2+, Cu2+, Co2+

Growth-limiting uptakes (s7_growth_limiting_exchanges.tsv, reduced cost): s7_simulation_medium L-Tryptophan -38.2659; s7_simulation_medium Niacin -38.2659; s7_gapfill_medium L-Arginine -14.8945

### 2.4 Gapfill lists with evidence classes

**Evidence classes.**

| class | meaning |
|---|---|
| E0 | no evidence |
| E1 | the same reaction is gene-linked in another compartment of the draft |
| E2 | the template role is linked |

**`post-hoc KOfam-EC genes`** are Phchr4_2 genes whose assigned KOfam KO has the reaction's EC. They are reported only; they are not in the GPR.

**Phchr4_2 s6 gapfill (33 reactions; medium MaltExtract_aerobic_gapfill, vitamin-open)**
Evidence classes: E0_no_evidence 7, E1_same_reaction_gene_linked_in_draft 2, E2_template_role_linked 24

| reaction | dir | evidence | GPR | post-hoc KOfam-EC genes (not in GPR) | equation |
|---|---|---|---|---|---|
| rxf00176_c0 | > | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | 3 NADPH + 3 O2 + 3 H+ + 4-methylzymosterol --> 4 H2O + 3 NADP + CO2 + Zymosterol |
| rxf10325_m0 | > | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | S-Adenosyl-homocysteine --> S-Adenosyl-homocysteine |
| rxf10913_m0 | > | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | 2-Hexaprenyl-6-methoxyphenol --> 2-Hexaprenyl-6-methoxyphenol |
| rxn00224_c0 | > | E2_template_role_linked(cpx01501,cpx35330) | none (template gapfill) | - | Protoporphyrin + Fe2+ --> Heme + 2 H+ |
| rxn00290_c0 | < | E2_template_role_linked(cpx00246,cpx00247,cpx00248) | none (template gapfill) | gene_1961 or gene_1962 | Succinyl-CoA + Acetoacetate <-- Succinate + Acetoacetyl-CoA |
| rxn00333_c0 | > | E2_template_role_linked(cpx01743,cpx01745,cpx30350) | none (template gapfill) | - | O2 + Glycolate --> H2O2 + Glyoxalate |
| rxn00959_c0 | > | E1_same_reaction_gene_linked_in_draft(rxn00959_m0) | none (template gapfill) | - | NADPH + O2 + H+ + Benzoate --> H2O + NADP + 4-Hydroxybenzoate |
| rxn00979_c0 | > | E2_template_role_linked(cpx00148,cpx31006) | none (template gapfill) | - | H2O + NAD + Glycolaldehyde --> NADH + 2 H+ + Glycolate |
| rxn00991_c0 | < | E2_template_role_linked(cpx00872,cpx34916) | none (template gapfill) | gene_10121 | HMG-CoA <-- Acetyl-CoA + Acetoacetate |
| rxn01039_c0 | < | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | NADH + Acetate + 2 H+ + Benzoate <-- 2 H2O + NAD + (E)-Cinnamate [c0] |
| rxn01454_c0 | < | E2_template_role_linked(cpx01566,cpx32121) | none (template gapfill) | gene_3385 | CoA + H+ + HMG-CoA <-- H2O + Acetyl-CoA + Acetoacetyl-CoA |
| rxn01607_c0 | > | E2_template_role_linked(cpx00842,cpx32781) | none (template gapfill) | gene_9477 | ATP + Mevalonic acid --> ADP + H+ + 5-phosphomevalonate |
| rxn02063_c0 | > | E2_template_role_linked(cpx30936) | none (template gapfill) | - | NADPH + O2 + H+ + Supraene --> H2O + NADP + Squalene 2,3-oxide |
| rxn02175_c0 | > | E2_template_role_linked(cpx01796,cpx01797,cpx32978) | none (template gapfill) | - | ATP + Phosphopantetheine --> PPi + Dephospho-CoA |
| rxn02304_c0 | > | E2_template_role_linked(cpx01505,cpx31242) | none (template gapfill) | gene_8881 | 3 O2 + 2 ProtoporphyrinogenIX --> 6 H2O + 2 Protoporphyrin |
| rxn03224_c0 | > | E1_same_reaction_gene_linked_in_draft(rxn03224_m0) | none (template gapfill) | - | S-Adenosyl-L-methionine + 3-Hexaprenyl-4,5-dihydroxybenzoate --> S-Adenosyl-homocysteine + |
| rxn03894_c0 | > | E2_template_role_linked(cpx32478) | none (template gapfill) | gene_1004 or gene_1258 or gene_1261 or gene_9094 | 4-Hydroxybenzoate + all-trans-Hexaprenyl diphosphate --> PPi + H+ + 3-Hexaprenyl-4-hydroxy |
| rxn03911_c0 | < | E2_template_role_linked(cpx31211) | none (template gapfill) | - | NADP + 14-Demethyllanosterol <-- NADPH + H+ + 4,4-Dimethyl-5alpha-cholesta-8,14,24-trien-3 |
| rxn03913_c0 | < | E2_template_role_linked(cpx31212) | none (template gapfill) | gene_3563 | NADP + Ergosterol <-- NADPH + H+ + 5,7,22,24(28)-Ergostatetraenol |
| rxn04147_c0 | > | E2_template_role_linked(cpx32494) | none (template gapfill) | gene_3828 | NADPH + 2 Farnesyldiphosphate --> NADP + 2 PPi + H+ + Supraene |
| rxn04680_c0 | > | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | H+ + 3-Hexaprenyl-4-hydroxy-5-methoxybenzoate --> CO2 + 2-Hexaprenyl-6-methoxyphenol |
| rxn04954_c0 | < | E2_template_role_linked(cpx00544,cpx31374) | none (template gapfill) | - | NAD + 5-Methyltetrahydrofolate <-- NADH + H+ + 5-10-Methylenetetrahydrofolate |
| rxn05104_c0 | > | E2_template_role_linked(cpx01040,cpx34956) | none (template gapfill) | - | methylthioribulose-1-phosphate --> H2O + 2,3-diketo5-methylthio-1-phosphopentane |
| rxn05514_c0 | < | E2_template_role_linked(cpx01502,cpx01503) | none (template gapfill) | - | Ca2+ + H+ <-- Ca2+ + H+ |
| rxn05645_c0 | > | E2_template_role_linked(cpx01889) | none (template gapfill) | - | H+ + Riboflavin --> H+ + Riboflavin |
| rxn07325_c0 | > | E2_template_role_linked(cpx30082) | none (template gapfill) | gene_1290 or gene_8317 | NADP + 4alpha-Methylzymosterol-4-carboxylate --> NADPH + CO2 + 3-Keto-4-methylzymosterol |
| rxn11683_c0 | > | E2_template_role_linked(cpx30804) | none (template gapfill) | - | 3 NADPH + 3 O2 + 2 H+ + 14-Demethyllanosterol --> 4 H2O + 3 NADP + 4alpha-Methylzymosterol |
| rxn12510_c0 | > | E2_template_role_linked(cpx00758,cpx00759,cpx00760) | none (template gapfill) | - | ATP + PAN --> ADP + H+ + 4-phosphopantothenate |
| rxn13204_c0 | > | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | 0.5 O2 + 3-Hexaprenyl-4-hydroxybenzoate --> 3-Hexaprenyl-4,5-dihydroxybenzoate |
| rxn13234_c0 | > | E0_no_evidence(template 'gapfilling') | none (template gapfill) | - | NADH + O2 + 5,7,24(28)-Ergostatrienol --> 2 H2O + NAD + 5,7,22,24(28)-Ergostatetraenol |
| rxn13782_c0 | > | E2_template_role_linked(cpx00519) | none (template gapfill) | - |  --> Protein biosynthesis_c0 |
| rxn13783_c0 | > | E2_template_role_linked(cpx00584) | none (template gapfill) | - |  --> DNA replication_c0 |
| rxn13784_c0 | > | E2_template_role_linked(cpx01056) | none (template gapfill) | - |  --> RNA transcription_c0 |

**Phchr4_2 s7 gapfill (2 reactions; medium MaltExtract_aerobic, simulation)**
Evidence classes: E2_template_role_linked 2

| reaction | dir | evidence | GPR | post-hoc KOfam-EC genes (not in GPR) | equation |
|---|---|---|---|---|---|
| rxn02989_c0 | < | E2_template_role_linked(cpx00669) | none (template gapfill) | - | H2O + Quinolinate <-- 2-Amino-3-carboxymuconate semialdehyde |
| rxn05039_c0 | > | E2_template_role_linked(cpx33427) | none (template gapfill) | - | H2O + 5-Amino-6--5-phosphoribitylaminouracil --> Phosphate + 4--1-D-Ribitylamino-5-aminour |

### 2.5 X1 extracellular reactions

**Phchr4_2 X1 extracellular reactions (s5_extracellular_reactions.tsv)**
| reaction | mechanism | n genes | families | equation |
|---|---|---|---|---|
| CBH_e0 | CBH | 8 | GH6;GH7 | H2O + 2 cellulose anhydroglucose unit (pseudo-compound, 1 glc-eq) --> CELB |
| EG_e0 | EG | 5 | GH12;GH45;GH5 | H2O + 2 cellulose anhydroglucose unit (pseudo-compound, 1 glc-eq) --> CELB |
| BGL_e0 | BGL | 3 | GH3 | H2O + CELB --> 2 D-Glucose |
| LPMO_CDH_e0 | LPMO+CDH | 15 | AA9;AA3 | O2 + CELB + 2 cellulose anhydroglucose unit (pseudo-compound, 1 glc-eq) --> H2O  |
| DEXEXO_DP2_e0 | dextrin(exo) | 5 | GH15;GH31 | H2O + Maltose --> 2 D-Glucose |
| DEXEXO_DP3_e0 | dextrin(exo) | 5 | GH15;GH31 | 2 H2O + Amylotriose --> 3 D-Glucose |
| DEXEXO_DP4_e0 | dextrin(exo) | 5 | GH15;GH31 | 3 H2O + Maltotetraose --> 4 D-Glucose |
| DEXEXO_DP5_e0 | dextrin(exo) | 5 | GH15;GH31 | 4 H2O + Maltopentaose --> 5 D-Glucose |
| DEXEXO_DP6_e0 | dextrin(exo) | 5 | GH15;GH31 | 5 H2O + Maltohexaose --> 6 D-Glucose |
| DEXENDO_DP4_e0 | dextrin(endo) | 1 | GH13 | H2O + Maltotetraose --> 2 Maltose |
| DEXENDO_DP5_e0 | dextrin(endo) | 1 | GH13 | H2O + Maltopentaose --> Maltose + Amylotriose |
| DEXENDO_DP6_e0 | dextrin(endo) | 1 | GH13 | 2 H2O + Maltohexaose --> 3 Maltose |
| CADEAC_SACA_e0 | CE_acetyl_esterase | 6 | CE1;CE16 | cellulose acetate anhydroglucose unit, DS=2.45 (SACA; PLACEHOLDER DS (not measur |
| CADEAC_GFCA_e0 | CE_acetyl_esterase | 6 | CE1;CE16 | cellulose acetate anhydroglucose unit, DS=1.8 (GFCA; PLACEHOLDER DS (not measure |

**Mechanisms.**
- No AA9 gene appears in any hydrolysis GPR. AA9 exists only as `LPMO_CDH_e0`, which consumes O2 and cellobiose as reductant (`aa9_mode='oxidative'`).
- Deacetylation keeps DS as a parameter: SACA 2.45 and GFCA 1.8 are **PLACEHOLDERS**.

### 2.6 Scenarios, including SACA vs GFCA

**Phchr4_2 s9 scenarios (MaltExtract_aerobic; DS and substrate supply 10 are PLACEHOLDERS)**
| medium | objective | acetate uptake | condition | value | EX_acetate | EX_O2 | CADEAC GFCA/SACA |
|---|---|---|---|---|---|---|---|
| simulation | bio1 | True | blank | 0.612993 | 0.0415 | -8.1521 | 0/0 |
| simulation | bio1 | True | cellulose | 0.612993 | 0.0415 | -8.1521 | 0/0 |
| simulation | bio1 | True | GFCA | 0.612993 | 0.0415 | -8.1521 | 0/0 |
| simulation | bio1 | True | SACA | 0.612993 | 0.0415 | -8.1521 | 0/0 |
| simulation | bio1 | False | blank | 0.612993 | 0 | -8.1456 | 0/0 |
| simulation | bio1 | False | cellulose | 0.612993 | 0 | -8.1456 | 0/0 |
| simulation | bio1 | False | GFCA | 0.612993 | 0 | -8.1456 | 0/0 |
| simulation | bio1 | False | SACA | 0.612993 | 0 | -8.1456 | 0/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | True | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | True | cellulose | 506.937933 | 0 | -100 | 0/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | True | GFCA | 506.937933 | 18 | -100 | 10/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | True | SACA | 506.937933 | 24.5 | -100 | 0/10 |
| simulation | ATP_nongrowth(rxn00062_c0) | False | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | False | cellulose | 506.937933 | 0 | -100 | 0/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | False | GFCA | 506.937933 | 18 | -100 | 10/0 |
| simulation | ATP_nongrowth(rxn00062_c0) | False | SACA | 506.937933 | 24.5 | -100 | 0/10 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | True | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | True | cellulose | 612.723745 | 0 | -122.9011 | 0/0 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | True | GFCA | 756.723745 | 0 | -158.9011 | 10/0 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | True | SACA | 808.723745 | 0 | -171.9011 | 0/10 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | False | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | False | cellulose | 612.723745 | 0 | -122.9011 | 0/0 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | False | GFCA | 612.723745 | 18 | -122.9011 | 10/0 |
| simulation | ATP_nongrowth_gas_exchange_not_limiting | False | SACA | 612.723745 | 24.5 | -122.9011 | 0/10 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | True | blank | 0.711416 | 0.0229 | -9.4039 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | True | cellulose | 0.711416 | 0.0229 | -9.4039 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | True | GFCA | 0.711416 | 0.0229 | -9.4039 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | True | SACA | 0.711416 | 0.0229 | -9.4039 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | False | blank | 0.711416 | 0 | -9.4014 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | False | cellulose | 0.711416 | 0 | -9.4014 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | False | GFCA | 0.711416 | 0 | -9.4014 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | bio1 | False | SACA | 0.711416 | 0 | -9.4014 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | True | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | True | cellulose | 506.937933 | 0 | -100 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | True | GFCA | 506.937933 | 18 | -100 | 10/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | True | SACA | 506.937933 | 24.5 | -100 | 0/10 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | False | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | False | cellulose | 506.937933 | 0 | -100 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | False | GFCA | 506.937933 | 18 | -100 | 10/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth(rxn00062_c0) | False | SACA | 506.937933 | 24.5 | -100 | 0/10 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | True | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | True | cellulose | 612.723745 | 0 | -122.9011 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | True | GFCA | 756.723745 | 0 | -158.9011 | 10/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | True | SACA | 808.723745 | 0 | -171.9011 | 0/10 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | False | blank | 312.723745 | 0 | -62.9011 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | False | cellulose | 612.723745 | 0 | -122.9011 | 0/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | False | GFCA | 612.723745 | 18 | -122.9011 | 10/0 |
| SENSITIVITY:vitamins_at_gapfill_level | ATP_nongrowth_gas_exchange_not_limiting | False | SACA | 612.723745 | 24.5 | -122.9011 | 0/10 |

**SACA vs GFCA, stoichiometrically.**
- **Growth does not separate the conditions.** Growth is 0.612993 in blank, cellulose, GFCA and SACA, because it is limited by L-Trp/niacin import (section 2.8), not by carbon or energy.
- **Maximum non-growth ATP with gas not limiting separates them only through acetate.**
  - With acetate uptake: blank 312.72, cellulose 612.72, GFCA 756.72, SACA 808.72.
  - Without acetate use: all three substrates give 612.72.
- **The gap is exactly the placeholder DS.** SACA − GFCA = 52 = 10 units × (2.45 − 1.8) acetyl per unit × 8 ATP per acetate. It is therefore a direct function of the placeholder DS.
- **Accessibility is not modelled here.** DS-dependent enzymatic accessibility, which would make highly substituted SACA behave like the blank, is a kinetic effect. It belongs in dFBA with the collaborator's DS values.

### 2.7 Expression (E1): E-Flux with a shared normaliser, GIMME, pFBA/FVA agreement

Expression is the reconstructed matrix over all genes. Every model gene with a DESeq2 value is scored; of the 818 exported genes, only gene_4502 has none.

**Phchr4_2 E1: shared-normaliser E-Flux, pFBA agreement**
| medium | vmax | condition | growth | spearman all | spearman active | on/off concordance | frac high active | frac low inactive | DE direction agree (of changed) |
|---|---|---|---|---|---|---|---|---|---|
| simulation | 100 | blank | 0.00789 | 0.047 | 0.217 | 0.553 | 0.209 | 0.816 |  |
| simulation | 100 | cellulose | 0.00989 | 0.149 | 0.232 | 0.515 | 0.26 | 0.827 | 0.893 |
| simulation | 100 | GFCA | 0.01166 | 0.138 | 0.23 | 0.496 | 0.243 | 0.834 | 0.802 |
| simulation | 100 | SACA | 0.00847 | 0.046 | 0.251 | 0.556 | 0.234 | 0.832 | 0 |
| simulation | 1000 | blank | 0.07884 | 0.051 | 0.199 | 0.553 | 0.219 | 0.808 |  |
| simulation | 1000 | cellulose | 0.06955 | 0.138 | 0.207 | 0.507 | 0.238 | 0.838 | 0.385 |
| simulation | 1000 | GFCA | 0.07919 | 0.152 | 0.268 | 0.498 | 0.242 | 0.841 | 0.793 |
| simulation | 1000 | SACA | 0.08297 | 0.056 | 0.274 | 0.559 | 0.244 | 0.829 | 0.667 |
| simulation | 10000 | blank | 0.61299 | 0.05 | 0.232 | 0.548 | 0.218 | 0.8 |  |
| simulation | 10000 | cellulose | 0.46971 | 0.154 | 0.247 | 0.515 | 0.256 | 0.834 | 0.265 |
| simulation | 10000 | GFCA | 0.59485 | 0.168 | 0.316 | 0.505 | 0.256 | 0.835 | 0.314 |
| simulation | 10000 | SACA | 0.61299 | 0.039 | 0.255 | 0.549 | 0.238 | 0.816 |  |
| SENSITIVITY:vitamins_at_gapfill_level | 100 | blank | 0.00791 | 0.048 | 0.2 | 0.558 | 0.202 | 0.829 |  |
| SENSITIVITY:vitamins_at_gapfill_level | 100 | cellulose | 0.0099 | 0.144 | 0.232 | 0.512 | 0.242 | 0.843 | 0.881 |
| SENSITIVITY:vitamins_at_gapfill_level | 100 | GFCA | 0.01168 | 0.144 | 0.226 | 0.498 | 0.234 | 0.85 | 0.795 |
| SENSITIVITY:vitamins_at_gapfill_level | 100 | SACA | 0.00849 | 0.049 | 0.261 | 0.558 | 0.223 | 0.846 | 0 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | blank | 0.0791 | 0.054 | 0.223 | 0.554 | 0.196 | 0.828 |  |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | cellulose | 0.06966 | 0.146 | 0.211 | 0.509 | 0.228 | 0.855 | 0.359 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | GFCA | 0.07931 | 0.155 | 0.278 | 0.498 | 0.228 | 0.859 | 0.828 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | SACA | 0.08312 | 0.058 | 0.281 | 0.56 | 0.233 | 0.84 | 0.667 |
| SENSITIVITY:vitamins_at_gapfill_level | 10000 | blank | 0.71142 | 0.045 | 0.233 | 0.547 | 0.198 | 0.813 |  |
| SENSITIVITY:vitamins_at_gapfill_level | 10000 | cellulose | 0.47045 | 0.156 | 0.227 | 0.516 | 0.243 | 0.851 | 0.255 |
| SENSITIVITY:vitamins_at_gapfill_level | 10000 | GFCA | 0.59578 | 0.165 | 0.301 | 0.504 | 0.244 | 0.85 | 0.282 |
| SENSITIVITY:vitamins_at_gapfill_level | 10000 | SACA | 0.70717 | 0.072 | 0.306 | 0.564 | 0.256 | 0.828 | 1 |

**Phchr4_2 E1: E-Flux FVA agreement (s9_eflux_shared_fva_agreement.tsv)**
| medium | vmax | condition | growth | required / variable / blocked | spearman score vs max abs flux | spearman vs min abs flux | frac high-score blocked | frac low-score required | on/off concordance |
|---|---|---|---|---|---|---|---|---|---|
| simulation | 1000 | blank | 0.07884 | 181 / 237 / 886 | 0.092 | 0.033 | 0.653 | 0.131 | 0.563 |
| simulation | 1000 | cellulose | 0.06955 | 207 / 190 / 907 | 0.168 | 0.108 | 0.65 | 0.13 | 0.513 |
| simulation | 1000 | GFCA | 0.07919 | 209 / 189 / 906 | 0.154 | 0.098 | 0.656 | 0.138 | 0.492 |
| simulation | 1000 | SACA | 0.08297 | 226 / 174 / 904 | 0.064 | 0.038 | 0.656 | 0.144 | 0.561 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | blank | 0.0791 | 165 / 233 / 906 | 0.107 | 0.036 | 0.665 | 0.119 | 0.567 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | cellulose | 0.06966 | 189 / 190 / 925 | 0.147 | 0.116 | 0.662 | 0.113 | 0.513 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | GFCA | 0.07931 | 191 / 189 / 924 | 0.147 | 0.108 | 0.668 | 0.12 | 0.493 |
| SENSITIVITY:vitamins_at_gapfill_level | 1000 | SACA | 0.08312 | 211 / 174 / 919 | 0.067 | 0.042 | 0.666 | 0.131 | 0.564 |

**Phchr4_2 E1: GIMME (shared p50 threshold, 90 % of max growth)**
| condition | inconsistency score | n penalised | n penalised active | n active | growth |
|---|---|---|---|---|---|
| blank | 16.44606 | 739 | 121 | 335 | 0.55169 |
| SACA | 13.11431 | 702 | 102 | 336 | 0.55169 |
| GFCA | 2.75827 | 559 | 68 | 333 | 0.55169 |
| cellulose | 1.55581 | 585 | 69 | 335 | 0.55169 |

**What the expression results show.**
- **GIMME agrees with the transcriptome.** Inconsistency scores: SACA 13.11 against blank 16.45, and GFCA 2.76 against cellulose 1.56. So SACA ≈ blank and GFCA ≈ cellulose, the same pattern as the DESeq2 contrasts.
- **E-Flux at vmax 10,000** gives blank 0.613, SACA 0.613, GFCA 0.595 and cellulose 0.470.
- **Agreement between flux and expression is weak.** Spearman(score, |flux|) over all scored reactions is 0.04–0.17 in pFBA.
- **FVA at vmax 1,000** gives the same picture: Spearman 0.06–0.17 against the maximum |flux|, and about 65 % of high-score reactions are blocked in every condition.
- **Both methods are partly circular.** Expression constrains the flux they are then compared with, so this is pattern agreement, not validation.

### 2.8 Acceptance audits (s8)

**Phchr4_2 s8 acceptance audits (s8_0_audit_summary.json)**
- `C_residual_gapfill_medium`: 0.0385
- `C_residual_simulation_medium`: 0.0241
- `atp_from_nothing_compartments`: ["c0", "e0", "g0", "m0", "n0", "r0", "v0", "x0", "z0"]
- `atp_from_nothing_fail`: []
- `db_direction_violations`: ["rxn09417_m0"]
- `growth_gapfill_medium`: 0.7114157060406746
- `growth_simulation_medium`: 0.6129933059932302
- `growth_without_carbon`: 0.0
- `joint_screens`: {"aerobic": {"atp_excess": 0.0, "carbon_excess": -0.0}, "anaerobic": {"atp_excess": 0.0, "carbon_excess": 0.0}}
- `n_o2_h2o2_tests`: 30
- `n_redox_tests`: 96
- `o2_h2o2_fail`: []
- `o2_open_simulation_medium`: [{"pass": true, "test": "structural_open_oxidant_forming_directions", "value": 0}, {"pass": true, "test": "max_net_O2_secretion[MaltExtract_aerobic,O2 uptake open,catalase_SOD_open]", "value": 0.0}, {"pass": true, "test": "max_net_O2_secretion[MaltExtract_aerobic,O2 uptake open,catalase_SOD_blocked]", "value": 0.0}, {"pass": true, "test": "max_O2_demand[MaltExtract_aerobic,O2 closed]:cpd00007_b0",
- `po_NADH_m0_final`: 3.0
- `po_e_used`: 1.5
- `redox_creation_fail`: []
- `scan_flag_gt5.5_within_ceiling`: []
- `scan_negative_C_balance`: []
- `scan_rows`: 972
- `scan_violations`: []

## 3. Caecom1 (C. churrovis)

### 3.1 Stage table (un-fitted)

**Caecom1 stage table (un-fitted)**
| stage | rxns | glc anaer ATP | glc O2 offered | no C anaer | no C aer | acetate anaer | ATP from nothing | GTP from nothing | PPi from nothing | redox fail | O2 (O2 closed) | H2O2 (O2 closed) | DB viol. | glc ATP PFOR+PFL off | genes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| s0_trackA_full_draft(all reversible) | 1521 | 1000.0 (unbounded(capped)) | 1000.0 (unbounded(capped)) | 1000.0 (unbounded(capped)) | 1000.0 (unbounded(capped)) | 0.0 (unbounded(capped)) | 1000.0 | 1000.0 | 1000.0 | 6 failures | 1000.0 | 1000.0 | 137 | 1000.0 | 387 |
| s1_directions+DB+oxidant+audits | 1521 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 1000.0 | 1000.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 387 |
| s2_respiration_blocked | 1521 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 387 |
| s3_hydrogenosome_module | 1552 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 458 |
| s4_vitamin_gene_additions | 1582 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 474 |
| s5_cazyme_layer | 1599 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| s6_biomass_variants(pre-gapfill) | 1606 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1673 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1673 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1670 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1673 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1692 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1692 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1690 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |
| 1 failures | 1691 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |  | 0.0 | 0.0 | 0 | 0.0 | 552 |

**C1, the O2 artefact.**
- **s0, the draft as built:** O2 and H2O2 production with O2 closed is 1000. Glucose ATP and no-carbon ATP are unbounded.
- **s1:** global ModelSEED-DB direction enforcement, with a documented whitelist, takes O2/H2O2 production to 0. The whitelist covers rxn00781 GAPDH, rxn00288 SDH/FRD, rxn00616 G3PDH, rxn01225 guanine deaminase and rxn34008 sulfite reductase. Enforcement is H2O-tolerant and runs on every reaction, not only gapfilled ones; it is logged in `CCF_s1_db_direction_enforcement.tsv`, 43 rows. The oxidant rule sets the direction of 12 more reactions (`CCF_s1_oxidant_rule.tsv`).
- **Every later stage** keeps every audit at 0.

### 3.2 C2 biomass variants: sterol x heme

**Caecom1 C2 biomass variants: growth (h-1) per stage row**
| stage | bio1_nosterol_noheme @sim | bio1_nosterol_noheme @gapfill | bio1_nosterol_hemin @sim | bio1_nosterol_hemin @gapfill | bio1_ergosterol_noheme @sim | bio1_ergosterol_noheme @gapfill | bio1_ergosterol_hemin @sim | bio1_ergosterol_hemin @gapfill |
|---|---|---|---|---|---|---|---|---|
| s6_biomass_variants(pre-gapfill) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| s7_gapfill_vitamin_open_bio1_nosterol_noheme | 0.000142655 | 0.471746124 |  |  |  |  |  |  |
| s7_gapfill_vitamin_open_bio1_nosterol_hemin |  |  | 0.000142655 | 0.471718367 |  |  |  |  |
| s7_gapfill_vitamin_open_bio1_ergosterol_noheme |  |  |  |  | 0.000142655 | 0.468601444 |  |  |
| s7_gapfill_vitamin_open_bio1_ergosterol_hemin |  |  |  |  |  |  | 0.000142655 | 0.47133012 |
| s8_gapfill_simulation_medium_bio1_nosterol_noheme | 0.454548801 | 0.471746124 |  |  |  |  |  |  |
| s8_gapfill_simulation_medium_bio1_nosterol_hemin |  |  | 0.454548801 | 0.471718367 |  |  |  |  |
| s8_gapfill_simulation_medium_bio1_ergosterol_noheme |  |  |  |  | 0.454548801 | 0.468601444 |  |  |
| s8_gapfill_simulation_medium_bio1_ergosterol_hemin |  |  |  |  |  |  | 0.454548801 | 0.47133012 |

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

**Caecom1 C3 hydrogenosome module GPRs (CCF_s3_module_gprs.tsv)**
| reaction | action | GPR after | bounds | n genes |
|---|---|---|---|---|
| rxn00147_c0 | gpr_set | gene_8444 or gene_8804 or gene_12803 or gene_14758 or gene_15484 | (0.0, 1000.0) | 5 |
| rxn00147_m0 | gpr_set | gene_8444 or gene_8804 or gene_12803 or gene_14758 or gene_15484 | (0.0, 1000.0) | 5 |
| rxn00157_c0 | gpr_set | (gene_50 or gene_85 or gene_935 or gene_2851 or gene_2852 or gene_2853 or gene_2854 or gene_2855 or gene_3984 or gene_3985 or gene_3986 or g | (-1000, 0) | 42 |
| rxn00157_m0 | gpr_set | (gene_50 or gene_85 or gene_935 or gene_2851 or gene_2852 or gene_2853 or gene_2854 or gene_2855 or gene_3984 or gene_3985 or gene_3986 or g | (-1000, 0) | 42 |
| rxn00159_m0 | gpr_set | gene_5291 or gene_6307 or gene_12257 | (0, 1000) | 3 |
| rxn00161_m0 | gpr_set | gene_5291 or gene_6307 or gene_12257 | (0, 1000) | 3 |
| rxn00171_c0 | gpr_set | gene_1740 or gene_27389 | (-1000, 1000) | 2 |
| rxn00248_c0 | gpr_set | gene_8579 or gene_9746 or gene_11949 | (-1000, 1000) | 3 |
| rxn00248_m0 | gpr_set | gene_8579 or gene_9746 or gene_11949 | (-1000.0, 1000.0) | 3 |
| rxn00284_m0 | gpr_set | gene_7807 or ((gene_6751 or gene_9175) and gene_2680) | (-1000, 0) | 4 |
| rxn00285_m0 | gpr_set | (gene_3139 or gene_6874) and gene_5864 | (-1000, 1000) | 3 |
| rxn00305_c0 | gpr_set | gene_561 or gene_1599 or gene_6820 or gene_11494 | (-1000, 1000) | 4 |
| rxn00500_c0 | gpr_set | gene_6893 | (-1000, 1000) | 1 |
| rxn00543_c0 | gpr_set | gene_1740 or gene_1779 or gene_2281 or gene_4066 or gene_5496 or gene_6565 or gene_6571 or gene_6574 or gene_7627 or gene_8396 or gene_8397  | (-1000, 1000) | 15 |
| rxn05759_m0 | gpr_set | gene_12921 | (0, 1000) | 1 |
| rxn05938_m0 | gpr_set | gene_10504 | (-1000, 0) | 1 |
| rxn16350_m0 | gpr_set | gene_12921 and gene_15205 and gene_7306 | (-1000, 0) | 3 |
| rxn25164_m0 | gpr_set | gene_6719 | (-1000, 1000) | 1 |
| rxn30674_c0 | gpr_set | gene_1426 | (-1000.0, 1000.0) | 1 |
| rxn30674_m0 | gpr_set | gene_1426 | (-1000, 1000) | 1 |

**Caecom1 C3 respiration copies propagated from templates (CCF_s2_etc_kofam_evidence.tsv)**
| reaction | tags | blocked | GPR genes | with ETC KO | GPR |
|---|---|---|---|---|---|
| ATPSYN__DASH__45__DASH__RXN__DASH__45__DASH__ | H+-ATPase/ATP_synthase;H+_translocating | True | 2 | none | gene_2208 or gene_414 |
| DYS1_m0 | other_Q_reductase | True | 1 | none | gene_4399 |
| D__DASH__DASH__DASH__LACDcm_c0 |  | True | 1 | none | gene_5678 |
| NCP1_m0 |  | True | 1 | none | gene_7383 |
| RATPSYN45RXN45L2R91CCO45VAC45_h98e4f621_c0 | H+-ATPase/ATP_synthase;H+_translocating | False | 4 | none | gene_16097 or gene_12762 or gene_3296 or gene_11756 |
| RATPSYN45RXN45R2L91CCO45EXTRACE_h9648350e_c0 | H+-ATPase/ATP_synthase;H+_translocating | False | 4 | none | gene_16097 or gene_12762 or gene_3296 or gene_11756 |
| RNADH45DEHYDROG45A45RXN45NADH4_h3d9f43a0_m0 | H+_translocating;NAD(P)H:Q_oxidoreductase | True | 1 | CI_nuclear[gene_7306:K03943] | gene_7306 |
| bio1 | NTP_kinase/ligase;other_Q_reductase;phospho-hydrolase | False | 0 | none |  |
| nadh__DASH__q__DASH__cyto_m0 | H+_translocating;NAD(P)H:Q_oxidoreductase | True | 1 | none | gene_1346 |
| nadh__DASH__q__DASH__mito_m0 | H+_translocating;NAD(P)H:Q_oxidoreductase | True | 1 | none | gene_1346 |
| r0117_m0 | H+_translocating;NAD(P)H:Q_oxidoreductase | True | 1 | none | gene_15205 |
| r0119_m0 | H+_translocating;NAD(P)H:Q_oxidoreductase | True | 1 | none | gene_15205 |
| r0120_m0 | NAD(P)H:Q_oxidoreductase | True | 1 | none | gene_15205 |
| r0122_m0 | H+-ATPase/ATP_synthase;H+_translocating | True | 1 | none | gene_2984 |
| r0128_m0 | H+-ATPase/ATP_synthase;H+_translocating | True | 1 | none | gene_2208 |
| r1010_c0 | other_Q_reductase | True | 1 | none | gene_4399 |
| r__DASH__0246_m0 | H+-ATPase/ATP_synthase;H+_translocating | True | 1 | none | gene_414 |
| r__DASH__1002_m0 | other_Q_reductase | True | 1 | none | gene_6751 |
| rxn00146_m0 |  | True | 1 | none | gene_5678 |
| rxn06109_m0 | other_Q_reductase | True | 1 | none | gene_3204 |
| rxn13083_m0 | other_Q_reductase | True | 1 | none | gene_2680 |
| rxn33889_m0 | NAD(P)H:Q_oxidoreductase | True | 1 | none | gene_15205 |
| rxn38995_m0 | other_Q_reductase | True | 1 | none | gene_6751 |

**Caecom1 anaerobic glucose ATP yield sensitivities**
| variant | case | ATP/glc | C balance |
|---|---|---|---|
| nosterol_noheme | as built | 4.0 | 0.0 |
| nosterol_noheme | bifurcating hydrogenase rxn16350_m0 off | 3.0 | 0.0 |
| nosterol_noheme | all hydrogenases off | 3.0 | 0.0 |
| nosterol_noheme | PFOR off (PFL only) | 3.0 | 0.0 |
| nosterol_noheme | Fd convention: PFOR Fd coefficients halved (2-e- Fd on PFOR only) | 3.333333 | 0.0 |
| nosterol_noheme | Fd convention: all Fd coefficients halved (consistent 2-e- Fd) | 4.0 | 0.0 |

(all 4 variants: Fd convention: PFOR Fd coefficients halved (2-e- Fd on PFOR only)=3.333333; Fd convention: all Fd coefficients halved (consistent 2-e- Fd)=4.0; PFOR off (PFL only)=3.0; all hydrogenases off=3.0; as built=4.0; bifurcating hydrogenase rxn16350_m0 off=3.0)

### 3.4 V1 vitamins

**Caecom1 V1 vitamin cases per variant**
| vitamin | nosterol_noheme | nosterol_hemin | ergosterol_noheme | ergosterol_hemin |
|---|---|---|---|---|
| folate | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) |
| thiamine | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) |
| riboflavin | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) |
| pantothenate_CoA | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s7+s8) |
| pyridoxal | genes (draft route) | genes (draft route) | genes (draft route) | genes (draft route) |
| biotin | uptake only | uptake only | uptake only | uptake only |
| nicotinate_NAD | genes + added reactions (s4) | genes + added reactions (s4) | genes + added reactions (s4) | genes + added reactions (s4) |

CCF_s4_vitamin_gene_additions.tsv: 132 rows; status [('missing_no_gene(gapfill_candidate)', 63), ('present_in_draft', 30), ('ADDED_gene_supported', 30), ('no_template_reaction_for_ec', 4), ('missing_with_gene_NOT_added(NAD variant of an NADPH-specific enzyme)', 3), ('missing_with_gene_NOT_added(O2/H2O2-dependent)', 2)]

KOs of the ADDED_gene_supported rows, per vitamin:

- biotin (1): K01012
- folate (16): K00287, K01495, K09007, K11754, K13938, K13998, K18589, K18590, K18591, K19643, K19644, K19645, K20457, K22099, K22391, K24102
- nicotinate_NAD (5): K00278, K00969, K01950, K03517, K06210
- pantothenate_CoA (5): K00606, K00859, K01598, K02318, K13038
- polyamine_spermidine(bio1 precursor) (7): K00772, K00789, K00797, K05810, K08963, K08966, K24034
- pyridoxal (1): K00868
- riboflavin (9): K00794, K01497, K14652, K20860, K20861, K20862, K21063, K21064, K22912
- thiamine (8): K00788, K00877, K00878, K00941, K14153, K14154, K21219, K21220

**Vitamins with no Caecom1 gene** are candidate auxotrophies for the collaborator to test:
- folate (pabB / pabC);
- riboflavin (RibB / RibD deaminase / RibE);
- pantothenate (bacterial panD);
- the thiamine pyrimidine and thiazole syntheses (no THI4 / THI5 / ThiC).

The case label ignores gene-less steps for which Caecom1 does have rank-1 KOfam genes (open issue O5).

### 3.5 Gapfill lists with evidence classes

**Caecom1 s7/s8 gapfill (341 rows over 4 variants)**
| variant | stage | domain_EC_match | enzymatic_no_gene_evidence | exchange | template_pseudo_token | transporter_no_gene | total |
|---|---|---|---|---|---|---|---|
| bio1_ergosterol_hemin | s7 | 3 | 36 | 3 | 3 | 22 | 67 |
| bio1_ergosterol_hemin | s8 | 2 | 15 | 0 | 0 | 1 | 18 |
| bio1_ergosterol_noheme | s7 | 3 | 32 | 3 | 3 | 23 | 64 |
| bio1_ergosterol_noheme | s8 | 2 | 17 | 0 | 0 | 1 | 20 |
| bio1_nosterol_hemin | s7 | 3 | 35 | 3 | 3 | 23 | 67 |
| bio1_nosterol_hemin | s8 | 2 | 16 | 0 | 0 | 1 | 19 |
| bio1_nosterol_noheme | s7 | 3 | 35 | 3 | 3 | 23 | 67 |
| bio1_nosterol_noheme | s8 | 2 | 16 | 0 | 0 | 1 | 19 |

Reactions added (one row per reaction and stage; 'variants' = in how many of the 4):

| stage | reaction | dir | evidence | EC | variants | name |
|---|---|---|---|---|---|---|
| s7 | EX_cpd00030_e0 | < | exchange (medium compound with no e0 exchange in the draft) | - | 4 | Exchange for Mn2+ [e0] |
| s7 | EX_cpd00034_e0 | < | exchange (medium compound with no e0 exchange in the draft) | - | 4 | Exchange for Zn2+ [e0] |
| s7 | EX_cpd00149_e0 | < | exchange (medium compound with no e0 exchange in the draft) | - | 4 | Exchange for Co2+ [e0] |
| s7 | rxn00015_c0 | > | enzymatic_no_gene_evidence | 2.5.1.44 | 4 | putrescine:putrescine 4-aminobutyltransferase (amm |
| s7 | rxn00029_c0 | > | enzymatic_no_gene_evidence | 4.2.1.24 | 4 | 5-aminolevulinate hydro-lyase (adding 5-aminolevul |
| s7 | rxn00060_c0 | > | enzymatic_no_gene_evidence | 2.5.1.61;4.3.1.8 | 4 | porphobilinogen:(4-[2-carboxyethyl]-3-[carboxymeth |
| s7 | rxn00137_c0 | > | enzymatic_no_gene_evidence | 3.1.3.7 | 4 | Adenosine 3',5'-bisphosphate 3'-phosphohydrolase |
| s7 | rxn00256_c0 | < | enzymatic_no_gene_evidence | 2.3.3.1;2.3.3.16;2.3.3.3;4.1.3.7 | 4 | acetyl-CoA:oxaloacetate C-acetyltransferase (thioe |
| s7 | rxn00306_c0 | > | enzymatic_no_gene_evidence | 6.2.1.4 | ergosterol_hemin,ergosterol_noheme,nosterol_hemin | Succinate:CoA ligase (GDP-forming) |
| s7 | rxn00339_c0 | > | enzymatic_no_gene_evidence | 6.3.1.4 | 4 | L-Aspartate:ammonia ligase (ADP-forming) |
| s7 | rxn00346_c0 | > | enzymatic_no_gene_evidence | 4.1.1.11;4.1.1.15 | ergosterol_hemin | L-aspartate 1-carboxy-lyase (beta-alanine-forming) |
| s7 | rxn00467_c0 | < | enzymatic_no_gene_evidence | 2.6.1.13 | 4 | L-Ornithine:2-oxo-acid aminotransferase |
| s7 | rxn00520_c0 | > | enzymatic_no_gene_evidence | 6.2.1.4 | nosterol_noheme | Succinate:CoA ligase (IDP-forming) |
| s7 | rxn00527_c0 | < | enzymatic_no_gene_evidence | 2.6.1.1;2.6.1.5;2.6.1.57;2.6.1.9 | 4 | L-tyrosine:2-oxoglutarate aminotransferase |
| s7 | rxn00599_c0 | > | enzymatic_no_gene_evidence | 2.3.1.37 | 4 | succinyl-CoA:glycine C-succinyltransferase (decarb |
| s7 | rxn00605_c0 | > | domain_EC_match (a Caecom1 gene carries a domain whose descr | 2.4.1.15 | 4 | UDP-glucose:D-glucose-6-phosphate 1-alpha-D-glucos |
| s7 | rxn00800_c0 | > | enzymatic_no_gene_evidence | 4.3.2.2 | 4 | N6-(1,2-dicarboxyethyl)AMP AMP-lyase (fumarate-for |
| s7 | rxn00898_c0 | > | enzymatic_no_gene_evidence | 4.2.1.9 | ergosterol_hemin,nosterol_hemin,nosterol_noheme | 2,3-Dihydroxy-3-methylbutanoate hydro-lyase |
| s7 | rxn00903_c0 | < | enzymatic_no_gene_evidence | 2.6.1.42;2.6.1.6 | ergosterol_hemin | L-Valine:2-oxoglutarate aminotransferase |
| s7 | rxn00904_c0 | < | enzymatic_no_gene_evidence | 2.6.1.66 | nosterol_hemin,nosterol_noheme | L-Valine:pyruvate aminotransferase |
| s7 | rxn00910_c0 | < | domain_EC_match (a Caecom1 gene carries a domain whose descr | 1.5.1.20 | ergosterol_hemin,nosterol_noheme | 5-methyltetrahydrofolate:NADP+ oxidoreductase |
| s7 | rxn00973_c0 | > | enzymatic_no_gene_evidence | 4.2.1.3 | ergosterol_hemin,nosterol_hemin,nosterol_noheme | citrate hydroxymutase |
| s7 | rxn00974_c0 | > | enzymatic_no_gene_evidence | 4.2.1.3;4.2.1.4 | ergosterol_noheme | citrate hydro-lyase (cis-aconitate-forming) |
| s7 | rxn01000_c0 | > | domain_EC_match (a Caecom1 gene carries a domain whose descr | 4.2.1.51;4.2.1.91 | 4 | prephenate hydro-lyase (decarboxylating; phenylpyr |
| s7 | rxn01361_c0 | > | enzymatic_no_gene_evidence | 1.3.1.14;1.3.3.2 | 4 | (S)-dihydroorotate:NAD+ oxidoreductase |
| s7 | rxn01388_c0 | < | enzymatic_no_gene_evidence | 4.2.1.3 | ergosterol_noheme | isocitrate hydro-lyase (cis-aconitate-forming) |
| s7 | rxn01405_c0 | < | enzymatic_no_gene_evidence | 2.5.1.44;2.5.1.45 | 4 | Spermidine:putrescine 4-aminobutyltransferase (pro |
| s7 | rxn01575_c0 | < | enzymatic_no_gene_evidence | 2.6.1.42 | 4 | L-Isoleucine:2-oxoglutarate aminotransferase |
| s7 | rxn02185_c0 | < | enzymatic_no_gene_evidence | 2.2.1.6 | ergosterol_hemin,nosterol_hemin,nosterol_noheme | 2-Acetolactate pyruvate-lyase (carboxylating) |
| s7 | rxn02186_c0 | > | enzymatic_no_gene_evidence | 1.1.1.86 | ergosterol_hemin,nosterol_hemin,nosterol_noheme | 2,3-Dihydroxy-3-methylbutanoate:NADP+ oxidoreducta |
| s7 | rxn02264_c0 | > | enzymatic_no_gene_evidence | 4.2.1.75 | 4 | Hydroxymethylbilane hydro-lyase(cyclizing) |
| s7 | rxn02287_c0 | > | enzymatic_no_gene_evidence | 2.1.1.107 | 4 | S-adenosyl-L-methionine:uroporphyrin-III C-methylt |
| s7 | rxn02895_c0 | > | enzymatic_no_gene_evidence | 6.3.4.13 | 4 | 5-Phospho-D-ribosylamine:glycine ligase (ADP-formi |
| s7 | rxn03136_c0 | > | enzymatic_no_gene_evidence | 4.3.2.2 | 4 | 1-(5'-Phosphoribosyl)-5-amino-4-(N-succinocarboxam |
| s7 | rxn03194_c0 | > | enzymatic_no_gene_evidence | 2.2.1.6 | 4 | (S)-2-Aceto-2-hydroxybutanoate pyruvate-lyase (car |
| s7 | rxn03435_c0 | < | enzymatic_no_gene_evidence | 1.1.1.86 | 4 | (R)-2,3-Dihydroxy-3-methylpentanoate:NADP+ oxidore |
| s7 | rxn03436_c0 | > | enzymatic_no_gene_evidence | 1.1.1.86;5.4.99.3 | 4 | (S)-2-Aceto-2-hydroxybutanoate:NADP+ oxidoreductas |
| s7 | rxn03437_c0 | > | enzymatic_no_gene_evidence | 4.2.1.9 | 4 | (R)-2,3-Dihydroxy-3-methylpentanoate hydro-lyase |
| s7 | rxn04786_c0 | > | enzymatic_no_gene_evidence | 2.6.1.-;2.6.1.76 | 4 | L-2,4-diaminobutyrate:2-oxoglutarate 4-aminotransf |
| s7 | rxn04954_c0 | < | domain_EC_match (a Caecom1 gene carries a domain whose descr | 1.5.1.20 | ergosterol_noheme,nosterol_hemin | 5-methyltetrahydrofolate:NAD+ oxidoreductase |
| s7 | rxn05145_c0 | > | transporter_no_gene | 3.6.3.27;3.A.1.7.-;7.3.2.1 | 4 | phosphate-transporting ATPase |
| s7 | rxn05150_c0 | > | transporter_no_gene | 3.A.1.15.-;7.2.2.s | 4 | zinc transport via ABC system |
| s7 | rxn05164_c0 | > | transporter_no_gene | 3.6.3.21 | 4 | ATP phosphohydrolase (polar-amino-acid-importing) |
| s7 | rxn05168_c0 | > | transporter_no_gene | 3.6.3.22 | ergosterol_noheme | nonpolar-amino-acid-transporting ATPase |
| s7 | rxn05219_c0 | > | transporter_no_gene | 3.6.3.22 | 4 | nonpolar-amino-acid-transporting ATPase |
| s7 | rxn05221_c0 | > | transporter_no_gene | null | ergosterol_noheme,nosterol_hemin,nosterol_noheme | Na+/Proline-L symporter |
| s7 | rxn05229_c0 | > | enzymatic_no_gene_evidence | null | 4 | NCAIR synthetase and NCAIR mutase |
| s7 | rxn05237_c0 | > | transporter_no_gene | 3.6.3.21 | 4 | ATP phosphohydrolase (polar-amino-acid-importing) |
| s7 | rxn05243_c0 | > | transporter_no_gene | null | 4 | TRANS-RXNBWI-115637.ce.maizeexp.LEU_LEU |
| s7 | rxn05244_c0 | > | transporter_no_gene | null | 4 | TRANS-RXNBWI-115637.ce.maizeexp.ILE_ILE |
| s7 | rxn05255_c0 | > | transporter_no_gene | null | 4 | folate transport via proton simport |
| s7 | rxn05292_c0 | > | transporter_no_gene | null | 4 | TRANS-RXNBWI-115528.ce |
| s7 | rxn05303_c0 | > | transporter_no_gene | null | ergosterol_hemin,nosterol_hemin,nosterol_noheme | TRANS-RXNBWI-115637.ce.maizeexp.ARG_ARG |
| s7 | rxn05514_c0 | < | transporter_no_gene | 2.A.19.-.- | 4 | calcium transport in/out via proton antiporter |
| s7 | rxn05555_c0 | > | transporter_no_gene | null | 4 | iron (II) transport via ABC system |
| s7 | rxn05596_c0 | < | transporter_no_gene | 2.A.37.-.- | nosterol_hemin | TRANS-RXNBWI-115525.ce.maizeexp.K+_K+ |
| s7 | rxn05616_c0 | < | transporter_no_gene | 1.A.35.-.- | 4 | TRANS-RXN-141.ce |
| s7 | rxn05618_c0 | > | transporter_no_gene | 2.A.55.-.- | 4 | manganese transport in via proton symport |
| s7 | rxn05638_c0 | > | transporter_no_gene | null | ergosterol_hemin | TRANS-RXNBWI-115637.ce.maizeexp.PRO_PRO |
| s7 | rxn05645_c0 | > | transporter_no_gene | null | 4 | riboflavin transport in via proton symport |
| s7 | rxn06023_c0 | > | enzymatic_no_gene_evidence | 2.7.8.-;2.7.8.7 | 4 | CoA:apo-[acyl-carrier-protein] pantetheinephosphot |
| s7 | rxn07465_c0 | > | enzymatic_no_gene_evidence | 4.1.1.86 | 4 | L-2,4-diaminobutanoate carboxy-lyase |
| s7 | rxn09399_c0 | > | enzymatic_no_gene_evidence | 2.4.1.18 | 4 | 1,4-alpha-glucan branching enzyme |
| s7 | rxn09657_c0 | > | transporter_no_gene | null | 4 | Thiamine transporter |
| s7 | rxn09674_c0 | > | transporter_no_gene | null | 4 | TRANS-RXN-58.cp |
| s7 | rxn10003_c0 | > | enzymatic_no_gene_evidence | null | 4 | phosphopantothenate-cysteine ligase |
| s7 | rxn10180_c0 | > | transporter_no_gene | null | ergosterol_noheme,nosterol_hemin,nosterol_noheme | TRANS-RXN-117.cp |
| s7 | rxn10473_c0 | < | transporter_no_gene | null | 4 | chloride (Cl-1) transport via diffusion (extracell |
| s7 | rxn10474_c0 | < | transporter_no_gene | null | 4 | cobalt (Co+2) transport via diffusion (extracellul |
| s7 | rxn10481_c0 | > | transporter_no_gene | null | 4 | Copper transport via ABC system |
| s7 | rxn10621_c0 | > | enzymatic_no_gene_evidence | null | 4 | sirohydrochlorin dehydrogenase (NAD) |
| s7 | rxn10623_c0 | > | enzymatic_no_gene_evidence | null | 4 | sirohydrochlorin ferrochetalase |
| s7 | rxn10868_c0 | < | transporter_no_gene | null | ergosterol_hemin,ergosterol_noheme,nosterol_noheme | ammonium transport out via K+ antiport |
| s7 | rxn13782_c0 | > | template_pseudo_token (protein token) | null | 4 | Protein biosynthesis |
| s7 | rxn13783_c0 | > | template_pseudo_token (DNA token) | null | 4 | DNA replication |
| s7 | rxn13784_c0 | > | template_pseudo_token (RNA token) | null | 4 | RNA transcription |
| s8 | rxf00076_c0 | > | enzymatic_no_gene_evidence | - | 4 | rxf00076_c |
| s8 | rxf00235_c0 | > | enzymatic_no_gene_evidence | - | 4 | rxf00235_c |
| s8 | rxf11419_c0 | < | transporter_no_gene | - | 4 | rxf11419_c |
| s8 | rxn00048_c0 | > | enzymatic_no_gene_evidence | 2.5.1.9 | 4 | 6,7-Dimethyl-8-(1-D-ribityl)lumazine:6,7-dimethyl- |
| s8 | rxn00196_c0 | > | domain_EC_match (a Caecom1 gene carries a domain whose descr | 1.2.1.26;1.2.1.3 | 4 | 2,5-dioxopentanoate:NADP+ 5-oxidoreductase |
| s8 | rxn00346_c0 | > | enzymatic_no_gene_evidence | 4.1.1.11;4.1.1.15 | ergosterol_noheme,nosterol_hemin,nosterol_noheme | L-aspartate 1-carboxy-lyase (beta-alanine-forming) |
| s8 | rxn00438_c0 | > | enzymatic_no_gene_evidence | 2.7.4.16 | 4 | ATP:thiamin-phosphate phosphotransferase |
| s8 | rxn00508_c0 | > | enzymatic_no_gene_evidence | 1.2.1.16;1.2.1.24 | ergosterol_hemin,ergosterol_noheme,nosterol_noheme | Succinate-semialdehyde:NAD+ oxidoreductase |
| s8 | rxn00509_c0 | > | enzymatic_no_gene_evidence | 1.2.1.16;1.2.1.79 | nosterol_hemin | Succinate-semialdehyde:NADP+ oxidoreductase |
| s8 | rxn00903_c0 | > | enzymatic_no_gene_evidence | 2.6.1.42;2.6.1.6 | ergosterol_noheme | L-Valine:2-oxoglutarate aminotransferase |
| s8 | rxn01204_c0 | > | enzymatic_no_gene_evidence | 2.6.1.19 | 4 | 4-aminobutanoate:2-oxoglutarate aminotransferase |
| s8 | rxn01257_c0 | > | enzymatic_no_gene_evidence | 2.6.1.85 | 4 | chorismate:L-glutamine aminotransferase |
| s8 | rxn01307_c0 | < | enzymatic_no_gene_evidence | 4.1.2.18;4.1.2.28 | 4 | 2-dehydro-3-deoxy-L-pentonate glycolaldehyde-lyase |
| s8 | rxn01633_c0 | > | enzymatic_no_gene_evidence | 4.2.1.141;4.2.1.43 | 4 | 2-Dehydro-3-deoxy-L-arabinonate hydro-lyase |
| s8 | rxn02200_c0 | > | domain_EC_match (a Caecom1 gene carries a domain whose descr | 2.5.1.15 | 4 | 2-amino-4-hydroxy-6-hydroxymethyl-7,8-dihydropteri |
| s8 | rxn02475_c0 | > | enzymatic_no_gene_evidence | 3.5.4.26 | 4 | 2,5-Diamino-6-hydroxy-4-(5-phosphoribosylamino)-py |
| s8 | rxn02504_c0 | > | enzymatic_no_gene_evidence | 4.1.2.25 | 4 | 2-amino-4-hydroxy-6-(D-erythro-1,2,3-trihydroxypro |
| s8 | rxn03167_c0 | > | enzymatic_no_gene_evidence | 3.1.3.1 | 4 | 2-Amino-4-hydroxy-6-(erythro-1,2,3-trihydroxypropy |
| s8 | rxn03841_c0 | > | enzymatic_no_gene_evidence | 4.1.3.38 | 4 | 4-amino-4-deoxychorismate pyruvate-lyase |
| s8 | rxn05040_c0 | > | enzymatic_no_gene_evidence | 4.1.99.12 | 4 | D-ribulose 5-phosphate formate-lyase (L-3,4-dihydr |
| s8 | rxn08131_c0 | > | enzymatic_no_gene_evidence | null | 4 | 4-amino-2-methyl-5-phosphomethylpyrimidine synthet |

### 3.6 X1 extracellular reactions

**Caecom1 X1 extracellular reactions (CCF_s5_cazyme_layer.tsv)**
| reaction | mechanism | n genes | families | notes |
|---|---|---|---|---|
| CBH_e0 | CBH | 16 | GH48;GH6 | family-level CBH/EG call (GH6/GH7 also contain EGs; flagged FAMILY_LEVEL_CBH ups |
| EG_e0 | EG | 31 | GH45;GH5;GH9 | family-level CBH/EG call (GH6/GH7 also contain EGs; flagged FAMILY_LEVEL_CBH ups |
| BGL_e0 | BGL | 13 | GH1;GH3 | gene_10423 (GH3, JGI 'beta-xylosidase') excluded upstream |
| DEXEXO_DP2_e0 | dextrin(exo) | 1 | GH31 | EXTENSION (DP2/DP3); GH31 gene_7072 (CDD GANAB, ER glucosidase II) excluded upst |
| DEXEXO_DP3_e0 | dextrin(exo) | 1 | GH31 | EXTENSION (DP2/DP3); GH31 gene_7072 (CDD GANAB, ER glucosidase II) excluded upst |
| DEXEXO_DP4_e0 | dextrin(exo) | 1 | GH31 | GH31 gene_7072 (CDD GANAB, ER glucosidase II) excluded upstream |
| DEXEXO_DP5_e0 | dextrin(exo) | 1 | GH31 | GH31 gene_7072 (CDD GANAB, ER glucosidase II) excluded upstream |
| DEXEXO_DP6_e0 | dextrin(exo) | 1 | GH31 | GH31 gene_7072 (CDD GANAB, ER glucosidase II) excluded upstream |
| DEXENDO_DP4_e0 | dextrin(endo) | 1 | GH13 | secreted hydrolytic GH13 only (GH13_22 Ags1 excluded upstream) |
| DEXENDO_DP5_e0 | dextrin(endo) | 1 | GH13 | secreted hydrolytic GH13 only (GH13_22 Ags1 excluded upstream) |
| DEXENDO_DP6_e0 | dextrin(endo) | 1 | GH13 | secreted hydrolytic GH13 only (GH13_22 Ags1 excluded upstream) |
| CADEAC_SACA_e0 | CE_acetyl_esterase | 23 | CE1;CE16 | DS=2.45 is a PLACEHOLDER DS (not measured; collaborator to provide); CE1/CE16 ac |
| CADEAC_GFCA_e0 | CE_acetyl_esterase | 23 | CE1;CE16 | DS=1.8 is a PLACEHOLDER DS (not measured; collaborator to provide); CE1/CE16 act |
| CELLULASE_e0 | CBH+EG | 47 |  | replaces CBH_e0 and EG_e0 of extracellular.add_mechanism_reactions (cellulosome- |

**Cellulase.**
- `CELLULASE_e0` = CBH AND EG. This departs from `gpr_recommended` per mechanism (decision D10).
- 5 truncated-model genes join the GPRs as family-only members flagged `truncated_model`.
- No AA9 gene is present.

### 3.7 Scenarios

**Caecom1 s10 scenarios (MaltExtract_anaerobic)**
| scenario | biomass | growth_h-1 | C_uptake | C_secreted | C_residual(in-out-biomass) | pFBA_H2 | pFBA_formate | pFBA_acetate | pFBA_ethanol | pFBA_D-lactate | pFBA_L-lactate | pFBA_succinate | pFBA_CO2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| blank | bio1_nosterol_noheme | 0.454549 | 62.2652 | 47.704 | 0.0245 | 27.35329 | 1.01921 | 14.76415 | 0.0 | 0.0 | 0.0 | 1.07416 | 12.26224 |
| +cellulose (glucan_unit uptake <= 10 glc-eq/g | bio1_nosterol_noheme | 0.454549 | 75.9365 | 61.3752 | 0.0245 | 10.48832 | 0.08746 | 10.2382 | 0.0 | 0.0 | 0.0 | 9.97252 | 0.0 |
| blank, s7 model (vitamin-open gapfill only; r | bio1_nosterol_noheme | 0.000143 | 0.0237 | 0.0191 | 0.0 | 0.00326 | 3e-05 | 0.00319 | 0.0 | 0.0 | 0.0 | 0.00311 | 0.0 |
| blank | bio1_nosterol_hemin | 0.454549 | 62.3409 | 47.704 | 0.0245 | 27.36219 | 1.01699 | 14.76638 | 0.0 | 0.0 | 0.0 | 1.07193 | 12.26892 |
| +cellulose (glucan_unit uptake <= 10 glc-eq/g | bio1_nosterol_hemin | 0.454549 | 76.0166 | 61.3797 | 0.0245 | 10.48906 | 0.08746 | 10.23894 | 0.0 | 0.0 | 0.0 | 9.97326 | 0.0 |
| blank, s7 model (vitamin-open gapfill only; r | bio1_nosterol_hemin | 0.000143 | 0.0237 | 0.0191 | 0.0 | 0.00326 | 3e-05 | 0.00319 | 0.0 | 0.0 | 0.0 | 0.00311 | 0.0 |
| blank | bio1_ergosterol_noheme | 0.454549 | 63.4209 | 47.9378 | 0.0245 | 28.16225 | 0.77197 | 15.04037 | 0.0 | 0.0 | 0.0 | 0.94588 | 12.70395 |
| +cellulose (glucan_unit uptake <= 10 glc-eq/g | bio1_ergosterol_noheme | 0.454549 | 77.374 | 61.8909 | 0.0245 | 10.76159 | 0.0 | 10.42043 | 0.0 | 0.0 | 0.0 | 10.0322 | 0.0 |
| blank, s7 model (vitamin-open gapfill only; r | bio1_ergosterol_noheme | 0.000143 | 0.0241 | 0.0193 | 0.0 | 0.00335 | 0.0 | 0.00324 | 0.0 | 0.0 | 0.0 | 0.00313 | 0.0 |
| blank | bio1_ergosterol_hemin | 0.454549 | 63.2623 | 47.7036 | 0.0245 | 27.36325 | 1.01669 | 14.76657 | 0.0 | 0.0 | 0.0 | 1.07159 | 12.2698 |
| +cellulose (glucan_unit uptake <= 10 glc-eq/g | bio1_ergosterol_hemin | 0.454549 | 76.9386 | 61.3798 | 0.0245 | 10.48905 | 0.0875 | 10.23895 | 0.0 | 0.0 | 0.0 | 9.97329 | 0.0 |
| blank, s7 model (vitamin-open gapfill only; r | bio1_ergosterol_hemin | 0.000143 | 0.024 | 0.0191 | 0.0 | 0.00326 | 3e-05 | 0.00319 | 0.0 | 0.0 | 0.0 | 0.00311 | 0.0 |

**Caecom1 s10 product FVA (bio1_nosterol_noheme; CCF_s10_scenario_product_fva.tsv)**
| scenario | fraction of max growth | product | pFBA | FVA min | FVA max |
|---|---|---|---|---|---|
| blank | 1.0 | H2 | 27.35329 | 27.35329 | 31.55834 |
| blank | 1.0 | formate | 1.01921 | 0.0 | 1.01921 |
| blank | 1.0 | acetate | 14.76415 | 14.76415 | 16.00818 |
| blank | 1.0 | ethanol | 0.0 | 0.0 | 0.53708 |
| blank | 1.0 | D-lactate | 0.0 | 0.0 | 0.50961 |
| blank | 1.0 | L-lactate | 0.0 | 0.0 | 0.0 |
| blank | 1.0 | succinate | 1.07416 | 0.0 | 1.07416 |
| blank | 1.0 | CO2 | 12.26224 | 12.26224 | 15.45551 |
| blank | 0.9 | H2 | 27.35329 | 12.8303 | 32.32731 |
| blank | 0.9 | formate | 1.01921 | 0.0 | 4.84333 |
| blank | 0.9 | acetate | 14.76415 | 11.32351 | 17.02707 |
| blank | 0.9 | ethanol | 0.0 | 0.0 | 2.44817 |
| blank | 0.9 | D-lactate | 0.0 | 0.0 | 2.42167 |
| blank | 0.9 | L-lactate | 0.0 | 0.0 | 0.0 |
| blank | 0.9 | succinate | 1.07416 | 0.0 | 4.89634 |
| blank | 0.9 | CO2 | 12.26224 | 1.21318 | 15.87355 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | H2 | 10.48832 | 0.0 | 71.55834 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | formate | 0.08746 | 0.0 | 25.94625 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | acetate | 10.2382 | 9.14356 | 42.67485 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | ethanol | 0.0 | 0.0 | 20.53708 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | D-lactate | 0.0 | 0.0 | 20.50961 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | L-lactate | 0.0 | 0.0 | 0.0 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | succinate | 9.97252 | 0.0 | 20.64773 |
| +cellulose (glucan_unit uptake <= 10 glc | 1.0 | CO2 | 0.0 | -18.25273 | 35.45551 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | H2 | 10.48832 | 0.0 | 72.32731 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | formate | 0.08746 | 0.0 | 27.31286 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | acetate | 10.2382 | 7.98161 | 43.69374 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | ethanol | 0.0 | 0.0 | 22.44817 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | D-lactate | 0.0 | 0.0 | 22.42167 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | L-lactate | 0.0 | 0.0 | 0.0 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | succinate | 9.97252 | 0.0 | 21.22562 |
| +cellulose (glucan_unit uptake <= 10 glc | 0.9 | CO2 | 0.0 | -18.40955 | 35.87355 |

**Caecom1 max-ATP product spectrum (glucose, anaerobic, bio1_nosterol_noheme)**
| fraction of max ATP | kos | product | pFBA | FVA min | FVA max |
|---|---|---|---|---|---|
| 1.0 | - | H2 | 3.9984 | 4.0 | 4.0 |
| 1.0 | - | formate | 0.0004 | 0.0 | 0.0 |
| 1.0 | - | acetate | 1.9996 | 2.0 | 2.0 |
| 1.0 | - | ethanol | 0.0 | 0.0 | 0.0 |
| 1.0 | - | D-lactate | 0.0 | 0.0 | 0.0 |
| 1.0 | - | L-lactate | 0.0 | 0.0 | 0.0 |
| 1.0 | - | succinate | 0.0004 | 0.0 | 0.0 |
| 1.0 | - | CO2 | 1.9988 | 2.0 | 2.0 |
| 0.5 | - | H2 | 3.9984 | 0.0 | 4.0 |
| 0.5 | - | formate | 0.0004 | 0.0 | 1.3333 |
| 0.5 | - | acetate | 1.9996 | 0.625 | 2.3333 |
| 0.5 | - | ethanol | 0.0 | 0.0 | 1.0 |
| 0.5 | - | D-lactate | 0.0 | 0.0 | 1.0 |
| 0.5 | - | L-lactate | 0.0 | 0.0 | 0.0 |
| 0.5 | - | succinate | 0.0004 | 0.0 | 1.1111 |
| 0.5 | - | CO2 | 1.9988 | -1.0 | 2.0 |

### 3.8 Acceptance audits (s9)

**Caecom1 s9 acceptance (CCF_s9_acceptance.tsv)**
| test | expected | nosterol_noheme | nosterol_hemin | ergosterol_noheme | ergosterol_hemin |
|---|---|---|---|---|---|
| ATP/GTP/PPi from nothing, every compartment, H+ open/closed, O2 closed/offered (max) | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| reductant drains (NAD(P)H, quinols, FADH2, reduced Fd) + H2/formate export, no carbon, every compartment | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| electron creation: no carbon + 10 free ATP (H2/formate/acetate/ethanol/succinate/D-lactate) | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| O2 production, O2/H2O2/O2- exchange closed, every compartment (2 media) | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| H2O2 production, O2/H2O2/O2- exchange closed, every compartment (2 media) | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| reactions open in a DB-forbidden direction (excl. whitelist) | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| growth on inorganic ions only (no CO2, no organics) | 0 | 0.0 | 0.0 | 0.0 | 0.0 |
| ATP-per-carbon scan (every C-containing e0 exchange, anaerobic, uptake 1) | <= 0.667 (glucose 4/6) | 0.6667 | 0.6667 | 0.6667 | 0.6667 |
| carbon balance at max growth, simulation medium (C_in - C_out - mu x biomass C) | ~0 | 0.0245 | 0.0245 | 0.0245 | 0.0245 |
| carbon created by C-unbalanced reactions at max growth (pFBA, simulation medium) | ~0 | -0.02448 | -0.02448 | -0.02448 | -0.02448 |

## 4. SAVE_PLAN summary (KBase export; nothing saved)

There are 20 `save_objects` payloads for ws 276551:
- 5 `KBaseFBA.FBAModel-15.0`;
- 15 `KBaseBiochem.Media-4.2`;
- 1 staging import of the Phchr4_2 expression matrix.

No object name exists in the workspace. The plan is `integration/export/SAVE_PLAN.md`: Media first, then models, with each payload's md5 checked before saving. Its Phchr4_2 model row and curated-input md5 were updated to this rerun.

**Export validation (integration/export/results/validation_summary_*.json)**
- Phchr4_2_pc_full_final: {"PASS": true, "atp": {"CI_glucose_aerobic": 30.0, "n": 24, "non_identical": 0, "not_equal_chain_s9": 0}, "growth_or_scenarios": {"growth_simulation_blank": 0.612993, "n": 48, "non_identical": 0, "not_equal_chain_s9": 0}, "jsonschema_errors": 0, "kbase_media": {"n": 7, "not_equal": 0}, "roundtrip_PASS": true, "typespec_PASS": true}
- Caecom1_cc_full_final_bio1_nosterol_noheme: {"PASS": true, "atp": {"ATP_glucose_anaerobic": 4.0, "n": 10, "non_identical": 0, "not_equal_chain": 0}, "growth_or_scenarios": {"n": 4, "non_identical": 0, "not_equal_chain": 0, "simulation_blank": 0.454548801}, "jsonschema_errors": 0, "kbase_media": {"n": 4, "not_equal": 0}, "roundtrip_PASS": true, "typespec_PASS": true}
- Caecom1_cc_full_final_bio1_nosterol_hemin: {"PASS": true, "atp": {"ATP_glucose_anaerobic": 4.0, "n": 10, "non_identical": 0, "not_equal_chain": 0}, "growth_or_scenarios": {"n": 4, "non_identical": 0, "not_equal_chain": 0, "simulation_blank": 0.454548801}, "jsonschema_errors": 0, "kbase_media": {"n": 4, "not_equal": 0}, "roundtrip_PASS": true, "typespec_PASS": true}
- Caecom1_cc_full_final_bio1_ergosterol_noheme: {"PASS": true, "atp": {"ATP_glucose_anaerobic": 4.0, "n": 10, "non_identical": 0, "not_equal_chain": 0}, "growth_or_scenarios": {"n": 4, "non_identical": 0, "not_equal_chain": 0, "simulation_blank": 0.454548801}, "jsonschema_errors": 0, "kbase_media": {"n": 4, "not_equal": 0}, "roundtrip_PASS": true, "typespec_PASS": true}
- Caecom1_cc_full_final_bio1_ergosterol_hemin: {"PASS": true, "atp": {"ATP_glucose_anaerobic": 4.0, "n": 10, "non_identical": 0, "not_equal_chain": 0}, "growth_or_scenarios": {"n": 4, "non_identical": 0, "not_equal_chain": 0, "simulation_blank": 0.454548801}, "jsonschema_errors": 0, "kbase_media": {"n": 4, "not_equal": 0}, "roundtrip_PASS": true, "typespec_PASS": true}

**Save payloads (integration/export/payloads/payload_manifest.json, 20 objects)**
| name | type | payload bytes | payload md5 | jsonschema errors | exists in ws |
|---|---|---|---|---|---|
| Phchr4_2_pc_full_final | KBaseFBA.FBAModel-15.0 | 5334754 | 6210cd331e9307a7f50e13d4b992e78e | 0 | False |
| Caecom1_cc_full_final_bio1_nosterol_noheme | KBaseFBA.FBAModel-15.0 | 2342179 | c96b5a120a5d5e1b1e10f5143d4d6f66 | 0 | False |
| Caecom1_cc_full_final_bio1_nosterol_hemin | KBaseFBA.FBAModel-15.0 | 2342291 | c261ac3b384faa6b47f504c4c1684f2d | 0 | False |
| Caecom1_cc_full_final_bio1_ergosterol_noheme | KBaseFBA.FBAModel-15.0 | 2340334 | 933e45a856e31e64bf7d031aa0770e6b | 0 | False |
| Caecom1_cc_full_final_bio1_ergosterol_hemin | KBaseFBA.FBAModel-15.0 | 2341638 | c4340bcb315dda42b3aca120c1ea87cb | 0 | False |
| ATP_acetate_aerobic | KBaseBiochem.Media-4.2 | 2291 | 10c470e3dfe76847ffd5a2377d24f115 | 0 | False |
| ATP_acetate_anaerobic | KBaseBiochem.Media-4.2 | 2302 | 528edd13c07b17c4c7c2cc2e94b65920 | 0 | False |
| ATP_glc_aerobic | KBaseBiochem.Media-4.2 | 2269 | e2d40ca1e24cf95aaae8afe7cc4a0a7f | 0 | False |
| ATP_glc_anaerobic | KBaseBiochem.Media-4.2 | 2280 | 14094b9213d25bd99197bf7b8351954a | 0 | False |
| ATP_nocarbon | KBaseBiochem.Media-4.2 | 2115 | 2b84eea123dc413994c32bc8efe1a1bf | 0 | False |
| MaltExtract_aerobic | KBaseBiochem.Media-4.2 | 8912 | c74083acdb05c2cb220779f42d95ebaf | 0 | False |
| MaltExtract_aerobic_gapfill | KBaseBiochem.Media-4.2 | 8883 | 7609d1104e516a9dc48d7a591a0cb350 | 0 | False |
| MaltExtract_anaerobic | KBaseBiochem.Media-4.2 | 8920 | 0c0c8d49ad14017a599a3b8b6c2a83cf | 0 | False |
| MaltExtract_anaerobic_gapfill | KBaseBiochem.Media-4.2 | 8891 | a428cb8029d14ba2f5064fff393d03c4 | 0 | False |
| MaltExtract_anaerobic_ergosterol | KBaseBiochem.Media-4.2 | 9296 | f2ba261d842b362d5589a69edd6d3661 | 0 | False |
| MaltExtract_anaerobic_ergosterol_hemin | KBaseBiochem.Media-4.2 | 9562 | 55bec5fe09343663938b8e8cf991aebb | 0 | False |
| MaltExtract_anaerobic_gapfill_ergosterol | KBaseBiochem.Media-4.2 | 9267 | 7dafbc2924337970ab1cf424692dff11 | 0 | False |
| MaltExtract_anaerobic_gapfill_ergosterol_hemin | KBaseBiochem.Media-4.2 | 9533 | 7032c2a551579f32f6755e6642d0f601 | 0 | False |
| MaltExtract_anaerobic_gapfill_hemin | KBaseBiochem.Media-4.2 | 9231 | c5b711b5cb4f624e68df7862f85c0f2f | 0 | False |
| MaltExtract_anaerobic_hemin | KBaseBiochem.Media-4.2 | 9260 | 1e2dd4442cdeba904bae301cb7a6d3ea | 0 | False |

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
