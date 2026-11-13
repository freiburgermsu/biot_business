# atp_harness: ATP-yield test harness + CFCMM ETC graft (P. chrysosporium)

This package runs the CFCMM ATP-yield test on any KBase FBAModel. It also restores reaction directions in the `default_temp` drafts, finds and breaks ATP, redox and proton artifacts, and grafts the curated CFCMM mitochondrial electron transport chain (ETC) into the P. chrysosporium draft.

All KBase access is **read-only**. It uses Workspace `get_objects2` through `cobrakbase.KBaseAPI` and caches the result in `cache/`. Nothing is saved to KBase and no job is submitted. The token is read from `~/.kbase/token` inside `biot_model_tools._kbase_api()` and is never printed or stored.

## Round 2 (2026-11-12): greedy fit is opt-in; un-fitted mechanistic stage; new QC/audit functions

**Why.** The round-1 review found that the "reproduces every CFCMM benchmark" result was a calibration: `greedy_overyield_fix` used the CFCMM values themselves as targets. Some of the constraints it applied are contradicted by the ModelSEED DB (rxn00379), or rest on formula artifacts (rxn00145 cyt c R groups).

**`run_atp_tests.py` (changed).**
- Default stage E is now **un-fitted**. It runs `rebalance_h_compartment(m0)`, then the 3 audits again, then the new PPi-energy audit. No benchmark value is used as a target.
  - It writes `E_<label>_unfitted_m0_H_rebalance.tsv`, `E_<label>_unfitted_audit_log.tsv`, `E_<label>_unfitted_matrix.tsv` and `<label>_curated_grafted_unfitted.json`.
  - `<label>_curated_grafted.json` is now the graft + audits model.
- The round-1 greedy stage runs only with `--greedy`, as an **opt-in diagnostic**. Everything it writes is FITTED: `*_Hfix.json`, and the greedy model as `*_greedy_FITTED.json`.
- New options:
  - `--results-dir DIR`;
  - `--skip-caecom`, which leaves `Caesom1_curated.json` alone (hydrogenosome_cc reads it) and copies the previous Caesom1 section into the summary.
- Fixtures load with `sort=True`: sorted ids, single-thread dual-simplex Gurobi with a fixed seed. This makes the audit picks reproducible.

**This folder's `results/` still holds the round-1 run, with greedy (FITTED).** It was not regenerated, so that `results/Caesom1_curated.json`, which hydrogenosome_cc consumes, stays untouched.
- The new default path was run with `--skip-caecom --results-dir <scratch>`.
- Stage E un-fitted gives Phch4_2 glucose 31 / 25 / 16 / 11 (CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO), 2.42 anaerobic and 0 without carbon. This is identical to `pc_chain` stage a1.
- The full P. chrysosporium chain, from un-fitted to final model, is `../pc_pipeline.py`; see `../extracellular_gapfill_pc/README.md`, section "Round 2".

**New in `biot_model_tools.py`.** Existing signatures are unchanged; only keyword arguments with defaults were added.

| function | purpose |
|---|---|
| `load_kbase_model(..., sort=False)`, `sort_model`, `make_deterministic` | deterministic ids and solver settings (default off, for existing callers) |
| `_setup_atp_problem` / `atp_yield(..., compartment="c0", h_exchange=True)` | ATP objective in any compartment; H+ exchange closable |
| `direction_report(fbamodel_obj)` + CLI `direction_qc.py` | step-2 QC: counts stored '=', '>', '<'; flags ALL_REVERSIBLE / MOSTLY_REVERSIBLE (exit status 2) |
| `rebalance_h_compartment(model, "m0")` | H+ bookkeeping on every single-compartment m0 reaction unbalanced only in H (model formulas). Replaces the route-selected Hfix; multi-compartment reactions are only listed |
| `constraint_evidence(model, rid, sign)` | independent evidence (DB direction and orientation, obsolete, genes, ferredoxin, formula-less or custom species, balances) for a proposed direction constraint |
| `audit_ppi_energy` | a free PPi source must not make ATP. Found the rxn00379 (DB '<') + rxn00380 forward (DB '<' forbids) loop ADP + PPi -> ATP + Pi, the real cause of the round-1 noCI over-yield |
| `atp_from_nothing_by_compartment` | no-carbon ATP hydrolysis in every compartment with ATP/ADP/Pi, aerobic/anaerobic, H+ exchange open/closed (closes the review's m0 blind spot) |
| `redox_creation_report` | no-carbon drains of NAD(P)H/ubiquinols/QH2/FADH2 in every compartment, plus H2/formate export, CO2 open/closed |
| `electron_count`, `substrate_ceiling`, `nadh_po`, `atp_per_carbon_scan`, `joint_screens`, `carbon_exchanges`, `carbon_balance_cc` | per-exchange ATP-per-carbon scan with an electron-based ceiling, and the joint co-feeding and carbon-creation LPs used as gapfill acceptance |

**Caesom1.** Nothing was changed for C. churrovis.
- The new `atp_from_nothing_by_compartment` is the tool the review asked for to find the m0 POS5-2/U105 cycle.
- It was not run on `Caesom1_curated.json` here, because hydrogenosome_cc owns that model.

## Usage

```bash
PY=~/Documents/py_venv/bin/python
$PY fetch_fixtures.py            # once: cache the KBase objects (read-only) into cache/
$PY run_atp_tests.py             # full run (~1.5 min with Gurobi); writes results/ (round 2: un-fitted stage E)
$PY run_atp_tests.py --greedy    # + the round-1 greedy fit as an OPT-IN DIAGNOSTIC (FITTED to CFCMM values)
$PY run_atp_tests.py --skip-caecom --results-dir /some/dir   # do not touch Caesom1_curated.json
$PY direction_qc.py 255060/31/1 255060/34/1   # step-2 QC of stored directions (exit 2 if all-reversible)
$PY selftest.py                  # after run_atp_tests.py
$PY run_atp_tests.py --only validate
$PY run_atp_tests.py --phchr <ws/obj/ver> --caecom <ws/obj/ver>   # e.g. the new Track A drafts
```

Library use:

```python
import biot_model_tools as bt
m  = bt.load_kbase_model("255060/31/1")              # or load_kbase_model("Phch4_2", 255060)
cf = bt.load_kbase_model("251530/2/2")                # CFCMM core model
rows, details = bt.run_atp_matrix(m)                   # 5-condition matrix
r = bt.atp_yield(m, "cpd00027", aerobic=True)          # one test; r["yield_"], r["energy_fluxes"]
log = bt.restore_directions(m, cfcmm=bt.cfcmm_directions(cf), template=bt.load_template_directions())
protect = {x["reaction"] for x in log if x["rule"].startswith(("cfcmm_","etc_redox","pump_rule","hydrolysis_rule"))}
bt.audit_energy_cycles(m, protect=protect); bt.audit_redox_sinks(m, protect=protect); bt.audit_redox_shuttles(m, protect=protect)
g = bt.graft_cfcmm_etc(m, cf, gene_map=None, add_aox=False)   # gene_map = Track B GPRs later
```

## Files

| file | content |
|---|---|
| `biot_model_tools.py` | Library: `load_kbase_model`, `apply_media`, `atp_test_media`, `atp_yield`, `run_atp_matrix`, `restore_directions`, `audit_energy_cycles`, `audit_redox_sinks`, `audit_redox_shuttles`, `respiration_inventory`, `quinone_inventory`, `graft_cfcmm_etc`, `greedy_overyield_fix`, `matrix_h_imbalances`, `rebalance_h`, `carbon_balance` |
| `run_atp_tests.py` | End-to-end run, stages A–E (below) |
| `fetch_fixtures.py` | Caches the KBase objects: 251530/2/2, 93/2, 94/7, 107/1; 255060/31/1, 34/1; 12998/5/7; 25992/245/2 |
| `selftest.py` | Self-tests: load by name+ws; `graft_cfcmm_etc(add_aox=True)`; JSON round-trip of the final models; acetate on the H-fixed model. Writes `results/selftest.tsv` (15/15 pass) |
| `results/summary.md` | All result tables |
| `results/A_validation_cfcmm*.tsv` | CFCMM and S11-template validation, plus energy fluxes |
| `results/B_<model>_*` | Raw matrix, raw energy fluxes, **minimal ATP-from-nothing route**, respiration inventory, quinone inventory |
| `results/C_<model>_*` | Direction-restoration log (rule per reaction), restored and curated matrices, curated energy fluxes |
| `results/C_D_Phch4_2_audit_log.tsv` | Every audit fix: condition, route, category, bounds before and after |
| `results/D_Phch4_2_graft_log.tsv` | Graft: added, replaced, quinone renames, quarantined, support transport |
| `results/D_Phch4_2_grafted_reaction_fva_glucose_aerobic.tsv` | Flux ranges of the grafted reactions |
| `results/D_E_Phch4_2_grafted_matrix.tsv`, `..._energy_fluxes.tsv` | Before and after the greedy fix, 4 ETC variants |
| `results/E_Phch4_2_greedy_overyield_log.tsv` | The direction constraints the greedy fix applied, each with its justification |
| `results/E_Phch4_2_residual_overyield_diagnostic.tsv`, `E_Phch4_2_matrix_H_imbalances_glucose_aerobic.tsv`, `E_Phch4_2_final_with_testonly_H_rebalance.tsv` | Diagnosis of the residual +0.5 |
| `results/E_Phch4_2_acetate_with_testonly_transport.tsv` | Acetate tests with test-only CFCMM reactions |
| `results/Phch4_2_curated_grafted.json` | Final curated and grafted Phch4_2 (cobra JSON) |
| `results/Phch4_2_curated_grafted_Hfix.json` | The same plus 3 matrix-H bookkeeping fixes and 1 direction (see E). Matches every CFCMM benchmark **because the greedy step targeted them (FITTED, round 1; now only with `--greedy`)** |
| `results/E_Phch4_2_Hfix_changes.tsv`, `E_Phch4_2_Hfix_matrix.tsv` | Changes made for the H-fixed model, and its matrix |
| `results/Caesom1_curated.json` | Curated Caesom1 |

## Stages and results (actual numbers from `results/summary.md`)

The ATP-test medium follows the CFCMM convention (synthesis.md step 4). Every boundary reaction is closed, and SK_/DM_ reactions are set to (0,0). H2O, Pi, CO2, H+, NH3, sulfate, Fe2+, Na+ and K+ are open at ±1000. Carbon uptake is fixed at exactly 1, and O2 is open (±1000) only in aerobic runs. Every exchange may secrete. The objective is ATP + H2O → ADP + Pi + H+ in c0: rxn00062_c0 is used if present (it is in all three models); otherwise an equivalent is found or added. Any reaction with lb > 0 (NGAM/ATPM) is relaxed to 0. If carbon uptake = 1 is infeasible, uptake is relaxed to 0..1 and the run is reported as `substrate_not_catabolized`, with a yield of 0. This matches the paper's 0..1 bounds.

**A. Validation (CFCMM 251530/2/2, built by cobrakbase): all benchmarks reproduced exactly.**
- Glucose aerobic: 30 with Complex I; 22 with Complex I KO (also 22 when rxn00083_m0 is knocked out as well).
- With AOX (frxn16346_m0 from 251530/107/1, made irreversible) and Complex III KO: 12; with Complex I also KO: 4.
- Glucose anaerobic: 2. No carbon: 0. Acetate: 8.25 aerobic, 0 anaerobic.
- The S11-derived MSTemplate gives the same values.
- No naming, compartment or objective fix was needed. CFCMM uses `EX_cpd*_e0` exchanges and keeps rxn00062_c0 as a real reaction. Its cobrakbase build also contains pseudo-biomasses (`bio1_m0`, `bio2_m0`, `bio2` as objective); the harness closes these.

**B. Fixtures as stored in KBase: every condition is an artifact.**
- Phch4_2 (255060/31/1) and Caesom1 (255060/34/1) have `direction` = `=` or `<=>` on **100 %** of reactions: 2036 + 108 and 1679 + 101.
- Their source, `master_fungal_template_fix` (25992/245/2), has `=` on all 11,083 reactions. Any `default_temp` draft is therefore *expected* to inherit full reversibility, **including the new Track A builds**. This is an inference; check `kbase_direction` counts on the new objects.
- Result: glucose aerobic, glucose anaerobic and no carbon are all 1000 (the flux cap, i.e. unbounded) in both models.
- Minimal ATP-from-nothing routes:
  - Phch4_2: dGTP phosphatase rxn38902/rxn38903 run backwards, plus NDK rxn01353.
  - Caesom1: apyrase-type rxn00061 (ATP + 2 H2O → AMP + 2 Pi) run backwards, plus adenylate kinase rxn00097.
- Acetate is 0: neither draft has an acetate transporter, so `cpd00029_e0` is a dead end.
- KBase FBA on these objects is *expected* to be unbounded too. This is an inference: fba_tools uses the stored `direction`. It was not run, because no jobs are submitted.

**C. Direction restoration (`restore_directions`, first matching rule wins), then audits:**
1. The CFCMM direction, when the same reaction id exists in 251530/2/2 and the orientation matches.
2. `etc_redox_rule`: electrons flow NAD(P)H → ubiquinol → cyt c → O2. Substrate:ubiquinone oxidoreductases run quinone-reducing. SDH/FRD is excluded and left reversible, as in CFCMM.
3. `pump_rule`:
   - Mitochondrial F1Fo (ATP, ADP and Pi in m0; H+ moves c0↔m0) runs in the synthesis direction.
   - Every other NTP-hydrolysis-coupled transporter (P/V-type ATPases, ABC transporters) runs in the hydrolysis direction.
   - ATP → AMP + PPi adenylations are irreversible.
4. `hydrolysis_rule`: phospho-hydrolysis and generic hydrolases run irreversibly in the hydrolysis direction. A generic hydrolase is H2O + exactly one substrate → ≥2 products, with no redox carriers, O2 or H2O2.
5. The Fungi template 12998/5/7 direction, but only where it is `>` or `<`.
6. MetaCyc `L2R`/`R2L` id tokens make the reaction irreversible in its stored orientation. Checked: all 8 R2L reactions are stored in the physiological direction.

**ModelSEED DB reversibility is NOT applied globally.** The current DB marks GAPDH `rxn00781` as `<`, SDH `rxn00288` as `<` and FAD-G3PDH `rxn00616` as `<`, and applying them blocked glycolysis and the TCA cycle. The DB is used only as evidence when choosing an audit fix. Restoration alone still leaves glucose at 1000 (1425 of the 2142 non-boundary Phch4_2 reactions remain reversible), so three audits follow.

All three audits use the same fix logic. They take the parsimonious route, choose one member by priority and forbid the direction it ran in.
- Priority: DB says the direction is forbidden > NTP-forming non-whitelisted kinase > uphill H+ export from the matrix > custom-namespace or unbalanced reaction > custom id > DB `?`/`=`.
- Never chosen: CFCMM-matched, rule-oriented (CFCMM, ETC-redox, pump, hydrolysis) or grafted reactions.
- Last resort only: uniports, nucleotide carriers and ATP-consuming directions.

The three audits:
- `audit_energy_cycles`: no ATP without carbon, aerobic and anaerobic.
- `audit_redox_sinks`: a free NADH/NADPH/QH2 source must not carry flux when there is no carbon, no O2 and CO2 uptake is closed. This finds electron sinks such as `R-FNADH_c0` (NADH ⇌ custom-namespace "NAD(+)" `m63_c0`).
- `audit_redox_shuttles`: tests whether NAD(P)H can move from c0 to m0 cheaply (cost < 4 H+; CFCMM sends cytosolic NADH only through NDE). It also tests whether NAD(P)H moving from m0 to c0 drags H+ out of the matrix.

Result:
- Phch4_2 pre-graft, reference run: 20 fixes (9 energy cycle, 1 redox sink, 10 shuttle). Glucose 4 aerobic and 3.5 anaerobic; no carbon 0.
- The native chain is capped at 4 because matrix phosphate supply limits the native ADP/ATP carrier (FVA max 2.13). Adding CFCMM's Pi carrier `rxn09121_c0` alone re-creates an ATP-from-nothing cycle (1000) with the native H+-coupled transporters.
- Pre-graft glucose-aerobic fluxes run through the yeast-GEM F1Fo `r-0246_m0` (3 H+/ATP), a pumping external NADH:Q `R-nadh-q-cyto_m0` (4 H+) and the non-pumping quinol oxidase `R-r0116_m0`. See `C_Phch4_2_curated_energy_fluxes.tsv`.
- Caesom1: 4 fixes, after which every condition is 0 (see findings).

**D. Graft (`graft_cfcmm_etc`) on curated Phch4_2.**
- All 8 requested IDs exist in 251530/2/2 and were copied with CFCMM stoichiometry and bounds:
  - `frxn13726_m0` (CI), `frxn35348_m0` (CIII), `rxn35347_m0` (CIV), `rxn08173_m0` (ATP synthase)
  - `rxn09780_c0` (ADP/ATP carrier), `rxn09523_m0` (NDI), `rxn09524_m0` (NDE), `rxn09417_m0` (SDH)
  - `rxn09417_m0` already existed in the draft with the same stoichiometry and was replaced; its native GPR (`gene_7347`) is kept (review fix).
- The draft already has equivalents of O2tm, CO2tm and H2Otm. `rxn09121_c0` (Pi c↔m) was added.
- GPR = '' and `notes['gpr_status'] = 'pending_trackB_gpr'` for newly added reactions; a replaced native reaction keeps its draft GPR (`native_draft_gpr_kept(trackB_pending)`). `gene_map` takes Track B GPRs.
- `add_aox=True` adds `frxn16346_m0` as irreversible.
- **25 native reactions quarantined** (bounds 0,0):
  - 7 F1Fo variants, at 3, 3.88, 4 and 4.7 H+/ATP and in two custom H+ namespaces
  - 9 NAD(P)H:quinone oxidoreductases, including a *pumping* external NADH dehydrogenase (`R-nadh-q-cyto_m0`, 4 H+)
  - 3 complex-III-like reactions and 4 terminal oxidases
  - 1 NADPH:cyt c reductase (`R-r0826_m0`)
  - the native ADP/ATP carrier
- None of the 6 listed bacterial ids (rxn10122/10806/10042/10113/13726/06108) is present in either draft.
- After the graft the audits ran again (9 more fixes in the reference run). Result: **32 / 26 / 16 / 11** for CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO, 2.42 anaerobic, 0 without carbon.

**E. Greedy over-yield fix (`greedy_overyield_fix`), round 1. Round 2: OPT-IN DIAGNOSTIC only (`--greedy`); the results are FITTED. Re-evaluation of each constraint against independent evidence: `../extracellular_gapfill_pc/results/pc_chain/a2_round1_constraint_evidence.tsv` (kept: rxn00690, rxn34265, rxn00506_m0; dropped: rxn00379, rxn00145, r-1182).** This is not guaranteed minimal. It only changes reactions in an evidence-backed suspect category, forbidding the direction they ran in. Five constraints were applied:

| reaction | change | justification | effect |
|---|---|---|---|
| `rxn00690_c0` formyl-THF synthetase | ATP-forming direction forbidden | DB `>` | anaerobic 2.42 → 2 |
| `rxn34265_c0` PFOR (pyruvate:ferredoxin) | forward forbidden | anaerobe-type ferredoxin route in an aerobic fungus | CI 32 → 30.5 |
| `rxn00379_c0` ATP sulfurylase | ATP-forming direction forbidden | non-whitelisted kinase/ligase | noCI 24 → 22.5 |
| `rxn00145_m0` L-lactate:cyt c (Cyb2-like, matrix lactate) | forward forbidden; reverse was already forbidden by the audit, so now blocked | cyt c R-formula, unbalanced; bypasses CIII | AOX 13.5 → 12.5 |
| `R-r-1182_m0` malate/citrate (custom-namespace citrate) | forward forbidden | custom-namespace duplicate pool | noCI+AOX 5 → 4.5 |

**Final:** 30.5 / 22.5 / 12.5 / 4.5 aerobic (targets 30 / 22 / 12 / 4), 2 anaerobic, 0 without carbon in all variants, carbon balance 0.

**Residual +0.5 (diagnosed).**
- Fluxes through CI, CIII and CIV are identical to CFCMM (8 / 12 / 6), but the ATP synthase carries 26.5 instead of 26, and the model takes about 2 H+ per glucose from the medium.
- Cause: `rxn00616_m0`, the FAD-glycerol-3-P dehydrogenase on the G3P shuttle (`R-r-1002_m0` then passes FADH2 to Q6), is **H-unbalanced by −1 under the KBase object's own formulas**. It destroys one matrix H+ per turn, which makes the G3P shuttle 0.5 ATP/glucose better than NDE.
- Under ModelSEED DB formulas the reaction is balanced. The KBase objects (both CFCMM and the draft) use an older protonation for FADH2, G3P and DHAP.
- With `rxn00616_m0` H-rebalanced the result is exactly **30 / 22 / 12 / 4, 2 anaerobic, 0 without carbon**.
- The unrestricted single-reaction scan found no single direction change that removes the +0.5.

**H-fixed model (`*_Hfix.json`): every CFCMM benchmark matched (FITTED: targets were the benchmarks).** The fixes are derived generically: the H-imbalance scan runs on the glucose and acetate routes, and the suspect-restricted greedy runs on acetate against CFCMM values with the test-only acetate module present.
- `rxn00616_m0`: remove 1 H+_m0.
- `rxn00097_m0` (matrix adenylate kinase): remove the extra H+_m0.
- `rxn12212_m0` (FADH2:Q6): remove the extra H+_m0.
- `rxn00506_m0` (matrix aldehyde dehydrogenase): reverse forbidden (DB `>`). Run backwards it acts as an H+-consuming matrix→cytosol NADH shuttle via acetaldehyde.
- Result: glucose **30 / 22 / 12 / 4**, acetate **8.25 / 5.25 / 2.25 / 0** (acetate with the test-only module), 2 anaerobic, 0 without carbon.

**Acetate.** The draft cannot use acetate at all. It has no acetate transporter, no route from cytosolic acetate or acetyl-CoA into the matrix, and **no inorganic pyrophosphatase (rxn00001, present in the master template and in Caesom1)**, so acetyl-CoA synthetase cannot run. With the CFCMM acetate module plus PPase added test-only, the final model gives 8.5 / 7 / 2.5 / 1 aerobic (CFCMM: 8.25 / 5.25 / 2.25 / 0) and 0 anaerobic.

**Caesom1.** Once directions are restored, the 4 audit fixes are applied and the `FNADH_c0` electron sink is closed, every condition is **0**. The draft has no fermentation route: no PDC (rxn00168), LDH, aldehyde dehydrogenase or ACS, and no formate or H2 exchange. Its only NADH outlet was the artifact. Its aerobic rows are not biologically meaningful in any case, so an anaerobic ATP test can only become meaningful after the hydrogenosome set (synthesis.md section 3) is added. Its respiration inventory (44 rows) is in `results/B_Caesom1_respiration_inventory.tsv`.

**Quinone strategy.**
- Q8 (cpd15560/15561) appears **only in c0** of the drafts, in the bacterial-type reactions.
- The m0 pool mixes ubiquinone-6 (cpd15290/cpd15291) with the generic ModelSEED Q/QH2 (cpd11669/cpd11665): 18 reactions use cpd11665_m0.
- Strategy `merge_qh2_into_q6h2`: rename cpd11665_m0 → cpd15291_m0 and cpd11669_m0 → cpd15290_m0 in every m0 reaction (30 edits, all logged). This leaves one CFCMM Q6/Q6H2 pool fed by all native dehydrogenases.
- No Q6 → Q8 rename was needed, and no c0 Q8 ↔ m0 link was created, because that would reconnect the bacterial chain. `rename_q6_to_q8` is still available as an option.

## Assumptions and caveats (flagged)
- The fixtures share gene_N feature ids with the queued genomes, as stated in the task. The new Track A drafts are *expected* to inherit the all-`=` directions, so run this whole harness on them.
- The direction rules are heuristics. Every change is logged (rule per reaction, every audit fix with its full route). Fixes were chosen so that ATP tests behave correctly, **not** validated for growth. Review them before gapfilling or growth simulation. In particular:
  - `rxn00145_m0` (Cyb2-like) is fully blocked.
  - The forward ATP-sulfurylase direction is the only one allowed (physiological).
  - PFOR is forward-blocked (appropriate for P. chrysosporium, **not** for C. churrovis).
- Two audit picks were last-resort nucleotide-carrier choices: `r-1531_m0` (UTP/UMP) and `r-1199_m0` (CTP/CMP), both H+-coupled. Shuttle tests use a 3-H+ allowance.
- Which reactions the audits pick depends on pFBA tie-breaking. Fix counts varied between reruns (19–21 pre-graft, 9–10 post-graft), but final yields were identical in every rerun (≥6).
- The greedy fix is not guaranteed minimal and is restricted to suspect categories. The unrestricted diagnostic is reported separately.
- The H-fixed model's stoichiometry edits (H+ coefficients) use the KBase objects' own formula convention. ModelSEED DB formulas differ for NAD(H), FADH2, G3P and DHAP, and must not be mixed in (`rebalance_h(use_db=True)` breaks the model).
- AOX is modelled exactly as frxn16346_m0 (O2 + 2 Q6H2 → 2 H2O + 2 Q6), made irreversible. Whether P. chrysosporium has an AOX gene has not been checked (synthesis.md); the AOX rows are a sensitivity case.
- The "no carbon" medium still allows CO2 uptake, following the CFCMM convention. Charges in the KBase objects are unreliable (most are stored as 1), so only H balance was used.
- Reaction ids longer than the solver limit are shortened deterministically (`<prefix>_h<md5>`). The original KBase id is in `reaction.notes['kbase_id']`, and the KBase direction field is in `notes['kbase_direction']`.
- The solver is Gurobi through optlang (default). GLPK also works because ids are kept under 255 characters.

## Independent review notes (2026-11-12)

**Fixes applied by the reviewer.** The pipeline was re-run afterwards. All reported yields were unchanged.
- `graft_cfcmm_etc`: replacing an existing reaction (rxn09417_m0) used to discard its native draft GPR (`gene_7347`) and set GPR ''. The native GPR is now kept when `gene_map` has no entry, with `gpr_status = native_draft_gpr_kept(trackB_pending)`. The graft log records `native_gpr`.
- `greedy_overyield_fix`: the `constrained_by` note is now reverted together with the bounds when the change is made inside `with model:`. Previously `Phch4_2_curated_grafted.json` carried a stale `constrained_by` note on rxn00506_m0 although its bounds were open; only the Hfix model constrains it.

**Open issues found in review (not fixed; judgment calls):**
- **`Caesom1_curated.json` still makes ATP from nothing in the matrix (m0), unbounded at 1000, both aerobic and anaerobic.**
  - The cycle: POS5-2_m0 reversed (NADP + ADP → ATP + custom "NAD(+)" m36_m0), then U105_m0 (Pi + m36_m0 → NADP).
  - It is hidden only because Caesom1 has no route that moves matrix ATP to c0.
  - `audit_energy_cycles` tests c0 ATP hydrolysis only. Add m0 (and other compartment) ATP-hydrolysis conditions **before** the hydrogenosome set (ADP/ATP carrier, m0 SCS) is added.
  - In Phch4_2 the same reaction U105_m0 is left in its NAD + Pi → NADP direction (a phosphorylation needing no ATP). It is harmless only because POS5-2_m0 is absent there.
- **Caesom1 gives 0 ATP for a second reason.** Glucose still gives 0 ATP even with a free NADH sink, because the draft has **no pyruvate kinase**. The only PEP/pyruvate reaction is PPS rxn00147_c0, set to '>' by the Fungi template. "No fermentation route" is therefore not the whole explanation.
  - Gut fungi send PEP through ATP-forming PEPCK (PEP + ADP + CO2 → OAA + ATP). `restore_directions` would force rxn00247_c0 into the gluconeogenic direction via the CFCMM layer (`cfcmm_251530/2/2 '>'`, as in Phch4_2). **Do not apply the CFCMM direction layer to rxn00247 in C. churrovis.**
- **The benchmark match is a calibration, not an independent validation.**
  - `greedy_overyield_fix` takes the CFCMM values themselves as targets: glucose 30 / 22 / 12 / 4 / 2, and acetate 8.25 / 5.25 / 2.25 / 0 for the Hfix model. A match with these values is therefore guaranteed by construction.
  - Several applied constraints remove plausible biology to fit benchmarks set on other organisms: Cyb2 rxn00145_m0 is fully blocked, and the formyl-THF synthetase ATP-forming direction is forbidden.
- **Runs are not fully deterministic.** The shipped results (regenerated after the review fixes) made 21 pre-graft and 9 post-graft fixes. Compared with the builder's run, 3 reaction bounds differ in both Phch4_2 JSONs: rxn00765_c0, rxn01108_c0 and rxn00763_c0. The builder's results are backed up in `../../review_atp_harness/orig_results_backup_before_fix/`.
  - A reviewer rerun made 22 pre-graft audit fixes (the README range above says 19–21). In one run r-0234_c0 was constrained in the opposite direction.
  - The final Hfix model differed in the bounds of 2 reactions (rxn00765_c0, rxn02358_c0). Yields were identical.
- **Other H+ imbalances remain.** 15 open m0 reactions are still H-unbalanced under the model's own formulas, including rxn09753_m0, rxn00414_m0 and rxn01019_m0. They were not on the glucose or acetate routes, so the +0.5-type error can return on other substrates or after gapfilling. A scan of all 677 e0 substrates on the Hfix model found no yield above an electron-based ceiling.
- **There is no KBase round trip.** The outputs are cobra JSON with rewritten ids (`__DASH__`, `_h<md5>`, '_' replacing illegal characters). The original ids are in `notes['kbase_id']`. The (0,0) quarantine state has no equivalent in the FBAModel `direction` field. No exporter to an `edit_metabolic_model` / `import_model` (SBML/TSV) format is provided.
- **The quinone merge leaves two problems.**
  - c0 keeps a dead-end mixed pool: Q6_c0 → generic QH2_c0, whose only re-oxidiser rxn36851_c0 is quarantined.
  - `_m0` succinate:Q reactions use c0 quinones (RTRANS...h27387978_m0 and h196682a2_m0).
  - Caesom1 is not merged at all, so r-1002_m0 (FADH2 + Q6 → FAD + generic QH2) stays elementally unbalanced (C −20).

## End-to-end rerun from empty outputs (top-level `run_all.sh`, 2026-11-12)
- **Change:** the 6 `cobra.io.save_json_model` calls in `run_atp_tests.py` now pass `sort=True`. Reason: cobra builds a
  model's genes from a *set* of GPR gene ids, so the gene order in a saved JSON depended on the per-process hash seed
  (the same bug the round-2 verifiers fixed in `pc_pipeline.py` and `hydrogenosome_cc`). Content is unchanged.
- **How it is run now:** `../run_all.sh` calls `run_atp_tests.py --greedy` (full, Caesom1 included) and then `selftest.py`.
  `--greedy` is needed because `selftest.py`, `extracellular_gapfill_pc/scripts/test_extracellular.py` and
  `kbase_export` step 1 read `results/Phch4_2_curated_grafted_Hfix.json`. That model stays **FITTED**; the round-2
  chains do not use it. With `--greedy` the un-fitted stage E is not run (the two paths are exclusive); its result is
  the same as `pc_pipeline.py` stage a1 (`extracellular_gapfill_pc/results/pc_chain/a1_*`).
- **Finding: the greedy fit is order-dependent.** With the fixtures now loaded in canonical order (`sort=True`, round 2),
  the greedy picks different reactions than round 1 and still reaches the same targets:
  - glucose anaerobic 2.42 -> 2: `ADH3_m0` forbid_forward (round 1: `rxn00690_c0` forbid_reverse).
  - glucose aerobic 32 -> 30.5: `r-0328_m0` forbid_reverse (round 1: `rxn34265_c0` forbid_forward).
  - noCI 23 -> 22.5: `rxn00429_c0` forbid_reverse (round 1: `rxn00379_c0` forbid_reverse, 24 -> 22.5).
  - the `r-1182_m0` step of round 1 is not taken.
  The Hfix ATP matrix values are unchanged. The pre-graft audit picks also differ (`C_D_Phch4_2_audit_log.tsv` 54 -> 52
  rows; e.g. `rxn00763_c0`/`rxn00765_c0` stay reversible). Because pFBA ties decide which reaction is picked, the round-1
  constraint set is one of several that fit the targets. This supports labelling every greedy result FITTED.
  `results/Caesom1_curated.json` is content-identical (canonical comparison) to `hydrogenosome_cc/cache/Caesom1_curated.pinned.json`.
- **Change (determinism):** stage A now loads the CFCMM 251530/2/2 with `sort=True` and the S11-derived template model
  through `bt.sort_model`. Two runs of the same code differed in the pFBA route reported in `A_validation_cfcmm.tsv`
  (`exchanges` column) and `A_validation_cfcmm_energy_fluxes.tsv` (92 vs 93 rows), because the CFCMM was loaded in
  hash-seed-dependent order with tied pFBA optima. The ATP yields were identical in both runs.

- **ModelSEED DB pin (2026-11-13, top-level `run_all.sh`).** `MSDB_DIR` now honours the environment variable
  `BIOT_MSDB_DIR`; the default (the live checkout `~/Documents/ModelSEEDDatabase/Biochemistry`) is unchanged. `../run_all.sh`
  sets it to a read-only snapshot of the DB TSVs at commit `5389554a` (branch `ferredoxin-one-electron`), made with
  `git archive` into `atp_harness/cache/ModelSEEDDatabase_5389554a/Biochemistry/` (gitignored, with a `REVISION` file).
  Reason: the shared checkout switched branches at 00:25 during a pipeline run. That halved the PFOR ferredoxin
  coefficient in the DB, and a run reading the live checkout produced different C. churrovis results (glucose ATP
  4.0 -> 3.33; gapfill-medium growth 0.0516 -> 0.0446).
