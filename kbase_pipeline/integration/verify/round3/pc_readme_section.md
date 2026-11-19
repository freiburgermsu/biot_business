## Round-3 adversarial verification (2026-11-19)

**Code-path note.** `results/` holds the integration-round-2 run (before this section). `results_round3/` holds the end-to-end run of the **current** `pc_full.py`, with the round-3 cysteine fix below (poplar `verify6/pc/`, 12:31–12:59 CST; models in `/scratch/afreiburger/biot_poplar/integration/verify6/pc/models/`). Where the two disagree, `results_round3/` is current. The verifier's own code and outputs are in `../verify/round3/` (`indep_verify.py`, probes, `checks/`).

**Reproduction of round 2.** The round-2 code was re-run end to end on poplar (`verify5/`, no PYTHONHASHSEED). All 11 stage/final models are identical to the round-2 ones (reactions, bounds, stoichiometry, GPRs). 139 of 142 tables are byte-identical; the other 3 differ only in timing (`seconds`, meta). The stage table reproduces exactly.

### Fix applied: the cysteine route (clear-cut; Pc-only; gene-supported)
The round-2 model could not make cysteine at all (`max de novo L-Cys = 0`). Growth on the simulation medium, 0.415183, was capped by cysteine import. This was not a missing pathway. Three defects split the route:
1. **Namespace split.** CGL r-0339 (gene_10216, K01758) and CBL r-0337 consume the custom 'L-cystathionine' `s-0888_c0`. Nothing in the Phchr4_2 draft makes `s-0888_c0`; CBS rxn00953 makes ModelSEED `cpd00424_c0`. (The Caecom1 draft has the custom CBS copy r-0338 that bridges this; Phchr4_2 does not.) CBS serine-sulfhydrase r910 (gene_3731, K01697) consumes the custom 'Hydrogen sulfide' `m252_c0`, which has 1 reaction. It should consume `cpd00239_c0`, which sulfite reductase rxn34008 makes.
2. **F3 restricted ATP sulfurylase rxn00379_c0 to DB '<'** (APS + PPi -> ATP + sulfate). That removed the only sulfate -> sulfide entry, although MET3 (K00958 gene_4620, gene_4973), MET14 (K00860 gene_4828), MET16 (K00390 gene_1101) and MET10 (K00381 gene_3617) are all present. The round-2 `diagnostics/sulfate_probe.py` opened rxn00379 alone. That could not help while r910 and CGL were on the dead custom species, so its conclusion ("not the cause") was wrong.
3. **MET17 O-acetylhomoserine sulfhydrylase was missing from the draft** (propagation gap): gene_2824 K01740 rank 1 (score/threshold 1.778), gene_7816 K01740 (1.704).

Changes in `pc_full.py`, all logged in `results_round3/s1_sulfur_route_fixes.tsv` and `s1_direction_layers.tsv` (layer `pc_correction(round3)`):
- `sulfur_route_fixes` (s1, before `restore_directions`): `s-0888_c0 -> cpd00424_c0` in r-0337 and r-0339; `m252_c0 -> cpd00239_c0` in r910.
- It also adds `rxn00952_c0` (MET17, Fungi template and DB direction '>') with GPR `gene_2824 or gene_7816`.
- `PC_DB_WHITELIST["rxn00379"]` (Pc-only, with justification) and `PC_CORRECTIONS`: rxn00379_c0 runs APS-forming, and only when it has a GPR. The shared `DB_DIRECTION_WHITELIST` is unchanged, so Caecom1, which has no MET3 gene, is not affected.

**Effect** (`results_round3/`, un-fitted, no benchmark used):

| | round 2 (`results/`) | round 3 (`results_round3/`) |
|---|---|---|
| ATP matrix glc CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO / anaer / no C; acetate | 30 / 22 / 13.5 / 5.5 / 2 / 0; 8 / 5 / 2 / 0 | identical |
| audits, every stage s1–s9 (ATP-nothing, redox, O2/H2O2 O2-closed) | 0/36, 0/96, 0/30 | 0/36, 0/96, 0/30 |
| non-whitelisted DB-direction violations (chain count) | 1 (rxn09417_m0) | 1 (rxn09417_m0) |
| growth, simulation medium (h-1) | 0.415183 (L-Cys import-capped) | **0.612993** (now L-Trp / niacin import-limited, `s7_growth_limiting_exchanges.tsv`) |
| growth, vitamin-open gapfill medium | 0.415183 | 0.711416 |
| L-Cys / L-Met essential on the simulation medium | yes / no | **no / no** |
| max de novo L-Cys (Cys, cystine, GSH closed) | 0 | 12.39 (12.37 with every gene-less non-transport reaction blocked) |
| gapfill additions s6 / s7 | 33 / 2 | 33 / 2 (set changed: −rxn00910, rxn00970, rxn01611; +rxn00959, rxn01039, rxn04954) |
| max non-growth ATP, gas not limiting: blank / cellulose / GFCA / SACA | 312.7 / 612.7 / 756.7 / 808.7 | identical |
| GIMME inconsistency: blank / SACA / GFCA / cellulose | 12.67 / 10.07 / 1.88 / 1.02 | 16.45 / 13.11 / 2.76 / 1.56 (same order: SACA ≈ blank, GFCA ≈ cellulose) |
| V1 vitamin cases (`s7_V1_vitamin_cases_annotated.tsv`) | as before | unchanged |

Amino acids still required from the medium: Pro, Lys, Ile, Phe, Tyr, Arg, His and Trp (`../verify/round3/checks/v6Pc_aa_probe.txt`). Pro, Lys, Ile and His cannot be made even by the all-reversible s0 draft, so these are draft-level gaps, not direction errors. This is still the most important open issue.

### Independent audits (verifier's own code, `../verify/round3/indep_verify.py`; round-2 final and round-3 final)
All of these pass on both models:
- **Energy and redox creation from nothing:** 244 tests, 0 fail. ATP/GTP/UTP/CTP/PPi/acetyl-CoA, NAD(P)H/FADH2/FMNH2, all quinol pools, cyt c, Fd, H2 and GSH, in every compartment; O2 closed or open, H+ closed or open.
- **O2/H2O2/O2- creation with O2 closed:** 60 tests, 0 fail, in every compartment, both on the simulation medium and with every uptake open.
- **O2 open, at the growth optimum:** no non-catalase reaction makes O2. Catalase makes exactly half of the H2O2 from O2-consuming oxidases (round 3: 0.02805 vs 0.05611). Maximum net O2 secretion is 0.
- **Flux against the DB direction:** checked with a separate matcher that tries every compartment assignment and is tolerant of H2O. The only anti-DB fluxes at the optimum are the whitelisted rxn00781, rxn01022 and rxn03063, plus (round 3) the Pc-only rxn00379 and rxn34008. The matchers never disagree.
- **ATP per carbon, every exchange:** 665 exchanges, aerobic and anaerobic. No substrate exceeds glucose's 2.5 ATP per electron pair aerobic or 0.17 anaerobic.
- **Latent loops:** no-carbon ATP is 0 with MPC present, also after adding free c0<->m0 uniports of 20 metabolites. Making Cyb2 reversible brings back 750 (1000 with a pyruvate uniport), which confirms Cyb2's direction is what closes the loop.
- **CFCMM validation:** `run_atp_tests.py --only validate` reproduces 30/22/12/4/2/0/8.25.
- **F1 enumeration:** `hydrolysis_rule_audit.py` re-run gives byte-identical tables. On the final model, none of the 65 one-directional H2O-consuming reactions without a class-3 EC is a condensation run backwards.

### Judgment calls found by the round-3 verifier (not applied)
1. **The AOX rows (13.5 / 5.5) depend on a mis-assigned GPR.** The bypass is: cytosolic NAD-L-LDH rxn00499_c0 (pyruvate + NADH -> L-lactate), lactate carrier r-1379_m0 (gene_8144), Cyb2 rxn00145_m0, then CIV. rxn00499_c0's only gene, gene_10045, is KOfam **K00467 lactate 2-monooxygenase** (EC 1.13.12.4), not an NAD-dependent L-LDH. Phchr4_2 has no K00016 gene. With rxn00499_c0 removed, the rows are 12.0 / 4.0 and growth is unchanged (`checks/v6Pc_ldh_whatif.txt`). The round-2 claim "physiological and gene-supported" is therefore not supported by the annotation.
2. **Glycogen carbon convention.** bio1 takes 0.3479 mmol of glycogen as C24H42O21. Every glycogen-forming reaction makes one C24 unit from one glucosyl unit (rxn13300, rxn13297 in the fixer run, custom r0217 in round 3). The chain's `carbon_residual` counts glycogen as one unit (`glycogen_as_unit=True`), so it reports 0.02. Counting the formula as written, 3.81 of 25.96 C-mmol/gDW/h (14.7 %) is created at the optimum. Either the bio1 mass or the carbon cost is wrong by that amount. Growth itself is not carbon-limited, and rebalancing changes it by 0 (`checks/polymer_probe_both.txt`). Product and CO2 yields are affected.
3. **rxn09566_c0 (DB 'pyridoxal oxidase', 0.5 O2 <=> 2 H2O2):** in its allowed direction it makes O2 from H2O2, i.e. it acts as an extra catalase. It consumes oxidising equivalents, so it cannot create oxidant, and it carries no flux. The real PNPOx (gene_8343, K00275) is PMP + O2 + H2O -> PLP + NH3 + H2O2. Replacing or blocking it is a one-line choice.
4. **rxn01360_c0 (dihydroorotate + O2 -> H2O2) has gene_4072 = K00254**, the class-2 quinone-dependent mitochondrial DHODH. The O2/H2O2 form is a template artefact and supplies most of the H2O2 at the optimum.
5. **9 gapfilled gene-less reactions carry flux although a rank-1 KOfam gene exists for their EC** (sterol, heme, ketone and Q steps: rxn01454, rxn01607, rxn04147, rxn07325, rxn03913, rxn02304, rxn03894, rxn00991, rxn00290; `checks/scan_v6Pc.tsv`). `posthoc.py` reports them as post-hoc evidence (`results_round3/s6_gapfilled_reactions_kofam.tsv`). V1-style pre-gapfill gene-supported additions could cover them, as was done for vitamins.
6. The `pantothenate_CoA` case says "gene-supported". Pantothenate is, but CoA from pantothenate still needs gene-less PanK rxn12510_c0 and PPAT rxn02175_c0. Phchr4_2 has no KOfam gene for EC 2.7.1.33 or 2.7.7.3.
7. 7,213 of the 9,221 metabolites in the final JSON are orphans (no reaction). Prune them before any KBase export.
8. Not part of the deliverable: `atp_harness/selftest.py` reads the 2026-11-13 00:55 (pre-F1) fixture JSONs, so its 15/15 says nothing about F1 on the 255060 fixture path. A fixture re-run with the current code is in `../verify/round3/atp_harness_all/` (un-fitted E: 31 / 25 / 16 / 11; pre-graft glucose anaerobic 4 vs 3.5 before).

