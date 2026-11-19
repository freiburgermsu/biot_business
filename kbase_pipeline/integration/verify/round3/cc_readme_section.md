## Round-3 adversarial verification (2026-11-19)
No code in this chain was changed in round 3. The verifier's code and outputs are in `../verify/round3/`.

**Reproduction and determinism.**
- The chain was re-run end to end on poplar twice with the current code, once with PYTHONHASHSEED 0 (`verify5/cc/`) and once with 4242 (`verify5/cc2/`).
- All 15 stage/final models are identical to `results/models/` in both runs: reactions, bounds, stoichiometry and GPRs.
- 35 of 39 tables are byte-identical. `CCF_stage_table.tsv`, `CCF_s7_s8_gapfill_summary.tsv` and `CCF_s7_s8_gapfill_rounds.tsv` differ only in the `seconds`/`build_s` columns, and `CCF_meta.json` only in timing.
- This closes the open issue "Determinism was not re-checked for the final Cc run". The thiamine/pantothenate case flip did not occur between these two seeds.

**Independent audits** (`../verify/round3/indep_verify.py`, all four variants) all pass:
- **Energy and redox creation:** 88 tests, 0 fail. Every NTP/PPi/acetyl-CoA/NAD(P)H/flavin/quinol/cyt c/Fd/H2/GSH pair, in every compartment, with O2 and H+ each closed or open.
- **O2/H2O2/O2- creation with O2 closed:** 28 tests, 0 fail, on the simulation medium and with every uptake open.
- **O2 opened artificially** (−100): no reaction makes or uses O2 at the optimum. Maximum net O2 secretion is 0, and there is no structural oxidant-forming direction.
- **Flux against the DB direction:** only GAPDH rxn00781 (whitelisted). There are no non-whitelisted open violations, and the independent all-compartment matcher agrees with the chain's matcher.
- **ATP per carbon, every exchange (666):** the maximum is 0.667 ATP per C, from glucose and the malto-oligosaccharides (4 ATP per hexose). No exchange without a formula gives ATP, except the cellulose pseudo-polymer `CELLU-e`: 12 ATP per unit.
- **Carbon balance at the optimum:** residual 0.024 of about 62 C-mmol/gDW/h. No flux-carrying reaction with a full formula is carbon-unbalanced.
- **Growth on the simulation medium:** 0.454549 h-1 in all four variants.

**Findings (judgment calls, not applied):**
1. **17 gapfilled gene-less reactions carry flux although a rank-1 KOfam gene exists for their EC, and no copy of the reaction carries that gene** (`../verify/round3/checks/scan_v5Cc_nn.tsv`). The strongest:
   - pantothenate precursor route: KARI rxn02186_c0 / rxn03436_c0 (gene_2920, K00053, score/threshold 6.82); acetolactate synthase rxn02185_c0 / rxn03194_c0 (gene_13851 K01653 4.97, gene_13095 K01652); DHAD rxn00898_c0 / rxn03437_c0 (gene_1766 K01687);
   - GAR synthetase rxn02895_c0 (gene_6229 K01945, 4.81) on the purine/folate route;
   - citrate synthase rxn00256_c0 (gene_680 K01647);
   - glycogen branching rxn09399_c0 (K00700);
   - Tyr and Ile aminotransferases;
   - succinyl-CoA ligase rxn00520_c0.

   So the "gapfilled gene-less (s8)" vitamin cases for folate, thiamine, riboflavin and pantothenate partly stand on reactions with genes. The Pc chain's F4 approach (KEGG-module KOs as gene-supported additions before gapfill) has not been applied here. Folate also uses c0 copies of DHPS and DHNA rxn02200_c0 / rxn02504_c0 whose gene_10388 sits on the m0 copies. That is a localisation choice.
2. **No de novo cysteine.** With Cys, cystine and GSH uptake closed, growth is 0, even with Met in the medium. CBS r-0338 and CGL r-0339 are connected, but no methyltransferase with a consumable product turns SAM into SAH, so homocysteine is 0 when biomass is not drawing. Caecom1 has no sulfate-assimilation genes. Cysteine is effectively a required medium component, which is usual for anaerobic-fungus media; state it as a model property.
3. **Spermidine stays on the gene-less homospermidine route.** Caecom1 has no K01243 (MTA nucleosidase) and no MDE1/ARD genes, so the "MTA has no sink" open issue is confirmed and not fixable from the annotation.
4. **The final model JSONs keep `bio1` as objective while `bio1` has bounds (0, 0).** Callers must set the variant objective (as `cc_full_lib.growth` does).

