# ATP-yield harness results

All values: mmol ATP hydrolysed (c0) per mmol carbon source taken up, CFCMM ATP-test medium (H2O, Pi, CO2, H+, NH3, sulfate, Fe2+, Na+, K+ open both ways; carbon fixed at 1; O2 only aerobic). 1000 = capped/unbounded.

## A. Validation on CFCMM 251530/2/2 (and the S11-derived template)

| model | variant | condition | ATP/C | paper | reproduced |
|---|---|---|---|---|---|
| CFCMM_251530/2/2 | CI(full CFCMM) | glucose_aerobic | 30 | 30 | True |
| CFCMM_251530/2/2 | CI(full CFCMM) | glucose_anaerobic | 2 | 2 | True |
| CFCMM_251530/2/2 | CI(full CFCMM) | no_carbon_aerobic | 0 | 0 | True |
| CFCMM_251530/2/2 | CI(full CFCMM) | acetate_aerobic | 8.25 | 8.25 | True |
| CFCMM_251530/2/2 | CI(full CFCMM) | acetate_anaerobic | 0 | 0 | True |
| CFCMM_251530/2/2 | noCI | glucose_aerobic | 22 | 22 | True |
| CFCMM_251530/2/2 | noCI_noTH | glucose_aerobic | 22 | 22 | True |
| CFCMM_251530/2/2 | AOX_CIIIko | glucose_aerobic | 12 | 12 | True |
| CFCMM_251530/2/2 | noCI_AOX_CIIIko | glucose_aerobic | 4 | 4 | True |
| CFCMM_from_S11.mstemplate | CI(full CFCMM) | glucose_aerobic | 30 | 30 | True |
| CFCMM_from_S11.mstemplate | CI(full CFCMM) | glucose_anaerobic | 2 | 2 | True |
| CFCMM_from_S11.mstemplate | CI(full CFCMM) | no_carbon_aerobic | 0 | 0 | True |
| CFCMM_from_S11.mstemplate | CI(full CFCMM) | acetate_aerobic | 8.25 | 8.25 | True |
| CFCMM_from_S11.mstemplate | CI(full CFCMM) | acetate_anaerobic | 0 | 0 | True |
| CFCMM_from_S11.mstemplate | noCI | glucose_aerobic | 22 | 22 | True |
| CFCMM_from_S11.mstemplate | noCI_noTH | glucose_aerobic | 22 | 22 | True |
| CFCMM_from_S11.mstemplate | AOX_CIIIko | glucose_aerobic | 12 | 12 | True |
| CFCMM_from_S11.mstemplate | noCI_AOX_CIIIko | glucose_aerobic | 4 | 4 | True |

## Phch4_2

Reactions: 2835. KBase `direction` field counts: {'=': 2036, '<=>': 108}.

| stage | glc aer | glc anaer | no C aer | acetate aer | acetate anaer |
|---|---|---|---|---|---|
| B raw (as in KBase) | 1000 | 1000 | 1000 | 0 | 0 |
| C directions restored | 1000 | 1000 | 1000 | 0 | 0 |
| C curated (audits), pre-graft | 4 | 3.5 | 0 | 0 | 0 |

ETC variants after the CFCMM graft (D), after the un-fitted mechanistic stage E (default: global m0 H+ bookkeeping + audits + PPi-energy audit, no benchmark target) and, only with --greedy, after the FITTED greedy stage E' (targets = CFCMM values):

| stage | variant | glc aer (target) | glc anaer | no C aer | acetate aer* | acetate anaer* |
|---|---|---|---|---|---|---|
| D graft+audits | CI | 32 (30) | 2.41667 | 0 | n/a | n/a |
| D graft+audits | noCI | 26 (22) | 2.06897 | 0 | n/a | n/a |
| D graft+audits | AOX_CIIIko | 16 (12) | 2.41667 | 0 | n/a | n/a |
| D graft+audits | noCI_AOX_CIIIko | 11 (4) | 2.06897 | 0 | n/a | n/a |
| E' greedy FITTED (--greedy) | CI | 30.5 (30) | 2 | 0 | 9.25 | 0 |
| E' greedy FITTED (--greedy) | noCI | 22.5 (22) | 2 | 0 | 7.75 | 0 |
| E' greedy FITTED (--greedy) | AOX_CIIIko | 12.5 (12) | 2 | 0 | 3.25 | 0 |
| E' greedy FITTED (--greedy) | noCI_AOX_CIIIko | 4.5 (4) | 2 | 0 | 1.75 | 0 |

*acetate after adding, TEST-ONLY, the CFCMM acetate module (every CFCMM reaction on cpd00029 absent from the model: ACtr_c0 uptake, c0<->m0 transport, ACS) PLUS the CFCMM inorganic pyrophosphatase rxn00001 (absent from the draft); the draft itself has no acetate uptake route (0 = substrate not catabolized). See E_*_acetate_with_testonly_transport.tsv.

H-fixed model (`Phch4_2_curated_grafted_Hfix.json`): matrix H-unbalanced route reactions rebalanced ['rxn00616_m0', 'rxn00097_m0'] and acetate-route greedy constraints [('rxn00379_c0', 'forbid_reverse'), ('rxn00506_m0', 'forbid_reverse')] (see E_*_Hfix_changes.tsv):

| variant | glc aer (target) | glc anaer | no C aer | acetate aer* (CFCMM) | acetate anaer* |
|---|---|---|---|---|---|
| CI | 30 (30) | 2 | 0 | 8.25 (8.25) | 0 |
| noCI | 22 (22) | 2 | 0 | 5.25 (5.25) | 0 |
| AOX_CIIIko | 12 (12) | 2 | 0 | 2.25 (2.25) | 0 |
| noCI_AOX_CIIIko | 4 (4) | 2 | 0 | 0 (0) | 0 |

Graft counts: {'added': 9, 'replaced': 1, 'quinone': 30, 'quarantined': 25, 'constrained': 0, 'support_transport': 4, 'new_metabolites': 0, 'missing_in_cfcmm': 0}

Direction rules applied: {'none(left reversible)': 1425, 'metacyc_token:L2R': 158, 'hydrolysis_rule:general_hydrolase': 134, 'fungi_template_12998/5/7:>': 88, 'etc_redox_rule': 75, 'pump_rule:adenylation(ATP->AMP+PPi)': 65, 'hydrolysis_rule': 63, 'cfcmm_251530/2/2': 63, 'fungi_template_12998/5/7:<': 21, 'pump_rule:NTP-hydrolysis-coupled_transport': 20, 'cfcmm_251530/2/2(stored reversed)': 12, 'pump_rule:mito_F1Fo_synthesis_direction': 7, 'metacyc_token:R2L': 7, 'cfcmm:stoichiometry_differs': 4}

## Caesom1

Reactions: 2471. KBase `direction` field counts: {'=': 1679, '<=>': 101}.

| stage | glc aer | glc anaer | no C aer | acetate aer | acetate anaer |
|---|---|---|---|---|---|
| B raw (as in KBase) | 1000 | 1000 | 1000 | 0 | 0 |
| C directions restored | 1000 | 1000 | 1000 | 0 | 0 |
| C curated (audits), pre-graft | 0 | 0 | 0 | 0 | 0 |

Direction rules applied: {'none(left reversible)': 1180, 'metacyc_token:L2R': 200, 'hydrolysis_rule:general_hydrolase': 110, 'hydrolysis_rule': 64, 'fungi_template_12998/5/7:>': 59, 'cfcmm_251530/2/2': 48, 'pump_rule:adenylation(ATP->AMP+PPi)': 47, 'etc_redox_rule': 28, 'fungi_template_12998/5/7:<': 16, 'pump_rule:NTP-hydrolysis-coupled_transport': 9, 'metacyc_token:R2L': 6, 'cfcmm_251530/2/2(stored reversed)': 6, 'pump_rule:mito_F1Fo_synthesis_direction': 4, 'cfcmm:stoichiometry_differs': 1}
