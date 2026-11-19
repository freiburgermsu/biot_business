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
| C curated (audits), pre-graft | 4 | 4 | 0 | 0 | 0 |

ETC variants after the CFCMM graft (D), after the un-fitted mechanistic stage E (default: global m0 H+ bookkeeping + audits + PPi-energy audit, no benchmark target) and, only with --greedy, after the FITTED greedy stage E' (targets = CFCMM values):

| stage | variant | glc aer (target) | glc anaer | no C aer | acetate aer* | acetate anaer* |
|---|---|---|---|---|---|---|
| D graft+audits | CI | 32 (30) | 2.625 | 0 | n/a | n/a |
| D graft+audits | noCI | 26 (22) | 2.06897 | 0 | n/a | n/a |
| D graft+audits | AOX_CIIIko | 16 (12) | 2.625 | 0 | n/a | n/a |
| D graft+audits | noCI_AOX_CIIIko | 11 (4) | 2.06897 | 0 | n/a | n/a |
| E un-fitted (default) | CI | 31 (30) | 2.625 | 0 | n/a | n/a |
| E un-fitted (default) | noCI | 25 (22) | 2.06897 | 0 | n/a | n/a |
| E un-fitted (default) | AOX_CIIIko | 16 (12) | 2.625 | 0 | n/a | n/a |
| E un-fitted (default) | noCI_AOX_CIIIko | 11 (4) | 2.06897 | 0 | n/a | n/a |

*acetate after adding, TEST-ONLY, the CFCMM acetate module (every CFCMM reaction on cpd00029 absent from the model: ACtr_c0 uptake, c0<->m0 transport, ACS) PLUS the CFCMM inorganic pyrophosphatase rxn00001 (absent from the draft); the draft itself has no acetate uptake route (0 = substrate not catabolized). See E_*_acetate_with_testonly_transport.tsv.

Graft counts: {'added': 9, 'replaced': 1, 'quinone': 30, 'quarantined': 25, 'constrained': 0, 'support_transport': 4, 'new_metabolites': 0, 'missing_in_cfcmm': 0}

Direction rules applied: {'none(left reversible)': 1428, 'metacyc_token:L2R': 158, 'hydrolysis_rule:general_hydrolase': 129, 'fungi_template_12998/5/7:>': 90, 'etc_redox_rule': 76, 'pump_rule:adenylation(ATP->AMP+PPi)': 65, 'hydrolysis_rule': 63, 'cfcmm_251530/2/2': 63, 'fungi_template_12998/5/7:<': 21, 'pump_rule:NTP-hydrolysis-coupled_transport': 20, 'cfcmm_251530/2/2(stored reversed)': 12, 'pump_rule:mito_F1Fo_synthesis_direction': 7, 'metacyc_token:R2L': 7, 'cfcmm:stoichiometry_differs': 3}
