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
