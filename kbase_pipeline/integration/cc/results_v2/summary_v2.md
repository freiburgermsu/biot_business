## stage table

| stage | rxns | genes | glc ATP | glc O2 | guard | ATP0 | GTP0 | PPi0 | red | O2 | H2O2 | O2- | DBviol |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| s0_trackA_full_draft(all reversible) | 1521 | 387 | 1000.0 (unbounded(capped)) | 1000.0 (unbounded(capped)) | 1000.0 | 1000.0 | 1000.0 | 1000.0 | 1000.0 | 1000.0 | 1000.0 | 0.0 | 137 |
| s1_directions+DB+oxidant+audits | 1521 | 387 | 0.0 | 0.0 | 0.0 | 1000.0 | 1000.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s2_respiration_blocked | 1521 | 387 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s3_hydrogenosome_module | 1552 | 458 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s4_vitamin_gene_additions+kegg_modules+tetrahymanol | 1624 | 492 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s5_cazyme_layer | 1641 | 570 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s6_biomass_variants(pre-gapfill) | 1649 | 570 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s7_gapfill_vitamin_open_bio1_nosterol_noheme | 1702 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s7_gapfill_vitamin_open_bio1_nosterol_hemin | 1701 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s7_gapfill_vitamin_open_bio1_ergosterol_noheme | 1702 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s7_gapfill_vitamin_open_bio1_ergosterol_hemin | 1701 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s7_gapfill_vitamin_open_bio1_tetrahymanol_hemin | 1701 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s8_gapfill_simulation_medium_bio1_nosterol_noheme | 1717 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s8_gapfill_simulation_medium_bio1_nosterol_hemin | 1716 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s8_gapfill_simulation_medium_bio1_ergosterol_noheme | 1717 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s8_gapfill_simulation_medium_bio1_ergosterol_hemin | 1716 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |
| s8_gapfill_simulation_medium_bio1_tetrahymanol_hemin | 1717 | 578 | 4.0 | 4.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0 |

## final growth (s8 rows)

| variant | gapfill | sim |
|---|---|---|
| ergosterol_hemin | 0.456050736 | 0.451940619 |
| ergosterol_noheme | 0.457187414 | 0.453056859 |
| nosterol_hemin | 0.456050736 | 0.451940619 |
| nosterol_noheme | 0.457187414 | 0.453056859 |
| tetrahymanol_hemin | 0.455036781 | 0.450542911 |

## s7 growth

| variant | gapfill | sim |
|---|---|---|
| ergosterol_hemin | 0.456050736 | 0.000142655 |
| ergosterol_noheme | 0.457187414 | 0.000142655 |
| nosterol_hemin | 0.456050736 | 0.000142655 |
| nosterol_noheme | 0.457187414 | 0.000142655 |
| tetrahymanol_hemin | 0.455036781 | 0.000142655 |

## s9 acceptance

| index | ergosterol_hemin | ergosterol_noheme | nosterol_hemin | nosterol_noheme | tetrahymanol_hemin |
|---|---|---|---|---|---|
| ATP-per-carbon scan (every C-containing e0 exchange, anaerobic, uptake 1) | 0.6667 | 0.6667 | 0.6667 | 0.6667 | 0.6667 |
| ATP/GTP/PPi from nothing, every compartment, H+ open/closed, O2 closed/offered (max) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| H2O2 production, O2/H2O2/O2- exchange closed, every compartment (2 media) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| O2 production, O2/H2O2/O2- exchange closed, every compartment (2 media) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| STRICT carbon balance at max growth, simulation medium (C atoms as written; no unit allowance)  | 0.0 | -0.0 | 0.0 | 0.0 | 0.0 |
| carbon balance at max growth, simulation medium (C_in - C_out - mu x biomass C) | -0.0 | -0.0 | -0.0 | 0.0 | -0.0 |
| carbon created by C-unbalanced reactions at max growth (pFBA, simulation medium) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| electron creation: no carbon + 10 free ATP (H2/formate/acetate/ethanol/succinate/D-lactate) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| growth on inorganic ions only (no CO2, no organics) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| net O2 production with O2 uptake open (max net O2 secretion, biomass closed; and max O2 export  | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| reactions open in a DB-forbidden direction (excl. whitelist) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| reductant drains (NAD(P)H, quinols, FADH2, reduced Fd) + H2/formate export, no carbon, every co | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| superoxide production, O2/H2O2/O2- exchange closed, every compartment (2 media) [v2] | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 |
| tetrahymanol route (C-5): O2-free synthesis, nothing from nothing, ATP cost >= 0, no reductant  | nan | nan | nan | nan | 0.0 |

## strict carbon

| biomass | growth | C_in | C_out | C_biomass | residual | C_unbalanced_reactions_with_flux |
|---|---|---|---|---|---|---|
| bio1_nosterol_noheme | 0.453056859 | 61.254925 | 46.636397 | 14.618528 | 0.0 |  |
| bio1_nosterol_hemin | 0.451940619 | 61.325683 | 46.667927 | 14.657756 | 0.0 |  |
| bio1_ergosterol_noheme | 0.453056859 | 62.173712 | 46.636397 | 15.537314 | -0.0 |  |
| bio1_ergosterol_hemin | 0.451940619 | 62.242206 | 46.667927 | 15.574278 | 0.0 |  |
| bio1_tetrahymanol_hemin | 0.450542911 | 61.320212 | 46.640207 | 14.680005 | 0.0 |  |

## O2 open

| biomass | max_net_O2_secretion_biomass_closed | growth_O2_open | O2_exchange_FVA_min_at_max_growth | O2_exchange_FVA_max_at_max_growth |
|---|---|---|---|---|
| bio1_nosterol_noheme | 0.0 | 0.453056859 | 0.0 | 0.0 |
| bio1_nosterol_hemin | 0.0 | 0.451940619 | 0.0 | 0.0 |
| bio1_ergosterol_noheme | 0.0 | 0.453056859 | 0.0 | 0.0 |
| bio1_ergosterol_hemin | 0.0 | 0.451940619 | 0.0 | 0.0 |
| bio1_tetrahymanol_hemin | 0.0 | 0.450542911 | 0.0 | 0.0 |

## tetrahymanol route checks

| test | value | expected | pass | detail |
|---|---|---|---|---|
| 1 max tetrahymanol demand, simulation medium, O2/H2O2/O2- exchanges closed | 0.726369 | > 0 | True | O2/H2O2/O2- reactions in the pFBA route: none; route key steps: rxn00178_c0 rxn00498_c0 rxn00829_c0 rxn00830_c0 rxn01213_c0 rxn01466_c0 rxn01501_c0 rxn02064_c0 rxn02322_c0 rxn28880_c0 rxn30701_c0 |
| 1b O2-dependent reactions carrying flux in that route | 0 | 0 | True |  |
| 2 tetrahymanol demand with no carbon source (inorganic ions, H2O, H+ only) | 0.0 | 0 | True |  |
| 3 ATP per glucose (anaerobic, CFCMM test) with tetrahymanol demand 0 / 0.01 per glucose | 4.0 / 3.46 | second <= first (route costs ATP) | True | ATP cost per tetrahymanol = 54.0 mol ATP/mol (from the yield difference) |
| 4 NADH / NADPH / reduced-Fd drain (c0, m0) with no carbon, tetrahymanol route open | 0.0 | 0 | True |  |

## vitamin cases

| vitamin | ergosterol_hemin | ergosterol_noheme | nosterol_hemin | nosterol_noheme | tetrahymanol_hemin |
|---|---|---|---|---|---|
| biotin | uptake only | uptake only | uptake only | uptake only | uptake only |
| folate | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) |
| nicotinate_NAD | genes + added reactions (s4) | genes + added reactions (s4) | genes + added reactions (s4) | genes + added reactions (s4) | genes + added reactions (s4) |
| pantothenate_CoA | genes + s4 additions + gapfilled with KOfam GPR (s7) [KOfam GPR via a secondary EC of a multi-EC DB record: rxn00346_c0] | genes + s4 additions + gapfilled with KOfam GPR (s7) [KOfam GPR via a secondary EC of a multi-EC DB record: rxn00346_c0] | genes + s4 additions + gapfilled with KOfam GPR (s7) [KOfam GPR via a secondary EC of a multi-EC DB record: rxn00346_c0] | genes + s4 additions + gapfilled with KOfam GPR (s7) [KOfam GPR via a secondary EC of a multi-EC DB record: rxn00346_c0] | genes + s4 additions + gapfilled with KOfam GPR (s7+s8) [KOfam GPR via a secondary EC of a multi-EC DB record: rxn00346_c0] |
| pyridoxal | genes (draft route) | genes (draft route) | genes (draft route) | genes (draft route) | genes (draft route) |
| riboflavin | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) |
| thiamine | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) | gapfilled gene-less (s8) |

## vitamin route counts (all open pFBA route; s4 / s7 KOfam / s8 KOfam / s7 gene-less / s8 gene-less)

| vitamin | ergosterol_hemin | ergosterol_noheme | nosterol_hemin | nosterol_noheme | tetrahymanol_hemin |
|---|---|---|---|---|---|
| biotin | 0 / 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 / 0 |
| folate | 9 / 0 / 0 / 1 / 5 | 9 / 0 / 0 / 1 / 5 | 9 / 0 / 0 / 1 / 5 | 9 / 0 / 0 / 1 / 5 | 9 / 0 / 0 / 1 / 5 |
| nicotinate_NAD | 10 / 0 / 0 / 4 / 2 | 10 / 0 / 0 / 5 / 2 | 10 / 0 / 0 / 4 / 2 | 10 / 0 / 0 / 5 / 2 | 10 / 0 / 0 / 4 / 2 |
| pantothenate_CoA | 10 / 4 / 0 / 5 / 2 | 10 / 4 / 0 / 6 / 2 | 10 / 4 / 0 / 5 / 2 | 10 / 4 / 0 / 6 / 2 | 10 / 3 / 1 / 5 / 2 |
| pyridoxal | 4 / 0 / 0 / 2 / 2 | 4 / 0 / 0 / 3 / 2 | 4 / 0 / 0 / 2 / 2 | 4 / 0 / 0 / 3 / 2 | 4 / 0 / 0 / 2 / 2 |
| riboflavin | 9 / 0 / 0 / 3 / 3 | 9 / 0 / 0 / 3 / 3 | 9 / 0 / 0 / 3 / 3 | 9 / 0 / 0 / 3 / 3 | 9 / 0 / 0 / 3 / 3 |
| thiamine | 5 / 0 / 0 / 2 / 7 | 5 / 0 / 0 / 2 / 7 | 5 / 0 / 0 / 2 / 7 | 5 / 0 / 0 / 2 / 7 | 5 / 0 / 0 / 2 / 7 |

## vitamin routes, tetrahymanol variant

| vitamin | route_s4_added | route_gapfill_kofam_gpr | route_gapfill_geneless |
|---|---|---|---|
| folate | rxn00190_c0;rxn00905_c0;rxn00916_c0;rxn02200_c0;rxn02504_c0;rxn02895_c0;rxn03167_c0;rxn05114_c0;rxn05115_c0 |  | rxn03136_c0;rxn00196_c0;rxn01257_c0;rxn01307_c0;rxn01633_c0;rxn03841_c0 |
| thiamine | rxn00190_c0;rxn00905_c0;rxn02305_c0;rxn02484_c0;rxn02895_c0 |  | rxn05145_c0;rxn05237_c0;rxf00076_c0;rxf00235_c0;rxf11419_c0;rxn00438_c0;rxn00508_c0;rxn01204_c0;rxn08131_c0 |
| riboflavin | rxn00190_c0;rxn00300_c0;rxn00905_c0;rxn00916_c0;rxn02895_c0;rxn03080_c0;rxn05039_c0;rxn05114_c0;rxn05115_c0 |  | rxn00800_c0;rxn03136_c0;rxn05145_c0;rxn00048_c0;rxn02475_c0;rxn05040_c0 |
| pantothenate_CoA | rxn00100_c0;rxn00190_c0;rxn00198_c0;rxn00256_c0;rxn00905_c0;rxn02341_c0;rxn02895_c0;rxn05114_c0;rxn05115_c0;rxn12512_c0 | rxn00898_c0;rxn02185_c0;rxn02186_c0;rxn00346_c0 | rxn00800_c0;rxn00973_c0;rxn03136_c0;rxn05145_c0;rxn05237_c0;rxn00508_c0;rxn01204_c0 |
| pyridoxal | rxn00190_c0;rxn00198_c0;rxn00256_c0;rxn00905_c0 |  | rxn00973_c0;rxn05145_c0;rxn00508_c0;rxn01204_c0 |
| biotin |  |  |  |
| nicotinate_NAD | rxn00190_c0;rxn00198_c0;rxn00256_c0;rxn00905_c0;rxn02155_c0;rxn02895_c0;rxn02988_c0;rxn05114_c0;rxn05115_c0;rxn08168_c0 |  | rxn00800_c0;rxn00973_c0;rxn03136_c0;rxn05145_c0;rxn00508_c0;rxn01204_c0 |

## gapfill summary

| biomass | stage | status | n_added | n_kofam_gpr_attached(C-4b) | growth_after_simulation_medium | growth_after_gapfill_medium |
|---|---|---|---|---|---|---|
| bio1_nosterol_noheme | s7 | solved | 53 | 10 | 0.000142655 | 0.457187414 |
| bio1_nosterol_hemin | s7 | solved | 52 | 10 | 0.000142655 | 0.456050736 |
| bio1_ergosterol_noheme | s7 | solved | 53 | 10 | 0.000142655 | 0.457187414 |
| bio1_ergosterol_hemin | s7 | solved | 52 | 10 | 0.000142655 | 0.456050736 |
| bio1_tetrahymanol_hemin | s7 | solved | 52 | 9 | 0.000142655 | 0.455036781 |
| bio1_nosterol_noheme | s8 | solved | 15 | 0 | 0.453056859 | 0.457187414 |
| bio1_nosterol_hemin | s8 | solved | 15 | 0 | 0.451940619 | 0.456050736 |
| bio1_ergosterol_noheme | s8 | solved | 15 | 0 | 0.453056859 | 0.457187414 |
| bio1_ergosterol_hemin | s8 | solved | 15 | 0 | 0.451940619 | 0.456050736 |
| bio1_tetrahymanol_hemin | s8 | solved | 16 | 1 | 0.450542911 | 0.455036781 |

## C-4b attachments

| stage | reaction | db_ec | gpr_after | evidence | multi_ec_flag | variants |
|---|---|---|---|---|---|---|
| s7 | rxn00137_c0 | 3.1.3.7 | gene_7693 | gene_7693:K01082@1.447(rank1,EC 3.1.3.7) |  | all 5 |
| s7 | rxn00306_c0 | 6.2.1.4 | gene_3139 or gene_5864 or gene_6874 | gene_3139:K01899@1.066(rank2,EC 6.2.1.4);gene_5864:K01900@1.213(rank1,EC 6.2.1.4);gene_6874:K01899@1.059(rank2,EC 6.2.1.4) |  | ergosterol_hemin,nosterol_hemin,tetrahymanol_hemin |
| s7 | rxn00346_c0 | 4.1.1.11;4.1.1.15 | gene_1073 | gene_1073:K01580@1.132(rank1,EC 4.1.1.15) | multi-EC DB record: matched 4.1.1.15 of 4.1.1.11;4.1.1.15 (the gene's KO is defined for the matched EC; activity on this reaction's substrate is an inference) | ergosterol_hemin,ergosterol_noheme,nosterol_hemin,nosterol_noheme |
| s7 | rxn00520_c0 | 6.2.1.4 | gene_3139 or gene_5864 or gene_6874 | gene_3139:K01899@1.066(rank2,EC 6.2.1.4);gene_5864:K01900@1.213(rank1,EC 6.2.1.4);gene_6874:K01899@1.059(rank2,EC 6.2.1.4) |  | ergosterol_noheme,nosterol_noheme |
| s7 | rxn00527_c0 | 2.6.1.1;2.6.1.5;2.6.1.57;2.6.1.9 | gene_2673 or gene_13394 | gene_2673:K14454@1.046(rank1,EC 2.6.1.1);gene_13394:K00817@1.034(rank1,EC 2.6.1.9) | multi-EC DB record: matched 2.6.1.1,2.6.1.9 of 2.6.1.1;2.6.1.5;2.6.1.57;2.6.1.9 (the gene's KO is defined for the matched EC; activity on this reaction's substrate is an inference) | all 5 |
| s7 | rxn00605_c0 | 2.4.1.15 | gene_782 or gene_1606 or gene_3355 or gene_11969 or gene_13576 | gene_782:K00697@1.320(rank1,EC 2.4.1.15);gene_1606:K16055@1.066(rank1,EC 2.4.1.15);gene_3355:K16055@1.030(rank1,EC 2.4.1.15);gene_11969:K00697@1.391(rank1,EC 2.4.1.15);gene_13576:K16055@1.259(rank1,EC 2.4.1.15) |  | all 5 |
| s7 | rxn00898_c0 | 4.2.1.9 | gene_1766 | gene_1766:K01687@1.600(rank1,EC 4.2.1.9) |  | all 5 |
| s7 | rxn02185_c0 | 2.2.1.6 | gene_9762 or gene_13095 or gene_13851 | gene_9762:K01652@1.282(rank1,EC 2.2.1.6);gene_13095:K01652@1.471(rank1,EC 2.2.1.6);gene_13851:K01653@4.971(rank1,EC 2.2.1.6) |  | all 5 |
| s7 | rxn02186_c0 | 1.1.1.86 | gene_2920 | gene_2920:K00053@6.823(rank1,EC 1.1.1.86) |  | all 5 |
| s7 | rxn06023_c0 | 2.7.8.7 | gene_6456 or gene_7066 | gene_6456:K00997@1.129(rank3,EC 2.7.8.7);gene_7066:K00997@1.137(rank3,EC 2.7.8.7) |  | all 5 |
| s7 | rxn09399_c0 | 2.4.1.18 | gene_917 or gene_6787 or gene_6789 | gene_917:K00700@2.516(rank1,EC 2.4.1.18);gene_6787:K00700@2.530(rank1,EC 2.4.1.18);gene_6789:K00700@2.304(rank1,EC 2.4.1.18) |  | all 5 |
| s8 | rxn00346_c0 | 4.1.1.11;4.1.1.15 | gene_1073 | gene_1073:K01580@1.132(rank1,EC 4.1.1.15) | multi-EC DB record: matched 4.1.1.15 of 4.1.1.11;4.1.1.15 (the gene's KO is defined for the matched EC; activity on this reaction's substrate is an inference) | tetrahymanol_hemin |

## module pass decisions

decision
present                       94
missing_no_gene               50
not_in_fungi_template         41
ADD_gene_supported            29
ADD_localisation_duplicate    11
NOT_added                      2
excluded                       2
| group | reaction | decision | model_ids | genes | kegg_modules | direction_rule | bounds_after_s4_rules | name |
|---|---|---|---|---|---|---|---|---|
| aa_Arg | rxn00192 | ADD_localisation_duplicate | rxn00192_c0 | gene_7878 | M00028;M00845 | fungi_template:> | (0.0, 1000.0) | acetyl-CoA:L-glutamate N-acetyltransferase |
| aa_Arg | rxn01636 | ADD_localisation_duplicate | rxn01636_c0 | gene_7878 | M00028 | kegg_module_direction:M00028:R00669 R02282 C00437 -> C00077 | (0.0, 1000.0) | N2-Acetyl-L-ornithine:L-glutamate N-acetyltransferase |
| aa_Arg | rxn01917 | ADD_gene_supported | rxn01917_c0 | gene_1739 gene_16704 | M00028;M00845 | kegg_module_direction:M00028:R02649 C00624 -> C04133 | (0.0, 1000.0) | ATP:N-acetyl-L-glutamate 5-phosphotransferase |
| aa_Arg | rxn02465 | ADD_gene_supported | rxn02465_c0 | gene_1739 gene_16704 | M00028;M00845 | fungi_template:< | (-1000.0, 0.0) | N-acetyl-L-glutamate-5-semialdehyde:NADP+ 5-oxidoreductase (phosphryla |
| aa_Glu | rxn00198 | ADD_localisation_duplicate | rxn00198_c0 | gene_3000 | M00010 | kegg_module_direction:M00010:R01899 R00268 R00267 R00709 C00 | (0.0, 1000.0) | Isocitrate:NADP+ oxidoreductase (decarboxylating) |
| aa_Glu | rxn00256 | ADD_gene_supported | rxn00256_c0 | gene_680 | M00010 | fungi_template:< | (-1000.0, 0.0) | acetyl-CoA:oxaloacetate C-acetyltransferase (thioester-hydrolysing) |
| aa_Glu | rxn00505 | ADD_gene_supported | rxn00505_c0 | gene_3000 | M00010 | fungi_template:> | (0.0, 1000.0) | Isocitrate:NAD+ oxidoreductase (decarboxylating) |
| aa_His | rxn02160 | ADD_gene_supported | rxn02160_c0 | gene_3237 | M00026 | fungi_template:> | (0.0, 1000.0) | L-Histidinol-phosphate phosphohydrolase |
| aa_His | rxn02320 | ADD_gene_supported | rxn02320_c0 | gene_13394 | M00026 | reversible (aminotransferase EC 2.6.1.-: module direction no | (-1000.0, 1000.0) | 5-Amino-2-oxopentanoate:2-oxoglutarate aminotransferase |
| aa_His | rxn02835 | ADD_gene_supported | rxn02835_c0 | gene_1915 | M00026 | kegg_module_direction:M00026:R04037 C02741 -> C04896 | (0.0, 1000.0) | 1-(5-phospho-D-ribosyl)-AMP 1,6-hydrolase |
| aa_His | rxn03135 | ADD_gene_supported | rxn03135_c0 | gene_12640 | M00026 | fungi_template:< | (-1000.0, 0.0) | R04558 |
| aa_Ile | rxn00737 | ADD_localisation_duplicate | rxn00737_c0 | gene_1532 gene_8464 | M00570 | fungi_template:> | (0.0, 1000.0) | L-threonine ammonia-lyase (2-oxobutanoate-forming) |
| aa_Ile | rxn01575 | ADD_gene_supported | rxn01575_c0 | gene_1622 | M00570 | reversible (aminotransferase EC 2.6.1.-: module direction no | (-1000.0, 1000.0) | L-Isoleucine:2-oxoglutarate aminotransferase |
| aa_Ile | rxn03435 | ADD_localisation_duplicate | rxn03435_c0 | gene_2920 | M00570 | kegg_module_direction:M00570:R05068 C14463 -> C06007 | (-1000.0, 0.0) | (R)-2,3-Dihydroxy-3-methylpentanoate:NADP+ oxidoreductase (isomerizing |
| aa_Ile | rxn03436 | ADD_gene_supported | rxn03436_c0 | gene_2920 | M00570 | kegg_module_direction:M00570:R05069 C06006 -> C14463 | (0.0, 1000.0) | (S)-2-Aceto-2-hydroxybutanoate:NADP+ oxidoreductase (isomerizing) |
| aa_Ile | rxn03437 | ADD_gene_supported | rxn03437_c0 | gene_1766 | M00570 | fungi_template:> | (0.0, 1000.0) | (R)-2,3-Dihydroxy-3-methylpentanoate hydro-lyase |
| aa_Ile | rxn08043 | ADD_localisation_duplicate | rxn08043_c0 | gene_9762 gene_13095 gene_13851 | M00570 | kegg_module_direction:M00570:R08648 C00109 -> C06006 | (0.0, 1000.0) | pyruvate:2-oxobutanoate acetaldehydetransferase (decarboxylating) |
| aa_Lys | rxn00202 | ADD_gene_supported | rxn00202_c0 | gene_6865 gene_12108 | M00030;M00433 | fungi_template:< | (-1000.0, 0.0) | acetyl-CoA:2-oxoglutarate C-acetyltransferase (thioester-hydrolysing,  |
| aa_Lys | rxn01419 | ADD_gene_supported | rxn01419_c0 | gene_7837 | M00030;M00433 | kegg_module_direction:M00030:R01934 C05662 -> C00322 | (0.0, 1000.0) | (1R,2S)-1-hydroxybutane-1,2,4-tricarboxylate:NAD+ oxidoreductase (deca |
| aa_Lys | rxn02466 | ADD_gene_supported | rxn02466_c0 | gene_895 gene_2642 | M00030;M00433 | kegg_module_direction:M00030:R03444 C01251 -> C04002 | (0.0, 1000.0) | 2-Hydroxybutane-1,2,4-tricarboxylate hydro-lyase |
| aa_Lys | rxn03034 | ADD_localisation_duplicate | rxn03034_c0 | gene_895 gene_2642 | M00030;M00433 | kegg_module_direction:M00030:R04371 C04002 -> C05662 | (-1000.0, 0.0) | Homoisocitrate hydro-lyase |
| aa_Lys | rxn06675 | ADD_gene_supported | rxn06675_c0 | gene_14270 | M00030 | kegg_module_direction:M00030:R04390 C05535 -> C04076 | (0.0, 1000.0) | L-2-Aminoadipate-6-semialdehyde:NAD(P)+ 6-oxidoreductase |
| aa_Lys | rxn06802 | ADD_gene_supported | rxn06802_c0 | gene_14270 | M00030 | fungi_template:> | (0.0, 1000.0) | L-2-Aminoadipate-6-semialdehyde:NAD(P)+ 6-oxidoreductase |
| aa_Phe | rxn01000 | ADD_gene_supported | rxn01000_c0 | gene_7811 | M00024 | fungi_template:> | (0.0, 1000.0) | prephenate hydro-lyase (decarboxylating; phenylpyruvate-forming) |
| aa_Pro | rxn00931 | ADD_gene_supported | rxn00931_c0 | gene_2695 | M00015 | kegg_module_direction:M00015:R01251 C03912 -> C00148 | (-1000.0, 0.0) | L-Proline:NADP+ 5-oxidoreductase |
| aa_Pro | rxn02373 | ADD_gene_supported | rxn02373_c0 | gene_19885 | M00015 | fungi_template:< | (-1000.0, 0.0) | L-glutamate-5-semialdehyde:NADP+ 5-oxidoreductase (phosphorylating) |
| aa_Trp | rxn00726 | ADD_gene_supported | rxn00726_c0 | gene_2300 gene_2301 gene_2327 | M00023 | fungi_template:> | (0.0, 1000.0) | chorismate pyruvate-lyase (amino-accepting; anthranilate-forming) |
| folate | rxn02200 | ADD_localisation_duplicate | rxn02200_c0 | gene_10388 | M00126;M00840;M00841 | kegg_module_direction:M00126:R03066 C01300 -> C00921 | (0.0, 1000.0) | 2-amino-4-hydroxy-6-hydroxymethyl-7,8-dihydropteridine:4-aminobenzoate |
| folate | rxn02201 | ADD_localisation_duplicate | rxn02201_c0 | gene_10388 | M00126;M00840;M00841 | fungi_template:> | (0.0, 1000.0) | 2-amino-4-hydroxy-6-hydroxymethyl-7,8-dihydropteridine-diphosphate:4-a |
| folate | rxn02503 | ADD_localisation_duplicate | rxn02503_c0 | gene_10388 | M00126;M00840;M00841 | kegg_module_direction:M00126:R03503 C01300 -> C04807 | (0.0, 1000.0) | ATP:2-amino-4-hydroxy-6-hydroxymethyl-7,8-dihydropteridine 6'-pyrophos |
| folate | rxn02504 | ADD_localisation_duplicate | rxn02504_c0 | gene_10388 | M00126;M00840 | kegg_module_direction:M00126:R03504 C04874 -> C01300 | (0.0, 1000.0) | 2-amino-4-hydroxy-6-(D-erythro-1,2,3-trihydroxypropyl)-7,8-dihydropter |
| folate | rxn03167 | ADD_gene_supported | rxn03167_c0 | gene_55 gene_1014 | M00126 | fungi_template:> | (0.0, 1000.0) | 2-Amino-4-hydroxy-6-(erythro-1,2,3-trihydroxypropyl) dihydropteridine  |
| pantothenate_CoA | rxn00903 | ADD_gene_supported | rxn00903_c0 | gene_1622 | M00119 | reversible (aminotransferase EC 2.6.1.-: module direction no | (-1000.0, 1000.0) | L-Valine:2-oxoglutarate aminotransferase |
| pantothenate_CoA | rxn12512 | ADD_gene_supported | rxn12512_c0 | gene_7138 | M00120 | fungi_template:> | (0.0, 1000.0) | (R)-4'-Phosphopantothenate:L-cysteine ligase |
| purine_IMP_GTP | rxn00916 | ADD_gene_supported | rxn00916_c0 | gene_1401 | M00050 | modelseed_db:> | (0.0, 1000.0) | Xanthosine-5'-phosphate:ammonia ligase (AMP-forming) |
| purine_IMP_GTP | rxn02895 | ADD_gene_supported | rxn02895_c0 | gene_6229 | M00048 | fungi_template:> | (0.0, 1000.0) | 5-Phospho-D-ribosylamine:glycine ligase (ADP-forming) |
| purine_IMP_GTP | rxn05114 | ADD_gene_supported | rxn05114_c0 | gene_9204 gene_15723 | M00048 | kegg_module_direction:M00048:R07404 C03373 -> C15667 | (0.0, 1000.0) | 5-amino-1-(5-phospho-D-ribosyl)imidazole:carbon-dioxide ligase (ADP-fo |
| purine_IMP_GTP | rxn05115 | ADD_gene_supported | rxn05115_c0 | gene_9204 gene_15723 | M00048 | kegg_module_direction:M00048:R07405 C15667 -> C04751 | (0.0, 1000.0) | 5-carboxyamino-1-(5-phospho-D-ribosyl)imidazole carboxymutase |
| pyridoxal | rxn03445 | ADD_gene_supported | rxn03445_c0 | gene_11274 | M00124 | reversible (aminotransferase EC 2.6.1.-: module direction no | (-1000.0, 1000.0) | O-Phospho-4-hydroxy-L-threonine:2-oxoglutarate aminotransferase |
| terpenoid_backbone | rxn01454 | ADD_gene_supported | rxn01454_c0 | gene_1463 gene_11410 | M00095;M00849 | fungi_template:< | (-1000.0, 0.0) | acetyl-CoA:acetoacetyl-CoA C-acetyltransferase (thioester-hydrolysing, |

## module pass NOT_added / excluded

| group | reaction | decision | genes | name |
|---|---|---|---|---|
| folate | rxn00684 | NOT_added(NAD variant of an NADPH-specific enzyme) | gene_3048 | 5,6,7,8-tetrahydrofolate:NAD+ oxidoreductase |
| nicotinate_NAD | rxn00338 | NOT_added(O2/H2O2/superoxide-dependent) | gene_9175 | L-aspartate:oxygen oxidoreductase |
| terpenoid_backbone | rxn01500 | excluded(HMG-CoA reductase: added by C-5 with the cofactor decision) | gene_1025 | (R)-Mevalonate:NAD+ oxidoreductase (CoA-acetylating) |
| terpenoid_backbone | rxn01501 | excluded(HMG-CoA reductase: added by C-5 with the cofactor decision) |  | (R)-Mevalonate:NADP+ oxidoreductase (CoA acylating) |

## tetrahymanol route (s4)

| reaction | action | gpr | bounds_after_s4_rules |
|---|---|---|---|
| rxn01501_c0 | added | gene_1025 | (-1000.0, 0.0) |
| rxn02064_c0 | added | gene_7790 | (0.0, 1000.0) |
| rxn00498_c0 | present_with_gene | gene_12122 | (0.0, 1000.0) |
| rxn01213_c0 | present_with_gene | gene_1643 | (0.0, 1000.0) |
| rxn01466_c0 | present_with_gene | gene_1643 | (0.0, 1000.0) |
| rxn02062_c0 | present_with_gene | gene_12122 | (0.0, 1000.0) |
| rxn04147_c0 | present_with_gene | gene_12122 | (0.0, 1000.0) |
| rxn28880_c0 | present_with_gene | gene_12122 | (0.0, 1000.0) |
| rxn00178_c0;rxn00178_m0 | mevalonate step present | gene_5850 / gene_5850 |  |
| rxn00829_c0 | mevalonate step present | gene_4933 | (0.0, 1000.0) |
| rxn00830_c0 | mevalonate step present | gene_106 | (-1000.0, 1000.0) |
| rxn01607_c0 | mevalonate step present | gene_2484 | (-1000.0, 1000.0) |
| rxn02322_c0 | mevalonate step present | gene_8190 | (-1000.0, 1000.0) |
| rxn30701_c0 | mevalonate step present | gene_1463 | (0.0, 1000.0) |

## s10 tetrahymanol sensitivity

| case | coef | mg_per_gDW | growth_simulation_medium | growth_gapfill_medium | ATP_per_glucose_anaerobic | ATP_cost_mol_per_mol_tetrahymanol | tetrahymanol_ATP_cost_mmol_per_gDW | percent_of_bio1_ATP_(GAM) | tetrahymanol_flux_at_max_growth | strict_C_residual |
|---|---|---|---|---|---|---|---|---|---|---|
| tetrahymanol 0 mmol/gDW | 0.0 | 0.0 | 0.45194451 | 0.456466559 | 4.0 | 54.0 | 0.0 | 0.0 | 0.0 | -0.0 |
| tetrahymanol 0.002 mmol/gDW | 0.002 | 0.857 | 0.451382825 | 0.455893571 | 4.0 | 54.0 | 0.108 | 0.18 | 0.000902766 | -0.0 |
| tetrahymanol 0.005 mmol/gDW (default) | 0.005 | 2.144 | 0.450542911 | 0.455036781 | 4.0 | 54.0 | 0.27 | 0.45 | 0.002252715 | -0.0 |
| tetrahymanol 0.012 mmol/gDW | 0.012 | 5.145 | 0.448595214 | 0.453050075 | 4.0 | 54.0 | 0.648 | 1.079 | 0.005383143 | -0.0 |
| HMGR cofactor alternative: rxn01500 (NADH) instead of rxn01501_c0, tetrahymanol 0.005 | 0.005 |  | 0.450542911 | 0.455036781 | 4.0 | 54.0 |  |  |  |  |
| HMGR blocked (rxn01501_c0 off): tetrahymanol route closed | 0.005 |  | 0.0 | 0.0 |  |  |  |  |  |  |

## s10 glucose ATP

| case | ergosterol_hemin | ergosterol_noheme | nosterol_hemin | nosterol_noheme | tetrahymanol_hemin |
|---|---|---|---|---|---|
| Fd convention: PFOR Fd coefficients halved (2-e- Fd on PFOR only) | 3.333333 | 3.333333 | 3.333333 | 3.333333 | 3.333333 |
| Fd convention: all Fd coefficients halved (consistent 2-e- Fd) | 4.0 | 4.0 | 4.0 | 4.0 | 4.0 |
| PFOR off (PFL only) | 3.0 | 3.0 | 3.0 | 3.0 | 3.0 |
| all hydrogenases off | 3.0 | 3.0 | 3.0 | 3.0 | 3.0 |
| as built | 4.0 | 4.0 | 4.0 | 4.0 | 4.0 |
| bifurcating hydrogenase rxn16350_m0 off | 3.0 | 3.0 | 3.0 | 3.0 | 3.0 |

## s10 scenarios

| scenario | biomass | growth_h-1 | C_uptake | C_secreted | C_residual(in-out-biomass) | pFBA_H2 | pFBA_formate | pFBA_acetate | pFBA_ethanol | pFBA_D-lactate | pFBA_succinate | pFBA_CO2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| blank | nosterol_noheme | 0.453057 | 61.2549 | 46.6364 | 0.0 | 30.88134 | 0.02411 | 15.45398 | 0.0 | 0.0 | 0.0 | 15.10672 |
| +cellulose (glucan_unit uptake <= 10 glc | nosterol_noheme | 0.454549 | 77.148 | 62.4814 | 0.0 | 10.58347 | 0.20026 | 10.35539 | 0.0 | 0.0 | 10.11175 | 0.0 |
| blank, s7 model (vitamin-open gapfill on | nosterol_noheme | 0.000143 | 0.0241 | 0.0195 | -0.0 | 0.00329 | 7e-05 | 0.00323 | 0.0 | 0.0 | 0.00315 | 0.0 |
| blank | nosterol_hemin | 0.451941 | 61.3257 | 46.6679 | -0.0 | 30.9019 | 0.02405 | 15.46423 | 0.0 | 0.0 | 0.0 | 15.11782 |
| +cellulose (glucan_unit uptake <= 10 glc | nosterol_hemin | 0.454549 | 77.4181 | 62.6758 | 0.0 | 10.61587 | 0.20026 | 10.38779 | 0.0 | 0.0 | 10.14415 | 0.0 |
| blank, s7 model (vitamin-open gapfill on | nosterol_hemin | 0.000143 | 0.0241 | 0.0195 | -0.0 | 0.0033 | 7e-05 | 0.00324 | 0.0 | 0.0 | 0.00316 | 0.0 |
| blank | ergosterol_noheme | 0.453057 | 62.1737 | 46.6364 | -0.0 | 30.88134 | 0.02411 | 15.45398 | 0.0 | 0.0 | 0.0 | 15.10672 |
| +cellulose (glucan_unit uptake <= 10 glc | ergosterol_noheme | 0.454549 | 78.0698 | 62.4814 | 0.0 | 10.58347 | 0.20026 | 10.35539 | 0.0 | 0.0 | 10.11175 | 0.0 |
| blank, s7 model (vitamin-open gapfill on | ergosterol_noheme | 0.000143 | 0.0244 | 0.0195 | -0.0 | 0.00329 | 7e-05 | 0.00323 | 0.0 | 0.0 | 0.00315 | 0.0 |
| blank | ergosterol_hemin | 0.451941 | 62.2422 | 46.6679 | -0.0 | 30.9019 | 0.02405 | 15.46423 | 0.0 | 0.0 | 0.0 | 15.11782 |
| +cellulose (glucan_unit uptake <= 10 glc | ergosterol_hemin | 0.454549 | 78.3399 | 62.6758 | 0.0 | 10.61587 | 0.20026 | 10.38779 | 0.0 | 0.0 | 10.14415 | 0.0 |
| blank, s7 model (vitamin-open gapfill on | ergosterol_hemin | 0.000143 | 0.0244 | 0.0195 | 0.0 | 0.0033 | 7e-05 | 0.00324 | 0.0 | 0.0 | 0.00316 | 0.0 |
| blank | tetrahymanol_hemin | 0.450543 | 61.3202 | 46.6402 | -0.0 | 30.85246 | 0.05885 | 15.43947 | 0.0 | 0.0 | 0.0 | 15.10482 |
| +cellulose (glucan_unit uptake <= 10 glc | tetrahymanol_hemin | 0.454549 | 77.6361 | 62.8256 | 0.0 | 10.61702 | 0.23545 | 10.39971 | 0.0 | 0.0 | 10.16685 | 0.0 |
| blank, s7 model (vitamin-open gapfill on | tetrahymanol_hemin | 0.000143 | 0.0242 | 0.0196 | 0.0 | 0.0033 | 8e-05 | 0.00324 | 0.0 | 0.0 | 0.00317 | 0.0 |

## max-ATP product spectrum (tetrahymanol variant)

| fraction_of_max_ATP | product | pFBA_at_max | FVA_min | FVA_max |
|---|---|---|---|---|
| 1.0 | H2 | 3.9984 | 4.0 | 4.0 |
| 1.0 | formate | 0.0004 | 0.0 | 0.0 |
| 1.0 | acetate | 1.9996 | 2.0 | 2.0 |
| 1.0 | ethanol | 0.0 | 0.0 | 0.0 |
| 1.0 | D-lactate | 0.0 | 0.0 | 0.0 |
| 1.0 | L-lactate | 0.0 | 0.0 | 0.0 |
| 1.0 | succinate | 0.0004 | 0.0 | 0.0 |
| 1.0 | CO2 | 1.9988 | 2.0 | 2.0 |
| 0.5 | H2 | 3.9984 | 0.0 | 4.0 |
| 0.5 | formate | 0.0004 | 0.0 | 1.3333 |
| 0.5 | acetate | 1.9996 | 0.625 | 2.3333 |
| 0.5 | ethanol | 0.0 | 0.0 | 1.0 |
| 0.5 | D-lactate | 0.0 | 0.0 | 1.0 |
| 0.5 | L-lactate | 0.0 | 0.0 | 0.0 |
| 0.5 | succinate | 0.0004 | 0.0 | 1.1111 |
| 0.5 | CO2 | 1.9988 | -1.0 | 2.0 |

## product FVA (tetrahymanol variant)

| scenario | fraction_of_max_growth | product | pFBA_at_max | FVA_min | FVA_max |
|---|---|---|---|---|---|
| blank | 1.0 | H2 | 30.85246 | 30.85246 | 30.87945 |
| blank | 1.0 | formate | 0.05885 | 0.0 | 0.05885 |
| blank | 1.0 | acetate | 15.43947 | 15.43947 | 15.44928 |
| blank | 1.0 | ethanol | 0.0 | 0.0 | 0.0 |
| blank | 1.0 | D-lactate | 0.0 | 0.0 | 0.0 |
| blank | 1.0 | L-lactate | 0.0 | 0.0 | 0.0 |
| blank | 1.0 | succinate | 0.0 | 0.0 | 0.0 |
| blank | 1.0 | CO2 | 15.10482 | 15.10482 | 15.14773 |
| blank | 0.9 | H2 | 30.85246 | 15.99972 | 31.72058 |
| blank | 0.9 | formate | 0.05885 | 0.0 | 3.97545 |
| blank | 0.9 | acetate | 15.43947 | 11.93426 | 16.51932 |
| blank | 0.9 | ethanol | 0.0 | 0.0 | 1.96124 |
| blank | 0.9 | D-lactate | 0.0 | 0.0 | 1.96124 |
| blank | 0.9 | L-lactate | 0.0 | 0.0 | 0.0 |
| blank | 0.9 | succinate | 0.0 | 0.0 | 3.92248 |
| blank | 0.9 | CO2 | 15.10482 | 3.7881 | 15.59749 |
| +cellulose (glucan_unit uptake | 1.0 | H2 | 10.61702 | 0.0 | 70.81269 |
| +cellulose (glucan_unit uptake | 1.0 | formate | 0.23545 | 0.0 | 25.46377 |
| +cellulose (glucan_unit uptake | 1.0 | acetate | 10.39971 | 9.37146 | 42.0208 |
| +cellulose (glucan_unit uptake | 1.0 | ethanol | 0.0 | 0.0 | 19.82562 |
| +cellulose (glucan_unit uptake | 1.0 | D-lactate | 0.0 | 0.0 | 19.82562 |
| +cellulose (glucan_unit uptake | 1.0 | L-lactate | 0.0 | 0.0 | 0.0 |
| +cellulose (glucan_unit uptake | 1.0 | succinate | 10.16685 | 0.0 | 20.36085 |
| +cellulose (glucan_unit uptake | 1.0 | CO2 | 0.0 | -18.01878 | 35.11176 |
| +cellulose (glucan_unit uptake | 0.9 | H2 | 10.61702 | 0.0 | 71.65386 |
| +cellulose (glucan_unit uptake | 0.9 | formate | 0.23545 | 0.0 | 26.87862 |
| +cellulose (glucan_unit uptake | 0.9 | acetate | 10.39971 | 8.18672 | 43.10036 |
| +cellulose (glucan_unit uptake | 0.9 | ethanol | 0.0 | 0.0 | 21.8043 |
| +cellulose (glucan_unit uptake | 0.9 | D-lactate | 0.0 | 0.0 | 21.8043 |
| +cellulose (glucan_unit uptake | 0.9 | L-lactate | 0.0 | 0.0 | 0.0 |
| +cellulose (glucan_unit uptake | 0.9 | succinate | 10.16685 | 0.0 | 20.96559 |
| +cellulose (glucan_unit uptake | 0.9 | CO2 | 0.0 | -18.19751 | 35.5618 |
