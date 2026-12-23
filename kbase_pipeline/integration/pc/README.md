# integration/pc: P. chrysosporium (Phchr4_2) full-gene curation chain (`pc_full.py`)

This chain takes the platform-verified Track A v2 full-gene draft and applies the enumerated fixes P1–P5, V1, X1 and E1 in order, plus the **verifier fixes F1–F5 of integration round 2** (section "Verifier fixes" below) and, since 2026-11-20, the **v2 user decisions D1–D3** (section "Version 2") and, since 2026-11-24, **version 3** (KOfam EC-exact GPRs on gene-less reactions; T1/T2 reports; section "Version 3"):
- input: `trackA_v2/results/full/Phchr4_2_full.fbamodel.json` (1,195 reactions, 689 genes, every stored direction reversible);
- after every stage it writes a stage-table row: the ATP matrix plus all-compartment energy, redox, O2/H2O2, DB-direction and oxidant-direction audits;
- the final model and the stage models are saved on poplar.

**The runs** were made on poplar on 2026-11-13 (Gurobi 13.0.1, cobra 0.29.1, modelseedpy 0.4.3, single-thread deterministic LPs, ModelSEED snapshot `5389554a`).
- s0–s3 ran 15:50–15:59 CST. s4–s9 were re-run 16:33–17:10 CST with `--from-stage s4` after the last two fixes, which act from s4 on (MTAP correction; guarded hydrolysis rule on V1 additions and gapfill candidates).
- A complete second run ran into separate directories (`pc_det/`, PYTHONHASHSEED 4242 vs the default) with the same code for every stage.
- s0–s3 were re-run once more with the final frozen code (`pc_s03check/`, 17:31–17:38). All four stage models are identical to the ones used here, and every s0–s3 result table is byte-identical. So the final model equals an end-to-end run of the final code.
- Nothing was written to KBase and no KBase job was run. No credential was copied to poplar.
- No CFCMM value was used as a target, and `greedy_overyield_fix` is never called.

Every number below comes from `results/` (pulled from poplar) of that run.

**Determinism.** In the two runs, all 11 stage/final model JSONs are identical apart from the model-level notes, and 139 of the 142 result tables are byte-identical. The other 3 (`s6/s7_gapfill_rounds.tsv`, `pc_full_meta.json`) differ only in timing fields. This covers s0–s9, including s9 E1.


## Version 4 (2026-12-23): user decisions on thiamine and the KEGG-reaction gene links

Saved in KBase as **276551/42/3** (version 3 of the object; repo v3 was never saved, so this one carries v3 and v4
together). Code: `v4_links.py`, called from `pc_full.py` s1 and s7. Results: `results_v4/`. Runs on poplar 2026-12-23,
`pc_v4a` (PYTHONHASHSEED 0, = `results_v4/`) and `pc_v4b` (4242): **all 11 stage and final models byte-identical**
(final md5 `1b9258fbf70214243f2bca1c5efdc51d`), 164 of 167 tables identical, the other 3 timing only.

| | v3 (unsaved) | v4 (276551/42/3) |
|---|---|---|
| r-14-hm_c0 (mis-mapped RNR reaction making TPP from dTDP) | open (-1000, 1000) | **(0, 0), removed at export** |
| thiamine | made de novo through that reaction | **required from the medium** |
| growth, MaltExtract_aerobic / KirkDefined_aerobic | 1.595371 / 1.199399 | **1.597009 / 1.200411** |
| growth without thiamine (either medium) | 1.595367 / 1.199177 | **0 / 0** |
| genes in GPRs | 843 | **845** (833 -> 835 exported) |
| ATP matrix, audits, scenario ranking | 30/22/12/4/2/0, all audits 0 | identical |

### Decision 1 (thiamine): block r-14-hm, raise the thiamine cap

`v4.block_r14hm` sets `r-14-hm_c0` to (0, 0) at s1, after every direction layer (the Caecom1 chain has always blocked it,
`cc_full_lib.MISMAPPED`). The reaction is a Track A custom RNR reaction written on cpd00056, which is **thiamin**
diphosphate in ModelSEED; run backwards it made TPP out of dTDP and created C, N and S. The genome has no THI5/NMT1 and
no ThiC, so the pyrimidine half cannot be made, which is what Kirk et al. 1978 report ("thiamine was the only vitamin
required"). Every genuine thiamine step in the model already carried zero flux (v3 task T2).

Blocking it alone made growth thiamine-limited, because the concentration-derived uptake caps (2.09568e-05 malt extract,
0.00105892 Kirk) are far below the biomass TPP demand, so the **thiamine cap in the two aerobic simulation media is now
0.02 mmol/gDW/h** (`media/README.md`, "Thiamine cap"; Media saved as 276551/32/2 and 49/2). That cap is an **assumption**:
it compensates for a template TPP coefficient (0.004897 mmol/gDW) that is 30-200x published yeast thiamine content. The
cap never binds (uptake = 0.004897 x growth in every scenario, by pFBA and FVA), but the margin in the fastest scenario is
only about 12 %, so re-check it if the substrate supply or the DS placeholders rise.

**Anyone running FBA on 276551/42/3 must select Media version 32/2 or 49/2**; with version 1 of either medium the model
grows at 0.00428 / 0.216245 h-1.

### Decision 3 (gene links): 4 genes attached through the KEGG reaction link

`v4.attach_links` gives a GPR to a gene-less reaction when KOfam ASSIGNS a gene (score/threshold >= 1) to a KO that KEGG
links to that reaction's own KEGG RN, while the pinned ModelSEED record still carries an older or partial EC, so the v3
EC-exact rule cannot match. This is an explicit, user-approved list, not a general rule; each entry is re-checked against
the KOfam table at run time (`results_v4/s7_v4_kegg_rn_gpr_links.tsv`). GPRs only: no bound or stoichiometry change, so no
flux result moved.

| reaction | gene (KO, score/threshold) | KEGG | why the EC-exact rule missed it |
|---|---|---|---|
| rxn00224_c0 ferrochelatase | gene_4930 (K01772, 8.632) | R00310 | DB EC 4.99.1.1, now 4.98.1.1 |
| rxn02063_c0 squalene epoxidase ERG1 | gene_2935 (K00511, 3.609) | R02874 | DB EC 1.14.13.132 / 1.14.99.7, now 1.14.14.17 |
| rxn04680_c0 COQ4 decarboxylase step | gene_6669 (K18586, 8.119) | R06866 | DB EC 4.1.1.- (partial) |
| rxn11683_c0 C-4 methylsterol oxidase ERG25 | gene_2827 (K07750, 1.333) | R07509 | DB EC 1.14.13.72, now 1.14.18.9 |

Each gene is the only protein in the genome with the family's diagnostic Pfam domain, and its JGI name agrees
(independent check, 2026-12-23). Open gene-less gapfilled reactions fall 16 -> 12.

### Open issues (v4)
1. **The template TPP coefficient**, not the cap, is the real problem (above). Lowering it to a measured value is the
   better fix and needs a decision.
2. **rxn03108_c0 (HMP-P + ATP -> HMP-PP + ADP) is open only in the reverse direction**, because the pinned ModelSEED
   record stores reversibility '<' with the equation written right-to-left. For a kinase that is backwards (KEGG R04509,
   EC 2.7.4.7; iJO1366 has it forward-only). Checked on a copy: forward-only or reversible changes no growth, ATP or audit
   result (1.597009 / 1.200411, 0 without thiamine, ATP 30/2/0/8, no TPP or ATP creation in a closed system); it only lets
   the model use a supplied HMP **plus** HET. Not changed in v4; it needs a decision, and a rebuild.
3. **Four reactions keep a cytosolic copy of a mitochondrial enzyme** (ferrochelatase rxn00224_c0 among the v4 links); they
   should be flagged as localisation duplicates, as the s4 additions are.
4. **rxf00176_c0** (the second C4-demethylation round, same flux as rxn11683_c0) is still gene-less, and **rxn12918_c0**
   (the ERG3 step) carries ERG25 gene_2827 instead of the ERG3 gene gene_9169, which is absent from the model. Both
   predate v4 (independent check, 2026-12-23).
5. v3 open issues 2 (gene_10045 / rxn02228_c0) and 4 (paralog GPRs on rxn03894_c0) are unchanged; v3 issue 1 (thiamine)
   and issue 3 (EC renumbering) are resolved by the decisions above.

## Version 3 (2026-11-24): T1 gene_10045, T2 thiamine, T3 gene-reaction mapping

v3 = v2 + one rule: **KOfam EC-exact GPRs on every gene-less reaction** (T3). T1 (gene_10045) and T2 (thiamine) were investigated; neither changed the model (T1: the user's rule does not call for removal; T2: report only). Code: `v3_gpr.py` (rule, census, GFF ids), `pc_full.py` (s7 `v3_kofam_gprs`, s8 `v3_census`, vitamin-case wording), `run_pc_full.sh` (syncs `v3_gpr.py` and `kofam_hits_Phchr4_2.tsv.gz`); `../run_full.sh` (Pc chain, post hoc and pull now use `results_v3`; not re-run end to end for v3); `../verify/v3/geneless_ec_scan.py` (any model, either organism); `diagnostics/v3/` (T1 script, thiamine scripts, `post_v3.sh`, CFCMM validation, export logs). Results: `results_v3/` (chain tables of the v3 run, `post/`, `t1/`, `thiamine/`, `scan_v2/`). Collaborator tables: `../../reports/gene_mapping_status.md`. Nothing was saved to KBase; no benchmark value is used as a target.

| | v2 (276551/42/2, `results_v2/`) | v3 (`results_v3/`) |
|---|---|---|
| reactions / metabolites / bounds / stoichiometry | – | identical to v2 (s0–s6 stage models byte-identical; s7–final differ only in 9 GPRs) |
| ATP per glucose CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO / anaerobic / no C; acetate | 30 / 22 / 12 / 4 / 2 / 0; 8 / 5 / 2 / 0 | identical (every stage) |
| growth MaltExtract_aerobic / gapfill medium / KirkDefined (thiamine closed) | 1.595371 / 1.609874 / 1.199399 (1.199177) | identical |
| genes in GPRs / open gene-less internal reactions (stage table) | 832 / 36 | **843 / 27** |
| gene-less gapfilled reactions / with an EC-exact assigned KOfam gene | 25 / 9 | 16 / **0** |
| exported FBAModel (reactions / features / payload md5) | 1,328 / 822 / 432d2c3b8f86d78033ac15540cedfa84 | 1,328 / **833** / **0fb20a1bb6da17b45c4f186a2d26982c** |

### T1: gene_10045 on rxn02228_c0 (decision under the user's rule; no change)

**The reaction.** rxn02228_c0, "3-Mercaptolactate:NAD+ oxidoreductase" (KEGG R03104, map00270), c0 only, bounds (-1000, 1000), GPR gene_10045 alone, from the Track A v2 draft (no chain stage touched it). Model orientation: 3-mercaptopyruvate + NADH + H+ <=> 3-mercaptolactate + NAD+. DB EC **1.1.1.27** (L-lactate dehydrogenase; the reaction is an LDH side activity), DB reversibility '='. gene_10045 is on no other reaction. Its annotation does not fit an NAD-LDH:
- KOfam K00467 lactate 2-monooxygenase (EC 1.13.12.4) 470.3/452.5 = **1.039** (rank 1, the only assignment); next K00101 L-LDH (cytochrome, Cyb2) 0.661, K16422 0.640, K11517 0.615;
- Pfam FMN_dh (PF01070, the FMN-dependent α-hydroxy-acid dehydrogenase family of Cyb2 / lactate oxidase) + Glu_synthase; JGI name "L-lactate dehydrogenase";
- the genome has no K00016 (NAD-L-LDH) gene; K00467 is also assigned to gene_5028 (1.232) and gene_8641 (1.286), K00101 to gene_564 / 6028 / 7290 / 7293.

**Connectivity.** Neither non-cofactor species has any other reaction: 3-mercaptolactate exists only as cpd03455_c0 (1 reaction, this one) and 3-mercaptopyruvate cpd00706_c0 has only this reaction (cpd00706_m0 / _z0 have none; no transport). The reaction is structurally blocked:
- flux at the pFBA optimum 0 on MaltExtract_aerobic (growth 1.595371) and KirkDefined_aerobic (1.199399; thiamine closed 1.199177);
- FVA at 100 % and at 0 % of the optimum [0, 0] on both media; loopless FVA [0, 0]; FVA with every exchange closed (internal-cycle test) and with every exchange open [0, 0];
- no metabolite links it to a flux-carrying reaction (only NAD / NADH / H+).

**Loop tests** (three models: v2 as saved, gene removed (gene-less, network identical), reaction deleted; `diagnostics/v3/t1_gene10045.py`, `results_v3/t1/`):

| test | v2 (gene on) | gene-less | deleted |
|---|---|---|---|
| chain audits: ATP from nothing (9 compartments, aer/anaer, H+ open/closed) / e- creation / O2-H2O2 (O2 closed) | 0/36, 0/96, 0/30 | same | same |
| ATP matrix (pc_steps.matrix, 24 cells) glucose CI/noCI/AOX+CIII-KO/noCI+AOX+CIII-KO, anaerobic, no C, acetate | 30/22/12/4, 2, 0, 8/5/2/0 | identical | identical |
| indep_verify A (energy/redox creation, every compartment, O2 x H+ open/closed) | 0 of 244 fail | 0 of 244 | 0 of 244 |
| indep_verify B (O2/H2O2/O2- with O2 closed) | 0 of 60 fail | 0 of 60 | 0 of 60 |
| indep_verify H: no carbon + Cyb2 reversible (MPC present) / + free pyruvate uniport | 0 / 0 | 0 / 0 | 0 / 0 |
| indep_verify H: no carbon + each of 20 free c0<->m0 uniports / all at once | 0 / 0 | 0 / 0 | 0 / 0 |
| indep_verify H: glucose + all free uniports | 31 | 31 | 31 |
| growth FBA = loopless (CycleFreeFlux), MaltExtract / Kirk / Kirk without thiamine | 1.595371 / 1.199399 / 1.199177 | same | same |
| s9 scenario grid (4 conditions x acetate on/off x bio1 / non-growth ATP) | 1.595371 ... 810.08 | identical (16/16) | identical (16/16) |

(The "glucose + all free uniports = 31" probe is the pre-existing value of the v2 model; free uniports are not physiological.)

**Verdict under the rule.** (1) Removing the gene (or the reaction) removes no hidden ATP or energy loop: the reaction cannot carry flux in any steady state, so every loop probe is identical with and without it. (2) It is not connected to any active reaction: both of its carbon species are dead ends. Neither branch of the rule fires, so **the rule does not call for removal and the gene was not removed** (v3 keeps rxn02228_c0 with gene_10045). Removing it would change no flux result; under D1's precedent (gene removed -> gene-less reaction removed) the user may still decide to drop it, on the annotation evidence above (FMN-dependent K00467/Cyb2-family protein on an NAD-dependent EC 1.1.1.27 reaction). The v3 EC-exact rule cannot re-attach anything to it: its only DB EC is 1.1.1.27 and no Phchr4_2 gene is assigned K00016.

### T2: thiamine (investigation only; the model's thiamine route is NOT changed)

Tables and scripts: `results_v3/thiamine/` (`t2_step_table.tsv`, `t2_ko_check.tsv`, `t2_pfam_check.tsv`, `t2_kofam_targets_cg_pc.tsv`, `t2_fix_option_a_*.tsv`), `diagnostics/v3/thiamine/`.

**The model's "de novo thiamine" is a mis-mapped draft reaction.** On KirkDefined_aerobic with every thiamine-family uptake closed (growth 1.199177), all TPP comes from `r-14-hm_c0` run in reverse at -0.00587 (= growth x bio1 TPP 0.004897 mmol/gDW). r-14-hm is a Track A custom ribonucleotide-reductase reaction, "TPP + reduced thioredoxin <=> H2O + dTDP + oxidised thioredoxin" (GPR gene_1045, KOfam K10808 RNR small subunit 1.103), written on cpd00056, which is thiamine diphosphate in ModelSEED (the intended species is a ribo-TDP). Reversed, it turns dTDP (C10H14N2O11P2, from dTMP kinase rxn01513_c0) into "TPP" (C12H17N4O7P2S): it creates C, N and S. The strict carbon audits do not see it, because oxidised thioredoxin (s-1517_c0) has no formula, and indep_verify G counts it as gene-supported (gene_1045). The Caecom1 chain already blocks it (`cc_full_lib.MISMAPPED["r__DASH__14__DASH__hm"]`, (0,0) in all 5 Cc v2 models); the Pc chain never did. Every genuine thiamine step in the model carries 0 flux. Even with thiamine offered, v2 still runs r-14-hm (-0.00481 on Kirk, -0.00779 on malt extract), because the medium caps thiamine uptake (Kirk 1 mg/L -> 0.00105892; MaltExtract 2.1e-5).

**Route, step by step** (ratio = KOfam score/threshold, rank in brackets; flux on Kirk without thiamine; yeast = S. cerevisiae control, below):

| step | reaction | GPR / origin | Pc KOfam | KO present? fungal / bacterial | yeast |
|---|---|---|---|---|---|
| 1 HMP-P synthase (His + PLP -> HMP-P), THI5/NMT1 | rxn40428 | not in model, not in Fungi template 12998/5/7 | K18278: **no hit at E <= 0.01** | **absent** / ThiC K03147: no hit | THI5, THI11, THI12, THI13 (YFL058W, YJR156C, YNL332W, YDL244W) 1.50 each |
| 2 thiazole synthase THI4 (NAD + Gly + Cys-S) | rxn47854 | not in model, not in template | K03146 gene_8069 **1.714** (r1); Pfam Thi4 PF01946 gene_8069 | present / ThiG 0.20, ThiH 0.22, ThiF 0.81, ThiS no hit | THI4 YGR144W 1.594 |
| 3 HMP -> HMP-P | rxn02484_c0 | gene_2660; V1 s4 (KOfam); flux 0 | K00877 gene_2660 1.568 (r1), K00941 1.087 (r2) | THI20/21 present | THI20 1.536, THI21 1.503, THI22 1.402 |
| 4 HMP-P -> HMP-PP | rxn03108_c0 | gene_2660; Track A draft; flux 0 | as step 3 | present | as step 3 |
| 5 HET -> HET-P | rxn03075_c0 | gene_4771; V1 s4; flux 0 | K00878 gene_4771 2.595 (r1) | THI6 kinase domain present | THI6 YPL214C 2.13 |
| 6 HMP-PP + HET-P -> TMP | rxn02305_c0 | gene_4771; V1 s4; flux 0 | K14154 gene_4771 1.485 (r2), K00788 1.321 (r3); K14153 best gene_2660 0.717 | THI6 present | THI6 K14154 1.409 |
| 7 TMP -> thiamine | rxn01539_c0 | gene_5655 / gene_9580 / gene_10103; V1 s4; flux 0 | K01078 1.096 / 1.786 (r1), K14394 1.134 (r2) | present | – |
| 7b TMP -> TPP (bacterial ThiL) | rxn00438 | not in model | K00946 best gene_5813 0.316 | absent | – |
| 8 thiamine -> TPP, THI80 | rxn00440_c0 | gene_9532; Track A draft; flux 0 | K00949 gene_9532 **6.636** (r1) | present | THI80 YOR143C 4.699 |
| 9 thiamine uptake | rxn09657_c0 | gene_2886 / 6256 / 8921 / 11259 (NCS1 Pfam/COG + JGI name); media_connect | THI7 K22283 no hit | – | – |
| salvage: thiaminase II | rxn01537_c0 | gene_2660; V1 s4 | K20896 gene_9150 1.148 (r1) | present | – |
| **stand-in** | **r-14-hm_c0 reversed** | gene_1045; Track A draft; **-0.00587** | K10808 (RNR) | – | – |

Pfam: NMT1 PF09084 only in gene_9661 (Phosphonate-bd + NMT1 architecture; best KOs K07080 0.42, K02051 0.39: an ABC substrate-binding-like protein, not THI5); ThiC_Rad_SAM PF01964 none; TMP-TENI + HK gene_4771; Phos_pyr_kin + TENA_THI-4 gene_2660; TPK domains gene_9532.

**S. cerevisiae control** (pyhmmer 0.12.1, the 20 target KOfam profiles of 2025-11-03 with their adaptive thresholds, against CG 169876/257/2 and the Phchr4_2 proteome on poplar, `/scratch/afreiburger/biot_poplar/integration/v3_thiamine/`): every yeast THI gene is assigned (above); the same K18278 profile that assigns all four yeast THI5 paralogs at 1.50 finds nothing in Phchr4_2, and the Phchr4_2 scores of the other targets reproduce the genome-wide KOfam table.

**Genomic basis of the requirement.** Phchr4_2 lacks the pyrimidine branch: no THI5/NMT1 (K18278) and no ThiC (K03147), so HMP-P cannot be made. The thiazole branch (THI4 gene_8069), the kinases (THI20/21 gene_2660, THI6 gene_4771), TMP synthase (THI6), the TMP phosphatase and THI80 (gene_9532) are all present. The genome therefore predicts a requirement for thiamine (or its pyrimidine moiety HMP), which agrees with "thiamine was the only vitamin required" (Kirk et al. 1978). The genuine THI4 and THI5 reactions are absent from the model because the Fungi template has neither; the only stand-in is the r-14-hm mis-mapping.

**Fix options (user decision; growth from `t2_fix_option_a_growth.tsv` / `t2_fix_option_a_thiamine_cap.tsv`):**

| option | Kirk without thiamine | Kirk, thiamine as in medium (cap 0.00105892) | Kirk, thiamine cap 1 | MaltExtract as medium (thiamine cap 2.1e-5) | MaltExtract, thiamine cap 1 |
|---|---|---|---|---|---|
| (a) block r-14-hm_c0 (as Cc; both directions, or only the TPP-forming reverse: same numbers) | **0** (max TPP 0) | 0.216245 | 1.200411 | 0.00428 | 1.597009 |
| (b) leave as is | 1.199177 | 1.199399 | 1.201056 | 1.595371 | 1.597868 |

- (a) makes thiamine uptake-only through the gene-supported salvage route (rxn09657_c0 transport -> THI80 rxn00440_c0). It also removes an element-creating reaction. But growth then becomes thiamine-limited on both media, because the medium caps (concentration-derived) supply less than bio1 needs (TPP 0.004897 mmol/gDW): (a) needs a second decision on the thiamine uptake caps and/or the bio1 TPP coefficient.
- (b) keeps a de novo TPP route that the genome does not support and that creates C/N/S.
- Not possible without new template content: a genuine HMP-dependent route (THI4 + HMP uptake), because the Fungi template has no THI4/THI5 reactions.

### T3: gene-reaction mapping (implemented; GPRs only)

**Rule** (`v3_gpr.attach_kofam_gprs`, called at the end of s7, after the s7 gapfill and audits, so no step that reads GPRs runs after it except s9 expression): a reaction WITHOUT a GPR gets GPR = OR(genes) when a gene is KOfam-ASSIGNED (score/threshold >= 1, any rank) to a KO whose EC equals one of the reaction's full ModelSEED-DB ECs. This is the Caecom1 v2 C-4b rule applied to every gene-less reaction, not only to gapfilled ones. Not eligible: exchanges/sinks/demands, bio1 and the pseudo tokens rxn13782-4, spontaneous steps (Fungi-template type 'spontaneous', DB name or notes, plus rxn02989), closed (0,0) reactions; transports are eligible but only a transporter KO can match. `gpr_status = kofam_gene(EC-exact)`; notes `kofam_ec_exact` (gene:KO@ratio, rank, EC), `kofam_ec_match` = primary | secondary_ec, `secondary_ec` (text), `gpr_attached`.
- **Primary vs secondary EC.** All 2,867 multi-EC records of the pinned DB list their ECs in sorted order, so the DB marks no EC as the reaction's own. *primary* = single-EC record, or the genes cover every listed EC; *secondary_ec* = multi-EC record and only a subset matched (the Cc v2 `kofam_ec_exact_multi_ec` condition).

**Scan of the v2 models (before; every reaction without a GPR, not only flux-carrying; `results_v3/scan_v2/`, `../cc/results_v3/scan_v2/`).**
- Phchr4_2 v2: 739 reactions without a GPR = 699 exchanges, 4 biomass/pseudo (bio1, rxn13782-4), 4 spontaneous (rxn02374, rxn02989, rxn05467, rxn05468), 7 transports, 25 gapfilled, 0 other, 0 closed. 9 have EC-exact assigned genes (all gapfilled in s6; 8 primary, 1 secondary), none closed.
- Caecom1 v2, all 5 variants: **no match** (open: 31-32 gapfilled, 37-38 transports, 2 spontaneous, 8 biomass/pseudo; closed 2). The v2 C-4b attachment is complete; the Cc v2 payloads are unchanged.

**Attached in v3** (`results_v3/s7_v3_kofam_gpr_attachments.tsv`; identical in both runs):

| reaction | DB EC | match | GPR (KO, score/threshold, rank 1 for all) | route |
|---|---|---|---|---|
| rxn00290_c0 succinyl-CoA:acetoacetate CoA-transferase | 2.8.3.5 | primary | gene_1961 or gene_1962 (K01027 1.698 / 1.810) | ketone body / acetoacetate |
| rxn00991_c0 HMG-CoA lyase | 4.1.3.4 | primary | gene_10121 (K01640 3.881) | HMG-CoA |
| rxn01454_c0 HMG-CoA synthase | 2.3.3.10;4.1.3.5 | **secondary_ec** | gene_3385 (K01641 2.408, EC 2.3.3.10) | mevalonate (4.1.3.5 is the transferred old number of 2.3.3.10, so the flag is formal) |
| rxn01607_c0 mevalonate kinase | 2.7.1.36 | primary | gene_9477 (K00869 2.576) | mevalonate |
| rxn02304_c0 protoporphyrinogen oxidase | 1.3.3.4 | primary | gene_8881 (K00231 2.540) | heme |
| rxn03894_c0 4-hydroxybenzoate polyprenyltransferase (COQ2) | 2.5.1.39 | primary | gene_1004 or gene_1258 or gene_1261 or gene_9094 (K03179 1.491 / 1.058 / 1.219 / 1.340) | ubiquinone |
| rxn03913_c0 sterol C-24(28) reductase (ERG4) | 1.3.1.71 | primary | gene_3563 (K00223 1.797) | ergosterol |
| rxn04147_c0 squalene synthase (ERG9) | 2.5.1.21 | primary | gene_3828 (K00801 3.170) | ergosterol |
| rxn07325_c0 3-keto-steroid reductase (ERG27) | 1.1.1.170 | primary | gene_1290 or gene_8317 (K07748 1.009 / 1.153) | ergosterol |

11 genes are new to the model (gene_9477 and gene_8881 were already on other reactions): 832 -> 843 genes; 833 of them are exported (10 sit only on removed (0,0) reactions, as in v2). This closes the round-3 / v2 open item "gapfilled gene-less reactions with rank-1 KOfam genes on sterol / heme / Q routes": the rank-1 scan of the round-3 verifier (`../verify/round3/geneless_with_gene_scan.py`) now finds **0** on the final model (`results_v3/post/scan_rank1_v3Pc.txt`; v2: 9).

**Still gene-less after v3: 16 gapfilled reactions** (list with ECs and best sub-threshold KOfam hits in `../../reports/gene_mapping_status.md` section 5). No KOfam gene is assigned to their DB ECs, but for 4 of them KOfam does assign a strong gene to a KO that KEGG links to the reaction (`rest.kegg.jp/link/ko/reaction`, fetched 2026-11-24, `../verify/v3/kegg_raw/`): the EC was renumbered after the ModelSEED record was made. These are **not attached** (the rule is EC-exact); they are a user decision:
- rxn00224_c0 ferrochelatase, DB 4.99.1.1 -> gene_4930 K01772 [EC:4.98.1.1] 8.632;
- rxn02063_c0 squalene epoxidase (ERG1), DB 1.14.13.132 / 1.14.99.7 -> gene_2935 K00511 [EC:1.14.14.17] 3.609;
- rxn04680_c0 (R06866, polyprenyl-hydroxybenzoate decarboxylase step), DB 4.1.1.- -> gene_6669 K18586 8.119;
- rxn11683_c0 C-4 methylsterol oxidase (ERG25), DB 1.14.13.72 -> gene_2827 K07750 [EC:1.14.18.9] 1.333.
The others have only sub-threshold hits (e.g. rxn02175 PPAT gene_1638 K02201 0.962, rxn12510 pantothenate kinase gene_6220 K09680 0.967, rxn03224 COQ3 gene_3575 K00591 0.958, rxn00333 glycolate oxidase gene_7293 K11517 0.931, rxn03911 ERG24 gene_8262 K00222 0.881, rxn00979 gene_4755 K07248 0.850, rxn05039 gene_4535 K20862 0.673, rxn00966 chorismate lyase gene_9084 K18240 0.093), or no DB EC (rxf00176, rxn13204, rxn13234 ERG5) or no hit (rxn05104). The independent checker's G test still lists rxn05039_c0 (riboflavin) with genes, but only through the partial EC 3.1.3.- (generic phosphatases), which is not EC-exact.

**Flux results are unchanged** (`results_v3/post/compare_v2c_vs_v3a.txt`, poplar `pc_v2c` vs `pc_v3a`):
- stage models s0–s6 byte-identical to v2; s7, s8, s9 and the final model differ only in the 9 GPR strings (same reactions, metabolites, bounds and stoichiometry; genes 832 -> 843);
- 150 of 162 result tables byte-identical, including every ATP matrix, every audit table, `s8_*`, `s9_pfba_scenarios.tsv`, the gapfill lists and the A1/vitamin tables. The 12 others: `stage_table.tsv` (only `n_genes` 832 -> 843 and `n_open_geneless` 36 -> 27 at s7–s9), `s7_V1_vitamin_cases(_annotated).tsv` (case wording + one new column; every number identical; none of the 9 reactions is essential for a vitamin), `s8_0_audit_summary.json` (all 31 v2 keys identical; 3 new v3 census keys), `pc_full_meta.json` and `s6/s7_gapfill_rounds.tsv` (timing, v3 keys), and the expression tables `s9_E1_coverage.json`, `s9_shared_normaliser.json`, `s9_gimme.tsv`, `s9_eflux_shared_pfba/fva_agreement.tsv`, which read GPRs by design: 1,332 instead of 1,323 scored reactions; E-Flux objective values identical in every condition and vmax, only alternative-optimum fluxes and agreement statistics move; GIMME objective flux identical, inconsistency blank 53.30 -> 53.71, SACA 124.82 -> 125.68, GFCA 47.64 -> 47.84, cellulose 43.56 -> 43.78 (9 more scored reactions, shared threshold 5.5685 -> 5.5699). `A1_why_not_captured*` were not regenerated (`aa_why.py` is a v1 analysis).
- Independent checker (`results_v3/post/indep/`): identical to v2 on A (0/244), B (0/60), C, D, E (5 flags), F (+0.0625 / +0.0491), H and I (66), except `n_genes` and the G route sizes (PLP 51 -> 52, NAD 125 -> 126; Kirk CoA 101 -> 102, PLP 46 -> 50, Met 79 -> 80) with identical de novo maxima: G solves its gene-supported-only LP (where the 9 newly annotated reactions are no longer blocked) on the same solver object just before the route pFBA, so Gurobi starts from a different basis and returns another, equally minimal route. On fresh models the PLP route is identical in v2 and v3 (max 7.478095, pFBA total flux 21.048413, 49 reactions).

### Determinism and acceptance (runs `pc_v3a` / `pc_v3b`, poplar 2026-11-24 11:50–12:27 CST)
- Two complete s0–s9 runs of the final code, PYTHONHASHSEED 0 (`pc_v3a`, = `results_v3/`) and 4242 (`pc_v3b`): all 11 stage/final model JSONs byte-identical (final model md5 **75c10763e8d966988b3d932e6b8c166b**), 158 of 161 tables byte-identical, the other 3 (`pc_full_meta.json`, `s6/s7_gapfill_rounds.tsv`) timing only (`results_v3/post/determinism_seed0_vs_seed4242.txt`, `models_md5_seed*.txt`). The export rebuilt twice gives the same md5s (`diagnostics/v3/export_logs/md5_first.txt`, `md5_second.txt`).
- Chain audits, every stage s1–s9 (`stage_table.tsv`): ATP from nothing (9 compartments, aerobic/anaerobic, H+ open and closed) 0/36; electron creation 0/96; O2/H2O2 creation with O2 closed 0/30; open oxidant-forming directions 0; non-whitelisted DB-direction violations (H2O-tolerant) 1 (rxn09417_m0, as v1/v2).
- s8 (`s8_0_audit_summary.json`, identical to v2): no net O2 production with O2 open, catalase O2 = half the oxidase H2O2; ATP per carbon 976 rows, 0 violations; strict carbon balance +0.0625 of 78.50 (simulation) and +0.0491 of 60.01 (defined medium), strict carbon-creation LP 0 on both; no-carbon growth 0; KirkDefined growth 1.199399 (thiamine closed 1.199177).
- CFCMM validation (`diagnostics/v3/atp_harness_validate/`, `run_atp_tests.py --only validate --skip-caecom`): 30 / 22 / 12 / 4 / 2 / 0 / 8.25 reproduced, `A_validation_cfcmm.tsv` identical to v2; `selftest.py` 15/15 PASS, `atp_harness/results/selftest.tsv` unchanged.
- `aox_route_probe`: CIII-KO glucose ATP 12, no lactate flux. `aa_stage_probe` (Kirk): s3 makes none of Pro/Lys/Ile/Phe/Tyr/Arg/His/Trp/Met/Val/Leu; s4 and final make all, values as v2.

### Export (`../export/`, nothing saved)
`Phchr4_2_pc_full_final` -> **276551/42/3** (v2 = 42/2). Curated input `export/inputs/Phchr4_2_pc_full_final.json` md5 75c10763e8d966988b3d932e6b8c166b (v2 input kept as `inputs/superseded/Phchr4_2_pc_full_final_v2_276551_42_2.json`); export 1,328 reactions (35 (0,0) removed), 9,221 compounds, **833 features**, md5 05057622c22f1c47ade271a908612766; payload `payloads/Phchr4_2_pc_full_final.save_objects.json` md5 **0fb20a1bb6da17b45c4f186a2d26982c**, 5,367,781 bytes. Validation PASS: round trip (stoichiometry / bounds / formula / charge / GPR-logic mismatches 0; 58 GPR strings differ only in term order), typespec (KBaseFBA.FBAModel-15.0, jsonschema errors 0, 833 feature refs all in 276551/7/1), ATP matrix 24/24 identical (CI glucose 30), s9 scenario grid 48/48 identical and equal to `results_v3`, KBase-Media checks 8/8. `build_exports.py` / `validate_exports.py` now default to `results_v3` and log `s7_v3_kofam_gpr_attachments`; `build_payloads.py` provenance says v3.

### Open issues (v3)
1. **T2 (thiamine): the de novo TPP route is the mis-mapped r-14-hm_c0**, an element-creating reaction (see T2). Blocking it (as Cc does) makes thiamine uptake-only but growth thiamine-limited at the current medium caps; needs a decision on r-14-hm, the thiamine uptake caps and/or the bio1 TPP coefficient.
2. **T1: gene_10045 / rxn02228_c0** left as is (rule undecided; dead-end reaction, no flux effect either way).
3. **EC renumbering**: 4 gene-less gapfilled reactions (ferrochelatase, ERG1, COQ-decarboxylase step, ERG25) have strong KOfam genes reachable only through the KEGG reaction link, not the DB EC. Attaching them needs a rule extension (user decision).
4. **Paralog GPRs**: rxn03894_c0 (COQ2) gets 4 K03179 (UbiA family) genes; some may be other UbiA-family prenyltransferases. The rule takes every assigned gene.
5. The v2 open issues 1, 3, 5–8 are unchanged (growth rates; Pc-only DB-direction whitelist; localisation duplicates; aconitase gene evidence; polymers outside bio1; rxn09566_c0, rxn01360_c0, rxn00966 still gene-less (no K18240 gene above 0.093), orphan metabolites). v2 issue 8's "gapfilled gene-less reactions with rank-1 KOfam genes" is resolved.

## Version 2 (2026-11-20): user decisions D1–D3

`pc_full.py` v2 implements the three user decisions on the round-3 judgment calls. The code is in `v2_fixes.py` (D1, D2, the namespace part of D3), `aa_pass.py` (the A1 amino-acid pass), `make_kegg_aa_table.py` + `inputs/kegg_raw_aa/` (KEGG amino-acid modules fetched 2026-11-20) and `aa_why.py` (why the steps were missed). The new defined medium is built by `../../media/scripts/build_defined_media.py`. Results: `results_v2/` (`results_round3/` = v1, unchanged). Nothing was saved to KBase; no benchmark value is used as a target.

**Runs (poplar, 2026-11-20).** Two complete s0–s9 runs of the final code with `run_pc_full.sh` (`PC_RUN_DIR`, temporary LP files in the run dir): `pc_v2c` (PYTHONHASHSEED 0, = `results_v2/`) and `pc_v2d` (4242); see "Determinism and acceptance" below. Earlier runs of this version: `pc_v2dev` (s1–s9 on the v1 s0 model) and `pc_v2a` / `pc_v2b` (s0–s9) — identical to the final runs up to the methionine step (MTHFR, see D3) and its consequences (s6 gapfill 32 -> 31, genes 831 -> 832, open gene-less 37 -> 36). The step was added after `post_v2.sh` showed that methionine on the defined medium depended on a gene-less gapfilled MTHFR although KOfam assigns K00297. The dev run's temporary LP files went to poplar `/tmp` (library default) before `TMPDIR` was set; the final runs keep them in the run directory.

| | v1 (276551/42/1, `results_round3/`) | v2 (`results_v2/`) |
|---|---|---|
| glucose CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO / anaerobic / no C | 30 / 22 / 13.5 / 5.5 / 2 / 0 | **30 / 22 / 12 / 4 / 2 / 0** |
| acetate CI / noCI / AOX / noCI+AOX | 8 / 5 / 2 / 0 | 8 / 5 / 2 / 0 |
| audits every stage s1–s9: ATP from nothing / e- creation / O2-H2O2 (O2 closed) | 0/36, 0/96, 0/30 | 0/36, 0/96, 0/30 |
| non-whitelisted DB-direction violations | 1 (rxn09417_m0) | 1 (rxn09417_m0) |
| growth, simulation medium MaltExtract_aerobic (h-1) | 0.612993 (Trp / niacin import) | 1.595371 (carbon: maltodextrin caps) |
| growth, vitamin-open gapfill medium | 0.711416 | 1.609874 |
| growth, defined medium KirkDefined_aerobic (no amino acid) | 0 | **1.199399** (thiamine closed: 1.199177) |
| amino acids required from the simulation medium | Pro, Lys, Ile, Phe, Tyr, Arg, His, Trp | **none** (only O2 and the inorganic ions) |
| strict carbon balance at the optimum (every species by its formula) | −3.81 of 25.96 C-mmol (14.7 % created) | **+0.0625 of 78.50** (0 % created); defined medium +0.0491 of 60.01 |
| strict carbon-creation LP (max C out + growth·C(bio1) − C in) | 186 (simulation medium) | **0** (both media) |
| model (final, internal reactions / genes / open gene-less) | 1,342 / 828 / 37 | 1,360 / 832 / 36 |
| gapfill s6 / s7 | 33 / 2 | 31 / 2 |
| exported FBAModel (reactions / features / payload md5) | 1,310 / 818 / 6210cd33… | 1,328 / 822 / 432d2c3b8f86d78033ac15540cedfa84 |

### D1: rxn00499_c0 (NAD-L-LDH) loses gene_10045

`v2_fixes.ldh_gene_fix` (s1, before `restore_directions`; table `s1_D1_ldh_gene_fix.tsv`) removes gene_10045 from the GPR of rxn00499_c0. gene_10045 is KOfam K00467 lactate 2-monooxygenase (EC 1.13.12.4); Phchr4_2 has no K00016 gene. With no gene left, the reaction has no evidence in this organism and is **removed**; `rxn00499` is added to `atp_safe_gapfill.PC_EXTRA_BLACKLIST`, so no gapfill re-adds it (none did). gene_10045 stays on `rxn02228_c0` (3-mercaptolactate:NAD oxidoreductase, an LDH side activity), which the decision did not cover (open issue).

Effect: the AOX rows are 12 / 4 from s2 on (s2: 27 / 21 / 9 / 3, s3–s9: 30 / 22 / 12 / 4) — the CFCMM values, which were not targeted. Growth on the v1 model was unchanged by D1 alone (0.612993). No other gene-less route recreates the lactate → Cyb2 → CIV bypass: `aox_route_probe.py` on the final model shows no lactate flux under CIII-KO (`post/aox_route_probe.txt`), and `s8_diag_cyb2_closed` equals the primary row. The D-LDH rxn00500_m0 (gene_6021) is mitochondrial and acts on D-lactate; it does not reach Cyb2.

### D2: one glycogen unit; bio1 at constant glycogen mass

**Unit.** Every glycogen species (cpd00155 in c0, e0, v0, z0) now has the formula of **one glucosyl residue, C6H10O5**. Every glycogen reaction in the draft already treats glycogen as one glucose unit (UDP-glucose -> UDP + glycogen; glycogen + H2O -> glucose), so no carbon coefficient had to change. `v2_fixes.glycogen_unit_fix` (s1; `s1_D2_glycogen_unit.tsv`):

| reaction | before (model) | after | change |
|---|---|---|---|
| rxn13300_c0 glycogen synthase (gene_2798) | UDP-glc -> UDP + glycogen (C +18 with C24) | same equation | element-balanced with C6H10O5 |
| rxn13297_c0 glucan 1,4-α-glucosidase (gene_3773) | glucose -> glycogen + H2O (DB '<', DB entry MI:C:-18) | glycogen + H2O -> glucose | balanced; **hydrolysis only** (Pc whitelist + correction) |
| r0217_c0 (gene_11698 or gene_9640) | glycogen + H2O <=> GLC_c0 (GLC: no formula) | glycogen + H2O -> GLC_c0 | GLC_c0 = C6H12O6; hydrolysis only |
| r0206_e0 (gene_11698) | glycogen + H2O <=> GLCe_e0 | glycogen + H2O -> GLCe_e0 | GLCe_e0 = C6H12O6; hydrolysis only |
| r0441_e0 (gene_7884) | glycogen <=> dglc-e_e0 (no H2O) | glycogen + **H2O** -> dglc-e_e0 | H2O added; dglc-e_e0 = C6H12O6; hydrolysis only |
| EX_cpd00155_e0 | exchange | unchanged | |

In v1 the optimum made glycogen by the **reverse** of r0217 (maltose -> GLC_c0 -> glycogen, without UDP-glucose). Now glycogen is made only by glycogen synthase from UDP-glucose. Charges were not changed: the Track A draft stores charge 1 on almost every species (water included), so charge balance is not informative in this model.

**bio1 coefficient (mass constant).** 0.347863 mmol/gDW × 666.5777 g/mol (C24H42O21) = 231.878 mg/gDW; / 162.1406 g/mol (C6H10O5) = **1.430104 mmol glucosyl/gDW**. The glycogen carbon in bio1 rises from the 2.087 C-mmol/gDW that the network actually supplied (0.3479 glucosyl units) to 8.581 (the formula claimed 8.349 as C24; the difference is the one H2O per C24 unit, 6.27 mg). Override option (not applied): keep 0.347863 mmol of glucosyl units (56.40 mg/gDW, growth unchanged by D2); then bio1 claims 175 mg/gDW less mass.

**Other polymers.** bio1 contains no other polymer: its only other carbohydrate is trehalose (C12H22O11, a defined disaccharide; rxn02004 / rxn15001 / rxn00605 are carbon-balanced). Chitin, glucans and mannan are not in bio1. `s8_D2_polymer_reactions.tsv` lists every polymer reaction with its carbon balance and flux capacity:
- r1050_e0 (mannanase, mannan C18H32O16 -> 1 mannose) and r0442_e0 (glucoamylase, starch C12 -> 1 glucose) were reversible; their reverse creates 12 / 6 C per unit and gave a strict carbon-creation LP of 120 C-mmol/gDW/h on the defined medium (via EX_cpd11685_e0). Both are set to **hydrolysis only** (same rule as the glycogen hydrolases; Pc correction).
- r-0007_c0 (UDP-glucose -> 1,6-β-glucan C18, +12 C) and rxn06151_c0 (chitin deacetylase, +12 C) still have a carbon-creating direction open, but carry no flux in either medium (FVA 0: the products are dead ends). Reported, not changed.

**Strict carbon balance** (`s8_D2_carbon_balance_strict.tsv`; every species by its model formula = the verifier's test F and `carbon_audit` with `glycogen_as_unit=False`, which is now identical to `=True`): simulation medium C in 78.503, out 23.221, biomass 55.220, residual **+0.0625** (carbon going to formula-less species, none created); defined medium +0.0491 of 60.013. No carbon-unbalanced reaction carries flux. The strict carbon-creation LP is 0 on both media (v1: 186).

### D3: amino-acid prototrophy (A1 pass)

**Organism.** P. chrysosporium grows and degrades lignin on a chemically defined glucose / ammonium tartrate / mineral-salts medium; "thiamine was the only vitamin required" (Kirk TK, Schultz E, Connors WJ, Lorenz LF, Zeikus JG 1978, Arch Microbiol 117:277–285, doi:10.1007/BF00738547). It must therefore make all 20 amino acids from ammonium.

**Medium.** `KirkDefined_aerobic` (`../../media/out/`, `build_defined_media.py`, `defined_media_build_meta.json`): glucose (28 mM; uptake ≤ 10, the same glucose-equivalent cap as the malt media), NH4+ as the only N source, phosphate, sulfate, K+, Mg2+, Ca2+, Cl-, Na+, Fe2+/Fe3+, Mn2+, Zn2+, Cu2+, Co2+, molybdate, thiamine (1 mg/L thiamine·HCl), O2, CO2, H2O, H+. Salts and trace elements follow the HCLN recipe that cites Kirk et al. 1978 (as transcribed in PMC11921375); tartrate, the dimethylsuccinate buffer, NTA, B and Al are not offered.

**Method (s4, after the F4 vitamin pass).** `make_kegg_aa_table.py` parses M00015 (Pro), M00030 + M00433 (Lys, AAA pathway), M00570 (Ile), M00022 (shikimate -> chorismate), M00024 / M00025 / M00023 (Phe / Tyr / Trp), M00028 + M00844 + M00845 (Arg), M00026 (His) and M00010 (OAA -> 2-oxoglutarate, the carbon skeleton of Glu/Gln/Pro/Arg/Lys), plus the fungal CPS-A (K01955/K01956) and glutamate dehydrogenase lines; NAD from Trp is M00912 of the vitamin snapshot. Every KEGG REACTION line is one step (main substrate -> product = the biosynthetic direction). `aa_pass.candidates()` decides per step, in c0:
- covered: an open c0 reaction converts the step's substrate into its product (KEGG -> ModelSEED compounds through the DB aliases and `linked_compound`; lumped template reactions count);
- ADD_gene_supported: not in the model, a module-KO gene is assigned by KOfam and the Fungi template has the reaction (EC-consistent);
- ADD_localisation_duplicate: present only outside c0 (m0) -> c0 copy with the module-KO genes, flagged (as F4 / decision D8);
- ADD_spontaneous: KEGG lists no KO -> gene-less, flagged;
- missing_no_gene / missing_not_in_template: never added.
Directions: Fungi template, then ModelSEED DB, else reversible; then the F1–F3 layers (`s4_A1_direction_layers.tsv`: no change). The s4 audits make the same 3 fixes as in v1 (NTP-forming kinases rxn08981, rxn15108, rxn00770, from the V1 additions). Tables: `s4_A1_aa_steps_before.tsv` (75 step rows: 44 covered, 13 ADD_gene_supported, 12 ADD_localisation_duplicate, 1 ADD_spontaneous, 2 covered outside c0 only, 2 missing_no_gene = bacterial M00845 argF/argE, 1 not in template = M00433 R09720), `s4_A1_aa_reactions_added.tsv` (21 reactions: 10 gene-supported, 9 localisation duplicates, 1 spontaneous, 1 explicit), `s4_A1_aa_steps_after.tsv`, `s4_A1_aa_denovo.tsv`, `s7_/s8_A1_aa_cases_defined_medium.tsv`. Methionine is included as one manual line (map00670 MTHFR, K00297), because KEGG's methionine module M00017 is the bacterial/plant route and the fungal route was complete except for 5-methyl-THF.

**Per step in v1** (`results_v2/post/A1_steps_in_v1_final.tsv`, 75 rows on the v1 final model 276551/42/1): KEGG module and RN, KOs, the KOfam genes with score/threshold and rank, the ModelSEED reactions (DB KEGG aliases), the Fungi-template copies, the v1 model reactions with bounds and orientation, whether one is open in the biosynthetic direction, the step genes found on other model reactions, and the status (present_open / present_blocked_or_closed / missing_gene_supported / missing_spontaneous / missing_no_gene). `A1_denovo_v1_final_all_aa_closed.tsv`: v1 makes none of the targets without amino acids.

**Per amino acid** (max de novo with all 20 amino acids + niacin closed, defined medium; evidence class of every essential addition):

| target | cause in v1 | fix (s1 / s4) | genes (KOfam score/threshold) | evidence | de novo |
|---|---|---|---|---|---|
| Pro | GSA -> P5C (R03314) and P5C reductase (R01251) missing | rxn02374_c0 spontaneous; rxn00931_c0 | – ; gene_1915 K00286 (2.27) | spontaneous (gene-less, flagged); KO | 10.55 |
| Lys | homocitrate synthase, homoaconitase, 2-aminoadipate transaminase, LYS9 missing; homoaconitate hydratase, HICDH, LYS1 only in m0; LYS2 lump on a custom species | rxn00202_c0, rxn02466_c0, rxn01423_c0, rxn01663_c0; c0 copies rxn03034, rxn01419, rxn00510; namespace s-0861 -> cpd00705 in r-0650 / r-0651 | gene_9177 K01655 (2.06); gene_6059 K17450 (1.13); gene_618/gene_1558 K00838 (1.51/1.20); gene_10427/gene_10444 K24034 (SPE3-LYS9 fusion, 1.42/1.10); gene_6826 K01705, gene_943 K05824, gene_6044 K00290; gene_10117 K00143 | KO; localisation duplicate; namespace | 7.83 |
| Ile | ALS (R08648) and DHAD (R05070) only in m0, KARI and BCAT in c0 | c0 copies rxn08043, rxn03437 | gene_1706/gene_4901 K01652/K01653; gene_4696/gene_8075 K01687 | localisation duplicate | 8.00 |
| chorismate (-> Phe, Tyr, Trp, pABA) | chorismate synthase (R01714) missing | rxn01255_c0 | gene_4333 K01736 (4.12) | KO | 5.94 |
| Phe | chorismate only | – | – | – | 5.77 |
| Trp | chorismate only | – | – | – | 4.74 |
| Tyr | chorismate; prephenate dehydrogenase (R01730) and Tyr aminotransferase (R00734) missing | rxn01269_c0, rxn00527_c0 | gene_1705 K00211 (1.67); gene_618/gene_1558 K00838 | KO | 5.94 |
| Arg | NAGK, NAGSA reductase, OTC only in m0; ASS made a second argininosuccinate id (cpd29673) that ASL does not use | c0 copies rxn01917, rxn02465, rxn01019; rxn01434_c0 | gene_7558 K12659; gene_2799 K00611 (1.59); gene_3474 K01940 (5.17) | localisation duplicate; KO | 9.25 |
| His | phosphoribosyl-AMP cyclohydrolase (R04037) missing | rxn02835_c0 | gene_404 K14152 HIS4 (1.26) | KO | 8.87 |
| Glu (+ Gln, Pro, Arg, Lys skeleton) | no net cytosolic 2-oxoglutarate: aconitase only in m0; the 2-oxodicarboxylate carrier exchanges 2-OG for 2-oxoadipate only | rxn00973_c0 (c0 copy of the draft's aconitase, GPR gene_6059), flagged | gene_6059 (KOfam K17450 homoaconitase 1470/1302; K01681 aconitase below threshold; no gene is assigned K01681) | localisation duplicate, KOfam K01681 unassigned | 12.20 |
| Met | 5,10-methylene-THF -> 5-methyl-THF (MTHFR, R07168) only in m0 (rxn31870_m0); v1's s6 gapfill added a gene-less c0 MTHFR (rxn04954) although KOfam assigns K00297 (its EC 1.5.1.54 differs from the ModelSEED EC 1.5.1.20, so the post-hoc EC match missed it) | c0 copy rxn04954 | gene_2154/gene_3800 K00297 (1.97/1.95) | localisation duplicate | 6.97 |
| NAD from Trp | Trp | – (M00912 steps from F4; spontaneous rxn02989_c0 gapfilled at s7, as in v1) | | spontaneous (gene-less) | 2.36 |

The pass adds no gene-less enzymatic step: the only gene-less steps on any amino-acid route are the two spontaneous ones (GSA -> P5C added at s4; ACMS cyclisation rxn02989 by the s7 gapfill, as in v1). With all 20 amino acids closed on the defined medium, no amino acid depends on a gapfilled reaction (closing each gapfilled reaction in turn), and the verifier's test G finds methionine gene-supported (7.33 with every gene-less reaction blocked). No gapfill on the defined medium was needed. The s6 gapfill changed against v1 (33 -> 31): rxn00959 (benzoate 4-monooxygenase) and rxn01039 (cinnamate -> benzoate) are gone, because 4-hydroxybenzoate for ubiquinone now comes from chorismate through the gene-less E2 gapfill rxn00966 (chorismate pyruvate-lyase, flux 0.0078 at the simulation optimum); rxn04954 (MTHFR) is gone because A1 adds it with genes. Thiamine: the model makes thiamine de novo (growth without it 1.199177), whereas Kirk et al. 1978 report that P. chrysosporium requires it (open issue).

**Why the annotations and the pipeline missed these steps** (one row per uncovered v1 step, 36 rows / 27 distinct KEGG steps; `results_v2/A1_why_not_captured.tsv`, `aa_why.py`: master template 25992/245/2 GPRs, template genomes 104/5 and 104/6, the Track A BLAST+ 2.2.29 table and BBH pairs, v1 s0/s1 models and logs):
- **(a) strict mutual-best propagation — the main cause (11 of the added steps, incl. MTHFR).** Track A gives a Phchr4_2 gene only the reactions that the master template links to its *mutual-best* template protein. For every missing gene-supported step the KOfam gene does have a mutual-best partner, but the template links that partner to no reaction (chorismate synthase gene_4333 -> AO090003000081; prephenate DH gene_1705 -> AO090011000595; LYS9 gene_10427 -> AO090003001086), to a different reaction (homoaconitase gene_6059 -> CTRG_00642 = aconitase rxn00973_m0; 2-aminoadipate / Tyr transaminase gene_618 -> ATEG_09275 = Phe transaminase rxn00493 only; P5C reductase gene_1915 -> YALI0B14399g = pyrroline-2-carboxylate reductase r-0936; HIS4 gene_404 -> PAS_chr1-4_0160 = three other HIS4 reactions; ASS gene_3474 -> CTRG_01005 = rxn29991; MTHFR gene_3800 -> Pc15g00480 = the m0 copy rxn31870, gene_2154 -> YALI0B14465g = no reaction), or only to a z0 custom reaction (homocitrate synthase gene_9177 -> PAS_chr1-4_0421 = R-r424_z0, which post-processing drops because only ids containing 'rxn' are re-added). The template proteins that *are* on the step reaction reach 85–99 % of the gene's best score, below the 100 % rule.
- **(h) compartment (8 added steps + aconitase).** The partner is linked only to the m0 copy (NAGK / NAGSA reductase PICST_55623, OTC ATEG_05492, LYS1 ATEG_04713, HICDH CTRG_00945, homoaconitate hydratase PICST_88705, ALS YALI0C00253g, DHAD ATEG_04415), so the draft has those steps only in m0, while the next steps are in c0. Same for aconitase.
- **(c) custom species / ids (3 cases).** r-0650 / r-0651 (LYS2) use the custom 's-0861' L-2-aminoadipate (fixed by a namespace bridge, as the round-3 cysteine fix); rxn29991 (ASS) makes cpd29673, a second ModelSEED id for argininosuccinate that ASL rxn00802 (cpd02152) does not consume; r-0936 is linked to the P5C reductase genes but uses Δ1-pyrroline-2-carboxylate (cpd02651).
- **(g) gene-less template reaction (1 step).** The spontaneous GSA -> P5C reaction rxn02374 has no gene in the master template, so `keep_nogene_rxn = 0` drops it.
- **(b) untranslatable template genes (104/5 not in 104/6).** Present for 1–4 template proteins of most steps (K. lactis KLLA0… ids) but never decisive: every step also has translatable template proteins. Only the LYS2 sub-steps rxn06802 / rxn06675 have no translatable template gene; the lumped r-0650 / r-0651 cover them.
- **(d) direction layers.** Not a cause of any auxotrophy. s1 closes two c0 reactions that match a step: LYS2 adenylation rxn02224_c0 (Fungi-template direction '<'; the lumped LYS2 reactions r-0650 / r-0651 make it irrelevant) and the L-amino-acid oxidase RXN2T-450 (Tyr + O2 -> HPP + NH3 + H2O2, kept O2-consuming by the MetaCyc 'L2R' token, correctly: its reverse would make Tyr from HPP and H2O2). The v1 s0 'routes' to Trp/Phe/Arg (verifier) were reversed reactions of other pathways, correctly forbidden by s1.
- **(e) gapfill media (all steps).** Both gapfill media supply all 20 amino acids; the import-only growth ceilings are 0.43 (Gly) to 3.56 (Pro) h-1, above the gapfill target 0.1 h-1, so neither gapfill had a reason to add biosynthesis (no amino-acid step among the v1 s6/s7 gapfilled reactions).
- **(f) F4 scope (all steps).** The F4 KEGG snapshot of 2026-11-13 holds only the vitamin, spermidine and purine modules.

### Determinism and acceptance (final runs `pc_v2c` / `pc_v2d`)
- **Determinism.** PYTHONHASHSEED 0 vs 4242: all 11 stage/final model JSONs are byte-identical (md5; final model e692364f5eb9c248eadd481315cecb7b), 157 of 159 result tables are byte-identical, the other 2 (`pc_full_meta.json`, `s7_gapfill_rounds.tsv`) differ only in timing (`results_v2/post/determinism_seed0_vs_seed4242.txt`, `models_md5_seed*.txt`). The export (`build_exports.py` + `build_payloads.py`) rebuilt twice gives the same payload md5.
- **Chain audits, every stage s1–s9** (`stage_table.tsv`): ATP from nothing in all 9 compartments, aerobic/anaerobic, H+ open and closed 0/36; electron creation 0/96; O2/H2O2 creation with O2 closed 0/30; open oxidant-forming directions 0; non-whitelisted DB-direction violations (H2O-tolerant) 1 (rxn09417_m0, CFCMM SDH, as v1).
- **s8** (`s8_0_audit_summary.json`, `s8_o2_open_simulation_medium_audit.tsv`, `s8_3_atp_per_carbon_scan.tsv`, `s8_D2_carbon_balance_strict.tsv`): O2 open on the simulation medium: no net O2 secretion (catalase open or blocked), no reaction in an oxidant-forming direction at the optimum, catalase O2 = half of the oxidase H2O2; per-exchange ATP per carbon 976 rows, 0 violations, 0 flags > 5.5, 0 negative C balances; joint co-feeding ATP / carbon excess 0 / 0; no-carbon growth 0; NADH P/O 3.0; strict carbon balance and creation LP as in D2.
- **Verifier's independent checker** (`../verify/round3/indep_verify.py`, `results_v2/post/indep/`, run by `diagnostics/v2/post_v2.sh` on `pc_v2c`): A energy/redox creation 244 tests, 0 fail; B O2/H2O2/O2- creation with O2 closed 60 tests, 0 fail; C no non-catalase O2 producer at the optimum, max net O2 secretion 0, catalase O2 0.0730 = half of the oxidase H2O2 0.1461 (C1 structural: rxn09566_c0, as v1); D anti-DB fluxes at the optimum only whitelisted ones plus the Pc-only rxn00379_c0, and open against the shared whitelist rxn00379_c0, rxn09417_m0 and now **rxn13297_c0** (Pc-only D2 entry), matcher disagreements 0; E 1,330 rows, the same 5 flags as v1; F residual +0.0625 (simulation) / +0.0491 (defined medium), no carbon-unbalanced reaction with flux; H matrix 30 / 2 / 0, acetate 8 / 0, and the latent Cyb2 loop probe "no carbon + Cyb2 reversible" is now **0** (v1: 750; it needed rxn00499_c0); I 66 one-directional H2O-consuming non-hydrolases (v1 65; new: rxn00202_c0 homocitrate synthase, a Claisen condensation with thioester hydrolysis, correct direction).
- `aox_route_probe.py`: CIII-KO glucose ATP 12, no lactate flux (MPC + PDH only). `aa_stage_probe.py` on the defined medium: s3 makes none of Pro, Lys, Ile, Phe, Tyr, Arg, His, Trp, Met, Val, Leu; s4 and the final model make all of them.
- **CFCMM validation and self-tests** (`atp_harness`, unchanged code): `run_atp_tests.py --only validate --skip-caecom` reproduces 30 / 22 / 12 / 4 / 2 / 0 / 8.25 (`A_validation_cfcmm.tsv` byte-identical); `selftest.py` 15/15 PASS, `results/selftest.tsv` unchanged (`diagnostics/v2/atp_harness_validate/`).
- **s9** (`s9_*`): growth now separates the conditions on the simulation medium (blank 1.5954, cellulose 2.7952, GFCA 3.3711, SACA 3.5790 with acetate uptake; 2.7952 for all three without it); non-growth ATP, gas not limiting, 314.08 / 614.08 / 758.08 / 810.08 (v1 312.7 / 612.7 / 756.7 / 808.7). GIMME inconsistency blank 53.3 / SACA 124.8 / GFCA 47.6 / cellulose 43.6 (v1 16.4 / 13.1 / 2.8 / 1.6): the objective ≥ 0.9·max now forces the new biosynthesis flux through low-expressed reactions. E-Flux at vmax 10,000 no longer reaches a cap (0.74 / 0.47 / 0.59 / 0.70).

### Open issues (v2)
1. **Growth rates are high**: 1.60 h-1 on malt extract and 1.20 h-1 on the defined medium (yield ≈ 0.67 gDW per g glucose), now carbon-limited. bio1's components sum to ≈ 0.93 g/gDW of formula mass (with the 231.9 mg glycogen kept by D2); the biomass mass closure and the GAM are not curated.
2. **Thiamine**: the model makes thiamine de novo (defined medium without thiamine 1.199177), but Kirk et al. 1978 report that P. chrysosporium requires it.
3. **Pc-only DB-direction whitelist**: rxn13297_c0 joins rxn00379_c0 (open against the shared whitelist in the verifier's test D).
4. **gene_10045** remains on rxn02228_c0 (3-mercaptolactate:NAD oxidoreductase, an LDH side activity), not covered by D1.
5. **Localisation**: 9 A1 c0 copies of m0 enzymes plus the c0 aconitase (all flagged `localisation_duplicate`); the in vivo routes (mitochondrial Lys/Arg/Ile steps with carriers) are not modelled.
6. **Aconitase gene evidence is weak**: no Phchr4_2 gene is assigned K01681; rxn00973 (m0 and the new c0 copy) uses gene_6059, KOfam K17450 (homoaconitase).
7. **Polymers outside bio1**: r-0007_c0 (1,6-β-glucan) and rxn06151_c0 (chitin deacetylase) keep a carbon-creating direction open but carry no flux; the aflatoxin custom reactions r1070 / r1076 / r1079 have C-imbalances of 1–2 with open directions and no flux (strict creation LP 0).
8. The other round-3 items stay open: rxn09566_c0, rxn01360_c0 (O2/H2O2 DHODH form), gapfilled gene-less reactions with rank-1 KOfam genes on sterol / heme / Q routes, now plus rxn00966 (chorismate lyase, gene-less), 7,210 orphan metabolites.

## Full-pipeline rerun (`../run_full.sh`, 2026-11-19)
`results_round3/` and the repo export now come from `run_full.sh` (poplar `full_run3`; `full_run4` with PYTHONHASHSEED 4242 is byte-identical apart from timing; see `../RESULTS_FULL.md` section 1).
- **One code change in this folder.** `stage_s0` now writes `notes["source_file"]` relative to `kbase_pipeline/`. `biot_model_tools.load_fbamodel_file` stored the absolute draft path, so every stage model depended on the run directory. Nothing reads this note.
- **Effect on the results.** Every reaction, bound, GPR and table is unchanged against verify6. The final model md5 changed only through this note: export input 471866fe… (was f7bdfd2b…).

## Round-3 adversarial verification (2026-11-19)

**Code-path note.** `results/` holds the integration-round-2 run (before this section). `results_round3/` holds the end-to-end run of the **current** `pc_full.py`, with the round-3 cysteine fix below (poplar `verify6/pc/`, 12:31–12:59 CST; models in `/scratch/afreiburger/biot_poplar/integration/verify6/pc/models/`). Where the two disagree, `results_round3/` is current. The verifier's own code and outputs are in `../verify/round3/` (`indep_verify.py`, probes, `checks/`).

**Determinism of the round-3 code.** A second full run (`verify6b/`, PYTHONHASHSEED 4242; `verify6` had no seed) gives 11/11 identical models and 140/143 byte-identical tables. The other 3 differ only in timing (`../verify/round3/checks/v6_vs_v6b_determinism.txt`).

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

Amino acids still required from the medium: Pro, Lys, Ile, Phe, Tyr, Arg, His and Trp (`results_round3/s7_nutrient_requirements_simulation_medium.tsv`; Cys and Met are no longer essential).
- Pro, Lys, Ile, His and Tyr cannot be made even by the all-reversible s0 draft.
- Trp, Phe and Arg are made by s0 only through reversed reactions, which s1 correctly forbids (`../verify/round3/checks/v6Pc_aa_bisect.txt`):
  - Trp: chorismate mutase rxn01256 and prephenate dehydratase rxn01000 run backwards (from Phe);
  - Phe: anthranilate synthase rxn00727, PRAI/IGPS rxn00791 / rxn02507 and Trp synthase rxn01964 run backwards (from Trp);
  - Arg: arginase rxn00394 and urease run backwards.
- So these are draft-level pathway gaps, not direction errors. This is still the most important open issue.

### Independent audits (verifier's own code, `../verify/round3/indep_verify.py`; round-2 final and round-3 final)
All of these pass on both models:
- **Energy and redox creation from nothing:** 244 tests, 0 fail. ATP/GTP/UTP/CTP/PPi/acetyl-CoA, NAD(P)H/FADH2/FMNH2, all quinol pools, cyt c, Fd, H2 and GSH, in every compartment; O2 closed or open, H+ closed or open.
- **O2/H2O2/O2- creation with O2 closed:** 60 tests, 0 fail, in every compartment, both on the simulation medium and with every uptake open.
- **O2 open, at the growth optimum:** no non-catalase reaction makes O2. Catalase makes exactly half of the H2O2 from O2-consuming oxidases (round 3: 0.02805 vs 0.05611). Maximum net O2 secretion is 0.
- **Flux against the DB direction:** checked with a separate matcher that tries every compartment assignment and is tolerant of H2O. The only anti-DB fluxes at the optimum are the whitelisted rxn00781, rxn01022 and rxn03063, plus (round 3) the Pc-only rxn00379 and rxn34008. The matchers never disagree. The verifier checks against the shared whitelist, so it counts rxn00379_c0 as a second open violation in round 3. With `PC_DB_WHITELIST` the chain's own count stays 1 (rxn09417_m0); this is not a regression.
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

## Verifier fixes (integration round 2, 2026-11-13)

Every fix below is evidence-based and labelled. None targets a benchmark. The shared ones live in `atp_harness/biot_model_tools.py` (see `atp_harness/README.md`, "Verifier fixes"), so the C. churrovis chain uses the same rules.

**Before → after (same draft, same chain):**

| | pre-fix (verified run) | after F1–F5 |
|---|---|---|
| glucose aerobic CI / noCI / AOX+CIII-KO / noCI+AOX+CIII-KO / anaerobic / no C | 28.5 / 20.5 / 13.5 / 7.0 / 2 / 0 | **30 / 22 / 13.5 / 5.5 / 2 / 0** (un-fitted; 4 of the 6 CFCMM glucose values reproduced: CI, noCI, anaerobic, no C; AOX rows 13.5 / 5.5 vs 12 / 4, see F5) |
| acetate CI / noCI / AOX / noCI+AOX | 8 / 5 / 2 / 0 | 8 / 5 / 2 / 0 |
| growth, simulation medium (h-1) | 0.415183 | 0.415183 (still L-cysteine-capped) |
| growth with every O2/H2O2-forming direction forbidden | **0** (needed reverse amine oxidase) | 0.415183 |
| open oxidant-forming directions (structural) | 27 | **0** |
| non-whitelisted reactions open against the DB direction | 84 (verifier count) | **1** (rxn09417_m0, CFCMM-grafted SDH, below) |
| anti-DB fluxes at the growth optimum | 7 (GAPDH, ERG6, rxn30417, rxn02250, rxn22781, rxn00921, rxn07337) | 3, all whitelisted with justification: GAPDH rxn00781, MTAP rxn01022, ERG6 rxn03063 |
| no-carbon ATP after adding a pyruvate uniport c0<->m0 | **1000** (latent Cyb2 loop) | **0** |
| reactions with changed orientation in the final model | – | 104 (`results/verifier_round2/final_model_diff_vs_prefix.tsv`) |

Evidence: `results/verifier_round2/verifier2_checks_prefix_final.tsv` and `verifier2_checks_final.tsv`, made by `diagnostics/verifier2_checks.py`. They are independent of the chain's own audits.

### F1 Hydrolysis-rule guard (shared; `atp_harness` `_hydrolysis_guard`)
- `restore_directions` no longer applies its hydrolysis rules to condensing enzymes. A reaction is treated as condensing when it has no class-3 EC and has an EC 4.2.1.- (hydro-lyase) or 2.5.1.- (alkyl/aryl transferase). The EC comes from the DB, else from the KOfam ECs of its GPR genes (`gene_ec`).
- s1 passes the Phchr4_2 KOfam ECs.
- **Enumeration on this draft** (`atp_harness/results/hydrolysis_rule_audit_Phchr4_2.tsv`): round 2 set 155 reactions with a hydrolysis rule. The guard releases 6:

  | reaction | round 2 | now | verdict |
  |---|---|---|---|
  | rxn00953_c0 cystathionine beta-synthase (4.2.1.22) | hydrolysis only | condensation (correction) | **wrong in round 2** |
  | r910_c0 CBS / serine sulfhydrase (K01697 gene) | Cys desulfhydration only | Cys-forming (correction) | **wrong** |
  | rxn02200_m0 dihydropteroate synthase (2.5.1.15) | hydrolysis only | dihydropteroate-forming (correction) | **wrong** |
  | rxn15113_c0 psiMP glycosidase (4.2.1.70, DB '=') | hydrolysis only | reversible | debatable |
  | rxn00060_c0, rxn00740_c0 | forward | forward (template) | correct, no change |

  The other 149 keep the hydrolysis direction. 35 of them have no class-3 EC; these were reviewed by hand (glycosidases, lipases, peptidases, thioesterases, deaminases, phosphatases, UDP-sugar glycosyl transfers written with water).
- The shared `DIRECTION_CORRECTIONS` table, moved from the Cc chain, now runs in the Pc chain too (`direction_layers`). They set CBS, r910, DHPS, ERG6 and sulfite reductase to the product-forming direction (s1, 5 rows) and MTAP rxn01022 (s4).
- The guarded hydrolysis rule is also applied to reactions that bypass `restore_directions`: V1 additions (s4: rxn01437_c0 and rxn01669_c0 restricted to hydrolysis) and every MSGapfill candidate. The trigger was the first rerun, whose s6 gapfill added **SAM hydrolase rxn00125 in reverse** (MTA + homoserine -> SAM without ATP). That route is gone.

### F2 Oxidant rule and the canonical spermidine route
- **Oxidant rule** (shared `bt.oxidant_direction`, ported from Cc) at s1 on every reaction, on V1 additions, and on gapfill candidates and integrated reactions.
  - Catalase and SOD run only O2-producing. O2 chemistry runs only O2-consuming. H2O2/O2- chemistry without O2 runs only oxidant-consuming.
  - Refinement: when O2 and H2O2 sit on opposite sides, the direction consuming net oxidising equivalents is allowed. The case is rxn09566 'pyridoxal oxidase', 0.5 O2 -> 2 H2O2.
  - s1 restricted 9 reactions (`s1_direction_layers.tsv`): r0205, r0588, r0589, r0590, r0613, r1022, r-0592_x0, rxn13146, rxn20627_m0. 72 were already oxidant-consuming. rxn02250_c0 (amine oxidase, the verifier's case) is now (0, 1000) through its DB direction.
  - `etc_redox_rule` now orients O2-coupled reactions O2-consuming. The 9 peroxisomal acyl-CoA-oxidase lumps r-0407..r-0413_x0 and rxn09471/2_x0 flip from '<' to '>', so peroxisomal beta-oxidation is alive.
- **Spermidine** (bio1 component). V1 now also takes KEGG-module route evidence (F4) and includes the bio1 precursor modules M00133 / M00134 / M00034 (`inputs/kegg_modules_2026-11-13.tsv`). s4 adds these gene-supported reactions:
  - spermidine synthase **rxn01406_c0 (gene_10427 or gene_10444, K00797)**;
  - MTAP **rxn01022_c0 (gene_82 or gene_8348, K00772)**;
  - rxn05106_c0 (gene_9028), rxn05108_c0 (gene_618 or gene_1558), agmatinase rxn00858_c0.

  The DB direction of MTAP ('<', MTA synthesis) is the reverse of methionine salvage, so it is set to phosphorolysis (shared correction + whitelist).
- **Result.** At the growth optimum, spermidine is made by ODC rxn00470_c0 -> SAMDC rxn00127_c0 -> spermidine synthase rxn01406_c0 (0.002033 each). MTA is recycled by MTAP (0.002033). The gene-less homospermidine reactions rxn01405_c0 / rxn00015_c0 are absent, and rxn02250_c0 / rxn22781_c0 carry 0.
  - Max de novo spermidine with uptake closed: 0.809, through rxn00470, rxn00127 and rxn01406.
  - One gene-less step remains on the route: gapfilled MTRu-1P dehydratase rxn05104_c0. KOfam has no K08964/K16054 gene.
- **O2 / H2O2 acceptance on the SIMULATION medium** (`s8_o2_open_simulation_medium_audit.tsv`; all pass):

  | test | result |
  |---|---|
  | structural open oxidant-forming directions | 0 |
  | max NET O2 secretion with O2 uptake open, catalase/SOD open / blocked | 0 / 0 |
  | max O2 demand with O2 closed (8 compartments) and max H2O2 demand (7 compartments) | all 0 |
  | pFBA growth optimum: reactions in an oxidant-forming direction | 0 |
  | H2O2 sources at the optimum | glycolate oxidase rxn00333_c0 0.0061 + rxn01360_c0 0.0319 = 0.0381 |
  | catalase rxn00006_c0 at the optimum | 0.0190 O2 = 0.5 × the H2O2 formed, i.e. exactly the dismutation stoichiometry |

  With O2 closed (all-uptakes-open and no-carbon modes), the s8 test is 0/30.

### F3 Global ModelSEED-DB direction enforcement, H2O-tolerant (Pc now as Cc C1)
- `bt._orientation_vs_db` now falls back to an H2O-tolerant match, the same rule as the Cc verifier's `_orient_h2o_tolerant`. This applies to every DB use in this chain: the audit fix chooser, `_template_bounds` of V1, and the unbalanced-copy layer.
- **New:** `bt.enforce_db_directions` with the shared `DB_DIRECTION_WHITELIST` runs at s1 on every reaction, on V1 additions, and on gapfill candidates (the cc_gapfill `db_direction_filter` equivalent) and integrated reactions.
  - At s1: 82 restricted, 6 whitelisted kept (GAPDH rxn00781, SDH rxn00288, G3PDH rxn00616, GDA rxn01225, ERG6 rxn03063, sulfite reductase rxn34008), 1 conflict (rxn38902).
  - The electron-creating NTPase mis-mappings rxn38902 / rxn38903 are blocked, as in Cc.
  - New shared whitelist entries with justification: SCS rxn31087 (DB '<' wrong for the TCA cycle), ERG6 rxn03063, MTAP rxn01022.
- **Remaining DB violation:** rxn09417_m0, the CFCMM-grafted succinate:Q6 SDH. It is reversible in the validated CFCMM 251530/2/2; DB says '>'. s1 restricts the draft copy, and the s2 graft replaces it with the CFCMM copy (protected). It is reported, not overridden: SDH/FRD is physiologically reversible, the same reasoning as the rxn00288 whitelist entry.
- The verifier's examples: rxn30417_c0 is now (0, 1000) with 0 flux; rxn00921_c0 and rxn07337_c0 are no longer added by the gapfill; SCS rxn31087_m0 carries 1.68 in the TCA direction.
- ATP-dependent carboxylases (shared `carboxylase_direction`, ported from Cc and extended to CO2 as carbon donor) run ATP-consuming only. Found at the first rerun: glucose aerobic CI rose to **31 > 30** through cytosolic pyruvate carboxylase rxn11274_c0 plus **reverse** mitochondrial pyruvate carboxylase rxn00250_m0 (OAA + ADP + Pi -> pyruvate + ATP). That route moved pyruvate into m0 with no carrier cost. At s1 the rule restricted 6 reactions: r0822, rxn00250_m0, rxn00414_m0, rxn02889, rxn11274, rxn12897.

### F4 V1: gene-supported vitamin-route additions before gapfill
- **Candidates.** The round-2 DB `pathways` pattern UNION KEGG-module route evidence: `inputs/kegg_modules_2026-11-13.tsv`, fetched from rest.kegg.jp and parsed offline by `make_kegg_module_table.py`.
  - The modules are folate M00126/M00840/M00841 plus the map00790 pABA branch; riboflavin M00125/M00911; pantothenate/CoA M00119/M00913/M00120; thiamine M00127/M00895–M00899; PLP M00124/M00916; biotin M00123/M00573/M00577/M00950; NAD M00912/M00115 plus the map00760 NAD kinase step.
  - The bio1 precursor modules are spermidine M00133/M00134/M00034 and purines M00048/M00050, labelled as precursors.
  - A module line maps to ModelSEED through the DB KEGG aliases of its RN ids (the EC is used only when no alias exists). Gene support comes from the **specific module KO** assigned by KOfam.
- **Localisation duplicates.** When the draft has a module-KO-supported reaction only outside c0 and the template has a c copy, the c0 copy is added with the same GPR and flagged `localisation_duplicate`. These are the FOL1 steps rxn02200/02201/02503/02504 (gene_10040), KPHMT rxn00912 (gene_7112) and NADK rxn00077 (gene_4439 or gene_7206). Pattern-only or generic-EC candidates (glycine cleavage, acid phosphatase) are not duplicated.
- **NAD-variant DHFR** reactions (rxn00684, rxn01601, rxn14120) are no longer added: NADPH-specific enzyme, the same rule as the Cc chain (they would act as a transhydrogenase).
- **s4 added 73 gene-supported reactions**, up from 54: folate 13, NAD 16, CoA 16, thiamine 7, PLP 6, riboflavin 2, biotin 2, spermidine 5, purine 6. Examples:
  - BNA7 **rxn01437_c0 (gene_7073 or gene_7074, K07130)**, which the verifier flagged;
  - KMO rxn01438, kynureninase rxn01930;
  - SAICAR synthetase **rxn03147_c0 (gene_3852, K01923)**;
  - AIR carboxylase rxn05114 and rxn05115 (gene_137), GMP synthase, IMPDH, GMK;
  - pABA synthase rxn01257 (gene_5801, K13950).

  101 KOs were used (`pc_full_meta.json` s4.kos_used).
- **Gapfill now adds much less:**

  | gapfill | round 2 | now |
  |---|---|---|
  | s6, vitamin-open medium | 35 | 33 (E2 25, E1 1, E0 7) |
  | s7, simulation medium | 8 | **2** (E2 2): rxn02989_c0 (spontaneous ACMS cyclisation, NAD) and rxn05039_c0 (R07280 phosphatase, riboflavin) |

  Simulation-medium growth: 5.03e-4 after s6, 0.415183 after s7.
- **Vitamin case table re-derived** (`s7_V1_vitamin_cases.tsv`, `s7_V1_vitamin_cases_annotated.tsv`). Gapfilled steps are reported as gene-less **in the model GPR**; post-hoc KOfam-EC evidence is a separate column and is not called gene support.

  | vitamin | case | essential gapfilled, gene-less in GPR (stage) | essential s4 gene-supported |
  |---|---|---|---|
  | thiamine | draft reactions (genes already propagated) | – | – |
  | pyridoxal (PLP) | draft reactions | – | – |
  | pantothenate/CoA | **genes + s4 additions**; no gapfilled step needed | – | rxn00912_c0 (gene_7112, localisation duplicate) |
  | folate | genes + s4, plus 2 gene-less | rxn00333_c0, rxn00979_c0 (s6; glycolate oxidase / glycolaldehyde DH disposing of the DHNA-aldolase side product; no KOfam gene) | rxn01437, rxn02504, rxn03004, rxn03147, rxn03167, rxn00239 |
  | riboflavin | genes + s4, plus 1 gene-less | rxn05039_c0 (s7; EC 3.1.3.104; no KOfam gene) | rxn05040, rxn03004, rxn03147, rxn00239 |
  | NAD | genes + s4, plus 1 gene-less | rxn02989_c0 (s7; spontaneous, no EC) | rxn01437, rxn01927, rxn02402, rxn03004, rxn03147, … |
  | biotin | uptake only (not in bio1) | – | – |
  | spermidine (precursor) | genes + s4, plus 1 gene-less | rxn05104_c0 (s6; MTRu-1P dehydratase, no KOfam gene) | rxn01406_c0 |

  None of the essential gene-less steps has a KOfam gene for its EC.

### F5 Mitochondrial pyruvate carrier and Cyb2
- **MPC.** At s3, template rxf10424_m (pyruvate/H+ symport) is added **import-only**, with GPR **gene_5568 AND gene_8085** (KOfam K22138 MPC1 + K22139 MPC2; heterodimer).
- **Cyb2.** rxn00145_m0 (gene_7290) is DB '?'. It is now oriented by a new `etc_redox_rule` branch: substrate:cytochrome c oxidoreductases (both cyt c forms, no O2/H2O2) run cyt-c-reducing. Its reverse, cyt c2+ reducing pyruvate, is about 0.44 V uphill (E0' cyt c +0.25 V; pyruvate/lactate -0.19 V). Its GPR is de-duplicated to `gene_7290`; 35 pure-OR GPRs with repeated genes were de-duplicated at s1 (`s1_gpr_dedupe.tsv`).
- **The 750-ATP loop, enumerated** on the pre-fix final model + MPC (`diagnostics/cyb2_loop_enum.py` -> `results/verifier_round2/cyb2_loop_enum_prefix_final.tsv`; route at 1 ATP; "breaks loop" = no-carbon ATP drops to 0 when that direction alone is forbidden):

  | reaction | role in the loop | flux | breaks loop | physiological? |
  |---|---|---|---|---|
  | rxn09524_m0 NDE (NADH c0 -> Q6) | electrons in | 1.33 | yes | yes (NDE forward) |
  | frxn35348_m0 Complex III | H+ pumping | 1.33 | yes | yes |
  | **rxn00145_m0 Cyb2, reverse** (pyruvate + 2 cyt c2+ -> lactate) | regenerates cyt c3+ | -1.33 | yes | **no: about 0.44 V uphill** |
  | r-1379_m0 lactate carrier m0 -> c0 | | -1.33 | yes | yes (reversible carrier) |
  | rxn00499_c0 L-LDH (lactate + NAD -> pyruvate + NADH) | regenerates NADH | 1.33 | yes | yes (near equilibrium) |
  | rxf10424_m0 MPC import | pyruvate back to m0 | 1.33 | yes | yes |
  | rxn08173_m0 F1Fo, rxn09780_c0 ANT, rxn09121_c0 Pi carrier | ATP synthesis and export | 1.0 | yes | yes |

  Only the Cyb2 reverse direction is thermodynamically wrong, so only it is fixed. After the fix, no-carbon ATP with the MPC is 0. With an extra pyruvate uniport it is also 0 (`verifier2_checks_final.tsv`).
- **Final un-fitted matrix:** glucose 30 / 22 / 13.5 / 5.5, anaerobic 2, no carbon 0; acetate 8 / 5 / 2 / 0, anaerobic 0.
  - The AOX rows stay above the CFCMM 12 / 4 because Cyb2 gives lactate electrons straight to cyt c, so they reach CIV around the CIII knockout. Closing Cyb2 (`s8_diag_cyb2_closed`) gives exactly 30 / 22 / 12 / 4 / 2 / 0.
  - Cyb2 is gene-supported (gene_7290) and forward Cyb2 is physiological, so it stays open. This is a property of the test design (CIII-KO does not remove the cyt c entry point), not an error.

## Run

```bash
cd kbase_pipeline/integration/pc
bash run_pc_full.sh sync                                   # local -> poplar (code + read-only inputs incl. inputs/kegg_modules_2026-11-13.tsv)
ssh poplar 'bash /scratch/afreiburger/biot_poplar/integration/code/kbase_pipeline/integration/pc/run_pc_full.sh run'   # nohup, ~40 min
#   resume: ... run_pc_full.sh run --from-stage s4         (stage models in models/pc_full_<stage>.json)
bash run_pc_full.sh pull                                   # results/ back (models stay on poplar)
~/Documents/py_venv/bin/python -I posthoc.py               # post-hoc KOfam-EC evidence of the gapfill tables (reporting only)
# P4 evidence, run once on poplar: python -I crc1_rbh.py --out inputs/crc1_rbh_evidence.tsv
# KEGG module table (already made; offline):  python -I make_kegg_module_table.py
```

**v2 (2026-11-20).** The chain reads `../../media/out/KirkDefined_aerobic.json` (gitignored like every media JSON): on a fresh checkout run `../../media/scripts/build_defined_media.py` before `sync` (command in the media README). `aa_why.py` is run by `post_v2.sh`, not by `run_full.sh`. `run` also builds the amino-acid KEGG tables (`make_kegg_aa_table.py`, offline from `inputs/kegg_raw_aa/`), puts temporary LP files under the run directory (`TMPDIR`), and takes `PC_RUN_DIR=<dir>` (default `$REMOTE/pc`); PYTHONHASHSEED is inherited:
```bash
ssh poplar 'cd /scratch/afreiburger/biot_poplar/integration; PC_RUN_DIR=$PWD/pc_v2c PYTHONHASHSEED=0 setsid bash code/kbase_pipeline/integration/pc/run_pc_full.sh run < /dev/null'   # ~23 min
ssh poplar 'bash /scratch/afreiburger/biot_poplar/integration/code/kbase_pipeline/integration/pc/diagnostics/v2/post_v2.sh /scratch/afreiburger/biot_poplar/integration/pc_v2c'
#   post_v2.sh: posthoc.py, aa_why.py (Track A data in poplar trackA_v2/, v1 models of full_run3), the round-3 verifier's
#   indep_verify.py (simulation medium: tests A-I; defined medium: F, G), aox_route_probe, aa_stage_probe, c_unbalanced_scan
python -I diagnostics/v2/compare_runs.py <resultsA> <resultsB> <modelsA> <modelsB>        # determinism
```

| v2 file | content |
|---|---|
| `v2_fixes.py` | D1 `ldh_gene_fix`; D2 `glycogen_unit_fix`, `polymer_scan`, `strict_carbon_balance`, `strict_carbon_creation`; D3 `AA_NAMESPACE` + `namespace_fixes` |
| `aa_pass.py` | A1: `steps`, `step_table`, `coverage`, `candidates`, `EXTRA_ADDITIONS` (c0 aconitase), `denovo`, `aa_cases` |
| `make_kegg_aa_table.py`, `inputs/kegg_raw_aa/`, `inputs/kegg_modules_aa_2026-11-20.tsv`, `inputs/kegg_module_reactions_aa_2026-11-20.tsv` | KEGG amino-acid modules fetched 2026-11-20 (+ manual CPS-A, GDH, MTHFR lines) |
| `aa_why.py` | why the steps were missed (Track A BLAST/BBH, master template GPRs, 104/5 vs 104/6, v1 s0/s1) |
| `diagnostics/v2/` | probes used to design v2 (`aa_step_audit.py`, `aa_candidate_probe.py`, `route_probe.py`, `whatif.py`, `v2_whatif_all.py`, `db_lookup.py`), `post_v2.sh`, `compare_runs.py`, `summarize_v2.py` + `summary_final.txt`, the CFCMM validation / self-test rerun, export logs |
| `results_v2/` | every chain table of the final run; `A1_why_not_captured*.tsv/json`; `post/` (verifier outputs, determinism, probes, `A1_steps_in_v1_final.tsv`) |

**What `run` sets up.** It freezes the code into `integration/pc/code_frozen/`, so a concurrent re-sync cannot change a running job. It then sets:

| setting | value |
|---|---|
| `BIOT_MSDB_DIR` | the pinned snapshot |
| `BIOT_TPM_ANNO` | JGI product names |
| `BIOT_DOMAIN_SOURCE` | `full` |
| cobra FVA processes | 4 |
| Gurobi threads | `gurobi.env Threads 8`; every model solver is also forced to 1 thread |

**Models on poplar** (`/scratch/afreiburger/biot_poplar/integration/pc/models/`):
- `pc_full_s0.json` … `pc_full_s9.json`;
- final model: **`Phchr4_2_pc_full_final.json`**, md5 `7a3969d0…`. It has 2,043 reactions (1,341 internal, of which 1,307 are open and 37 of the open ones are gene-less), 9,221 metabolites and 826 genes. All 826 genes are JGI gene_N ids of the full proteome.
- The pre-fix run is kept in `/scratch/afreiburger/biot_poplar/integration/pc_pre_verifierfix_backup/`. The determinism run is in `pc_det/`.

**Files**

| file | content |
|---|---|
| `pc_full.py` | orchestrator and stage functions (`direction_layers`, `o2_open_audit` are new) |
| `evidence.py` | P1/P2/P4/V1 evidence builders (V1 with KEGG-module support) and the O2/H2O2 creation test |
| `make_kegg_module_table.py`, `inputs/kegg_raw/`, `inputs/kegg_modules_2026-11-13.tsv` | KEGG module snapshot for V1 |
| `crc1_rbh.py` | P4 RBH |
| `posthoc.py` | post-hoc gene evidence for gapfilled reactions (reporting only) |
| `run_pc_full.sh` | sync, run, pull |
| `diagnostics/cyb2_loop_enum.py`, `verifier2_checks.py`, `route_diff.py`, `compare_bounds.py`, `sulfate_probe.py` | integration-round-2 diagnostics |
| `results/verifier_round2/` | loop enumeration, independent checks before and after, final-model diff, sulfate probe |
| `results/attempts/`, `results/diagnostics_prefix/` | evidence of the aborted first-round attempts and the pre-fix diagnostics (MPC probe, s4 trace), cited in the P5 table |
| `results/` | every table |

## Stage table (`results/stage_table.tsv`)

Values are mol ATP per mol substrate on the CFCMM ATP-test medium; the CFCMM reference values are in brackets.

Each row also carries these audits, with H+ exchange open and closed:
- ATP from nothing in all 9 compartments, aerobic and anaerobic: 36 tests;
- electron creation (every reduced carrier in every compartment, plus H2/formate): 96 tests;
- O2/H2O2 production with O2 exchange closed: 30 tests;
- new: the number of open non-whitelisted DB-direction violations, and the number of open oxidant-forming directions.

| stage | glc aer CI [30] | noCI [22] | AOX+CIII-KO [12] | noCI+AOX+CIII-KO [4] | glc anaer [2] | no C [0] | acetate CI / noCI / AOX / noCI+AOX [8.25/5.25/2.25/0] | ATP-nothing / e- / O2 fails | DB viol. / oxidant-forming open |
|---|---|---|---|---|---|---|---|---|---|
| s0 draft as built | 1000 | 1000 | 1000 | 1000 | 1000 | 1000 | 0 / 0 / 0 / 0 | 12/36, 36/96, 6/30 | 225 / 81 |
| s1 directions + DB + oxidant + carboxylase + audits | 2 | 2 | 2 | 2 | 2 | 0 | 0 / 0 / 0 / 0 | 0, 0, 0 | 0 / 0 |
| s2a ETC graft (P1/P2/P3) + audits | 28.5 | 21 | 13.5 | 5.5 | 2 | 0 | 0 / 0 / 0 / 0 | 0, 0, 0 | 1 / 0 |
| s2 + m0 H+ bookkeeping | 28.5 | 21 | 13.5 | 5.5 | 2 | 0 | 0 / 0 / 0 / 0 | 0, 0, 0 | 1 / 0 |
| s3 quinone + acetate + P4 + **MPC (F5)** | **30** | **22** | 13.5 | 5.5 | 2 | 0 | **8 / 5 / 2 / 0** | 0, 0, 0 | 1 / 0 |
| s4 V1 gene-supported vitamin/precursor reactions (73) | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | 1 / 0 |
| s5 X1 extracellular | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | 1 / 0 |
| s6 gapfill, vitamin-open medium (33) | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | 1 / 0 |
| s7 gapfill remainder, simulation medium (2) | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | 1 / 0 |
| s8 acceptance / s9 scenarios (no change) | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | 1 / 0 |
| *diag* s2, Cyb2 closed | 27 | 21 | 9 | 3 | 2 | 0 | 0 / 0 / 0 / 0 | 0, 0, 0 | |
| *diag* s8, Cyb2 closed | 30 | 22 | **12** | **4** | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | |
| *diag* s8 + round-2 a2 DB constraints | 30 | 22 | 13.5 | 5.5 | 2 | 0 | 8 / 5 / 2 / 0 | 0, 0, 0 | |

Notes on the table:
- The "DB viol." 1 from s2a on is the CFCMM-grafted SDH rxn09417_m0 (F3).
- Every primary row is **independent / un-fitted**; no step targeted a benchmark. The *diag* rows are computed in `with model:` blocks and are not carried forward.
- The two `s8_diag_mpc_kofam_cyb2_*` rows in the TSV are now identical to s8: the final model already has the MPC and Cyb2 forward-only, and that diagnostic no longer opens Cyb2. Their `note` text predates F5. The latent-loop test is now the pyruvate-uniport probe in `results/verifier_round2/verifier2_checks_final.tsv` (0).
- s0 is unbounded because every stored direction is reversible (`s0_direction_report.tsv`: `=` 1,124, `<=>` 71, flag `ALL_REVERSIBLE`).

**Why the full-gene values differ from the round-2 fixture chain** (`results/compare_round2_fixture_vs_full.tsv`; round 2 = 255060/31/1, 2,144 reactions incl. gene-less ones):
1. **Pre-gapfill the draft cannot respire.** The full draft keeps only gene-bearing template reactions (`keep_nogene_rxn = 0`). It therefore has no O2 or CO2 diffusion, no MPC and none of the gene-less custom bridges. s1 adds spontaneous O2/CO2 diffusion (template type 'spontaneous'), and s3 adds the MPC with its KOfam genes.
2. **The un-fitted baseline does not over-yield.** Round-2 a0/a1 gave 32/26/16/11 and anaerobic 2.417 from gene-less bridges. Here the result is 30/22/13.5/5.5 and anaerobic 2.0, without the round-2 a2 constraints (the a2 diagnostic changes nothing).
3. **CI 30 and noCI 22 need the MPC.** Without it (s2), pyruvate enters m0 only as lactate (LDH rxn00499_c0, lactate carrier r-1379_m0, Cyb2), which gives 28.5 / 21.
4. **AOX rows 13.5 / 5.5:** the Cyb2 cyt c entry, see F5.

## Fixes as applied (evidence tables in `results/`)

### P1 Complex I GPR (`s2_P1_complexI_genes.tsv`)

**KO set.** KOfam (2025-11-03, adaptive thresholds, full proteome) on the nuclear CI subunit KOs K03934–K03966, K11352 and K11353 (KEGG M00143/M00146/M00147) assigns **26 genes, one gene per KO**.
- The task's "24" is Track B's canonical CI list, which lacks **K11352 NDUFA12 (gene_1065)** and **K11353 NDUFA13/GRIM-19 (gene_513)**. Both are kept and flagged.
- gene_5683 (K03955 SDAP) is flagged `DUAL_ROLE`: its rank-1 KO is K02078 ACP (mitochondrial acyl-carrier protein).

**Evidence classes.**

| class | genes |
|---|---|
| KO + BBH in the V5 platform build + BBH in v3 | 9 |
| KO + BBH in the V5 platform build only (incl. NDUFV1 gene_8762, NDUFV2 gene_2403, NDUFS1 gene_11300, NDUFS8 gene_511) | 11 |
| KO only | 6 |

Pfam support is listed per gene.

**Excluded** (the rule requires a CI KO):
- Pfam-only: gene_3719 NUO-21 and gene_5703 NDUFB11/ESSS;
- no CI KO and no CI Pfam: gene_4707, gene_11938 (partner-name only) and gene_11230 (MRPL43).

**Semantics (decided).** The GPR is a strict AND over all 26 KO-supported nuclear subunits, with no OR: one gene per subunit means there are no isozymes.
- It is a **PARTIAL complex**: the mitochondrially encoded ND1–ND6 and ND4L cannot appear. This is written in the reaction notes.
- **Consequence for expression (min over AND)**, from `s9_E1_complexI_expression_min_over_AND.tsv`: the E-Flux/GIMME score of CI is the least-expressed subunit, and that is always an accessory subunit.

  | condition | min-gene, all-KO AND (TPM-like) | min-gene, core-7 AND (sensitivity) |
  |---|---|---|
  | blank | gene_5556 NDUFS6 (24.6) | gene_2403 NDUFV2 (49.5) |
  | SACA | gene_5556 NDUFS6 (28.7) | gene_2403 NDUFV2 (48.8) |
  | GFCA | gene_922 NDUFA1 (53.3) | gene_2403 NDUFV2 (77.9) |
  | cellulose | gene_7599 NDUFA2 (49.7) | gene_2403 NDUFV2 (64.5) |

  The all-AND score is 0.6–1.0 log2 below the core-7 score. A knockout of any of the 26 genes removes CI.

### P2 Other ETC GPRs (`s2_P2_etc_gpr_provenance.tsv`, `s2_grafted_reaction_gprs.tsv`)

The GPRs come from `gpr_ko_supported` of `trackB_v2/results/etc_gpr_map_Phchr4_2.tsv`, **not** from the propagated `gpr` column. **In the Track B v3 builds, 77 % (Pc) and 90 % (Cc) of gene–reaction pairs rest only on CFX partners**: spliceosome, ribosomal and V-ATPase genes in F1Fo, U5 snRNP and HSP20 in CIII.

| complex | genes (KO-supported / propagated) |
|---|---|
| CIII | 6 / 24 |
| CIV | 3 / 4 |
| F1Fo | 8 / 88 |
| SDH | 2 / 19 |
| NDI/NDE | 1 (gene_7573) / 10 |
| ADP/ATP carrier | 1 (gene_5612) / 2 |

**Pi carrier.** rxn09121_c0 has an empty `gpr_ko_supported`, because the CFCMM template carries no gene for it. It was given the KOfam K15102 genes gene_3900 OR gene_8036. The graft labels it `gpr_status=trackB`; the provenance TSV records the real source.

**Caveats.**
- `gpr_ko_supported` keeps the platform's single-gene alternatives: F1Fo `… or gene_8653`. Under max-over-OR and knockouts, that one gene carries the whole complex.
- KOfam assigns 4 NDH-2 genes (K03885: gene_1556, gene_7573, gene_8453, gene_10405), but only gene_7573 is on NDI and NDE.

### P3 AOX

frxn16346_m0 is added irreversible, with the 251530/107/1 stoichiometry, through `graft_cfcmm_etc(add_aox=True)`. Its GPR, **gene_8346** (KOfam K17893), is set after the graft. The native quinol oxidase r0116_m0 (also gene_8346) is quarantined by the graft.

### P4 Acetyl-carnitine carrier (`inputs/crc1_rbh_evidence.tsv`, `s3_P4_crc1_rbh_evidence.tsv`)

**gene_5649 is the reciprocal best hit of S. cerevisiae CRC1 (YOR100C)** in both existing BLAST+ 2.2.29 tables, with subjects restricted to the 6,002 S288c proteins:

| BLAST table | YOR100C → best Pc gene | runner-up | gene_5649 → best S288c hit |
|---|---|---|---|
| Track A vs FungalTemplate 25992/104/6 | gene_5649, 258 bits | gene_5253, 134 bits | YOR100C, 258 bits |
| Track B vs CG 257/2 | same | same | same |

- gene_5649 is a fused gene model: 4 Fasciclin domains, then 3 C-terminal Mito_carr domains.
- It has KOfam **K15109** (SLC25A20 carnitine/acylcarnitine carrier) assigned, score 392.2 against threshold 359.4.
- The round-2 verdict "fasciclin protein, not a carrier" came from the KBase DomainAnnotation, which stores one best Pfam per gene.
- gene_3243, which round 2 proposed instead, has YPR058W (YMC1) as its best S288c hit, not CRC1.

r-1171_m0 keeps gene_5649, now with this evidence. PF00153 alone was not used.

### P5 Quinone, acetate, ETC graft, directions and audits (round-2 logic, guarded for the full draft)

**s1.**
- `restore_directions` (with the F1 guard and the F5 cyt c / O2 branches) assigned directions by these rules: CFCMM 76 (+3 stoichiometry differs), ETC-redox 61, pump 89, hydrolysis 149, Fungi template 106, MetaCyc token 65. 646 reactions are left reversible.
- The guard released 6 reactions (F1).
- Then `direction_layers` (F1/F2/F3) ran, and the all-compartment audits made 4 fixes: r-1199_m0, r-1531_m0 (nucleotide carriers, last resort), r0275_c0, rxn09753_m0 (DB '>').

**s2.**
- The graft added 13 reactions, quarantined 24, made 29 quinone renames and replaced 1 reaction; the audits made no fix.
- m0 H+ bookkeeping changed 19 reactions.

**s3, quinone.** bio1 Q8[c0] → Q6[m0]; quinone reactions with c0 quinones in m0 or with chain-length C imbalance were closed (`s3_quinone_changes.tsv`).

**s3, acetate.**
- PFOR rxn34265 is **absent** from the full draft; it stays blacklisted for gapfill.
- PPase rxn00001_c0 is in the draft with gene_6149 (PF00719).
- CAT rxn01726_c0/_m0 added with gene_3307; ACS rxn00175_c0 GPR extended; FUN34 rxn05488_c0 added.
- **MPC rxf10424_m0 added (F5).**
- The audit forbade the reverse direction of r-1444_m0 (matrix H+ export).

**Result:** acetate 8 / 5 / 2 / 0, anaerobic 0.

**Not enumerated: additions to P5.** These were needed for the full draft. None used a CFCMM value, and each is logged with its trigger evidence.

| change | trigger evidence | table |
|---|---|---|
| class-pool bridges one-way at s1 (round 2 did this at gapfill time; 8 bridges) | anaerobic glucose 4.0 ATP: RNA pool CTP→RNA→UTP plus reverse CTP synthase rxn00410 made ATP + NH3 from glucose | `s1_class_pool_bridges.tsv` |
| DB direction for element-unbalanced model copies (7 in the pre-fix run; now 1, rxn38995_m0, because the global DB enforcement of F3 handles the others first) | rxn15361 F-2,6-bisphosphatase is stored without H2O; run backwards it phosphorylates F6P with Pi (+2 ATP per glucose) | `s1_unbalanced_db_direction.tsv` |
| spontaneous diffusion of O2 (rxn05468_c0, uptake only) and CO2 (rxn05467_c0), template type 'spontaneous' | no O2 import: every aerobic row equals anaerobic (attempt 2) | `s1_spontaneous_diffusion.tsv` |
| electron-creation and O2/H2O2-creation **audits with fixes** | in the pre-fix run the s1 creation audits made 3 fixes, all reversed peroxidases making H2O2 from water: thioredoxin peroxidases r0590_c0/r0588_c0 and ethanol peroxidation rxn26776_c0. After F2 the oxidant rule orients these before the audits run, and the s1 creation audits make 0 fixes (the 4 s1 audit fixes are no-carbon m0 ATP picks). In the first smoke run, before these audits existed, the s1 report had 24/96 electron-creation and 3/30 O2/H2O2 fails. The fix rule picks the O2/H2O2-forming direction of an O2/H2O2-consuming enzyme first, then `_choose_fix` | `s1_audit_log.tsv` |
| ATP-safe gapfill gate: AEROBIC checks capped at max(pre-gapfill value, electron ceiling) instead of the pre-gapfill value; acetate ceiling 13 replaces the CFCMM 8.25 | pre-gapfill aerobic yield of a non-respiring draft would reject every respiratory reconnection. Ceiling = `bt.substrate_ceiling` at the network's own P/O 3.0 (glucose 39). No-carbon, anaerobic and joint co-feeding screens unchanged | `_atp_violations_full` |
| O2/H2O2-forming directions of template candidates blocked in MSGapfill (1,009 at s6, 1,002 at s7) | attempt 2 gapfilled rxn00056 `<`, rxn00962 `<`, rxn01401 `<` to make O2 | `attempts/` |
| integration round 2: `direction_layers` at s1, on s4 additions and on gapfill candidates / integrated reactions | F1–F5 (above) | `s1_direction_layers.tsv`, `s4_direction_layers.tsv`, `s6/s7_direction_layers_gapfilled.tsv`, `s6/s7_gapfill_pool_direction_restrictions.tsv` (1,829 / 1,824 candidate restrictions) |

Two of the creation tests open every boundary, including SK_ sinks, to (−1000, 1000) as the worst case. No audit pick had a sink in its route (checked across all `*_audit_log.tsv`).


### V1 Vitamins (`s4_V1_vitamin_candidates.tsv`, `s4_V1_vitamin_reactions_added.tsv`, `s7_V1_vitamin_cases*.tsv`)

The method, additions, gapfill and case table are described under F4 above.

**What limits growth now.** It is not a vitamin. It is still **L-cysteine import**: reduced cost −35.0, uptake 0.0237 (`s7_growth_limiting_exchanges.tsv`). The model needs 9 amino acids from the medium, the same set as before the fixes: Pro, Lys, Ile, Phe, Tyr, Arg, His, Trp, Cys (`s7_nutrient_requirements_simulation_medium.tsv`).
- F3 restricts ATP sulfurylase rxn00379_c0 to its DB direction '<'. A diagnostic shows that this is **not** the cause of the Cys auxotrophy (`results/verifier_round2/diag_sulfate_probe.tsv`, `diagnostics/sulfate_probe.py`). With rxn00379 opened in the sulfate-activating direction, growth without cysteine uptake is still 0 and ATP-from-nothing is still 0/36.

### X1 Extracellular (`s5_extracellular_reactions.tsv`)

14 reactions from `full_annotation/dbcan` `gpr_recommended`. For Phchr4_2 these are byte-identical to cazyme_gating.

| reaction | GPR |
|---|---|
| CBH | 8 genes |
| EG | 5 genes |
| BGL | 3 genes |
| LPMO_CDH (oxidative) | 14 AA9 AND CDH gene_7349 |
| DEXEXO DP2–6 | 5 genes |
| DEXENDO DP4–6 | gene_7375 |
| CADEAC_SACA / CADEAC_GFCA (CE1+CE16) | 6 genes |

- No AA9 gene is in any hydrolysis GPR.
- All 14 reactions are element- and charge-balanced (DB).
- DS is a **PARAMETER**: SACA 2.45 and GFCA 1.8 are **PLACEHOLDERS**.
- ATP per substrate (final model): glucan 30; ca_unit SACA 49.6 = 30 + 2.45 × 8; GFCA 44.4 = 30 + 1.8 × 8. Deacetylation itself makes 0 ATP.
- The truncated-model flag is Caecom1-only; it does not apply here.

### s8 Acceptance (`s8_0_audit_summary.json`, `s8_o2_open_simulation_medium_audit.tsv`)

| test | result |
|---|---|
| ATP from nothing (9 compartments × aerobic/anaerobic × H+ open/closed) | 0/36 fail |
| electron creation | 0/96 |
| O2/H2O2 creation with O2 closed (every compartment; worst-case uptakes, and the no-carbon base) | 0/30 |
| O2/H2O2 on the simulation medium, O2 open and closed (F2) | all pass (see F2) |
| DB-direction violations (non-whitelisted) | 1 (rxn09417_m0, CFCMM SDH; F3) |
| per-exchange ATP/C scan | 972 rows, 0 violations, 0 flags > 5.5, 0 negative C balances |
| joint co-feeding ATP / carbon excess | 0 / 0 |
| growth without carbon | 0 |
| final P/O(NADH_m0) | 3.0 |
| C residual, simulation medium | +0.0163 C-mmol/gDW/h |

### s9 Scenarios and E1 (`s9_*`; substrate 10 glc-eq/gDW/h PLACEHOLDER)

| readout, simulation medium | blank | +cellulose | +GFCA | +SACA |
|---|---|---|---|---|
| pFBA growth (h⁻¹) | 0.4152 | 0.4152 | 0.4152 | 0.4152 (Cys-capped; substrate unused) |
| max non-growth ATP, O2/CO2 capped at 100 | 312.7 | 506.9 | 506.9 | 506.9 (O2-limited) |
| max non-growth ATP, gas not limiting, acetate uptake on | 312.7 | 612.7 | **756.7** | **808.7** |
| same, acetate uptake off | 312.7 | 612.7 | 612.7 | 612.7 |
| E-Flux growth, vmax 1,000 | 0.0766 | 0.0696 | 0.0791 | 0.0818 |
| E-Flux growth, vmax 10,000 | 0.4152 | 0.4152 | 0.4152 | 0.4152 (reaches the Cys cap) |
| E-Flux, substrate used (glc-eq or ca_unit), vmax 1,000 and 10,000 | – | 0 | 0 | 0 |
| GIMME inconsistency score (shared threshold 5.557, objective ≥ 0.9·max) | 12.67 | 1.02 | 1.88 | 10.07 |
| GIMME penalised reactions that must carry flux | 110 | 62 | 64 | 90 |
| Spearman(score, \|v\|) pFBA, all 1,303 scored reactions, vmax 1,000 | 0.053 | 0.138 | 0.151 | 0.044 |

E-Flux uses one shared normaliser, N = 17,587.7 (tr-pi_e0, GFCA).

Other E1 checks:
- FVA at vmax 1,000: 180–217 reactions required and 884–908 blocked; Spearman(score, max|v|) 0.079–0.153.
- Direction agreement vs blank (pFBA, |Δscore| > 1), cellulose / GFCA:

  | vmax | cellulose | GFCA |
  |---|---|---|
  | 100 | 0.89 | 0.80 |
  | 1,000 | 0.41 | 0.80 |
  | 10,000 | 0.85 | 0.44 |

- 825 of 826 model genes are measured; gene_4502 is not.
- P1 min-over-AND result unchanged (see P1).

**What changed versus the pre-fix run:**
- The GIMME inconsistency scores fell by an order of magnitude (pre-fix 192.8 / 180.6 / 163.0 / 150.1). The model now carries less low-expressed obligatory flux.
- E-Flux at vmax 1,000 no longer selects the substrates.
- The glucan is worth 30 instead of 28.5 ATP per glc-eq.

**SACA vs GFCA, reported honestly.**
1. **Stoichiometric result.** SACA ≥ GFCA ≥ cellulose holds only through acetate: SACA +196 ATP over cellulose = 10 × 2.45 × 8.0, GFCA +144 = 10 × 1.8 × 8.0. It scales with the placeholder DS. Without acetate uptake the three are identical (612.7), and growth does not separate any condition (Cys cap).
2. **GIMME follows the transcriptome.** GFCA ≈ cellulose (IS 1.88 vs 1.02) and SACA ≈ blank (IS 10.07 vs 12.67).
   - E-Flux no longer separates the conditions. At vmax 1,000 the growth values are within 0.07–0.08 and no substrate is taken up. At vmax 10,000 all reach the Cys cap.
   - Both readouts are partly circular: the expression is the response.
3. **Mechanism.** DS-dependent accessibility of the ester is kinetic. It belongs in the dFBA, with the collaborator's DS, CE activity and release data (sketch in `extracellular_gapfill_pc/README.md`, round-2 g).

## Comparison with round 2 (RESULTS.md, fixture 255060/31/1)

| | round 2 (fixture) | full-gene, after verifier fixes |
|---|---|---|
| un-fitted ATP baseline after graft | 31 / 25 / 16 / 11, anaer 2.417 | 28.5 / 21 / 13.5 / 5.5, anaer 2.0 (s2, before MPC) |
| final glucose matrix | 30 / 22 / 13.5 / 8 / 2 (a2 'benchmark-informed') | **30 / 22 / 13.5 / 5.5 / 2 (un-fitted)** |
| acetate CI / noCI / AOX / noCI+AOX | 8 / 5 / 2 / 0 | 8 / 5 / 2 / 0 |
| acetyl-carnitine carrier | gene_5649 judged wrong; gene-less uniports carried flux | gene_5649 = CRC1 RBH + K15109 |
| CI GPR | Track B propagated (9 genes) | KOfam 26 genes, AND |
| gapfill | 31 reactions (E0 6) | 73 gene-supported V1/precursor additions first, then 33 + 2 |
| growth, simulation medium | 1.43e-4 (folate import ceiling) | **0.4152** (L-cysteine import ceiling) |
| acceptance audits | 0 / 0 / 0 | 0 / 0 / 0, O2/H2O2 0/30, O2-open on the simulation medium all pass, DB violations 1 (explained) |
| SACA vs GFCA, non-growth ATP (gas not limiting) | +496 / +444 over blank | +496 / +444 over blank |

## Open issues (most important first)
1. **Amino-acid auxotrophy (round 2: 9 amino acids, Cys-capped growth 0.415; round 3: 8 amino acids, Trp-limited growth 0.613).**
   - Neither gapfill adds amino-acid synthesis, because both media supply amino acids.
   - P. chrysosporium is prototrophic on defined media (background knowledge, unverified).
   - Round-2 text "the block is not ATP sulfurylase" was wrong; see "Round-3 adversarial verification": cysteine was blocked by a namespace split plus the F3 restriction of rxn00379, and is fixed. Still required: Pro, Lys, Ile, Phe, Tyr, Arg, His, Trp (Pro/Lys/Ile/His/Tyr not producible even by the all-reversible draft; Trp/Phe/Arg only through reversed reactions).
   - The next step is a gene-supported amino-acid pass (the F4 KEGG-module method applied to amino-acid modules) or a defined-medium gapfill.
2. **rxn09417_m0 (CFCMM SDH) is reversible against DB '>'.** It is kept because it comes from the validated CFCMM graft. Whitelisting it, or restricting it, is a one-line decision.
3. **Localisation.**
   - V1 adds cytosolic copies of mitochondrial enzymes when the template has only `_c` (glycine cleavage rxn00908, MTHFD rxn00906, SHMT rxn00692).
   - F4 adds module-supported `localisation_duplicate` c0 copies of FOL1, KPHMT and NADK, flagged in the reaction notes.
   - The in vivo location is not resolved.
4. **Gene-less steps left on vitamin/precursor routes** (no KOfam gene for their EC):
   - rxn00333_c0, rxn00979_c0 (folate side product);
   - rxn05039_c0 (riboflavin);
   - rxn02989_c0 (NAD; spontaneous);
   - rxn05104_c0 (spermidine / MTA salvage).

   7 E0 gapfill reactions remain at s6: rxf00176_c0, rxf10325_m0, rxf10913_m0, rxn00970_c0, rxn04680_c0, rxn13204_c0, rxn13234_c0.
5. **EC-level matching in the pattern part of V1 still admits generic enzymes**, e.g. acid phosphatase K01078/K14394 on rxn01539 and rxn00088, and pyridoxal kinase K00868 on thiamine/NAD steps. Module candidates use the specific module KO.
6. **P2 GPRs are spec-compliant but incomplete** (verifier minor item).
   - SDH lacks SDHC/SDHD (gene_9373, gene_3819).
   - CIV lacks COX4/5a/6b/7; CIII lacks QCR6/QCR10.
   - Cytochrome c gene_6694 is an AND member of CIII and CIV.
   - F1Fo keeps `or gene_8653`.

   Reported only, since P2 says to use gpr_ko_supported.
7. **PLACEHOLDERS.** DS (2.45 / 1.8), substrate 10 glc-eq, vmax (swept, not fitted). The glycogen C24 carbon convention of bio1 (verifier minor item) is inherited from the template and not changed.
8. **Track A draft vs the platform build.** The draft is the emulated full-gene build. 317 genes have no KBase translation; a platform rebuild on 276551/7/1 would miss gene_1290 (ERG26) and gene_9213 (`trackA_v2/README.md`). Both are measured in the expression matrix.


## Edits outside this folder (each documented in that component's README)

| file | change | self-test |
|---|---|---|
| `atp_harness/biot_model_tools.py` | `load_fbamodel_file`. Integration round 2: hydrolysis guard + `load_kofam_gene_ec` + `reaction_ec_evidence`; H2O-tolerant `_orientation_vs_db`; `etc_redox_rule` O2-consuming and cyt c branches; shared `oxidant_direction` / `apply_oxidant_rule`, `carboxylase_direction` / `apply_carboxylase_rule`, `hydrolysis_rule_direction`, `DB_DIRECTION_WHITELIST`, `DIRECTION_CORRECTIONS`, `db_direction`, `enforce_db_directions`, `db_violations`; DB default = pinned snapshot; `hydrolysis_rule_audit.py` (new) | CFCMM validation 30/22/12/4/2/0/8.25 unchanged (`run_atp_tests.py --only validate`); `selftest.py` 15/15, `results/selftest.tsv` byte-identical |
| `extracellular_gapfill_pc/scripts/media_connect.py` | `BIOT_TPM_ANNO` overrides the JGI-name CSV path; `BIOT_DOMAIN_SOURCE=full` reads the full-proteome Pfam/COG evidence | `test_extracellular.py` 26/26 (re-run after the round-2 edits) |
| `integration/cc/cc_full_lib.py`, `cc_full.py` | import the shared tables and rules; pass KOfam gene ECs to the guard; guarded hydrolysis rule on the gapfill pool | Cc chain re-run (see `../cc/README.md`) |
| `expression/scripts/` | not edited | – |
