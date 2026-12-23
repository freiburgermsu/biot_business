# What-if runs for the unanswered collaborator questions (2026-12-23)

The experimental team has not replied to `../../../Fungal metabolic models open questions for the experimental team2.pdf`.
The user asked to **assume each open answer true in turn and see what the models then say**. `run_hypotheticals.py` does
that on **copies** of the saved models; no model file and no KBase object is changed. `product_fva.py` adds product
ranges, because one parsimonious (pFBA) solution is not a prediction when the range is wide.

```bash
~/Documents/py_venv/bin/python -I run_hypotheticals.py --pc ../export/inputs/Phchr4_2_pc_full_final.json \
    --cc-dir ../cc/models_v3 --out results          # results/hypotheticals.tsv
~/Documents/py_venv/bin/python -I product_fva.py ../cc/models_v3 results/hypotheticals_product_fva.tsv
```

Models: Phchr4_2 v4 (KBase 276551/42/3) and the five Caecom1 v3 variants (43/2, 44/2, 45/2, 46/2, 50/1), recommended
variant `bio1_tetrahymanol_hemin`. Growth is the maximum bio1 flux in h-1.

## Read these caveats before quoting any number

1. **Absolute rates are not predictions.** They follow from assumed uptake caps. The *C. churrovis* model grows at
   0.45 h-1 where every measured anaerobic-fungal rate is 0.028-0.063 h-1 (7-16x lower) and its glucose uptake is 6.5x the
   only measured value (1.5 mmol/gDW/h, *Neocallimastix lanati*). Compare rows with each other, never with a measurement.
2. **Any row that ends in "at its medium cap" is arithmetic, not biology:** growth = uptake cap / biomass demand. It
   restates the concentration-derived cap and the (inflated) template cofactor coefficient.
3. **0.88 h-1 (cysteine + cellulose) is the lysine uptake cap**, not a cysteine property: 0.208827 / 0.236856.
4. **0.383 h-1 (heme and siroheme dropped) is an artefact.** Siroheme synthesis is the methylation that lets methionine
   sulfur reach cysteine in this model; removing it from biomass idles that route and growth falls to the cysteine cap.
   It does not mean siroheme helps growth.
5. **The niacin and pyridoxol drop-out rows test nothing**: the model has no uptake reaction for either.
6. **Products with cellulose are not determined** (`hypotheticals_product_fva.tsv`): succinate 0-20.4, H2 0-70.8,
   ethanol or D-lactate 0-19.8 mmol/gDW/h. In the sugar-limited malt-extract rows the ranges are narrow, so those product
   values are meaningful.
7. **Gene-less steps**: blocking one vitamin's steps at a time is a narrow test. Blocking all 14 at once with the vitamins
   freely supplied gives 0.455037 h-1, so only thiamine, riboflavin and folate depend on them.
8. The Caecom1 **anaerobic** media keep the concentration-derived thiamine cap (2.09568e-05); only the two aerobic
   *P. chrysosporium* media use 0.02 (`../../media/README.md`, "Thiamine cap"). Raising it anaerobically too would move the
   cellulose row from 0.454549 to 0.501182.

## A. *P. chrysosporium*: does it need thiamine? (question 2.5)

| assumption | growth, Kirk defined | growth, malt extract |
|---|---|---|
| thiamine supplied (v4 as saved) | 1.200411 | 1.597009 |
| **no thiamine at all** | **0** | **0** |
| thiamine supplied at the old concentration-derived cap | 0.216245 | 0.00428 |
| no thiamine, HMP (pyrimidine half) supplied, model as built | 0 | - |
| no thiamine, HMP supplied, rxn03108_c0 opened forward | 1.200364 | - |

The model now agrees with the genome (no THI5/NMT1, no ThiC) and with Kirk et al. 1978. **A thiamine drop-out test would
confirm the requirement; an HMP-rescue test would show whether the pyrimidine half alone is enough** - the model can only
use HMP if rxn03108_c0 is opened in the kinase direction (v4 open issue 2) *and* the thiazole half is assumed, since the
Fungi template has no THI4 reaction.

## B-C. *C. churrovis*: the medium, and hemin (questions 1.6, 3.4)

| assumption | growth | note |
|---|---|---|
| malt extract, anaerobic, hemin supplied (recommended variant) | 0.450543 | H2 30.9, acetate 15.4, CO2 15.1 |
| + cellulose | 0.454549 | limited by cysteine, not by cellulose |
| no amino acids at all (no peptone) | 0 | five are essential: Lys, Met, Cys, Leu, Pro |
| only those five amino acids | 0.450543 | the rest of the peptone is not used |
| **heme needed but no hemin in the medium** | **0** | |
| heme needed, hemin supplied | 0.450543 | uptake 0.0022 mmol/gDW/h |
| heme not needed (dropped from biomass) | 0.450568 | |
| heme and siroheme both not needed | 0.382715 | **artefact, see caveat 4** |
| no-heme variant (`bio1_nosterol_noheme`) | 0.453057 | the alternative if hemin was absent |

**Hemin is the single most consequential answer**, and the literature supports needing it: heme is experimentally
essential in *N. lanati* (Wilken et al. 2021), and hemin is in every standard anaerobic-fungal medium (2 mL/L of 1 mg/mL
in the current defined medium). **If hemin was in the medium, the recommended variant stands; if not, use
`bio1_nosterol_noheme` (276551/43/2).**

## D. Pantothenate: is the panD gene link real? (question 2.8)

| assumption | malt extract | + cellulose |
|---|---|---|
| link kept, pantothenate at its medium cap | 0.450543 | 0.454549 |
| link kept, no pantothenate in the medium | 0.450539 | 0.454549 |
| **link rejected, no pantothenate in the medium** | **0** | **0** |
| link rejected, pantothenate freely supplied | 0.450945 | 0.454549 |
| link rejected, beta-alanine supplied instead | 0.45059 | 0.454549 |
| link rejected, pantothenate at its medium cap | 0.00431 | 0.00431 (caveat 2) |

So the link decides **only whether the organism needs pantothenate**, not how fast it grows. The literature check of
2026-12-23 **strengthened the link**: Perli et al. 2021 found and experimentally validated an O2-independent aspartate
decarboxylase in a Neocallimastigomycete (Nc_AdcA, UniParc UPI000A261127), which rescued a pantothenate-free yeast, and
GAD-family PLP enzymes do decarboxylate aspartate (Tomita et al. 2014). A pantothenate or beta-alanine drop-out test
would settle it; comparing gene_1073 with the Nc_AdcA ortholog group is the cheaper first step.

## E. Spermidine and MTA (question 3.6)

| assumption | malt extract | + cellulose |
|---|---|---|
| gene-less homospermidine route (model as built) | 0.450543 | 0.454549 |
| that route blocked, nothing else changed | 0 | 0 |
| **route blocked, MTA excreted instead** | **0.450113** | **0.454549** |
| route blocked, spermidine dropped from biomass | 0.450695 | 0.454549 |

**MTA excretion costs essentially nothing** (0.1 %), and it uses the canonical genes the genome has (ODC gene_9163, SAM
decarboxylase gene_11551, spermidine synthase gene_14690) instead of a route with no genes at all. Draining
methylthioribose-1-phosphate instead, which keeps the adenine, gives 0.450315. The literature gives no polyamine
measurement for any anaerobic fungus, so both options remain modelling choices - but on gene evidence the MTA sink is the
better one. **Measuring MTA or methylthioribose in the supernatant, or the polyamine content, would decide it.**

## F. Which vitamins does it really need? (question 2.8)

| vitamin | drop-out, gene-less steps believed | drop-out, its gene-less steps not believed | supplied freely, steps not believed |
|---|---|---|---|
| thiamine | 0.450538 | 0 | 0.45102 |
| riboflavin | 0.450541 | 0 | 0.451914 |
| folate | 0.450542 | 0 | 0.452758 |
| niacin, pantothenate, pyridoxol | unchanged | no step is specific to that vitamin | - |

Only thiamine, riboflavin and folate rest on reactions with no gene. **A vitamin drop-out test would tell us which of the
three is a real requirement.** Note the one clear conflict with the literature: **pABA is experimentally essential in
*N. lanati*, but this model is pABA- and folate-independent**, because its only pABA-producing reaction (rxn03841_c0) has
no gene and the medium contains no pABA. That looks like a real auxotrophy the model misses.

## G. Everything uncertain assumed unfavourable at once

| assumption | growth |
|---|---|
| anaerobic + hemin + MTA excreted + panD kept | 0.450113 |
| the same, panD rejected but pantothenate supplied | 0.450514 |
| all 14 gene-less vitamin steps blocked, vitamins supplied freely | 0.455037 |
| the same + panD rejected + homospermidine blocked + MTA excreted | 0.454598 |
| ... and then hemin removed, or the MTA sink removed, or the gene-less siroheme step blocked | 0 each |

**The model survives dropping every uncertain favourable assumption at once, provided the nutrients those assumptions
stood in for are supplied.** What it cannot survive is losing hemin, the MTA sink or siroheme.

## H. How is H2 made? New experimental evidence (question 2.6)

Zhang et al. 2026 (mBio 17:e0164326, PMID 42560076) measured, **in this species**, H2:NAD+ oxidoreductase activity but
**no** pyruvate:ferredoxin oxidoreductase activity, and reconstituted [FeFe] hydrogenase + NuoE/NuoF making H2 from NADH
without ferredoxin. The model uses the bifurcating hydrogenase rxn16350_m0 and PFOR rxn05938_m0.

| assumption (malt extract) | growth | ATP/glucose | products (mmol/gDW/h) |
|---|---|---|---|
| model as built (bifurcating + PFOR) | 0.450543 | 4.0 | H2 30.9, acetate 15.4, CO2 15.1, formate 0.06 |
| **measured route: non-bifurcating NADH hydrogenase, no PFOR** | **0.450543** | **4.0** | **H2 15.4, acetate 15.4, formate 15.5** |
| neither hydrogenase, no PFOR | 0.356955 | 3.0 | acetate 8.2, formate 8.2, succinate 8.2 |

**This answers the model's open "4 or 3 ATP" question in favour of 4**, and it moves the product profile towards the
measured one: published profiles are formate-rich (formate 34-57 % of products; measured *N. lanati* formate:acetate
about 2.5, H2:acetate about 0.18), whereas the model as built makes almost no formate. The measured route gives roughly
equal H2, acetate and formate - closer, but still more H2 than measured, and with no lactate or ethanol. These malt-extract
values are well determined by FVA. **Rebuilding the Caecom1 chain on this mechanism needs your decision.**

## I. Can it even use this medium's sugars? (question 1.6)

Henske et al. 2017 report growth on glucose, fructose and cellobiose and **no growth on maltose or sucrose**; the
malt-extract medium supplies about 90 % of its sugar carbon as maltose and malto-oligosaccharides.

| assumption | growth |
|---|---|
| malt extract as modelled | 0.450543 |
| **no growth on maltose, maltodextrins or sucrose** | **0.043441** |
| the same, plus cellobiose (the published substrate) | 0.454549 |
| cellulose only | 0.454549 |

**This is the largest single discrepancy in the C. churrovis work.** If the published substrate panel holds for this
strain, the malt-extract medium is the wrong medium for it, and every absolute *C. churrovis* number in the reports is
conditional on a carbon source the organism may not use. The model hydrolyses the malto-oligosaccharides extracellularly
through gene-supported reactions (gene_1139, gene_3367, gene_2426), so the model and the growth data disagree about the
genome, not just about the medium.

## J. Sulfur (question 2.9)

| assumption | growth |
|---|---|
| malt extract as modelled (cysteine and methionine from peptone) | 0.450543 |
| no sulfate offered | 0 |
| sulfide supplied, no cysteine or methionine | 0 |
| cysteine at 1 mmol/gDW/h (1 g/L cysteine-HCl is the standard reductant) | 0.450543 |
| cellulose + cysteine at 1 mmol/gDW/h | 0.881662 (caveat 3) |

Wilken et al. 2021 found that **only cysteine** served as a sulfur source for *N. lanati* and that other reducing agents
appeared toxic, which matches the model's inability to use sulfide (it has cysteine synthase genes but no O-acetylserine
reaction). Note that the model still needs **sulfate** as a formal biomass component even though it cannot assimilate it:
growth is 0 without it. **Tell us which reducing agent the medium contained.**
