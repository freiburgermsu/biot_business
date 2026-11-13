# trackA_v2: local emulator of KBase Build Fungal Model, release `default_temp`

`trackA.py` reproduces, on poplar, what the release `kb_fungalmodeling` commit `8e62fff` (module 1.0.0) builds with these settings: `template_model = 'default_temp'`, `gapfill_model = 0`, `translation_policy = 'translate_only'`. The rule, with source citations, is in `TRACKA_RULE.md`. The code excerpts it cites are in `reference_sources/`, with sha256 sums in `PROVENANCE.txt`.

- Nothing was written to KBase and no KBase job was started.
- KBase objects in ws 276551 were read locally with the token and copied to poplar as JSON. The token itself never left this machine.
- `../trackB_v2/propagate.py` is imported unchanged (`run_blast`, `bbh_map`, `read_fasta`, `fid`, `gpr_string`, `sha256`), so the Track B gate needs no re-proof.

## Pipeline

1. **BBH.** BLAST+ 2.2.29 through `propagate.run_blast`, followed by `propagate.bbh_map`:
   - query: target proteome; DB: FungalTemplate.genome 25992/104/6, 96,290 proteins;
   - both FASTAs are written in GenomeProteomeComparison order (`extractProteome` sort plus `LinkedHashMap`);
   - `scripts/blast_trackA.py` changes only the DB file name.
2. **`translate_release`.** fba_tools b083384 `translate_model` with `keep_nogene_rxn = 0` on `master_fungal_template_fix` 25992/245/2. All alternatives are kept as stored structure.
3. **`impl_postprocess`.** Impl 8e62fff L779–1010:
   - source-GEM filter, which is empty for this run;
   - drop of compartments with fewer than 15 reactions;
   - z0 removal, and re-add of `rxn` reactions as c0 `<=>` with one gene.
4. **`edit_metabolic_model`.** Additions come from the Fungi template 12998/5/7 or from `kbase/default` 489/6/15. `save_normalize` then applies `translate_to_localrefs` and the lazy inchikey/smiles builders.

## Gate (passed)

The emulator was compared with the platform objects for Phchr4_2. All three checks pass, as identical JSON:

| Check | Input | Compared with |
|---|---|---|
| G1 | platform BBH 276551/12/1 → translate | draft **13/1** |
| G2 | real 13/1 → post-processing + edit | final **15/1**, and the provenance-recorded edit call (182 removals, 71 additions) |
| G3 | KBase translations of 276551/7/1 → BLAST+ 2.2.29 → full chain | 12/1 BBH: 5,487/5,487 pairs identical, same target order. 13/1 and 15/1: identical JSON. |

Final model: 1,192 reactions, 689 genes, 0 gene-less, 9,206 compounds. Results are in `results/gate/` and `results/replay/`.

## Run

```bash
# local (read-only fetches; the token stays local)
P=~/Documents/py_venv/bin/python; T=<scratch>/ta
$P -I scripts/fetch_platform_trackA.py $T        # 276551/12/1 13/1 15/1 + reports + provenance
$P -I scripts/fetch_public_templates.py $T       # 25992/245/2, 104/6 proteome, 13 GEMs
$P -I scripts/fetch_genomes_loc.py $T            # 276551/7/1, 10/1 (ids, locations, translations)
$P -I scripts/fetch_template_genome_db.py $T     # BLAST DB FASTA in BlastStarter order
$P -I scripts/stage_queries.py $T $T/queries     # query sets (gate, extras, Caecom1)
$P -I scripts/fetch_refdata.py $T                # 104/5 ids, Fungi 12998/5/7, kbase/default 489/6/15, fba_tools
                                                 # b083384 data/Compounds.json, ModelSEEDDatabase v1.0 reactions.tsv
                                                 # (sha256 in results/refdata_sha256.txt)
$P -I trackA.py replay --ta $T --out $T/replay   # G1/G2 without BLAST
# poplar (/scratch/afreiburger/biot_poplar/trackA_v2: inputs/, inputs/ref/, code/)
code/scripts/run_blast_all.sh        # 4 BLAST runs, 32 single-thread workers each
code/scripts/run_builds.sh           # replay, gate build, hit assembly, full builds, Caecom1 KBase-translation build
python -I code/scripts/compare_full_vs_kbase.py $PWD <ModelSEEDDatabase v1.0 reactions.tsv> results/compare
```

Full-proteome hits are assembled per query (`trackA.py assemble_hits`, `scripts/assemble_full.py`). Phchr4_2 genes whose KBase translation equals the JGI sequence take their lines from the gate run; the 317 untranslated and 4 differing genes come from a separate run. Each run also included 100 shared control queries; the comparison of their lines is in `results/assemble_full.json`.

## Results (2026-11-13)

**Gate on the KBase translations.**

| Organism | Platform objects | BBH pairs | Final model |
|---|---|---|---|
| Phchr4_2 | 12/1, 13/1, 15/1 | 5,487 / 5,487 | 1,192 reactions, 689 genes |
| Caecom1, post-hoc | 21/1, 22/1, 24/1 | 3,620 / 3,620 | 814 reactions, 381 genes |

Every emulated draft and final model equals its platform object as JSON. Files: `results/gate/`, `results/caecom1_kbase/`, `results/replay/`.

**Full JGI proteomes (`results/full/`).**

| | Phchr4_2 (12,256 genes) | Caecom1 (15,009 genes) |
|---|---|---|
| Reactions, KBase translations → full | 1,192 → 1,195 | 814 → 830 |
| Genes | 689 → 689 | 381 → 387 |
| BBH pairs | 5,487 → 5,520 (+36, −3) | 3,620 → 3,681 (+75, −14) |
| Reactions added | 4 (below) | 17 (below) |
| Reactions lost | 1: rxn26927_c0 (4α-methylzymosterol-4-carboxylate C-3 dehydrogenase, gene_8317) | 1: rxn06449_c0, valine-tRNA ligase (gene_16085) |
| New genes | 2, both lacking a KBase translation | 7, all lacking a KBase translation |
| Genes lost | gene_8317, gene_941 | gene_16085 |

Phchr4_2 additions:

- **gene_1290, ERG26 (C-3 sterol dehydrogenase/decarboxylase).** Adds rxn09626_c0 plus the custom half-reactions R-ERG26-1_c0 and R-ERG26-2_c0, and replaces gene_8317 in rxn09625_c0. This is ergosterol biosynthesis; ModelSEED gives no KEGG map for these ids.
- **gene_9213, R-r0134_m0.** Mitochondrial 10-formyl-THF/ATP → 5-methyl-THF/ADP/Pi (custom template reaction).
- **gene_941 (ADH).** Leaves rxn00536_c0 and rxn00543_c0 (Glycolysis/Gluconeogenesis), which keep their other genes.

Caecom1 additions, with names and equations from the model:

- **gene_20942.** rxn00452, rxn00693, rxn03052: homocysteine S-methyltransferases / methionine synthase (KEGG rn00270 Cys/Met metabolism, rn00670 one-carbon pool, rn01230).
- **gene_1643.** rxn01213, rxn01466: GPP and FPP synthase (rn00900 terpenoid backbone).
- **gene_10934.** rxn00186: 5-oxoprolinase (rn00480 glutathione).
- **gene_7044, acetyl-CoA carboxylase.** rxn06673 (carboxyltransferase) and R-r0822_c0 (biotin carboxylase).
- **gene_20502, valyl-tRNA synthetase.** r-1075_c0 (cytosolic) and r-1076_m0 (mitochondrial). The same gene displaces gene_16085 from rxn06449_c0 (see below).
- **gene_28109, mitochondrial pyrimidine-nucleotide carrier.** Six m0 transports: r-1187, r-1198, r-1199, r-1526, r-1530, r-1531 (CMP/CTP/UMP/UTP uniport and antiport).
- **gene_8276, extracellular xylanase.** R-r0220_e0 (xylan + H2O → xylose).

**How reactions and genes are lost.** A JGI-only paralog scores higher against a template protein than the existing BBH gene does. That raises the template protein's best score, so the old pair drops below 100 %. The paralog's own BBH lies elsewhere, so the template protein maps to nothing:

| Template protein | JGI-only paralog | Displaced gene |
|---|---|---|
| CTRG_04041 | gene_1290, 217 bits | gene_8317, 212 bits |
| PICST_45137 | gene_12290, 334 bits | gene_941, 330 bits |
| CAGL0G03091g | gene_20502, 776 bits | gene_16085, 704 bits |

The 4 Phchr4_2 and 6 Caecom1 genes whose KBase translation differs from JGI change no reaction (one Caecom1 BBH pair). Details: `results/compare/full_vs_kbase_translations.{json,tsv}`. KEGG pathways come from ModelSEEDDatabase v1.0 `reactions.tsv` (sha256 683ea9da…).

**Direction QC (stored `direction` field).**

| Model | `=` | `<=>` | Irreversible |
|---|---|---|---|
| Phchr4_2, KBase translations | 1,121 | 71 | 0 |
| Phchr4_2, full | 1,124 | 71 | 0 |
| Caecom1, KBase translations | 757 | 57 | 0 |
| Caecom1, full | 773 | 57 | 0 |

`biot_model_tools.direction_report` flags 15/1 and 13/1 as ALL_REVERSIBLE. The template stores `=` everywhere, and the z0 re-adds store `<=>`, which Janaka's `to_cobra` treats as reversible. No model has a gene-less reaction.

**Other checks.**

- Gene ids: all 12,256 and 15,009 gene_N ids are features of 276551/7/1 and 276551/10/1, and every model gene resolves.
- Cross-run controls (`results/assemble_full.json`): Phchr4_2 100/100 queries have identical lines. Caecom1 has 98/100; gene_86 and gene_97 differ by one secondary HSP each (70–110 bits, the known BLAST+ 2.2.29 nondeterminism), and the BBH maps are unaffected.
- Determinism: rebuilding both full models with another `PYTHONHASHSEED` gives byte-identical files.
- Models on poplar: `/scratch/afreiburger/biot_poplar/trackA_v2/results/{gate,full,caecom1_kbase}/*.fbamodel.json`; final models are also in `results/`.
