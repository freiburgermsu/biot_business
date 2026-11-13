# full_annotation/dbcan: CAZyme gating rebuilt from the full JGI proteomes (dbCAN HMMdb V10)

**Why.** The KBase Genome objects have no protein translation for some genes, and kb_hmmer only searched the genes that do. Every KBase-derived CAZyme call (`REPO/CAZY_H100_hits.csv` → `kbase_pipeline/cazyme_gating/`) therefore missed those genes without saying so. Here the same search is repeated with the same HMM database version and the same filter, on **all** genes read directly from the JGI GeneCatalog protein files. The cazyme_gating deliverables are then rebuilt from the new hits.

| | Phchr4_2 | Caecom1 |
|---|---|---|
| JGI genes (= proteins searched here) | 12,256 | 15,009 |
| proteins in the **old** KBase genome that kb_hmmer searched | 11,951 (255060/12/1) | 14,173 (255060/3/1) |
| genes missed by kb_hmmer | **305** | **836** |
| genes with no translation in the **new** genome (276551/7/1, 276551/10/1) | 317 | 877 |

(Old vs new: Phchr4_2 has 12 genes, and Caecom1 41, that were translated in the old genome and are not in the new one. No gene gained a translation. Source: `cache/kbase_translation_status.tsv`, `intermediate/kbase_translation_summary.json`.)

**Bottom line**
- **P. chrysosporium (Phchr4_2): no change.** One gene the old search missed has dbCAN rows: gene_7705, two AA5 domains with bitscore ≥ 100 but only 16% coverage of the 1,281-position AA5 model (HMM positions 47–246 and 50–251), so it fails the coverage filter. No gene and no family is gained or lost. Every gate, GPR and secretion table has the same gene content as `cazyme_gating`.
- **C. churrovis (Caecom1): 22 genes gained a CAZy family** (17 at the strict kb_hmmer level), and **none were lost**. All 22 have no translation in either KBase genome.
  - 8 of them now pass the primary gate (`gate_pass`). Before this run they were candidates only through Pfam (`pfam_only` tier, which the gate does not admit), and Phobius had already called them secreted:
    - cellulose_endo_exo / EG: **gene_3808** and **gene_6670** (both GH5_4; gene_6670 is "cellulase CelD", 1,154 aa, with three GH5_4 domains of identical score 304.2).
    - hemicellulose_xylan_backbone: **gene_2994**, **gene_11371** (GH11) and **gene_6257**, **gene_8276**, **gene_11257**, **gene_18295** (GH10).
  - The **EG** GPR gains gene_3808 and gene_6670: 29 → 31 in `secreted`, `recommended`, `secreted_incl_cell_surface` and `secreted_dbcan_strict`, and 21 → 23 in `secreted_core_only`. `secreted_dockerin` stays at 26: no dockerin is called on either gene, but both gene models are 3′-truncated (caveat 6), so their dockerin status is unknown, not absent.
  - The `gate_pass` count changes from 44 to 46 for cellulose_endo_exo and from 24 to 30 for xylan_backbone. Unique `gate_pass` genes change from 151 to 159. Unique genes in any mechanism change from 85 to 87 (`secreted`) and from 80 to 82 (`recommended`).
  - The CBH, BGL, dextrin and CE `secreted`/`recommended` GPRs are unchanged. Only the no-secretion `family_only` variants grow:
    - CBH: +gene_5515, "exocellobiohydrolase CbhB", GH6. It has no signal peptide.
    - CE: +gene_14734 and gene_19200, CE1. Phobius predicts no signal peptide for either.
  - The other gained genes (GT8, GH16_3, CE18, CE2, GH73, and the relaxed-only CBM29, CBM87 and CE1 gene_7969) fall outside every reaction group's rule, or are not secreted.

## Database and software versions

| item | value |
|---|---|
| dbCAN HMM database | **dbCAN-HMMdb-V10.txt**, 692 HMMs. The family classes are AA 26, CBM 86, CE 18, GH 332, GT 119, PL 107, plus single HMMs for cohesin, dockerin, SLH and CBM35inCE. |
| URL | `https://pro.unl.edu/dbCAN2/download/Databases/V10/dbCAN-HMMdb-V10.txt`. The task's `https://bcb.unl.edu/dbCAN2/download/Databases/...` now redirects to the dbCAN2 home page, and the files are served from pro.unl.edu. Downloaded 2026-11-13 05:12 UTC on poplar. |
| md5 / sha256 | `3e9a951131891e533e457497ff85d028` / `f12492a7b9dc1baf30858640eb6f18730132a86840526a9c6af1f6ebcfbc8500` (100,147,232 bytes) |
| V10 = the kb_hmmer database? | **Yes, checked.** All 344 HMMs with rows in `CAZY_H100_hits.csv` exist in V10 with an identical model length (`qlen` = `LENG`, 344/344). The control below then reproduces every row. |
| search | pyhmmer **0.12.1**, bundling HMMER **3.4 (Aug 2023)**. The version was read from the `HMMER3/f [3.4 | Aug 2023]` header that pyhmmer writes for an HMM. Python 3.12.3, poplar venv. kb_hmmer used HMMER **3.3.2** (from the `HMMER_output_TAB` footers). |
| search settings | `pyhmmer.hmmsearch(all 692 HMMs, proteome, domE=1e-15)`, with default E = 10 and default Z (the number of target sequences). This matches kb_hmmer's `hmmsearch --domtblout --noali --notextw --domE 1e-15` run per HMM. Each query HMM is scored on its own, so one call over 692 HMMs gives the same result as 692 separate runs. |
| filter (unchanged, `scripts/common.py`) | **strict** = domain bitscore ≥ 100 AND HMM coverage `(hmm_to−hmm_from+1)/qlen` ≥ 35% (kb_hmmer defaults; the c-Evalue ≤ 1e-15 is already applied by `domE`). **relaxed** = coverage ≥ 35% only. |
| threads | 24 on poplar. A rerun with 8 threads gave byte-identical `.domtblout` and `.hits.csv` files (all 4 runs). |
| proteomes | `poplar:/scratch/afreiburger/biot_poplar/inputs/targets/<org>.gene_N.faa` (headers = gene_N; terminal `*` stripped). Built from the JGI `*_GeneCatalog_proteins_*.aa.fasta.gz` and GFF `ID=gene_N;proteinId=` (provenance and sha256 in `stage_target_proteomes.json` there). sha256: Phchr4_2 `26378b4f…0cd`, Caecom1 `821e7040…f6ec`. Each has one gene with an internal `*` (Phchr4_2 gene_11557, Caecom1 gene_18922), which HMMER digitises as a non-residue. Neither gene has a dbCAN row. |
| Phobius | Same route as `cazyme_gating` step 3: `https://phobius.sbc.su.se/api/predict`. The task text says "EBI Phobius REST, as the README documents", but the cazyme_gating README documents the SBC API; EBI had refused the placeholder e-mail. Same predictor, same parser and same rule. |
| Pfam evidence (s02, s06) | Unchanged inputs, read-only from `cazyme_gating`: (1) KBase DomainAnnotation 255060/27/1 and 255060/29/1 (Pfam 35 / CDD, best Pfam per gene, **old translated genes only**); (2) `cazyme_gating/intermediate/pfam_local_<org>.tsv`, a local pyhmmer Pfam GA-cutoff scan of the **full** JGI proteomes (current InterPro Pfam; versions in `cazyme_gating/intermediate/pfam_local_hmm_versions.tsv`). |

## Step 1: control, reproducing kb_hmmer

**(a) Row level.** pyhmmer and V10 were run on the old KBase translations, the exact sequences kb_hmmer searched (`cache/kbase_translations_255060_*.faa`, read-only from the Workspace by `scripts/fetch_kbase_translations.py`). The result was compared with `CAZY_H100_hits.csv`, keyed on (target, HMM, domain #). Details are in `intermediate/control_summary.json` and `intermediate/control_row_level_<org>.tsv`.

| | Phchr4_2 | Caecom1 |
|---|---|---|
| rows kb_hmmer / pyhmmer | 1,106 / 1,106 | 1,294 / 1,294 |
| rows in only one of the two | 0 | 0 |
| HMMs with rows | 262 / 262 | 223 / 223 |
| hmm/ali/env coordinates, tlen, qlen identical | 1,106 / 1,106 | 1,294 / 1,294 |
| strict and relaxed flags identical | 1,106 / 1,106 | 1,294 / 1,294 |
| max \|Δ domain score\| | 0.0 | 0.1 (print rounding) |
| E-values identical (c-E / i-E / sequence-E) | 1,104 / 1,102 / 1,104 | 1,294 / 1,294 / 1,294 |

In Phchr4_2, 2 rows print an E-value of 0 in one program and not in the other, and the largest other i-Evalue ratio is 1.06. Both are differences between the two HMMER builds, and every one of these rows is far below 1e-15.

**(b) Gene → family.** In the full run, restricted to the genes that had a KBase translation, the parent-family sets equal those in `cazyme_gating/gene_families_<org>.tsv` for **every gene** at both tiers:

| | strict | relaxed |
|---|---|---|
| Phchr4_2 | 347 / 347 | 399 / 399 |
| Caecom1 | 400 / 400 | 529 / 529 |

**Effects of the larger Z on the translated genes.** The full run has more target sequences: Z goes from 11,951 to 12,256 (Phchr4_2) and from 14,173 to 15,009 (Caecom1).
- E-values scale by about 1.03 and 1.06.
- Caecom1 loses 2 relaxed-only rows that now cross the c-Evalue cutoff: gene_8488 GH5_5 (c-E 9.0e-16) and gene_93 GH5_8 (c-E 9.5e-16). Neither changes a family set.
- Phchr4_2 gene_10025 (GH18: envelope 2–392 → 1–392, score 207.0 → 207.2) and Caecom1 gene_23718 (GT22) are searched as slightly different sequences in the two runs. Their old KBase translation differs from the JGI protein at the first residue (`old_identical_to_jgi = N` in `cache/kbase_translation_status.tsv`). Neither family call changes.
- Caecom1 gene_12276 (PL4) has the same score in the control and the full run (412.7). kb_hmmer printed 412.8, the 0.1 rounding difference between the two HMMER builds.

**The extra 348 HMMs add nothing.** The control above searched **all 692** V10 HMMs, yet it returns exactly the 344 HMMs of the KBase run, and the full proteomes add no further HMM. What is proven is that the other 348 V10 HMMs return 0 rows at c-Evalue ≤ 1e-15 on both the old translations and the full proteomes. It is therefore inferred, not shown, that kb_hmmer kept the files of every HMM with a hit in either genome (the empty Caecom1 AA files show it does write empty hitouts), and that the 344 are not a subset the user chose. CE3, **CE5**, CE7, GH54, GH62, AA10, AA16 and the bacterial cohesin, dockerin and SLH HMMs are all in V10 and have **0 rows at c-Evalue ≤ 1e-15 in both full proteomes**. This corrects `cazyme_gating` README assumption 1 and its step-2 note that "the CE5 HMM was not among the 344 searched": CE5 was very likely searched and found nothing. A separate run limited to the 344 HMMs would give identical output, so it was not made.

## Step 2: genes gained and lost (`diff_vs_kbase_gene_families.tsv`, `diff_vs_kbase_summary.tsv`, `gained_genes_detail.tsv`)

**Lost: 0 in both organisms, at both tiers.** **Gained: Phchr4_2 0; Caecom1 as below.** Every gained gene lacks a translation in the old **and** the new KBase genome (reason `no_kbase_translation`). Family hits found only through new HMMs: 0.

| Caecom1 family | strict (kb_hmmer filter) | relaxed only (coverage ≥ 35%) | now `gate_pass` |
|---|---|---|---|
| GH5 (GH5_4) | gene_3808, gene_6670 | | both (EG) |
| GH6 | gene_5515 ("exocellobiohydrolase CbhB") | | no (no SP) |
| GH10 | gene_6257, gene_8276, gene_11257, gene_18295 | | all 4 (xylan backbone) |
| GH11 | gene_2994, gene_11371 | | both (xylan backbone) |
| GH16 (GH16_3) | gene_3767 | | no group |
| GH73 | gene_13236 | gene_13823 | no group |
| GT8 | gene_1589 | | no group |
| CE1 | gene_14734 (1,944 aa, 8 CE1 domains), gene_19200 | gene_7969 | no (no SP) |
| CE2 | gene_12338 | | no (no SP) |
| CE18 | gene_8270, gene_11723 | | no group |
| CBM29 | | gene_8021, gene_8022 | no group |
| CBM87 | | gene_11723, gene_17857 | no group |

Totals for Caecom1: strict genes 400 → 417, relaxed genes 529 → 551, domain rows 1,294 → 1,351 (+59 on 24 untranslated genes, −2 by Z as above).

## Step 3: regenerated deliverables (this folder)

These are the same file names and schemas as `cazyme_gating`, made by copies of its scripts. `cazyme_gating` itself was not edited.

| file | vs `cazyme_gating` |
|---|---|
| `gene_families_<org>.tsv` | Phchr4_2: same 406 genes and family sets. Only gene_10025's region text changes (score 207.0 → 207.2). Caecom1: 529 → 551 rows (+22 above); no family set changed on an existing gene. |
| `reaction_group_genes_<org>.tsv` | Phchr4_2: same 191 rows; E-values are Z-scaled (e.g. 3.5e-16 → 3.6e-16). Caecom1: 457 → 464 rows. `gate_pass` changes: cellulose_endo_exo 44 → 46, xylan_backbone 24 → 30; all other groups unchanged. |
| `reaction_mechanism_gprs_<org>.tsv` | Phchr4_2: **byte-identical**. Caecom1: EG 29 → 31 in every secreted variant; EG `family_only` 42 → 44; CBH `family_only` 23 → 24; CE `family_only` 50 → 52. |
| `reaction_mechanism_genes_<org>.tsv` | Caecom1 +3 rows (gene_5515 CBH, gene_14734 and gene_19200 CE). There is a new caution code, `NO_KBASE_DOMAINANNOTATION` (Phchr4_2 1 row, Caecom1 8 rows; see below). |
| `secretion_<org>.tsv` | All 157 + 318 existing predictions reused, identical. 4 new Caecom1 predictions: gene_7969, gene_12338, gene_14734 and gene_19200, **none with an SP**. Phchr4_2 is byte-identical. |
| `intermediate/` | `hits_<org>.tsv`, `group_candidates_<org>.tsv`, `candidates_<org>.faa`, `gpr_gene_lists_<org>.tsv` (deprecated for GPRs, as before), `group_summary.tsv` and the `s0*_summary.json` files. Step-6 consistency checks are all `True` for both organisms. |
| `diff_vs_kbase_deliverables.tsv` | One row per changed gene, group gate or mechanism × variant, with the genes added or removed. `intermediate/diff_deliverables_summary.json` summarises it. |

**New caution code `NO_KBASE_DOMAINANNOTATION` (s06).** Genes without an old KBase translation have no KBase DomainAnnotation record, so they have no CDD best hit and no KBase best Pfam. In particular, the GH31 `GH31_CDD_GANAB` exclusion cannot fire for them. None of the gained `gate_pass` genes is GH31. Pfam support, dockerin (PF02013) and CBM1 for these genes still come from the full-proteome local GA scan.

**Genes that would also be missed by a KBase rerun on the new genomes** (`intermediate/diff_deliverables_summary.json`):
- Caecom1: all 22 gained genes plus gene_23718, which was translated in the old genome but not in the new one. Of these, 8 are `gate_pass`.
- Phchr4_2: gene_10025 (GH18, in no group).

Any further KBase protein-based annotation should be read against this list.

## How to run

```bash
# Stage A (poplar; done once, outputs rsynced to hits/):
cd /scratch/afreiburger/biot_poplar/annotation/dbcan
/scratch/afreiburger/venvs/biot/bin/python scripts/hmmsearch_dbcan.py \
  --hmm downloads_untrusted/dbCAN_V10/dbCAN-HMMdb-V10.txt --cpus 24 --out hits \
  control_Phchr4_2='[Phchr4_2]'=targets/kbase_translations_255060_12_1.faa \
  control_Caecom1='[Caecom1]'=targets/kbase_translations_255060_3_1.faa \
  full_Phchr4_2='[Phchr4_2]'=../../inputs/targets/Phchr4_2.gene_N.faa \
  full_Caecom1='[Caecom1]'=../../inputs/targets/Caecom1.gene_N.faa
# Stage B (local, ~1 min):
bash kbase_pipeline/full_annotation/dbcan/run_all.sh            # Phobius only for proteins not yet cached
bash kbase_pipeline/full_annotation/dbcan/run_all.sh --offline  # forbid any new Phobius request
```

| script | does |
|---|---|
| `scripts/fetch_kbase_translations.py` | **Read-only** Workspace fetch of the translations of 255060/12/1, 255060/3/1, 276551/7/1 and 276551/10/1 into `cache/`. Writes `cache/kbase_translation_status.tsv`. The token is read from `~/.kbase/token` and never printed. |
| `scripts/hmmsearch_dbcan.py` | pyhmmer search (poplar). Writes `hits/<label>.domtblout`, `hits/<label>.hits.csv` (in the `CAZY_H100_hits.csv` schema) and `hits/run_manifest_<label>.json` (Z, sha256 of the FASTA and the HMM file, versions, row counts). |
| `scripts/common.py` | Copy of the cazyme_gating version. Inputs are set by environment variables (`DBCAN_OUT`, `DBCAN_HITS`, `DBCAN_HMM_LIST`). `CACHE` and `PFAM_LOCAL` point read-only at cazyme_gating. Adds `genes_without_old_kbase_translation()`. |
| `scripts/s01, s02, s03, s04, s06, group_map.py, mechanism_map.py` | Copies of cazyme_gating. Only s02 (reads `PFAM_LOCAL`) and s06 (adds `NO_KBASE_DOMAINANNOTATION`) are changed, and each says so in its docstring. The rules are byte-identical. s00 (Pfam scan) and s05 (energy markers) are not re-run. |
| `scripts/compare_hits.py` | The control (step 1) and the gained/lost tables (step 2). |
| `scripts/diff_deliverables.py` | Diff of every deliverable against cazyme_gating, and `gained_genes_detail.tsv`. |

**Reproducibility.** `run_all.sh --offline` was run three times. All 42 `.tsv`, `.json`, `.csv` and `.faa` outputs had identical md5 sums, except the run timestamp in `intermediate/s03_phobius_log.json`. The hmmsearch outputs are thread-independent (see above).
- The third run came after a concurrent top-level `kbase_pipeline/run_all.sh` (another session, 23:25–23:31) had deleted and regenerated the `cazyme_gating` outputs.
- The regenerated `pfam_local`, `gene_families`, `reaction_group_genes` and `secretion` tables have the same md5 as git HEAD `c6f1c2e`.
- This folder reads its inputs and baselines from `cazyme_gating`. Their md5 sums are written to `intermediate/cazyme_gating_inputs_md5.txt` on every run.

**Gitignored** (`.gitignore` here): `cache/` (KBase translations) and `downloads_untrusted/` (Phobius JSON responses, 10 copied from cazyme_gating plus 1 new batch `Caecom1_batch05_ae269d5dc6c8`). The dbCAN V10 file stays on poplar under `annotation/dbcan/downloads_untrusted/dbCAN_V10/`. It is data only and was never executed.

## Caveats

1. The filter, overlap resolution, group and mechanism rules, and secretion rule are the cazyme_gating ones, unchanged. Their caveats apply here too (cazyme_gating README, assumptions 2–11). Assumption 1 is corrected above.
2. Of the 22 gained Caecom1 genes, 8 came in through the KBase-independent Pfam route (`pfam_only`) before this run. Their Phobius calls were reused from the existing cache: the same gene_N, the same JGI sequence and the same length check.
3. The untranslated genes probably have non-standard gene models (for example, non-ATG starts or a final codon that is not a stop; see `kbase_pipeline/qc/`). They are still JGI GeneCatalog models, so a CAZyme call on one carries the same gene-model risk as any other JGI model. gene_14734 (1,944 aa, 8 tandem CE1 domains) and gene_6670 (3 identical GH5_4 domains) are long multi-domain models worth checking before relying on them.
4. Only a positive Phobius call (SP, no TM outside the SP) admits a gene. SignalP 6 and DeepTMHMM were not run (confidence MEDIUM, as in cazyme_gating).
5. Nothing was written to KBase. The repo outside this folder was only read.
6. **The gained Caecom1 genes are partial JGI gene models** (verifier check, 2026-11-13, from the GFF CDS and `Caecom1_AssemblyScaffolds.fasta`). 20 of the 22 have no stop codon at the end of the CDS (no terminal `*` in the JGI protein), and 2 start without a Met (gene_5515 "CbhB" starts with K, gene_8022 with Y). This is the likely reason KBase has no translation for them. Only 5 lie within 100 bp of a scaffold end. For the 4 genes inspected by eye (gene_3808, gene_6670, gene_11257, gene_19200), an open reading frame continues past the model end into low-complexity, linker-like sequence.
   - The best domain of each strict call covers 0.88–1.00 of its HMM, so the catalytic domains are intact. The exception is gene_6257 (GH10, 189 aa, coverage 0.53, C-terminally cut), which still passes the strict filter and `gate_pass`.
   - Dockerin status is not observable on these models. In the in-frame continuation downstream of gene_11257 (GH10, `gate_pass`), Pfam PF02013 finds two dockerin domains (i-E 1.9e-15 and 2.7e-12); downstream of gene_19200 (CE1) there are two more in an open frame shifted by one nucleotide. For comparison, 26 of the 29 baseline secreted EG genes in Caecom1 carry a dockerin. `secreted_dockerin` therefore probably undercounts by the gained genes.
   - Script: `python -I scripts/verify_partial_models.py <PF02013.hmm>` (gunzip `cazyme_gating/downloads_untrusted/pfam_hmm/PF02013.hmm.gz`). It reads 3,000 nt downstream of each model end on the gene's strand, translates 3 frames with stops masked as X, and runs pyhmmer with E and domE 1e-3. It also prints the first stop per frame: for gene_11257 the frame-0 stop is at aa 260, after both dockerins (aa 174–254), and for gene_19200 the frame-1 stop is at aa 600, after both dockerins (aa 507–593).
   - gene_5515 (GH6) is called non-secreted, but its model starts with K (codon AAA) and probably lacks the N-terminus, so Phobius may not be able to see a signal peptide. Its absence from the secreted CBH GPR is a gene-model limitation, not evidence that it is intracellular.
   - The Phobius calls for the 8 new `gate_pass` genes, gene_5515 and the 4 new predictions were re-queried at the SBC API and came back identical to the cached responses.

