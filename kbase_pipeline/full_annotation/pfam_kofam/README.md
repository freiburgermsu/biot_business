# full_annotation/pfam_kofam: Pfam, COG and KOfam annotation of the full JGI proteomes

**Why.** The KBase genome objects have no protein translation for some genes (Phchr4_2: 305 in the annotated genome 255060/12/1, 317 in the new 276551/7/1; Caecom1: 836 in 255060/3/1, 877 in 276551/10/1). Every annotation derived from those objects, including the DomainAnnotation objects 255060/27/1 and 255060/29/1 used by `cazyme_gating`, never saw these genes. Here the annotation is redone on poplar from the JGI protein FASTA, which contains every gene (12,256 and 15,009 sequences, headers = `gene_N`).

Nothing was written to KBase; KBase was only read (Workspace `get_objects2`). No git operations. All numbers below come from the runs in this folder (2026-11-13 UTC).

## Run

```bash
cd kbase_pipeline/full_annotation/pfam_kofam
bash run_all.sh                 # p00 locally, p01-p04/p08 on poplar, then p05-p07 locally
bash run_all.sh --skip-poplar   # reuse results/ already copied back from poplar
```

Local Python is `~/Documents/py_venv/bin/python` (pandas, pyhmmer not needed locally). On poplar: `/scratch/afreiburger/venvs/biot/bin/python` (pyhmmer 0.12.1, pandas 3.0.3), working directory `/scratch/afreiburger/biot_poplar/annotation/pfam_kofam/`. Pfam and COG ran with 32 threads each, KOfam with 64.

| Script | Where | Does |
|---|---|---|
| `scripts/p00_fetch_kbase_translation_status.py` | local | Reads the 4 KBase genomes **read-only** (Workspace `get_objects2`, same call as `qc_genome.py`) and writes per-gene translation status → `intermediate/kbase_translation_status_<org>.tsv` |
| `scripts/p01_pfam_scan.py` | poplar | pyhmmer `hmmsearch`, all 19,632 Pfam 35.0 models, `bit_cutoffs="gathering"` (= `--cut_ga`) → `results/pfam_domains_<org>.tsv.gz` |
| `scripts/p02_cog_rpsblast.sh`, `scripts/p04_cog_table.py` | poplar | rpsblast against the CDD `Cog` db shipped with DomainAnnotation, PSSM-Id → COG via `cddid.tbl.gz` → `results/cog_hits_<org>.tsv.gz` |
| `scripts/p03_kofam_scan.py` | poplar | KOfam with KofamScan adaptive thresholds → `results/kofam_hits_<org>.tsv.gz` |
| `scripts/p08_subthreshold_check.py` | poplar | PK / PEPCK / PPDK Pfams **without** GA cutoffs (E ≤ 1e-3) → `results/subthreshold_cc_<org>.tsv` |
| `scripts/p05_energy_markers_full.py` | local | Parameterised copy of `cazyme_gating/scripts/s05_energy_markers.py` (see step 2) |
| `scripts/p06_compare.py` | local | DomainAnnotation control (Pfam, COG), gene × Pfam table, marker diffs |
| `scripts/p07_kofam_tables.py` | local | gene → KO, focus-KO table, supplementary central-carbon Pfam table |
| `scripts/run_poplar.sh`, `run_all.sh` | | drivers |

Outputs are sorted before writing; re-running p05 and p07 gave byte-identical tables (md5 checked). The poplar searches are deterministic for fixed inputs and versions (pyhmmer results do not depend on thread count).

## Inputs and versions

| item | value |
|---|---|
| Proteomes | `/scratch/afreiburger/biot_poplar/inputs/targets/<org>.gene_N.faa` (staged earlier from the JGI GeneCatalog protein FASTA via the GFF `ID=gene_N;proteinId=`; terminal `*` stripped; see `stage_target_proteomes.json` there). Phchr4_2: 12,256 proteins, sha256 `26378b4f…0cd`; Caecom1: 15,009 proteins, sha256 `821e7040…9be`. One protein per organism has an internal `*`; `*` is removed before search, the same convention as `cazyme_gating/scripts/s00_pfam_local_scan.py`. |
| Pfam | **Pfam 35.0**, `/kb/data/domainannotation/1.0.10.1/db/Pfam-A.hmm`, 19,632 models (e.g. PF00006.28, DATE Oct 2021), md5 `eb895a2152c0e977cb6cf1fee27e3003`, identical to `1.0.10/db/Pfam-A.hmm`. This is the release the KBase DomainAnnotation objects used (their accessions carry the same `.version`). Not used: `/kb/data/metaannot/1.0.0/Pfam-A.hmm` (Pfam 31, 2018). |
| COG | NCBI CDD `Cog` database in `/kb/data/domainannotation/1.0.10.1/db/` (+ `cddid.tbl.gz`), `rpsblast.linux` 2.13.0+ from the same refdata, `-evalue 1e-4` (the largest COG E-value in the KBase objects is 9.99e-05), default other options. |
| KOfam | **KOfam 2025-11-03** from `/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03/` (27,362 profile files; `K*.hmm` built with HMMER 3.2.1, DATE Dec 2025) and its ko_list `profiles/2025-11-03.txt` (27,883 KOs: 17,450 `full`, 8,592 `domain`, 1,841 with threshold `-`); copy in `intermediate/ko_list_2025-11-03.tsv`. All profiles were searched (prokaryote + eukaryote), **not** only `eukaryote.hal` (16,120), so that prokaryote-leaning hydrogenosomal KOs (PFOR, PFL, hydrogenase) can be called. Not used: the older KOfam in `/kb/data/kb_dram/0.0.5/DRAM_databases/` (downloaded by DRAM 1.4.0rc1 on 2022-09-27). |
| KOfam rule | KofamScan 1.3 rule, checked against its source (`executor.rb`: `hmmsearch -T 0`; `result/parser.rb`; `result/with_evalue_threshold/hit.rb`). Z = proteome size. A hit is **assigned** when, for `score_type=full`, the full-sequence E ≤ 0.01 and score ≥ threshold, or for `score_type=domain`, the best 1-domain E (tblout column 8 = pyhmmer `best_domain.i_evalue`, verified) ≤ 0.01 and the best-domain score ≥ threshold. Rows are written when the full E ≤ 0.01 or (domain-type) the best-domain E ≤ 0.01. KOs with threshold `-` are never assigned. *Verification fix 2026-11-13:* the first version tested only the full-sequence E-value. The corrected rerun changes **no** assignment (column `assigned_fullE_rule` keeps the old flag; 0 differences) and only adds unassigned rows. |
| Search engine | pyhmmer 0.12.1 on poplar (hmmsearch). |
| KBase reads | DomainAnnotation 255060/27/1 and 255060/29/1 (cached JSON in `cazyme_gating/cache/`, DomainModelSet All-1.0.10); genomes 255060/12/1, 255060/3/1 (old, annotated) and 276551/7/1, 276551/10/1 (new). |

**Translation status** (`intermediate/kbase_translation_status_summary.json`):

| | old (annotated) genome | new genome | untranslated in both | only in new |
|---|---|---|---|---|
| Phchr4_2 | 255060/12/1: 305 untranslated | 276551/7/1: 317 | 305 | 12 |
| Caecom1 | 255060/3/1: 836 untranslated | 276551/10/1: 877 | 836 | 41 |

The 12 and 41 genes that lost their translation only in the new genomes were translated in the annotated objects, so they do not affect the comparisons below; they will however be invisible to future KBase protein apps run on 276551.

## Step 1: Pfam 35.0 on the full proteomes

`results/pfam_domains_<org>.tsv.gz` has one row per GA-passing domain (same columns as `cazyme_gating/intermediate/pfam_local_<org>.tsv`). `results/gene_pfam_<org>.tsv` is the gene × domain table for **every** gene: N→C architecture, Pfam set, names, best Pfam and the KBase translation flags.

| | Phchr4_2 | Caecom1 |
|---|---|---|
| domain rows | 14,799 | 26,867 |
| genes with ≥ 1 Pfam | 7,831 | 9,517 |
| distinct Pfams | 3,858 | 3,501 |
| run time (32 threads) | 113 s | 139 s |
| **untranslated genes with a Pfam** (new information) | **125 of 305** (192 gene × Pfam pairs) | **398 of 836** (682 pairs) |

**Control against DomainAnnotation** (`results/pfam_control_summary.tsv`), on genes that had a KBase translation:
- Each KBase object stores at most one Pfam per gene (0 genes with > 1). **Every** KBase Pfam is recovered by the GA scan with the identical accession.version: Phchr4_2 **7,663 / 7,663**, Caecom1 **9,114 / 9,114** (100 %). It is the top-scoring Pfam of the gene in 7,653 and 9,108 cases. `results/pfam_control_kbase_disagreements_<org>.tsv` is therefore empty.
- The GA scan finds a Pfam on 43 (Phchr4_2) and 5 (Caecom1) translated genes that have none in KBase. All are near the GA threshold (best sequence score 22.5–34.4 bits); 37 of the 43 are PF12937 (F-box-like). This is consistent with small hmmsearch vs hmmscan scoring differences; none is a marker family.
- The KBase objects carry 0 Pfam and 0 COG on the untranslated genes.

**COG control** (`results/cog_control_summary.tsv`): rpsblast reproduces the KBase COG layer exactly. Gene × COG pairs on translated genes: Phchr4_2 12,497 vs 12,497 (all shared), Caecom1 15,684 vs 15,684 (all shared). HSP rows identical in start, stop and bits (1 dp): 15,753 / 15,758 and 23,160 / 23,176 (the remaining 5 and 16 HSPs differ by < 1.1 bit or start one residue earlier, as expected for genes whose old KBase translation differs from JGI at the first residue; Caecom1 has 1 extra rpsblast HSP). New on untranslated genes: Phchr4_2 64 genes / 143 gene × COG pairs, Caecom1 241 genes / 957 pairs.

## Step 2: energy / hydrogenosome markers recomputed

`scripts/p05_energy_markers_full.py` is a copy of `cazyme_gating/scripts/s05_energy_markers.py` (md5 `a1a0cdc0…661`, not edited). `MARKERS`, the COG lists, `best_cog`, `top_cog`, `classify()`, the review fix (51/24 kDa NuoF/E relabelled when no CI core subunit is positive) and the `is_positive` rule are verbatim; a `diff` of that block is empty. Only the evidence inputs are parameterised:

| `--variant` | Pfam evidence | COG evidence |
|---|---|---|
| `orig` | KBase best Pfam + InterPro-current 98-HMM scan (`cazyme_gating/intermediate/pfam_local_<org>.tsv`) | KBase |
| **`full_union`** (primary) | KBase best Pfam ∪ InterPro 98-HMM scan ∪ **Pfam 35.0 full GA scan** | KBase for genes translated in the annotated genome; **rpsblast** for the 305 / 836 untranslated genes |
| `full_source` | Pfam 35.0 full scan ∪ InterPro 98-HMM scan (both on the JGI FASTA), no KBase object | rpsblast for every gene |

Domain counts per accession (used for F0 c vs V0 proteolipid) take the maximum of the two scans, never their sum. Two columns are added at the end of each table: `kbase_untranslated_old` and `cog_source`. `evidence_source` can now also read `pfam35_full_GA` or `rpsblast_COG`; as in the original, it lists a COG source only when a COG is one of the marker's required domains.

**Regression:** `--variant orig` reproduces `cazyme_gating/energy_markers_<org>.tsv` exactly (all 18 original columns, 86 and 80 rows, `DataFrame.equals` True).

**Why the old tables could miss genes.** All 98 marker Pfams were already scanned on the full JGI proteome by `s00`, so Pfam-only markers already saw the untranslated genes. The blind spot was the COG layer: `CI_TYKY_NDUFS8` and `PFL_activating_enzyme` *require* a COG, and PFL, SCS, F1 vs V1, NDH-2, SDH, Rieske and TYKY are split by the best COG. An untranslated gene had no COG, so it could only be dropped or demoted.

**Result** (`results/energy_marker_diff_summary.full_union.tsv`, `results/energy_marker_diff_<org>.full_union.tsv`; `full_source` gives the identical summary):

| organism | marker | change |
|---|---|---|
| Phchr4_2 | all 51 markers | **no change** (same genes, classes and `is_positive`). The only untranslated gene in its marker table is malic enzyme gene_6528 (`malic_enzyme_partial/COG0281`, not positive), unchanged. |
| Caecom1 | PFL_glycyl_radical | positive **32 → 34**. gene_24327 (620 aa, PF02901 445 bits + PF01228 140 bits, COG1882 748 bits) and gene_22595 (96 aa, PF02901 + PF01228 26.2 bits, COG1882 156 bits) were `glycyl_radical_enzyme_PFL-like (no COG1882)` because they had no KBase translation; with rpsblast they get COG1882 and become `PFL`. |
| Caecom1 | FeFe_hydrogenase_or_NAR1 | gene_12921 unchanged in call and `is_positive`; the classification string adds PF13187 (found by Pfam 35, not by the InterPro release). |

No gene was gained or lost by any marker in either organism; only these 3 rows changed.

Caveat on gene_22595: `classify()` is length-blind. gene_22595 (96 aa, scaffold_5618:3438–3728 −, 8,051 bp scaffold) is a 5′-incomplete fragment (no start Met; it covers only PF02901 HMM 597–647 and PF01228 HMM 1–29). gene_22594 (121 aa, scaffold_5618:69–616 −) is the N-terminal piece of a PFL (PF02901 HMM 7–113). On the minus strand the N-terminal piece would have to lie 5′ (at the higher coordinate) of the C-terminal piece, but here it lies 3′ of it, so the two are **not** a simple split of one gene model. They are partial copies, or a misassembly, on a small scaffold. Either way gene_22595 is a fragment, so the real gain is probably 1 full-length PFL (gene_24327), not 2. gene_24327 (620 aa) starts with Met and its PF01228 domain is complete (HMM 1–106 at residues 508–614). The JGI model has no terminal stop codon, and the PF02901 alignment starts at HMM position 58, so its N-terminal region is shorter than the family's. *(Verification, 2026-11-13.)*

**Conclusions checked:**
- **Phchr4_2 Complex I core (49 kDa gene_6268, 30 kDa gene_5920, PSST gene_4747, TYKY gene_511) and AOX (gene_8346):** unchanged; all present and positive. No untranslated gene hits any CI, CIII, CIV, AOX or NDH-2 marker.
- **Caecom1 Complex I:** no 49/30 kDa, PSST or TYKY subunit appears among the untranslated genes (TYKY rows remain the 2 `other_FeS_protein` calls), so the review-fix relabel of the 51 kDa (gene_15205) and 24 kDa (gene_7306) rows to `standalone_NuoF/E-like` still applies. No CIII/CIV subunit, AOX or NDH-2 appears.
- **Caecom1 hydrogenosome markers:** PFOR 1 (gene_10504), PFL-AE 3, [FeFe]-hydrogenase 1 (gene_12921), ADHE 2, malic enzyme 3, SCS α 2 / β 1, Ach1 1, no acetate kinase or PTA: all unchanged; PFL +2 as above.

## Step 3: KOfam (adaptive thresholds)

`ko_list` with thresholds **is** available on poplar (`/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03.txt`), so KOfam was run. 27,360 HMM profiles were searched per organism (the directory's 27,362 entries include `eukaryote.hal` and `prokaryote.hal`); every profile has a ko_list entry. Run time on the shared machine: 1,164 s (Phchr4_2) and 1,216 s (Caecom1) at 64 threads (verification rerun with the corrected rule: 538 s and 1,249 s).

| | Phchr4_2 | Caecom1 |
|---|---|---|
| reported hits (full E ≤ 0.01, or best-domain E ≤ 0.01 for domain-type KOs) | 358,585 (358,158 with full E ≤ 0.01) | 476,552 (475,874 with full E ≤ 0.01) |
| assignments (gene × KO) | 4,207 | 4,154 |
| genes with ≥ 1 KO | 4,071 (33 %) | 3,997 (27 %) |
| distinct KOs | 3,305 | 2,826 |
| **untranslated genes with a KO** | **28 of 305** | **82 of 836** |

Outputs: `results/gene_ko_<org>.tsv` (assigned KOs, `rank_in_gene` 1 = highest score/threshold), `results/ko_focus_<org>.tsv` (every reported hit to a focus KO, assigned or not, with score/threshold), `results/ko_focus_summary.tsv` (per focus KO: assigned genes, untranslated ones, best sub-threshold hit), `results/marker_vs_kofam.tsv` (s05-rule positives vs KOfam), `results/kofam_summary.tsv`. The raw hit tables `results/kofam_hits_<org>.tsv.gz` (6–8 MB) are gitignored and regenerated by `run_all.sh`.

Untranslated genes with a KO include, for Phchr4_2, K07748 (ERG26, sterol-4α-carboxylate 3-dehydrogenase, gene_1290), K01934 (5-formyltetrahydrofolate cyclo-ligase, gene_9213), K01520 (dUTPase, gene_11153), K01303 and K01062; for Caecom1 the only focus-KO assignment is K00656 PFL on gene_24327.

**Focus KOs** (assigned genes; `ko_focus_summary.tsv`):

| group (KOs) | Phchr4_2 | Caecom1 |
|---|---|---|
| PFOR (K00169–K00172, K03737) | 0 | K03737: gene_10504 |
| PFL K00656 | 0 | **33** (incl. untranslated gene_24327) |
| PFL-AE K04069 | 0 | 2 (gene_3538, gene_5038) |
| ADHE K04072 | 0 | 2 (gene_1740, gene_27389) |
| [FeFe]-hydrogenase (K00532, K00533, K18330–K18332) | 0 | **0 assigned**; gene_12921 is just below threshold (K18332 764.8 / 807.4) |
| SCS α K01899 / β K01900 | gene_5775 / gene_5909 | gene_3139, gene_6874 / gene_5864 |
| ASCT K18118 / ACH1 K01067 | 0 / 0 | 0 / 0 (gene_6719: K18118 622.2 / 695.5) |
| AckA K00925 / Pta K00625, K13788 | gene_9158 / 0 | 0 / 0 |
| malic enzyme K00027 / K00029 | 2 / 2 (gene_6450, gene_8894) | 2 / 3 (gene_5291, gene_6307, gene_12257) |
| PEPCK GTP K01596 / ATP K01610 | 0 / **gene_4427** | **4** (gene_561, gene_1599, gene_6820, gene_11494) / 0 |
| PPDK K01006 / PPS K01007 | 0 / 0 | 0 / 0 (best: gene_15484 PPS 217.8 / 393.7; gene_12803 PPDK 77.0 / 375.2) |
| pyruvate kinase K00873 | gene_5763 | **0** (no reported hit at all) |
| PDH E1α/E1β/E2/E3 | 1/1/1/1 | 0/0/0/0 |
| AOX K17893 | gene_8346 | 0 |
| NDH-2 K03885 | 4 (gene_1556, gene_7573, gene_8453, gene_10405) | 0 |
| Complex I nuclear (K03934–K03966, K11352, K11353; 35 KOs) | 26 of 35 KOs assigned, incl. all core subunits (K03934–K03936, K03940–K03943) | only K03943 (24 kDa NDUFV2/NuoE) on gene_7306; K03942 (51 kDa) on gene_15205 just below (843.6 / 898.2) |
| SDH K00234–K00237 | 4 / 4 | 0 |
| CIII K00411 / K00413 | gene_5436 / gene_3622 | 0 |
| CIV nuclear K02263–K02267 + assembly K02258–K02260 | 8 / 8 | 0 |
| F1 α/β/γ/OSCP (K02132/3/6/7) | 4 / 4 | **0 assigned**; gene_1083, gene_414, gene_2208 at 0.84–0.96 of threshold, no OSCP hit |
| mito-encoded (COX1–3, COB, ATP6, ATP9) | 0 | 0 (as expected for nuclear catalogs) |

**KOfam vs the s05 marker calls** (`marker_vs_kofam.tsv`): Phchr4_2 agrees on every marker (CI core, AOX, NDH-2, SCS, F1, SDH, AckA); the only difference is malic enzyme gene_6526 (K00029 297.3 vs threshold 298.2). Caecom1 agrees on PFL (33/34), PFL-AE (2/3), ADHE 2/2, PFOR 1/1, SCS 2/2 and 1/1, malic enzyme 3/3. KOfam misses, at 0.53–0.96 of the threshold: gene_22595 (PFL fragment, 0.53), gene_2307 (PFL-AE, 0.64), the hydrogenase gene_12921 (0.95), ASCT gene_6719 (0.89), F1 α/β/γ (0.84–0.96) and the SDH/FRD pair (0.69–0.85). These are divergent eukaryotic/hydrogenosomal homologs of mostly prokaryote-trained profiles, so KOfam absence here is weak evidence. KOfam assigns K03943 (NDUFV2) to gene_7306; it cannot tell the hydrogenosomal NuoE-like module from Complex I, so this does not change the review-fix reading.

## Step 4: supplementary central-carbon Pfam markers (not part of s05)

`results/central_carbon_pfam_<org>.tsv` (Pfam 35 GA, full proteome; with KBase best Pfam, KOs and translation flag) and `results/subthreshold_cc_<org>.tsv` (the same Pfams **without** GA, E ≤ 1e-3):

| | Phchr4_2 | Caecom1 |
|---|---|---|
| pyruvate kinase PF00224 + PF02887 | gene_5763 (K00873) | **0**, and 0 hits even without GA cutoffs |
| PEPCK GTP-type PF00821 (+ PF17297) | 0 | **4** (gene_561, gene_1599, gene_6820, gene_11494; all K01596) |
| PEPCK ATP-type PF01293 | gene_4427 (K01610) | **0** (also 0 without GA) |
| PF01326 (PPDK_N) + PF00391 | 0 | 5 (gene_8444, gene_8804, gene_12803, gene_14758, gene_15484; 685–905 aa) — none has PF02896 (PEP-binding TIM barrel, 0 hits even without GA); PF00391 sits at the C-terminus; COG0574 covers only the N-terminal 29–44 %; no K01006 or K01007 assignment |

All of these genes had KBase translations, so none of these calls is new; the full scan shows that no untranslated gene adds a PK, PEPCK or PPDK. This confirms on the full proteome what `hydrogenosome_cc/README.md` concluded from the KBase objects: Caecom1 has **no pyruvate kinase**, uses **GTP-type PEPCK** only, and its 5 PF01326 genes are not supported as PPDK (they lack the PEP-binding domain; that README calls them PEP-synthase-like from PRK06241). Phchr4_2 has one PK and one ATP-type PEPCK.

## Do any conclusions change?

**No.** Every conclusion in `cazyme_gating/README.md` step 5 and in `hydrogenosome_cc` holds on the full proteomes:
- Phchr4_2: all nuclear Complex I core subunits, AOX, 4 NDH-2, CIII, CIV, F1F0 and SDH present (Pfam/COG rules and KOfam agree). No marker changed. No untranslated gene carries an energy marker apart from the non-positive malic-enzyme fragment gene_6528.
- Caecom1: still no Complex I core subunit (49/30 kDa, PSST, TYKY), no CIII/CIV, no AOX, no NDH-2, no pyruvate kinase, no ATP-PEPCK, no acetate kinase or PTA; the 51/24 kDa rows stay `standalone_NuoF/E-like`. The only change is **PFL +2 positive (32 → 34)**, from two untranslated genes that now get COG1882; gene_24327 (620 aa) is a full-length PFL (KOfam K00656 assigned), gene_22595 (96 aa) looks like a fragment of a split gene model.

## Open issues

- gene_22595 / gene_22594 (Caecom1, scaffold_5618, same strand, but in inverted order for one minus-strand gene, so they are partial copies or a misassembly) and gene_10492 / gene_10493 (scaffold_390, order consistent with one split model) are fragmented PFL gene models; `classify()` is length-blind, so `PFL` counts genes, not proteins.
- The Pfam-35 scan finds a few near-threshold domains that the KBase hmmscan run did not (43 / 5 translated genes, mostly PF12937); no effect on any marker.
- KOfam thresholds are tuned largely on prokaryotic sequences; several real Caecom1 hydrogenosomal proteins (hydrogenase, ASCT, F1, FRD) score 0.84–0.96 of threshold. Use `ko_focus_<org>.tsv` (score/threshold) rather than the binary assignment for these.
- `CAZY_H100_hits.csv` (dbCAN) is outside this task; it still misses the untranslated genes.

## Output files

| file | content |
|---|---|
| `results/pfam_domains_<org>.tsv.gz`, `results/pfam_run_<org>.json` | Pfam 35.0 GA domains, all genes |
| `results/gene_pfam_<org>.tsv` | gene × Pfam (architecture, set, best), all 12,256 / 15,009 genes, KBase translation flags |
| `results/pfam_control_summary.tsv`, `results/pfam_control_kbase_disagreements_<org>.tsv` | DomainAnnotation control (disagreement tables are empty) |
| `results/cog_hits_<org>.tsv.gz`, `results/cog_control_summary.tsv`, `results/cog_table_summary.json`, `results/cog_rpsblast_<org>.version.txt` | COG (CDD) hits, all genes; control |
| `results/energy_markers_<org>.<variant>.tsv`, `results/energy_marker_summary.<variant>.tsv` | marker tables, variants `orig` / `full_union` (primary) / `full_source` |
| `results/energy_marker_diff_<org>.<variant>.tsv`, `results/energy_marker_diff_summary.<variant>.tsv` | rows that differ from `cazyme_gating/energy_markers_<org>.tsv` |
| `results/gene_ko_<org>.tsv`, `results/ko_focus_<org>.tsv`, `results/ko_focus_summary.tsv`, `results/kofam_summary.tsv`, `results/kofam_run_<org>.json`, `results/marker_vs_kofam.tsv` | KOfam |
| `results/central_carbon_pfam_<org>.tsv`, `results/subthreshold_cc_<org>.tsv` | PK / PEPCK / PPDK |
| `intermediate/kbase_translation_status_<org>.tsv`, `intermediate/kbase_translation_status_summary.json` | per-gene KBase translation flags (old and new genomes) |
| `intermediate/p0*_log.txt` | stdout of the local steps |

## Verification (independent rerun, 2026-11-13)

Rerun on poplar in `/scratch/afreiburger/biot_poplar/annotation/pfam_kofam/verify_rerun/` (load average 450–500 on 336 cores). The builder's original KOfam tables are kept in `verify_rerun/results_oldrule_builder/`.

- **gene_N mapping.** The staged proteomes were rebuilt independently from the JGI FASTA and GFF (gene and mRNA `proteinId` agree for every gene). All 12,256 and 15,009 sequences match the staged files, sha256 `26378b4f…` and `821e7040…`. Translating every CDS from the assembly scaffolds (table 1, phase-aware) reproduces the staged protein for all 12,256 and all 15,009 genes (0 mismatches).
- **Versions.** Confirmed:
  - `Pfam-A.hmm` md5 `eb895a21…` is identical in DomainAnnotation 1.0.10 and 1.0.10.1: 19,632 models, `DATE Thu Nov 4 2021`, HMMER 3.1b2 format (Pfam 35.0).
  - `rpsblast` 2.13.0+ (build Feb 2 2022).
  - KOfam 2025-11-03: 27,360 `K*.hmm` files (HMMER 3.2.1, `DATE Dec 1 2025`). ko_list has 27,883 KOs: 17,450 `full`, 8,592 `domain`, 1,841 `-`. `eukaryote.hal` lists 16,120.
  - The KBase objects were DomainAnnotation-1.0.1 `search_domains` with `All-1.0.10` on 255060/12/1 and 255060/3/1.
- **Determinism.** Rerunning p01, p02 + p04 and p08 on poplar gives byte-identical outputs (`pfam_domains_*`, raw rpsblast, `cog_hits_*`, `subthreshold_cc_*`, `cog_table_summary.json`). The builder-code KOfam rerun for Phchr4_2 is byte-identical (md5 `f91bc897…`). The corrected KOfam run reproduces every score, E-value and old `assigned` flag of the builder's tables on all 358,158 and 475,874 shared rows. Rerunning p00 and p05–p07 locally gave byte-identical files.
- **KOfam rule fix.** See the KOfam rule row above. For domain-type KOs KofamScan filters on the best-domain E-value. With Z ≈ 12–15 k, every assigned domain-type hit has best-domain E ≤ 9.4e-4 (Caecom1) and ≤ 3.2e-6 (Phchr4_2), so 0 assignments change. `gene_ko_*`, `ko_focus_Phchr4_2.tsv` and `marker_vs_kofam.tsv` are byte-identical. `ko_focus_Caecom1.tsv` gains one unassigned row (gene_7325 vs COX1 K02256, 15.0 bits against a threshold of 918, ratio 0.016), which is noise.
- **Untranslated genes are mostly incomplete JGI gene models.** This is probably why the KBase import has no translation for them. Read the gained counts (Pfam 125 / 398 genes, COG 64 / 241, KO 28 / 82) as gene models, not complete proteins.

| | genes | median aa | < 100 aa | no start Met | no terminal stop in JGI FASTA | CDS length not a multiple of 3 |
|---|---|---|---|---|---|---|
| Phchr4_2 untranslated (old) | 305 | 229 | 40 | 164 | 219 | 66 |
| Phchr4_2 translated | 11,951 | 377 | 341 | 16 | 0 | 0 |
| Caecom1 untranslated (old) | 836 | 260 | 80 | 305 | 559 | 274 |
| Caecom1 translated | 14,173 | 374 | 552 | 47 | 0 | 0 |

  The 12 and 41 genes that are untranslated only in the new genomes are complete at the 3′ end but all lack a start Met.
- **Pfam control scope.** The KBase objects keep one Pfam per gene, so the 100 % recovery only shows that the scan finds the KBase call. It does not test the scan's extra domains. The 43 / 5 translated genes with a GA hit but no KBase Pfam (37 PF12937) all pass GA; KBase probably applied an additional E-value filter (not checked).
- **Phobius / dbCAN.** Neither is used in this folder. The dbCAN (`kb_hmmer` thresholds) recomputation is outside this subtask.

