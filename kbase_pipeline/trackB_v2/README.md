# trackB_v2: local emulator of KBase Build Fungal Model (CFCMM custom template)

`propagate.py` rebuilds, on poplar, what `kb_fungalmodeling` beta `b8d56ce` produces when it is given a CFCMM template as the Custom model (`gapfill_model=0`, `translation_policy=translate_only`). The rule it implements, with its source-code citations, is in `PROPAGATION_RULE.md`. Nothing is submitted to KBase, and Janaka Edirisinghe's files are only read or copied.

## Pipeline

1. **BBH (`blast`).** One `blastp` run: target proteome against the CG 169876/257/2 proteome (54,602 proteins), `-outfmt 6 -evalue 1e-10`, everything else default.
   - The default engine `blast229` is **NCBI BLAST+ 2.2.29**, the version in the GenomeProteomeComparison app image. It is the official x64-linux tarball unpacked in `/scratch/afreiburger/opt/blast-2.2.29/`; NCBI publishes no md5 (the companion file returns 404), so its sha256 `f53e97aaff424c2583cebff76a318f36610b5444657cee2b2072513ca907fedf` is recorded instead (`PROVENANCE.txt` beside it). Section 10 of `PROPAGATION_RULE.md` explains why the version matters.
   - `blast217` (poplar's BLAST+ 2.17.0) is kept as a sensitivity run. `diamond` is a recorded fallback only.
   - Queries are split into 100-sequence chunks run single-threaded, at most 64 at a time. Per-query results do not depend on chunking.
   - Every `qseqid` and `sseqid` is checked against the input id sets.
2. **BBH scoring (`bbh_map`).** A literal port of `BlastProteomes.java`: per-HSP `Math.round(bits*100/max(best_query, best_CG) + 1e-6)`; a CG→target translation when the result is 100.
3. **Translation, three rules.**
   - `platform`: fba_tools `translate_model`.
   - `janaka`: his corrected prediction rule, applied after the platform rule. It removes the 7 artifact complexes listed in `cfcmm_fix_before_after.json`.
   - `strict`: every gene-bearing subunit must be mapped. This is an informational sensitivity, not app behaviour.
   - Templates: 281/1, 393/1 and 258/2 (258/2 is the pre-fix template, which still has the Cartesian-product complexes).
4. **FBA.** Janaka's `kb_to_cobra.to_cobra`, `ensure_glucose_transporter` and `apply_media`, vendored unmodified with provenance. Objective `bio1`. Media 169876/91/1 (aerobic) and 169876/100/5 (anaerobic), plus aerobic with glucose `lb = 0` (no carbon).
   - Solved with glpk; gurobi is used as a cross-check.
   - Cross-checked with `atp_harness/biot_model_tools.run_atp_matrix`.
5. **Cobra deliverable.** The same biochemistry, with the GPR written as OR over alternatives, AND over subunits and OR within a subunit.

## Run (on poplar)

```bash
# local: sync code (and the harness module used for the cross-check)
. ~/.ssh/agent-env; cd kbase_pipeline
rsync -a -e "ssh -o BatchMode=yes" --exclude results trackB_v2/ poplar:/scratch/afreiburger/biot_poplar/code/
rsync -a -e "ssh -o BatchMode=yes" atp_harness/biot_model_tools.py poplar:/scratch/afreiburger/biot_poplar/code/atp_harness_vendor/
# poplar
ENGINE=blast229 code/scripts/run_gate.sh          # 5 benchmarks: blast + build + gate
ENGINE=blast229 code/scripts/run_cohort393.sh     # 14 extra 393/1 rebuild organisms (out of gate)
# single target (e.g. our genomes)
PY="/scratch/afreiburger/venvs/biot/bin/python -I"; export GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic
$PY code/propagate.py blast --query inputs/targets/Phchr4_2.gene_N.faa --label Phchr4_2
$PY code/propagate.py build --label Phchr4_2 --templates 393,281 --rules platform,strict
```

Supporting scripts:
- `scripts/precheck.py`: checks that ground-truth genes are in the proteomes, the template structure and dangling loci, and that 281/1 equals 258/2 minus the removed complexes.
- `scripts/diagnose_mismatches.py`: explains, at the HSP level, every per-reaction gene mismatch.
- `scripts/stage_extended_cohort.py`: stages the extra organisms' proteomes.

## Outputs

- **Poplar `results/trackB_v2/<engine>/`**, copied back to `results/<engine>/`:
  - `gate_report.json` and `gate_summary.tsv`;
  - `cohort393_report.json` and `cohort393_summary.tsv`;
  - `mismatch_diagnosis.json`;
  - `<Org>/<Org>_summary.json`;
  - `<Org>/<Org>_t<tmpl>_<rule>_reactions.tsv`, the per-reaction gene sets.
- **Poplar only:**
  - `work/trackB_v2/models/<engine>/<Org>/`: translated FBAModel JSON, cobra JSON, `bbh_pairs.tsv`, `near_ties.json`;
  - `work/trackB_v2/blast/<engine>/<Org>/`: raw outfmt-6 hits and a manifest with the command and sha256 values.

## Adversarial verification (2026-11-13)

Scripts: `scripts/verify/`. Outputs: `results/verify/`. Poplar work dir: `/scratch/afreiburger/biot_poplar/verify/`.

- **Fresh rerun.** `run_gate.sh` was rerun in an isolated root (`verify/rerun_root`): new BLAST DB, new BLAST, build and gate. The gate passed 5/5.
  - `gate_summary.tsv` is identical to the original.
  - All 45 per-reaction tables, all 5 `bbh_pairs.tsv` files and the t281 cobra JSONs are byte-identical.
- **BLAST+ 2.2.29 raw output is not bitwise deterministic.** Between runs, 2–6 HSP lines per organism appear or disappear (e from 8e-19 to 9e-11).
  - Reproduced on a single chunk: the output changes with the process environment (`env -i` gives a different result) and with the DB path/title. It is stable when both are fixed. Query chunking had no effect: 4 chunks run as 1 query file gave identical output.
  - `hits_sha256` is therefore not a reproducibility fingerprint. The BBH map was invariant for all 5 benchmarks, but distant targets have more hits near the edge, so diff the BBH pairs of two runs in different environments before trusting a Phanerochaete or Caecomyces gene set.
- **Complex I genes.** Each emulated CI gene was checked two ways: against its own eggNOG/KOfam KO (fungi_recon.sqlite, read-only), and with blastp at e<1e-5 against 1,115 proteins that carry a CI KO in the 46 recon proteomes. Janaka's `genuine_CI_subunits.faa` exists only under a dotdir, so it was not used.
  - **393/1 builds:** every CI gene in 18 organisms has a CI KO or is annotated as a CI subunit. M. circinelloides 233 uses the 77 strain's numeric ids with a `MUCCIDRAFT_` prefix, so the 77 result (11/11) carries over. The 6 R. irregularis genes rest on homology alone, because their ids do not match the sqlite genome. Homology alone does not discriminate: MRPL51 also hits the CI reference.
  - **281/1 builds:** non-CI bridge genes are present: K. phaffii `PAS_chr2-1_0152` (UBA3, the NEDD8 E1, K10686); Y. lipolytica `YALI0F04147g` (UBA3) and `YALI0E11033g` (MRPL51, K17424). The verdict does not hinge on them: there are at least 15 CI-annotated genes in each organism.
  - **258/2 platform builds:** the K. lactis and E. gossypii verdicts rest only on JMJD6 (K11323) genes, which matches Janaka's finding.
- **Self-matching.** All 6,002 S. cerevisiae proteins are in the CG (100%). The other benchmarks have 21–25% of their proteins in the CG, and the cohort organisms 3–25%.
  - **Leave-self-out test** (`loo.py`: CG proteins identical to the target are removed, then BLAST, BBH and build are rerun):
    - K. lactis, E. gossypii, K. phaffii and Y. lipolytica keep their verdicts on both 281/1 and 393/1.
    - **S. cerevisiae gains Complex I on 281/1** (bio1 30, CI flux 8), carried only by UBA3 (YPR066W, mapped from CFX000422) and MRPL51 (YPR100W, mapped from ATEG_06159). On 393/1 it stays CI-absent (22).
  - The 281/1 benchmark result for S. cerevisiae is therefore self-match driven. For targets outside the CG, use 393/1 and inspect the CI genes.
- **App parameters, checked at the source** (`reference_sources/`, with `PROVENANCE.txt`):
  - `kb_fungalmodelingImpl.pm` b8d56ce, L724–728: `genome1 = target`, `genome2 = template genome`. It passes no `max_evalue` or `sub_bbh_percent`, so the defaults 1e-10 and 90 apply. L746: `keep_nogene_rxn => 1`.
  - GenomeProteomeComparison f96f629: BlastStarter runs blastp with `-outfmt 6 -evalue` only, and the Dockerfile installs BLAST+ 2.2.29.
  - fba_tools 68247fe `translate_model` (L2306–2431) matches `translate_platform`.
  - These are repository versions; the deployed app versions are not proven.
  - `research/code_repos/`, cited in PROPAGATION_RULE.md, does not exist in this repo.

## core_models_pc_cc: Phchr4_2 and Caecom1 on CFCMM 393/1 + CG 257/2 (2026-11-13)

The gate-validated emulator (BLAST+ 2.2.29, BBH port, `translate_platform`) was applied unchanged to our two JGI targets (gene_N proteomes from `inputs/targets/`). Rules: `platform` (the gate rule) on 393/1, 281/1 and 258/2; `janaka` (rule b; on 393/1 and 281/1 it is identical to platform by construction, so its informative form is `t258_janaka`); `strict` (informational only).

Run (poplar, from `/scratch/afreiburger/biot_poplar`):
```bash
nohup code/scripts/run_targets.sh > work/trackB_v2/logs/run_targets.log 2>&1 &   # blast + build + replicate BLAST
# THREADS=32 when another of our jobs runs (64-thread cap); SKIP_MAIN=1 = replicate only; WAIT_PID=<pid> to chain
python -I code/scripts/stage_cg_sources.py      # once: CG feature -> source genome, CFCMM pathway lists (read-only copies)
GRB_LICENSE_FILE=/opt/gurobi/gurobi.lic python -I code/scripts/core_models_pc_cc.py   # reports
```
Outputs: poplar `results/trackB_v2/blast229/core_models/`, copied to `results/blast229/core_models/`; `results/etc_gpr_map_Phchr4_2.tsv` and `results/core_gpr_Phchr4_2_Caecom1.tsv` are copies at the top level. Models (poplar only): `work/trackB_v2/models/blast229/{Phchr4_2,Caecom1}/<Org>_t<tmpl>_<rule>.{cobra,fbamodel}.json` (primary: `*_t393_platform.cobra.json`).

Results (primary = 393/1 platform; bio1 glpk = gurobi everywhere):

| | Phchr4_2 | Caecom1 |
|---|---|---|
| reactions kept / 218 (GPR + geneless) | 203 (157 + 46) | 194 (148 + 46) |
| genes | 1569 | 1555 |
| Complex I | present, 9 genes, flux 8 | absent |
| bio1 aerobic / anaerobic / no-C | 30 / 2 / 0 | 2 (hypothetical, O2 allowed) / 2 / 0 |
| rule b (t258_janaka) | 203 rxns, CI 17 genes, 30 / 2 / 0 | 195 rxns, CI 2 genes (bridges), 2 / 2 / 0, CI flux 0 |
| strict | 153 rxns, no CI, 0 / 0 / 0 | 137 rxns, no CI, 0 / 0 / 0 |
| AOX (frxn16346_m0) | not in 393/1; KOfam K17893 gene_8346 | not in 393/1; no K17893 gene |

- **ATP matrix (run_atp_matrix, Phchr4_2 393/1):** CI 30, noCI 22, AOX+CIII-KO 12, noCI+AOX+CIII-KO 4, anaerobic 2, no carbon 0, acetate 8.25 (noCI 5.25): the CFCMM 30/22/12/4/2/0/8.25 values. AOX is the 251530/107/1 stoichiometry added as a variant (gene_8346 supports it; it was not propagated).
- **Caecom1 Complex I (the test of the fix on a gut fungus):** 393/1 propagates no CI under any rule. The NuoF/E-like probes gene_15205 and gene_7306 are BBHs of Mortierella elongata NDUFV1 (143231_gene, 650 bits) and NDUFV2 (139404_gene, 288 bits); those proteins sit only in the 258/2 artifact alternatives, so they give CI in `t258_platform` (28 genes) and are removed by rule b. 281/1 and rule b keep CI through two non-CI bridge genes only: gene_2011 (UBA3/NEDD8 E1, BBH CFX000422) and gene_1346 (no KO; BBH ATEG_06630, 26% query coverage), the same bridges Janaka removed in 361/1 (v2). No Piromyces or Laccaria protein is in any CI GPR (393/1, 281/1); the CG has 0 Laccaria CFX features (469 native Laccaria proteins) and 42 Piromyces CFX.
- **Phchr4_2 Complex I partners (393/1):** N. crassa NCU00418/NCU03156/NCU03093, A. terreus ATEG_04040/ATEG_00428, A. oryzae AO090001000300, A. nidulans AN7497.2, C. neoformans CNAG_02266/CNAG_05631, U. maydis UMAG_11896; all 9 genes carry a CI KO. NDUFV1/V2 (gene_8762, gene_2403) propagate only on 281/1 (their partners were purged in v3).
- **Template contamination beyond CI (defect A, outcome):** 77% (Phchr4_2) and 90% (Caecom1) of gene-reaction pairs in the primary builds rest only on CFX partners, and many are unrelated proteins (spliceosome, ribosomal, V-ATPase subunits in F1Fo; U5 snRNP, HSP20 in CIII). `etc_gpr_map_*.tsv` therefore has `gpr` (faithful emulation) and `gpr_ko_supported` (same GPR restricted to genes whose own KOfam KO is a subunit of that complex; QC only). Both columns keep the platform alternative structure, so single-subunit alternatives survive in either (e.g. F1Fo `... or gene_8653`): neither is a curated complete-complex GPR. Phchr4_2 KO-supported / emulated genes: CI 9/9, CIII 6/24, CIV 3/4, F1Fo 8/88, SDH 2/19, NDI/NDE 1/10 (gene_7573), ANT 1/2. Caecom1 CIII 0/17, so its emulated CIII is spurious.
- **BLAST environment check:** the replicate BLAST (`rep_targets/`, `env -i`, different DB path) differs from the main run in 1 HSP line for Phchr4_2 (1 only in main, 0 only in replicate) and 26 for Caecom1 (16 / 10; sorted-line `comm`); the BBH maps are identical (4236 and 3264 pairs).
- **gene_map smoke test** (`scripts/check_genemap.py`, local, cached fixtures): `{r["reaction"]: r["gpr"] for r in csv.DictReader(open(path), delimiter="\t") if r["gpr"]}` grafts 8 ETC reactions with `gpr_status=trackB` into 255060/31/1 (`gpr_ko_supported` column likewise); rxn09121_c0 is geneless. `graft_cfcmm_etc(add_aox=True)` ignores gene_map for AOX, so set its GPR after grafting.
- Janaka's `canonical_ci_ko` contains K03885 (NDH-2); it is excluded from the CI KO set used for QC here.
- Provenance notes: the Caecom1 BLAST ran 07:55–08:03 UTC; its manifest says 08:03:34–35 because a chained rerun of `run_targets.sh Caecom1` skipped the `.done` chunks and only re-concatenated them. A concurrent job on the same account (`xargs -P 32` blastp vs `db/piromyces`, not part of this work) was running, so the later steps used 32 workers; a first, premature replicate launch was stopped and its `rep_targets/work` deleted before the clean replicate.

### Verification of core_models_pc_cc and comparison with the KBase platform V5 build (2026-11-13)

Scripts: `scripts/verify/{fetch_platform_v5.py, platform_v5_replay.py, platform_v5_bbh.py, platform_v5_ci_table.py, genemap_kbase_check.py, run_verify_core.sh}`. Outputs: `results/verify/{platform_v5_vs_v3_complexI_Phchr4_2.tsv, platform_v5_bbh_compare.json, core_verify.log}`. Poplar: `verify/platform_v5/`, `verify/core_models_rerun/`, `verify/hashrun{1,2}/`.

- **The emulator reproduces a real platform build of our genome exactly.** The KBase build `Phchr4_2_CFCMMv5_core` (276551/18/1, read-only fetch) was made by `build_fungal_model` (Custom = CoreFungalModelTemplate_V5 276551/2/1, a copy of 251530/2/2; translate_only), against FungalTemplateGenome 276551/3/1 (a copy of 251530/17/2; 44,697 proteins), with ProteomeComparison 276551/12/2 (max_evalue 1e-10, sub_bbh_percent 90, as assumed).
  - BLAST+ 2.2.29 + `bbh_map` on the same two proteomes (KBase 276551/7/1 translations, 11,939 proteins): 3,738 BBH pairs, **3,738 identical to the platform's percent==100 pairs**, 0 only on either side (2 CG ids list the same targets in a different order).
  - `translate_platform` on the platform's own BBH map and the V5 template: 202 reactions, 377 genes, every per-reaction gene set and the non-empty GPR structure identical to 276551/13/2 and 276551/18/1.
- **Rerun.** `propagate.py build` (both organisms, 9 builds each) and `core_models_pc_cc.py` were rerun in an isolated root from copies of the BLAST hits. All model JSONs, `bbh_pairs.tsv`, `near_ties.json` and per-build tables are byte-identical. Summaries differ only in timestamps and root paths. An independent re-implementation of the BBH and the platform rule (not `propagate.py`) gives the same 4,236 / 3,264 pairs and the same 393/281/258 Complex I gene sets.
- **Bug fixed (determinism).** `ci_detail_<Org>.json` `cg_desc` picked the longest description from a set, so two equally long strings ("Mitochondrial ribosomal protein L43" / "large subunit ribosomal protein L43", ATEG_06159) came out in hash-seed order. Ties are now broken by text; two runs with different `PYTHONHASHSEED` are byte-identical. Only `ci_detail_Phchr4_2.json` changed (3 lines).
- **gene_N mapping.** Re-derived independently from the GFFs (gene and mRNA `proteinId` agree for all 12,256 / 15,009 genes): identical to the staged FASTA. KBase's own translations (276551/7/1, 276551/10/1) match our gene_N sequence for 11,935/11,939 and 14,126/14,132 genes; no differing translation matches another gene (no id shift). Caveat: 317 Phchr4_2 and 877 Caecom1 genes have no KBase translation, 9 and 34 of them are in the primary builds (one F1Fo gene_689, one CIII gene_2356); no reaction depends only on them.
- **Caecom1 Complex I.** No Caecom1 gene reaches percent 100 against any of the 130 CI features of 393/1 (best 81%, gene_12921 vs UMAG_10695).
- **Phchr4_2 Complex I, platform V5 (25 genes) vs v3 (9 genes)** (`results/verify/platform_v5_vs_v3_complexI_Phchr4_2.tsv`). The builds differ in template, comparison genome and target proteome. All 9 v3 genes are among the 25. Of the 16 extra genes:
  - **13 are genuine Complex I subunits that v3 loses** (CI KO and/or CI Pfam). Mechanisms:
    - (a) v3 purge gate 3 ("shared family"): NDUFV1 gene_8762, NDUFV2 gene_2403. 393/1 has no NDUFV1.
    - (b) v3 purge gate 1 (no canonical CI KO): NDUFA12 gene_1065, NUO-21 gene_3719.
    - (c) The only reciprocal-best partner sat in the 258/2 / V5 artifact complexes (complex_2164/2165, removed in 281/1): NDUFS8 gene_511 (Tuber GSTUM_00003783001), NDUFA9 gene_7693 and NDUFS1 gene_11300 (Laccaria 646371_gene, 569171_gene).
    - (d) CG 257/2 CFX features, which are in no CI GPR, take the BBH: NDUFA13 gene_513, NDUFA1 gene_922, NDUFS6 gene_5556, NDUFA11 gene_5618, NDUFB11 gene_5703, NDUFS5 gene_8901.
  - **1 is non-CI:** gene_11230 (MRPL43 / L51 domain), the bridge type Janaka purged.
  - **2 are supported only by the partner's name** (no KO and no Pfam): gene_4707 and gene_11938 (A. terreus "21.3 kDa" / "9.5 kDa" subunits).
  - In V5, 9 of the 25 genes (including the v3-retained NDUFS2/3/7 and NDUFS4) entered only through artifact alternatives, because the basidiomycete CI proteins were listed only there. Artifact-only entry therefore does not mean the protein is non-CI.
- **gene_511 (NDUFS8/TYKY, K03941 + K00338, Pfam Fer4 x2).** Its BBH partner is the Tuber NDUFS8 GSTUM_00003783001 (295 bits) in V5 and in CG 257/2 alike. In 258/2 that protein is only in artifact complexes 2164/2165, and it is absent from 281/1 and 393/1. 393/1 does keep an NDUFS8 (ATEG_02961), but gene_511 scores 281 bits against it, 95% of its best, so it is not a BBH (100 needed).
- **Net for Phchr4_2 v3:** CI is still present (single-subunit sufficiency), but the 393/1 + CG 257/2 path cannot propagate the N-module (NDUFV1, NDUFV2, NDUFS1) or NDUFS8 for this basidiomycete. 24 Phchr4_2 genes carry a CI KO (not 28); 9 propagate.
- **Piromyces evidence in Caecom1 is mostly membership in Janaka's 393/1 GPRs, not reaction-specific support.** 114 primary-build gene–partner pairs have a Piromyces partner, 41 of them CFX. For example, native Piromyces V-type ATPase subunits (580129_gene, 412988_gene, 582055_gene) sit in the mitochondrial F1Fo GPR rxn08173_m0; only the F-type α/β genes gene_1083 and gene_414 carry a matching KO. rxn00062_c0 alone has 672 Piromyces-partner rows (counted before de-duplication). This reflects the 393/1 GPR contents; the emulator propagates it faithfully. Use `gpr_ko_supported` for gene-level work.
- ATP matrix: every row has flag ok and C balance 0. The AOX stoichiometry equals `biot_model_tools.graft_cfcmm_etc`.

## hydrogenosome/ (C. churrovis hydrogenosome gene evidence, Piromyces-anchored)

Read-only on Janaka's `fungi_recon.sqlite` (`mode=ro&immutable=1`) and the 46 proteomes (`proteomes/`, `proteomes_extra/`; the `orthofinder_input/` symlinks point into /home/janakae and are resolved by basename). Code: `hydrogenosome/{roles.py,query_db.py,prep_seqs.py,run_search.sh,wait_and_search.sh,control_check.sh,build_evidence.py}`; `hydrogenosome/local_inputs/` holds copies of the hydrogenosome_cc GPR snapshot (`Caecom1_cc_final_bio1_nosterol.json`, md5 18bf7bff4a8ca92ca4db4b01205144b4), gene_evidence, energy markers and a compact KBase DomainAnnotation table.

```bash
# on poplar, from /scratch/afreiburger/biot_poplar (after rsync of trackB_v2/ to code/)
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
$PY code/hydrogenosome/query_db.py --out results/trackB_v2/hydrogenosome
$PY code/hydrogenosome/prep_seqs.py --work work/trackB_v2/hydrogenosome --caecom1 inputs/targets/Caecom1.gene_N.faa \
    --role_genes results/trackB_v2/hydrogenosome/db_role_genes.tsv
cp code/hydrogenosome/extra_caecom1_ids.txt work/trackB_v2/hydrogenosome/
T=32 code/hydrogenosome/wait_and_search.sh     # waits until <= 32 other blastp/diamond run; ~30 min under load
code/hydrogenosome/control_check.sh
$PY code/hydrogenosome/build_evidence.py --db_dir results/trackB_v2/hydrogenosome --work work/trackB_v2/hydrogenosome \
    --local code/hydrogenosome/local_inputs --out results/trackB_v2/hydrogenosome
```

Outputs: `results/hydrogenosome_gpr_evidence_Caecom1.tsv` (main table, copy of `results/hydrogenosome/` version), `results/hydrogenosome/{hydrogenosome_gpr_evidence_Caecom1_summary.tsv, hydrogenosome_pk_pepck_Caecom1.tsv, hydrogenosome_piromyces_anchors.tsv, db_*.tsv, build_evidence_meta.json}`. Search outputs (BLAST+ 2.2.29 Caecom1<->Piromyces both directions; DIAMOND 2.2.8 --ultra-sensitive for the 46 genomes) stay on poplar in `work/trackB_v2/hydrogenosome/out/` with `SHA256SUMS`.

Verification pass (2026-11-13), with fixes to `build_evidence.py`:
- **Family anchors must share a HOG with a source gene.** Before, a Piromyces `family_reaction_assoc` member counted as an anchor whenever recon_confidence was high or medium, even when the gene sat in a different HOG from every source-model gene (`same_hog_as_source=0`). That is family membership alone, which is not a reaction-specific association. It affected 588496_gene (OG0000036, a family that spans 5 HOGs) and 333067_gene (OG0003168). Both are now left out and listed in the summary column `piromyces_family_assoc_other_hog_not_used`.
  - gene_2281 moves from piromyces_RBH to 46genome_RBH_only (RBH in 5 genomes).
  - gene_22874 moves from piromyces_RBH to 46genome_best_hit_only, flagged weak.
- **New column `weak_support`** in the main table, with a `n_weak_support` count in the summary. It is 1 when the gene is not an RBH with any anchor and its own best hit among the 46 genomes is not an anchor of this role. Flagged rows:
  - D-LDH: gene_6051, gene_6987, gene_7143
  - FRD: gene_10964 (its FRD call still rests on the KBase domain evidence)
  - [FeFe]-hydrogenase: gene_7959, a NAR1 homolog, in both reactions
  - ADH: gene_22874
- **New caveat on the HYD_BIFURC rows:** their anchors are Complex I NuoE/NuoF orthologs.
- **Reproduction:** query_db and prep_seqs outputs are byte-identical on a fresh rerun. The searches were rerun into `work/trackB_v2/hv_verify/`. tblastn of all 64 KO-confirmed PK references against the Caecom1 assembly scaffolds (`work/trackB_v2/hv_verify/tbn/`) found 0 hits at e <= 1e-5. The ENO, TPI and PGK controls do hit (e = 8e-168, 3e-75 and 3e-146).
- **Determinism:**
  - The DIAMOND 2.2.8 outputs and query_db/prep_seqs outputs are byte-identical on rerun.
  - BLAST+ 2.2.29 is *not* deterministic run to run on identical inputs: the same chunk run twice gave 4597 lines one time and 4596 the next. At e <= 1e-10, the best bitscore differs between the original run and the rerun for 15 Caecom1->Pf pairs and 26 Pf->Caecom1 pairs.
  - Every derived hydrogenosome table is still byte-identical between the two search runs, and the RBH count stays at 4,051. The only change is in `build_evidence_meta.json`, where the pair counts differ by 1.
  - With a kb_fungalmodeling-style 90%-of-best co-best rule, there are 5,419 RBH pairs instead of 4,051.
- **Final counts:** 151 rows, the same as before the fixes.
  - 106 confirmed, of which 4 are weak.
  - 42 new_candidate, of which 3 are weak.
  - 3 current_gpr_unsupported.
  - As unique genes: 64 confirmed, 30 new_candidate, 3 unsupported.

Second verification pass (2026-11-13 08:00–08:35):
- **Rerun:** the full pipeline was rerun from scratch into `work/verify_hydro/`. Every derived table was byte-identical to the published run: db_*, the main TSV, the summary, pk_pepck and the anchors table. All 5 DIAMOND outputs were byte-identical too.
  - BLAST+ 2.2.29 raw HSP lists differ again, in 484,111 vs 484,108 lines and 450,165 vs 450,171 lines. Two concurrent runs of chunk cc_0002 agreed with each other but differed from both full runs. The differences are only secondary HSPs of repeat or multidomain proteins near the cutoff.
  - Rebuilding from the published searches at e-value 1e-5, 1e-10 and 1e-20, and with an anchor-coverage rule of 0.7, flips only weak rows, plus the support class of gene_1779, gene_1740 and gene_27389. The run is in `work/verify_hydro/sens_*`.
- **Gene IDs:** caecom1.faa equals the JGI Caecom1 proteins renamed through the GFF `ID=gene_N;proteinId=` attributes: 15,009 of 15,009 sequences match. The 80 protein_id/gene_id pairs in energy_markers also match. All 65 GPR genes, 53 marker genes, 70 gene_evidence genes and 13 PK/PEPCK genes are among the 498 forward-search candidates.
- **Fix (`build_evidence.py`): `agreement` now gets the suffix `_weak` when `weak_support=1`.**
  - Before, 4 weak in-GPR rows were counted as plain `confirmed`: D-LDH gene_6051, gene_6987 and gene_7143, and FRD gene_10964.
  - The summary now has `current_confirmed` (strong) and `current_confirmed_weak`.
  - The weak caveat now reads "best 46-genome hit is not an anchor of this role". It used to read "another function", which is wrong for gene_10964: its best hit, Linderina gene_3474 (488 aa, aligned over residues 6–486 at 43%), is an FRD flavoprotein that eggNOG mislabels as CPSF100 (K14402). The next 7 hits are all eggNOG "fumarate reductase".
  - rxn00159_m0 now has a reaction note: its anchors are NADP-ME (K00029), so homology does not resolve the cofactor.
  - The summary splits `new_candidates` into strong and `new_candidates_weak`. The weak ones are gene_7959 (both hydrogenase reactions) and gene_22874 (rxn00543).
  - **Completeness control coverage fix.** The control used target coverage (`scov`) where the header promises reference coverage. It now uses `qcov`, because the reference is the query. The only cell that changes is NDK in Piromyces: 34% -> 24% identity. The ENO and TPI absences are unchanged: they have no raw hit even at 1e-5.
  - **New counts:** 102 confirmed, 4 confirmed_weak, 39 new_candidate, 3 new_candidate_weak, 3 current_gpr_unsupported. As unique genes: 60, 4, 28, 2 and 3.
- **Complex I in Caecom1:** core CI subunits (NDUFS1/S2/S3/S7/S8/V1/V2 and accessory subunits; 57 kofam-confident references from Yarrowia, Neurospora, Spizellomyces and Gonapodya) were searched against Caecom1 with DIAMOND (`work/verify_hydro/ci/`).
  - Only NDUFV1 (gene_15205), NDUFV2 (gene_7306) and the NuoG-like domain of hydrogenase gene_12921 were hit.
  - There were no hits to the CI core (S2/S3/S7/S8) or to any membrane or accessory subunit.
  - The model's CI-like reactions are all (0,0), and with all uptakes closed, ATP and biomass are 0.
  - This argues for the hydrogenosomal NADH module rather than a CI remnant.
- **Complex I check:** gene_7306 and gene_15205 also sit in 5 Complex-I-shaped custom reactions in the final model, and all 5 are bounded (0,0). The Piromyces hydrogenase anchor 585840_gene is itself labelled K00336 (NuoG) by eggNOG.
