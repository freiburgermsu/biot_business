# KBase media TSV format: what the importer actually reads

Sources were fetched read-only with git (blob-filtered) into `src/`. Excerpts are in `src/fba_tools_b083384_files/` and `src/kb_uploadmethods_files/`.
- **fba_tools**: release 2.2.1 = commit `b083384ac00d4f9d7cb796a664ee3ffd017cf248` (2024-04-17). The catalog hash comes from `research/code_repos/kbase_api/catalog_fba_tools.json`. GitHub `master` is a stale 2018 commit (`68247fe`), so the release commit was fetched explicitly.
- **kb_uploadmethods**: release 1.0.57 = commit `5b9346463df88a422ff5d4f4cba421679f63c73f`. `ImportMediaUtil.py` is identical at HEAD `654e7ede` (`git diff` gives 0 lines).

## Call chain
1. The narrative app `import_tsv_excel_as_media_from_staging` calls `kb_uploadmethods.import_tsv_or_excel_as_media_from_staging` (`spec.json` line 40).
2. `ImportMediaUtil.import_media_from_staging` calls `fba_tools.tsv_file_to_media(params)` first. If that raises an error, it tries `excel_file_to_media`. If both fail, the error is `"... is not a valid EXCEL nor TSV file"` (`ImportMediaUtil.py` lines 62-68).
3. `fba_toolsImpl.pm::tsv_file_to_media` (lines 4554-4571) calls `util_parse_input_table(file, [["compounds",1], ["concentration",0,"0.001"], ["minflux",0,"-100"], ["maxflux",0,"100"]])` (lines 4557-4562). It then calls `Bio::KBase::ObjectAPI::functions::func_import_media`.

## Parser rules (`util_parse_input_table`, `fba_toolsImpl.pm` lines 160-245)
- **Header:** line 1 is always the header. Its `\r`, `\n` and underscores are removed (`tr/\r\n_//d`, line 174) and it is lowercased (line 185). This has three consequences:
  - Column names are case-insensitive, and `max_flux` and `maxFlux` both work.
  - **The column must be named `concentration`.** `concentrations` (used in kb_uploadmethods' own `test/data/media_example.txt`) or `concentration_mM` do not match, and the default 0.001 is used silently.
  - **No comment lines are allowed.** A `#` line would be taken as the header.
- **Delimiter:** tab if the header contains a tab, otherwise comma (lines 176-180). Fields are split with a plain `split`, so quoting is not supported. Use TSV and keep tabs out of values.
- **Columns:**
  - Required: `compounds`. If it is missing, the job calls `exit()` (line 218).
  - Optional, with defaults when the column is absent: `concentration` = 0.001, `minflux` = -100, `maxflux` = 100.
  - Column order is free. Extra columns (for example `name` and `formula`, as in fba_tools `test/data/test_media.tsv`) are ignored.
- **Empty cells:** a cell that is empty in the *middle* of a row is defined but empty. It replaces the default, and `0+""` evaluates to **0** (lines 231 and 5483). Trailing empty cells are dropped by Perl `split`, so those fall back to the defaults. **Every cell is filled in our files.**

## Media object (`func_import_media`, `functions.pm` lines 5418-5495)
- Each row becomes `{id, name, concentration, maxFlux, minFlux, compound_ref}`. Values are converted with Perl `0+`, so scientific notation such as `1e-05` is accepted.
- `searchForCompound(id)` (line 5491) resolves the compound against the KBase default Biochemistry. If it is found, `compound_ref = <biochem>/compounds/id/cpdXXXXX`. **If it is not found, the default `compound_ref .../cpd00000` is kept and no error is raised** (line 5471).
- We therefore use ModelSEED `cpd` IDs only. All 58 IDs were confirmed in KBase Biochemistry 489/6/15 (the current default, 33,992 compounds) and 489/6/5 (16,285 compounds), using `scripts/fetch_kbase_biochem_ids.py` and the `check_media.py` summary key `kbase_biochemistry`.
- **Fields stored, confirmed on the public objects:** 251530/93/2 (`GlucoseMMAerobic`, KBaseBiochem.Media-4.2) and 251530/94/7 store only `compound_ref` (`489/6/5/compounds/id/cpdXXXXX`), `concentration`, `minFlux` and `maxFlux` per compound. Other fields in those objects: `id`, `name`, `source_id`, `type`, `isDefined`, `isMinimal`. The `MediaCompound.pm` attribute map is `compound_ref, id, name, concentration, maxFlux, minFlux, smiles, inchikey`.

## Sign convention and treatment of unlisted compounds
- **`maxFlux` is the maximum UPTAKE (positive). `minFlux` is minus the maximum excretion.**
  - Evidence: 93/2 glucose has minFlux -0.1 and maxFlux 1 (uptake 1).
  - cobrakbase `core/kbasebiochem/media.py` lines 24-25, cobrakbase `__init__.py` lines 258-259 and modelseedpy `MSMedia.from_kbase_object` all set `EX lb = -maxFlux` and `ub = -minFlux`.
  - Verified in `scripts/test_media_utils.py`: 93/2 glucose becomes EX bounds (-1, 0.1).
  - The fba_tools `FBA.pm` drain-variable code (`research/code_repos/fba_tools_FBA_b083384.pm`, lines ~3111-3115) sets the e-compartment drain `upper = media maxFlux` and `lower = minFlux`.
- **Compounds not in the medium:** `util_build_fba` (`functions.pm` lines 112 and 183-184) sets `defaultMaxDrainFlux = default_max_uptake = 0` (no uptake) and `defaultMinDrainFlux = -1000` (excretion allowed).
  - So the FSP237 rule "close all exchanges, then open X" is the same as **listing only X** in a KBase medium.
  - The local equivalent is `media_utils.apply_media` (lb 0, ub 1000 for every unlisted EX_).
- **Compounds without an e0 species:** KBase only makes drain variables for compounds in the model's extracellular compartment. A medium compound that has no e0 species in the model is **silently ignored**. See `out/checks/exchange_check.tsv`.

## Template (what our files look like)
```
compounds	name	formula	concentration	minFlux	maxFlux
cpd00027	D-Glucose	C6H12O6	2.553	-100	0.945275
```
`scripts/check_media.py` re-parses every TSV with a Python emulation of the Perl rules above and compares it with the JSON: 168/168 rows match, with no defaults used.
