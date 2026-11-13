#!/usr/bin/env bash
# Re-run the cazyme_gating pipeline end to end. Network use: KBase Workspace (read-only, step 0a),
# InterPro Pfam HMM download (step 0b), Phobius SBC API (step 3). All three steps cache their downloads,
# so a rerun with caches present makes no network calls (pass --offline to step 3 to enforce it).
# The caches live in cache/ and downloads_untrusted/ (both gitignored): --offline needs downloads_untrusted/phobius/.
set -euo pipefail
PY=~/Documents/py_venv/bin/python
cd "$(dirname "$0")"
$PY    scripts/fetch_domain_annotations.py        # 0a: KBase DomainAnnotation 255060/27/1, 255060/29/1 -> cache/
$PY -c "import json,cobrakbase;k=cobrakbase.KBaseAPI();import pathlib;p=pathlib.Path('cache/dms_2959_59_2.json');(p.exists() or json.dump(k.ws_client.get_objects2({'objects':[{'ref':'2959/59/2'}]})['data'][0]['data'],open(p,'w')))" >/dev/null
$PY -I scripts/s00_pfam_local_scan.py             # 0b: local pyhmmer Pfam GA scan of full proteomes
$PY    scripts/s01_gene_families.py               # 1 : gene_families_<org>.tsv
$PY    scripts/s02_reaction_group_candidates.py   # 2 : group candidates + candidate FASTA
$PY -I scripts/s03_secretion_phobius.py "$@"      # 3 : secretion_<org>.tsv (Phobius)
$PY    scripts/s04_merge_groups_secretion.py      # 4 : reaction_group_genes_<org>.tsv
$PY    scripts/s05_energy_markers.py | tee intermediate/s05_stdout.txt   # 5 : energy_markers_<org>.tsv (stdout kept, tracked)
$PY    scripts/s06_mechanism_gprs.py              # 6 : reaction_mechanism_gprs_<org>.tsv + reaction_mechanism_genes_<org>.tsv
$PY    scripts/check_domain_annotation_coords.py | tee intermediate/domain_annotation_coord_check.txt  # QC: coords vs GFF (tracked)
