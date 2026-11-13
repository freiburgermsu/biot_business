# Step-2 genome QC (narrative 276551)

`../qc_genome.py <ws_ref> <gff> <jgi_proteins.faa.gz> [old_ref]` compares a KBase Genome with the JGI gene catalog.

| genome | ref | genetic code | domain | features = GFF genes | gene_N ids | KBase translation identical to JGI | no KBase translation |
|---|---|---|---|---|---|---|---|
| P. chrysosporium Phchr4_2 | 276551/7/1 | 1 | Eukaryota | 12,256 / 12,256 | all | 11,935 (+4 first residue only) | 317 |
| C. churrovis Caecom1 | 276551/10/1 | 1 | Eukaryota | 15,009 / 15,009 | all | 14,126 (+6 first residue only) | 877 |

Imported 2026-11-13 with `kb_uploadmethods/import_gff_fasta_as_genome_from_staging` (release 5b93464), `taxon_id` 5306 / 2019372, `genetic_code` 1, source JGI.
The old 255060 genomes had genetic code 11 and domain Unknown; translations of all other genes are identical.

**Open issue:** setting genetic code 1 did not recover the untranslated genes (Phchr4_2 had 305 in the old genome, now 317).
These genes are invisible to KBase apps that work on protein translations (proteome comparison, HMMER).
- No JGI-annotated CAZyme is affected (0 of 356).
- 73 of the untranslated Phchr4_2 genes are DE on GFCA vs blank.
- The poplar Track B v2 BBH uses the JGI protein FASTA, so it covers every gene.
