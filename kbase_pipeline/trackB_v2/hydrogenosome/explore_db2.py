"""Read-only exploration, part 2: source models, Piromyces gene ids, proteome headers."""
import sqlite3, glob, os
R = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon"
DB = R + "/data/derived/fungi_recon.sqlite"
con = sqlite3.connect(f"file:{DB}?mode=ro&immutable=1", uri=True)
q = lambda s, *a: con.execute(s, a).fetchall()
print(q("select source_model, source_organism, count(*) from family_reaction_assoc group by source_model, source_organism"))
print(q("select model_id, organism, ws_ref, source_type from source_models"))
print(q("select gene_id, protein_id, annotation from protein_family_members where genome_id='Piromyces_finnis' limit 5"))
print(q("select gene_id, ko, ec, description, pfam from independent_annotations where genome_id='Piromyces_finnis' and source='kofam' limit 5"))
print(q("select count(distinct gene_id) from independent_annotations where genome_id='Piromyces_finnis'"))
fs = sorted(glob.glob(R + "/data/external/protein_family_genomes/proteomes/*.faa"))
print(len(fs)); print([os.path.basename(f) for f in fs])
for f in fs:
    if "Piromyces" in f:
        with open(f) as h:
            print([next(h) for _ in range(4)])
print(open(R + "/data/external/protein_family_genomes/genome_family_inventory.tsv").read()[:1500])
