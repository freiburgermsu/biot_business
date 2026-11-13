"""Read-only exploration of Janaka's fungi_recon.sqlite (schema, indexes, genome ids)."""
import sqlite3, sys
DB = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/derived/fungi_recon.sqlite"
con = sqlite3.connect(f"file:{DB}?mode=ro&immutable=1", uri=True)
q = lambda s, *a: con.execute(s, a).fetchall()
print(q("select sql from sqlite_master where name='family_reaction_assoc'")[0][0])
for n, t, s in q("select name, tbl_name, sql from sqlite_master where type='index'"):
    if t in ("family_reaction_assoc","protein_family_members","independent_annotations","reaction_reconciliation_confidence","family_reaction_support"):
        print("IDX", t, n, s)
print(q("select source, count(*), count(distinct genome_id) from independent_annotations group by source"))
print(q("select genome_id, count(*) from independent_annotations where source='kofam' group by genome_id"))
print(q("select genome_id, organism, count(*) from protein_family_members group by genome_id, organism"))
print(q("select * from independent_annotations limit 3"))
print(q("select * from protein_family_members limit 3"))
print(q("select * from family_reaction_assoc limit 3"))
print(q("select * from reaction_reconciliation_confidence limit 3"))
print(q("select mapping_tier, count(*) from family_reaction_assoc group by mapping_tier"))
