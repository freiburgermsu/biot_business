"""For every gene-less reaction in a route table (G_geneless_steps), list same-base-id copies in other compartments and
their GPRs, and the reaction's 'gapfilled'/'added_by' notes (round-3 verifier)."""
import csv, sys, cobra
m = cobra.io.load_json_model(sys.argv[1])
rows = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
seen = set()
for r in rows:
    rid = r["reaction"]
    if rid in seen:
        continue
    seen.add(rid)
    rx = m.reactions.get_by_id(rid)
    b = rid.rsplit("_", 1)[0]
    copies = [(x.id, x.gene_reaction_rule[:40], x.bounds) for x in m.reactions if x.id.rsplit("_", 1)[0] == b and x.id != rid]
    note = {k: str(v)[:50] for k, v in rx.notes.items() if k in ("gapfilled", "added_by", "gf_kind")}
    print(f"{rid}\tEC={r['db_ec']}\tkofam={r['kofam_genes_for_ec'][:40]}\tnotes={note}\tcopies={copies}")
