"""v2 diagnostic: amino-acid KEGG-module step table (aa_pass.step_table) and de novo capacity for one or more models.
usage: BIOT_MSDB_DIR=<pinned>/Biochemistry python -I aa_step_audit.py OUTDIR TAG=model.json|draft:<fbamodel.json> ...
Models given as draft:<path> are loaded as KBase FBAModel data dicts (bt.load_fbamodel_file), others as cobra JSON."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
PC = os.path.dirname(os.path.dirname(HERE))
PIPE = os.path.dirname(os.path.dirname(PC))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts")); sys.path.insert(0, PC)
import cobra  # noqa
from common import bt, msdb_reactions, msdb_compounds, apply_media_json, load_media_json, write_tsv  # noqa
import atp_safe_gapfill as asg  # noqa
import aa_pass as aa  # noqa
out = sys.argv[1]; os.makedirs(out, exist_ok=True)
tpl, td = asg.load_fungi_template()
tpl_ids = [r["id"] for r in td["reactions"]]
md = load_media_json("MaltExtract_aerobic")
for arg in sys.argv[2:]:
    tag, p = arg.split("=", 1)
    if p.startswith("draft:"):
        m = bt.load_fbamodel_file(p[6:], "draft/0/0", sort=True)
    else:
        m = cobra.io.load_json_model(p)
    bt.make_deterministic(m)
    rows = aa.step_table(m, msdb_reactions(), msdb_compounds(), tpl_ids)
    write_tsv(rows, os.path.join(out, f"aa_steps_{tag}.tsv"))
    dn = aa.denovo(m, md, apply_media_json)
    write_tsv(dn, os.path.join(out, f"aa_denovo_{tag}.tsv"))
    print(tag, {r["group"]: r["max_denovo"] for r in dn})
    import collections
    print(tag, collections.Counter((r["group"], r["status"]) for r in rows))
