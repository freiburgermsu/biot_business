# Diagnostic run ON POPLAR from /scratch/afreiburger/biot_poplar/integration/pc (reads models/ and code_frozen/); output in results/diagnostics/
import sys
sys.path.insert(0, "/scratch/afreiburger/biot_poplar/integration/pc/code_frozen/atp_harness")
sys.path.insert(0, "/scratch/afreiburger/biot_poplar/integration/pc/code_frozen/extracellular_gapfill_pc/scripts")
import biot_model_tools as bt, cobra
from modelseedpy.core.mstemplate import MSTemplateBuilder
import json
cobra.Configuration().processes = 1
m = bt.make_deterministic(cobra.io.load_json_model("/scratch/afreiburger/biot_poplar/integration/pc/models/pc_full_s7.json"))
d = json.load(open("/scratch/afreiburger/biot_poplar/integration/pc/code_frozen/atp_harness/cache/12998_5_7.json"))["data"]
tpl = MSTemplateBuilder.from_dict(d).build()
r = tpl.reactions.get_by_id("rxf10424_m").to_reaction(m, "0"); m.add_reactions([r]); r = m.reactions.rxf10424_m0
print(r.build_reaction_string(True), r.bounds)
for b in [(-1000,1000),(0,1000)]:
    r.bounds = b
    y = bt.atp_yield(m, None, True, pfba=False)
    print(b, "noC", y["yield_"], "glc", bt.atp_yield(m, "cpd00027", True, pfba=False)["yield_"])
r.bounds = (0, 1000)
vmax, fl = bt._minimal_atp_route(m, ("nc", None, True))
print("route vmax", vmax)
if fl is not None:
    for k, v in fl.items():
        if abs(v) > 1e-7 and not m.reactions.get_by_id(k).boundary:
            x = m.reactions.get_by_id(k); print(round(v,3), k, x.bounds, x.build_reaction_string(True)[:110], x.gene_reaction_rule[:25])
