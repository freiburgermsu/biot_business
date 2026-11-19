# Diagnostic run ON POPLAR from /scratch/afreiburger/biot_poplar/integration/pc (reads models/ and code_frozen/); output in results/diagnostics/
import sys, os
sys.path.insert(0, "/scratch/afreiburger/biot_poplar/integration/pc/code_frozen/atp_harness")
import biot_model_tools as bt, cobra
cobra.Configuration().processes = 1
M = "/scratch/afreiburger/biot_poplar/integration/pc/models"
aox = bt.load_kbase_model("251530/107/1").reactions.get_by_id(bt.AOX_ID)
for st in sys.argv[1:]:
    m = bt.make_deterministic(cobra.io.load_json_model(f"{M}/pc_full_{st}.json"))
    added = set(m.notes.get("pc_chain", {}).get("v1_added", []))
    r = bt.atp_yield(m, "cpd00027", True, kos=("frxn13726_m0", "frxn35348_m0"), pfba=True, top=80)
    f = r["_fluxes"]
    print(st, "noCI+AOX+CIIIko", r["yield_"])
    for k, v in f.items():
        rx = m.reactions.get_by_id(k)
        if abs(v) > 1e-6 and not rx.boundary and (k in added or len({x.compartment for x in rx.metabolites}) > 1
                                                or any(x.id.startswith(("cpd00004_","cpd00005_","cpd15291_","cpd00110_")) for x in rx.metabolites)):
            print("  ", round(v, 3), "V1" if k in added else "  ", k, rx.build_reaction_string(True)[:120], "|", rx.gene_reaction_rule[:30])
