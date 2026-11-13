"""Leave-self-out sensitivity (NOT app behaviour): remove from the CG proteome every protein whose
sequence is identical to a target protein (or shares its id), then rerun the emulator's BLAST
(2.2.29, same command), BBH and platform-rule translation on 281/1 and 393/1 + FBA.
Tells how the CI verdict behaves when the target is not a CG member (the Phanerochaete/Caecomyces case)."""
import argparse, json, os, sys
B = "/scratch/afreiburger/biot_poplar"
sys.path.insert(0, B + "/code")
import propagate as P
ap = argparse.ArgumentParser(); ap.add_argument("org"); a = ap.parse_args()
o = a.org
faa = f"{B}/inputs/benchmark/{o}.faa"
if not os.path.exists(faa): faa = f"{B}/inputs/extended/{o}.faa"
base = f"{B}/verify/loo/{o}"; os.makedirs(base, exist_ok=True)
q = P.read_fasta(faa); cg = P.read_fasta(P.CG_FAA)
qs = {s.rstrip("*") for s in q.values()}
drop = {k for k, s in cg.items() if s.rstrip("*") in qs or k in q}
loo = f"{base}/CG_LOO_{o}.faa"
with open(loo, "w") as fh:
    for k, s in cg.items():
        if k not in drop: fh.write(f">{k}\n{s}\n")
P.CG_FAA = loo; P.WORK = f"{base}/work"; P.RESULTS = f"{base}/results"
label = f"{o}_LOO"
P.run_blast(argparse.Namespace(label=label, engine="blast229", query=faa, threads=64, chunk=100))
P.build(argparse.Namespace(label=label, engine="blast229", templates="281,393", rules="platform"))
s = json.load(open(f"{P.RESULTS}/{label}/{label}_summary.json"))
out = {"org": o, "n_cg_removed": len(drop), "n_cg_left": len(cg) - len(drop), "bbh": s["bbh"], "builds": {}}
for k, b in s["builds"].items():
    out["builds"][k] = {"n_reactions": b["n_reactions"], "n_genes": b["n_genes"], "ci_present": b["ci_present"],
                        "ci_genes": b["ci_genes"], "bio1": {c: b["fba"][c]["bio1"] for c in ("aerobic", "anaerobic", "nocarbon")},
                        "ci_flux": b["fba"]["aerobic"]["ci_flux"]}
json.dump(out, open(f"{base}/{o}_loo_summary.json", "w"), indent=1)
print(json.dumps(out, indent=1))
