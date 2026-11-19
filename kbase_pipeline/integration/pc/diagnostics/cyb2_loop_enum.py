"""Verifier fix F5 evidence: enumerate the hidden ATP-from-nothing loop that opens when the mitochondrial pyruvate carrier
(MPC, template rxf10424_m, gene_5568 AND gene_8085) is added to a model in which Cyb2 rxn00145_m0 is reversible.
Input: a pc_full model JSON (default: the pre-fix final model). No carbon, aerobic, CFCMM ATP-test medium, max c0 ATP
hydrolysis; the minimal-flux route at 1 ATP is listed, then each route reaction's used direction is forbidden alone and
the no-carbon ATP is re-maximised (which single reactions break the loop).
  python -I cyb2_loop_enum.py <model.json> <out.tsv>
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts"))
import cobra  # noqa: E402
import biot_model_tools as bt  # noqa: E402
import atp_safe_gapfill as asg  # noqa: E402


def no_carbon_atp(m):
    with m:
        atp, sign, _ = bt._setup_atp_problem(m, None, True, 1.0, (), compartment="c0")
        v = m.slim_optimize(error_value=float("nan"))
        fl = bt._pfba_at(m, atp, sign, min(v, 1.0)) if (v == v and v > 1e-6) else None
    return v, fl


def main(path, out):
    m = bt.make_deterministic(cobra.io.load_json_model(path))
    tpl, _ = asg.load_fungi_template()
    if "rxf10424_m0" not in m.reactions:
        r = tpl.reactions.get_by_id("rxf10424_m").to_reaction(m, "0")
        m.add_reactions([r])
    mpc = m.reactions.get_by_id("rxf10424_m0")
    mpc.gene_reaction_rule = "gene_5568 and gene_8085"
    mpc.bounds = (0.0, 1000.0)
    cyb2 = m.reactions.get_by_id("rxn00145_m0")
    rows = []
    for label, lb in (("cyb2_reversible", -1000.0), ("cyb2_forward_only", 0.0)):
        cyb2.lower_bound = lb
        v, fl = no_carbon_atp(m)
        rows.append({"test": f"no_carbon_ATP_c0[{label}]", "value": v})
        if label == "cyb2_reversible" and fl is not None:
            route = [(k, float(x)) for k, x in fl.items() if abs(x) > 1e-7 and k in m.reactions
                     and not m.reactions.get_by_id(k).boundary]
            for k, x in sorted(route):
                r = m.reactions.get_by_id(k)
                with m:
                    if x > 0:
                        r.upper_bound = 0.0
                    else:
                        r.lower_bound = 0.0
                    v2, _ = no_carbon_atp(m)
                rows.append({"test": "route_member", "reaction": k, "flux_at_1ATP": round(x, 4),
                             "direction_used": "forward" if x > 0 else "reverse", "bounds": str(r.bounds),
                             "no_carbon_ATP_if_this_direction_forbidden": v2, "gpr": r.gene_reaction_rule,
                             "db_reversibility": bt.load_modelseed_reactions().get(k.rsplit("_", 1)[0], {}).get("rev", ""),
                             "name": r.name, "equation": r.build_reaction_string(use_metabolite_names=True)[:220]})
    bt.write_tsv(rows, out)
    for x in rows:
        print({k: x.get(k) for k in ("test", "value", "reaction", "flux_at_1ATP", "no_carbon_ATP_if_this_direction_forbidden", "db_reversibility", "name")})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
