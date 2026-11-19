"""Integration round 2: checks of the verifier findings on a pc_full final model (independent of the chain's own audits).
  python -I verifier2_checks.py <model.json> <out.tsv>
Rows:
  - the reactions named by the verifiers: bounds, GPR and growth-optimum pFBA flux (MaltExtract_aerobic);
  - spermidine: max de novo spermidine with spermidine uptake closed, and the flux route of spermidine synthase;
  - growth with the O2-forming direction of every oxidase forbidden (must equal the unconstrained growth);
  - fluxes against the ModelSEED-DB direction at the growth optimum (whitelisted ones labelled);
  - no-carbon ATP after adding a pyruvate uniport c0<->m0 (latent-loop probe; must be 0).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
sys.path.insert(0, os.path.join(PIPE, "extracellular_gapfill_pc", "scripts"))
import cobra  # noqa: E402
import biot_model_tools as bt  # noqa: E402
from common import apply_media_json, load_media_json  # noqa: E402

NAMED = ["rxn02250_c0", "rxn22781_c0", "rxn01405_c0", "rxn00015_c0", "rxn01406_c0", "rxn01022_c0", "rxn00127_c0",
         "rxn00470_c0", "rxn01437_c0", "rxn03147_c0", "rxn00912_c0", "rxn02200_c0", "rxn02504_c0", "rxn00145_m0",
         "rxf10424_m0", "rxn30417_c0", "rxn00921_c0", "rxn07337_c0", "rxn00781_c0", "rxn31087_m0", "rxn03063_c0",
         "rxn00953_c0", "r910_c0", "rxn02200_m0", "rxn09566_c0", "r0589_c0", "rxn00250_m0", "rxn11274_c0",
         "r__DASH__0407_x0", "rxn09471_x0"]


def main(path, out):
    m = bt.make_deterministic(cobra.io.load_json_model(path))
    md = load_media_json("MaltExtract_aerobic")
    rows = []
    with m:
        apply_media_json(m, md)
        m.objective = "bio1"
        sol = cobra.flux_analysis.pfba(m)
        fl = sol.fluxes
        g0 = float(fl["bio1"])
    rows.append({"check": "growth_simulation_medium(pFBA)", "value": g0})
    for rid in NAMED:
        if rid not in m.reactions:
            rows.append({"check": "named_reaction", "reaction": rid, "value": "absent"})
            continue
        r = m.reactions.get_by_id(rid)
        rows.append({"check": "named_reaction", "reaction": rid, "value": round(float(fl.get(rid, 0.0)), 6),
                     "bounds": str(r.bounds), "gpr": r.gene_reaction_rule, "db_direction": bt.db_direction(r),
                     "equation": r.build_reaction_string(True)[:160]})
    # spermidine de novo
    with m:
        apply_media_json(m, md)
        if "EX_cpd00264_e0" in m.reactions:
            m.reactions.get_by_id("EX_cpd00264_e0").lower_bound = 0
        m.reactions.get_by_id("bio1").bounds = (0, 0)
        dm = cobra.Reaction("TEST_DM_spermidine", lower_bound=0, upper_bound=1000)
        dm.add_metabolites({m.metabolites.get_by_id("cpd00264_c0"): -1})
        m.add_reactions([dm])
        m.objective = dm
        v = m.slim_optimize(error_value=float("nan"))
        route = ""
        if v == v and v > 1e-7:
            dm.bounds = (min(v, 1.0), min(v, 1.0))
            m.objective = m.problem.Objective(0)
            f2 = cobra.flux_analysis.pfba(m).fluxes
            route = " ".join(f"{k}:{x:.3g}" for k, x in f2.items() if abs(x) > 1e-7 and k in
                             ("rxn01406_c0", "rxn01405_c0", "rxn00015_c0", "rxn00127_c0", "rxn00470_c0", "rxn01022_c0",
                              "rxn02250_c0", "rxn22781_c0"))
    rows.append({"check": "max_denovo_spermidine(uptake closed)", "value": v, "route_at_1": route})
    # growth with every O2/H2O2-forming direction forbidden
    with m:
        apply_media_json(m, md)
        n = 0
        for r in m.reactions:
            if r.boundary:
                continue
            s_ = bt.oxidant_direction(r)
            if s_ is None:
                continue
            if s_ > 0 and r.lower_bound < 0:
                r.lower_bound = 0.0
                n += 1
            elif s_ < 0 and r.upper_bound > 0:
                r.upper_bound = 0.0
                n += 1
        m.objective = "bio1"
        g1 = m.slim_optimize(error_value=float("nan"))
    rows.append({"check": "growth_with_all_oxidant_forming_directions_forbidden", "value": g1,
                 "detail": f"{n} directions had to be closed"})
    # anti-DB fluxes at the optimum
    for rid, x in fl.items():
        if abs(x) <= 1e-9 or rid not in m.reactions:
            continue
        r = m.reactions.get_by_id(rid)
        if r.boundary:
            continue
        d = bt.db_direction(r)
        if (d == ">" and x < 0) or (d == "<" and x > 0):
            b = rid.rsplit("_", 1)[0]
            rows.append({"check": "anti_DB_flux_at_growth_optimum", "reaction": rid, "value": round(float(x), 6),
                         "db_direction": d, "whitelisted": b in bt.DB_DIRECTION_WHITELIST,
                         "gpr": r.gene_reaction_rule, "equation": r.build_reaction_string(True)[:160]})
    # latent pyruvate-carrier loop probe
    with m:
        p_c, p_m = m.metabolites.get_by_id("cpd00020_c0"), m.metabolites.get_by_id("cpd00020_m0")
        t = cobra.Reaction("TEST_pyr_uniport", lower_bound=-1000, upper_bound=1000)
        t.add_metabolites({p_c: -1, p_m: 1})
        m.add_reactions([t])
        atp, sign, _ = bt._setup_atp_problem(m, None, True, 1.0, (), compartment="c0")
        v = m.slim_optimize(error_value=float("nan"))
    rows.append({"check": "no_carbon_ATP_with_extra_pyruvate_uniport_c0_m0", "value": v})
    bt.write_tsv(rows, out)
    for r in rows:
        print({k: r.get(k) for k in ("check", "reaction", "value", "bounds", "db_direction", "whitelisted")})


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
