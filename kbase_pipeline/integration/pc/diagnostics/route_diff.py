"""Diagnostic: minimal-flux route at max ATP (glucose aerobic, CFCMM ATP-test medium) for two models; prints the
reactions whose flux differs (route of model B vs model A). python -I route_diff.py <A.json> <B.json> [cpd00027] [aerobic]"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PIPE = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(PIPE, "atp_harness"))
import cobra  # noqa: E402
import biot_model_tools as bt  # noqa: E402


def route(path, carbon, aer):
    m = bt.make_deterministic(cobra.io.load_json_model(path))
    with m:
        atp, sign, _ = bt._setup_atp_problem(m, carbon, aer, 1.0, ())
        v = m.slim_optimize(error_value=float("nan"))
        fl = bt._pfba_at(m, atp, sign, v)
    return m, v, {k: float(x) for k, x in fl.items() if abs(x) > 1e-7}


def main(a, b, carbon="cpd00027", aer="1"):
    aer = aer in ("1", "True", "true")
    ma, va, fa = route(a, carbon, aer)
    mb, vb, fb = route(b, carbon, aer)
    print("ATP A", va, "B", vb)
    for k in sorted(set(fa) | set(fb)):
        x, y = fa.get(k, 0.0), fb.get(k, 0.0)
        if abs(x - y) > 1e-6:
            r = mb.reactions.get_by_id(k) if k in mb.reactions else ma.reactions.get_by_id(k)
            bA = ma.reactions.get_by_id(k).bounds if k in ma.reactions else None
            bB = mb.reactions.get_by_id(k).bounds if k in mb.reactions else None
            print(f"{k:28s} A={x:9.4f} B={y:9.4f} bA={bA} bB={bB} | {r.build_reaction_string(True)[:120]}")


if __name__ == "__main__":
    main(*sys.argv[1:])
