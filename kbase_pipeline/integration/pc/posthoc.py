"""Post-hoc gene-evidence annotation of the pc_full gapfill outputs (reporting only; the model is NOT changed).

For every reaction added by the s6/s7 gapfills: the ModelSEED EC numbers (pinned DB snapshot) and the Phchr4_2 genes
whose ASSIGNED full-proteome KOfam KO carries the same full EC (evidence.ec_genes), plus the gapfill evidence class.
Then the V1 vitamin table is re-read with that column. Integration round 2: an essential gapfilled reaction stays
'gene-less in the model GPR'; E1 (same reaction gene-linked in another compartment) or a KOfam EC gene is reported as
post-hoc evidence only, in a separate column.

  BIOT_MSDB_DIR=<snapshot> python -I posthoc.py [results_dir]
writes <results>/s6_gapfilled_reactions_kofam.tsv, s7_gapfilled_reactions_kofam.tsv, s7_V1_vitamin_cases_annotated.tsv
"""
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import evidence as ev  # noqa: E402

RES = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results")
MSDB = os.environ.get("BIOT_MSDB_DIR") or os.path.join(ev.PIPE, "atp_harness", "cache", "ModelSEEDDatabase_5389554a",
                                                         "Biochemistry")


def read(path):
    with open(path) as fh:
        rows = [ln for ln in fh if not ln.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


def write(rows, path):
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def db_ec():
    out = {}
    for f in sorted(glob.glob(os.path.join(MSDB, "reaction_*.tsv"))):
        for r in read(f):
            out[r["id"]] = [e for e in (r.get("ec_numbers") or "").split("|") if ev.EC_FULL.match(e)]
    return out


def main():
    ec = db_ec()
    eg = ev.ec_genes()
    ann = {}
    for tag in ("s6", "s7"):
        p = os.path.join(RES, f"{tag}_gapfilled_reactions.tsv")
        if not os.path.exists(p):
            continue
        rows = read(p)
        for r in rows:
            b = r["reaction"].rsplit("_", 1)[0]
            genes = {}
            for e in ec.get(b, []):
                for g, (ko, s) in eg.get(e, {}).items():
                    genes.setdefault(g, f"{ko}({e})")
            gl = sorted(genes, key=lambda g: int(g.split("_")[1]))
            r["db_ec_full"] = ";".join(ec.get(b, []))
            r["kofam_ec_genes"] = " or ".join(gl)
            r["kofam_kos"] = ";".join(sorted(set(genes.values())))
            e1 = r.get("evidence_class", "").startswith("E1")
            r["gene_support_posthoc"] = ("E1_gene_linked_other_compartment" if e1 else "") + \
                (("+" if e1 else "") + "KOfam_EC" if gl else "")
            ann[r["reaction"]] = r
        write(rows, os.path.join(RES, f"{tag}_gapfilled_reactions_kofam.tsv"))
    vp = os.path.join(RES, "s7_V1_vitamin_cases.tsv")
    if os.path.exists(vp):
        rows = read(vp)
        for r in rows:
            # integration round 2 (verifier minor item): gapfilled reactions are GENE-LESS IN THE MODEL GPR whatever the
            # post-hoc evidence; the post-hoc column is reported separately and never called 'gene-supported'
            ess = [x.split("(")[0] for x in r.get("essential_gapfilled_reactions", "").split(";") if x]
            sup = {x: ann.get(x, {}).get("gene_support_posthoc", "") for x in ess}
            r["essential_gapfilled_posthoc_evidence(not in GPR)"] = ";".join(f"{x}:{sup[x] or 'none'}" for x in ess)
            if ess:
                withev = [x for x in ess if sup[x]]
                r["case_refined"] = (f"de novo needs {len(ess)} gapfilled reaction(s), all gene-less in the model GPR; "
                                     f"{len(withev)} with post-hoc evidence only ({';'.join(withev) or '-'})")
            else:
                r["case_refined"] = r["case"]
        write(rows, os.path.join(RES, "s7_V1_vitamin_cases_annotated.tsv"))
    print("ok", RES)


if __name__ == "__main__":
    main()
