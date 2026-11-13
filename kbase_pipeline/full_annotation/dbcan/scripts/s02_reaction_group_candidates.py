#!/usr/bin/env python
"""[Copy of cazyme_gating/scripts/s02; only change: pfam_local is read from common.PFAM_LOCAL (read-only).]
Step 2: map gene families to extracellular reaction groups; write candidate protein FASTA for secretion prediction.

Inputs : gene_families_<org>.tsv, intermediate/hits_<org>.tsv (step 1), cache/domain_<org>.json (KBase
         DomainAnnotation 255060/27/1, 255060/29/1; best Pfam per gene only), intermediate/pfam_local_<org>.tsv
         (s00 local pyhmmer Pfam GA scan, multi-domain), JGI GFF + protein FASTA.
         Pfam support / module flags (dockerin PF02013, CBM1 PF00734) use the UNION of both Pfam sources.
Outputs: intermediate/group_candidates_<org>.tsv (long form: one row per gene x group x family),
         intermediate/candidates_<org>.faa (headers = bare gene_N), intermediate/s02_summary.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import INTERMEDIATE, ORGS, OUT, PFAM_LOCAL, gene_protein_map, load_domain_annotation, load_gff_genes, write_tsv
from group_map import FAMILY_PFAM, MODULE_PFAM, PFAM_ONLY_ADMIT, RULES


def _split(x):
    return [t for t in str(x).split(";") if t and t != "nan"]


def main():
    INTERMEDIATE.mkdir(exist_ok=True)
    summary = {}
    for org in ORGS:
        fam = pd.read_csv(OUT / f"gene_families_{org}.tsv", sep="\t", comment="#", dtype=str).fillna("")
        fam = fam.set_index("gene_id")
        hits = pd.read_csv(INTERMEDIATE / f"hits_{org}.tsv", sep="\t", comment="#")
        hits = hits[hits.pass_relaxed]
        best = hits.sort_values("dom_score", ascending=False).drop_duplicates(["target", "family"]).set_index(["target", "family"])
        da_k = load_domain_annotation(org)
        loc = pd.read_csv(PFAM_LOCAL[org], sep="\t", comment="#")  # read-only, cazyme_gating s00 (full proteome)
        # union: gene -> pfam -> list of (source, evalue)
        da = {}
        for gid, doms in da_k.items():
            for pf, places in doms.items():
                if pf.startswith("PF"):
                    da.setdefault(gid, {}).setdefault(pf, []).extend(("kbase", p[2]) for p in places)
        for r in loc.itertuples(index=False):
            da.setdefault(r.gene_id, {}).setdefault(r.pfam_acc, []).append(("local", r.i_evalue))
        g2p, g2s = gene_protein_map(org)
        gff = load_gff_genes(org)

        def pfam_hits(gid, pfs):
            out = []
            for pf in pfs:
                pl = da.get(gid, {}).get(pf, [])
                if pl:
                    src = "+".join(sorted({s for s, _ in pl}))
                    out.append(f"{pf}({src}):{min(e for _, e in pl):.1e}")
            return out

        rows = []
        genes = set(fam.index)
        # Pfam-only genes for admitted families
        for f in PFAM_ONLY_ADMIT:
            for gid, d in da.items():
                if any(pf in d for pf in FAMILY_PFAM[f]):
                    genes.add(gid)
        for gid in sorted(genes, key=lambda x: int(x.split("_")[1])):
            r = fam.loc[gid] if gid in fam.index else None
            s_f = set(_split(r["families_strict"])) if r is not None else set()
            j_f = set(_split(r["jgi_families"])) if r is not None else set()
            r_f = set(_split(r["families_relaxed"])) if r is not None else set()
            subs_s = _split(r["subfamilies_strict"]) if r is not None else []
            subs_j = [t for t in _split(r["jgi_caz_anno"]) if "_" in t] if r is not None else []
            subs_r = _split(r["subfamilies_relaxed"]) if r is not None else []
            modules = [k for k, pf in MODULE_PFAM.items() if pf in da.get(gid, {})]
            if r is not None and any(x.startswith("CBM1") and x in ("CBM1",) for x in _split(r["families_relaxed"]) + _split(r["jgi_families"])):
                if "CBM1_fungal_CBD" not in modules:
                    modules.append("CBM1_fungal_CBD(dbCAN/JGI)")
            for group, F, mode, subset, in_syn, note in RULES:
                pf_ev = pfam_hits(gid, FAMILY_PFAM.get(F, []))
                sources = [n for n, s in (("hmmer_strict", s_f), ("jgi", j_f), ("hmmer_relaxed", r_f)) if F in s]
                if pf_ev:
                    sources.append("pfam")
                if not sources:
                    continue
                if sources == ["pfam"] and F not in PFAM_ONLY_ADMIT:
                    continue
                tier = "strict" if "hmmer_strict" in sources else "jgi" if "jgi" in sources else \
                       "relaxed" if "hmmer_relaxed" in sources else "pfam_only"
                if tier == "strict":
                    subs = [x for x in subs_s if x.startswith(F + "_")]
                    if not subs:
                        subs = [x for x in subs_j if x.startswith(F + "_")]
                elif tier == "jgi":
                    subs = [x for x in subs_j if x.startswith(F + "_")]
                else:
                    subs = [x for x in subs_r if x.startswith(F + "_")]
                include, reason = True, ""
                if mode == "include":
                    if not subs:
                        include, reason = False, f"{F} subfamily unresolved; rule requires one of {sorted(subset)}"
                    elif not set(subs) & subset:
                        include, reason = False, f"subfamily {','.join(subs)} not in {sorted(subset)}"
                elif mode == "exclude" and subs and set(subs) <= subset:
                    include, reason = False, f"subfamily {','.join(subs)} excluded (non-hydrolytic/intracellular)"
                key = (gid, F)
                bs = best.loc[key] if key in best.index else None
                rows.append({
                    "organism": org, "group": group, "family": F, "gene_id": gid, "protein_id": g2p.get(gid, ""),
                    "protein_length": len(g2s.get(gid, "") or ""),
                    "jgi_product_name": gff.get(gid, {}).get("product_name", ""),
                    "subfamily": ",".join(subs), "evidence_tier": tier, "evidence_sources": "+".join(sources),
                    "dbcan_max_domain_bitscore": round(float(bs.dom_score), 1) if bs is not None else "",
                    "dbcan_hmm_cov": round(float(bs.hmm_cov), 2) if bs is not None else "",
                    "dbcan_best_hmm": bs.hmm if bs is not None else "",
                    "dbcan_i_evalue": f"{float(bs.dom_i_evalue):.1e}" if bs is not None else "",
                    "pfam_support": ";".join(pf_ev), "modules": ";".join(modules),
                    "all_families_merged": r["families_merged"] if r is not None else "",
                    "include_by_family_rule": include, "exclusion_reason": reason,
                    "in_synthesis_list": in_syn, "rule_note": note,
                })
        df = pd.DataFrame(rows)
        write_tsv(df, INTERMEDIATE / f"group_candidates_{org}.tsv",
                  f"{org}: reaction-group candidates before secretion gating (see scripts/group_map.py for rules).")
        cand = sorted(df.gene_id.unique(), key=lambda x: int(x.split("_")[1]))
        missing = [g for g in cand if not g2s.get(g)]
        with open(INTERMEDIATE / f"candidates_{org}.faa", "w") as fh:
            for g in cand:
                if g2s.get(g):
                    fh.write(f">{g}\n{g2s[g]}\n")
        summary[org] = {
            "n_candidate_genes": len(cand), "n_missing_sequence": len(missing),
            "n_residues": int(sum(len(g2s[g]) for g in cand if g2s.get(g))),
            "rows_by_group_tier": df.groupby(["group", "evidence_tier"]).gene_id.nunique().unstack(fill_value=0).to_dict(orient="index"),
            "n_genes_with_dockerin_PF02013_union": int(sum(1 for g, d in da.items() if "PF02013" in d)),
            "n_genes_with_dockerin_PF02013_kbase_only": int(sum(1 for g, d in da_k.items() if "PF02013" in d)),
            "n_candidate_genes_with_dockerin": int(df[df.modules.str.contains("CBM10")].gene_id.nunique()),
        }
    json.dump(summary, open(INTERMEDIATE / "s02_summary.json", "w"), indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
