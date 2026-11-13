#!/usr/bin/env python3
"""Stage the proteomes of the extra organisms that Janaka rebuilt with CFCMM 393/1
(guarantee_v3_results.json / remaining_v3_results.json) for an out-of-gate count/CI/bio1
comparison. Source: the 46-proteome set (read-only). Terminal '*' is stripped (KBase
protein_translation carries none). Colletotrichum sublineola FSP237 is skipped: none of the
three C. sublineola proteomes in the set is that strain.

Usage (poplar): stage_extended_cohort.py <biot_poplar root>
"""
import hashlib
import json
import os
import sys

SRC = ("/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/external/"
       "protein_family_genomes/proteomes")
MAP = {
    "Cglabrata": "Candida_glabrata_CBS_138_GCF_000002545_3.faa",
    "Spombe": "Schizosaccharomyces_pombe.faa",
    "Rtoruloides": "Rhodotorula_toruloides_NP11_GCF_000320785_1.faa",
    "Umaydis": "Ustilago_maydis_521_GCF_000328475_2.faa",
    "Rirregularis": "Rhizophagus_irregularis.faa",
    "Ctropicalis": "Candida_tropicalis_MYA_3404_GCF_000006335_2.faa",
    "Sstipitis": "Scheffersomyces_stipitis_CBS_6054_GCF_000209165_1.faa",
    "Aoryzae": "Aspergillus_oryzae_RIB40_GCF_000184455_2.faa",
    "Aterreus": "Aspergillus_terreus_NIH2624_GCF_000149615_1.faa",
    "Prubens": "Penicillium_rubens_Wisconsin_54_1255_GCF_000226395_1.faa",
    "Ncrassa": "Neurospora_crassa_OR74A.faa",
    "Chigginsianum": "Colletotrichum_higginsianum_IMI_349063.faa",
    "Mcircinelloides233": "Mucor_circinelloides_f_lusitanicus_CBS277_49.faa",
    "Mcircinelloides77": "Mucor_circinelloides_CBS277_49_v2_0.faa",
}


def main():
    root = sys.argv[1]
    out = os.path.join(root, "inputs", "extended")
    os.makedirs(out, exist_ok=True)
    rep = {"source_dir": SRC, "skipped": {"Csublineola": "no FSP237 proteome in the 46-proteome set"}, "orgs": {}}
    for org, fn in MAP.items():
        src = os.path.join(SRC, fn)
        seqs, order, cur = {}, [], None
        with open(src) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if line.startswith(">"):
                    cur = line[1:].split()[0]
                    if cur in seqs:
                        raise ValueError(f"dup id {cur} in {fn}")
                    seqs[cur] = []
                    order.append(cur)
                elif cur:
                    seqs[cur].append(line.strip())
        n_star = 0
        dst = os.path.join(out, org + ".faa")
        with open(dst, "w") as fh:
            for i in order:
                s = "".join(seqs[i])
                if s.endswith("*"):
                    s = s[:-1]
                    n_star += 1
                if s:
                    fh.write(f">{i}\n{s}\n")
        rep["orgs"][org] = {"source": src, "source_sha256": hashlib.sha256(open(src, "rb").read()).hexdigest(),
                            "staged": dst, "n_proteins": len(order), "n_terminal_star_stripped": n_star}
        print(org, len(order), n_star)
    json.dump(rep, open(os.path.join(out, "stage_extended_cohort.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
