#!/usr/bin/env python3
"""Recon step 3b (runs on poplar): stage reference/benchmark proteomes + CG proteome.

Reads Janaka Edirisinghe's files read-only and COPIES (never links/writes back) into
/scratch/afreiburger/biot_poplar/inputs/:
  cg/CG_169876_257_2.faa          protein features of CG 169876/257/2
                                  (= core-model-project/data/kbase/new_CG.json),
                                  in CG feature order, header = feature id
  benchmark/<label>.faa           the 5 platform-rebuild organisms
  reference/<label>.faa           Laccaria bicolor, Piromyces finnis (closest relatives
                                  of our targets among the 46 proteomes)
and writes inputs/stage_poplar_inputs.json with provenance, sha256, sequence counts,
the overlap of each benchmark proteome with CG feature ids (self-hit context), and
per-id sequence identity against the KBase genome JSONs that are on disk
(complexI_fix/data/genome_169876_{7_2,9_2,61_4}.json).
"""
import hashlib
import json
import os
import shutil

CMP = "/scratch/fliu/hub_home/janakae/claude_projects/core-model-project"
P46 = ("/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/"
       "data/external/protein_family_genomes/proteomes")
MANIFEST = ("/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/"
            "data/external/protein_family_genomes/MANIFEST_genomes.tsv")
CG_JSON = f"{CMP}/data/kbase/new_CG.json"
GUARD_FAA = f"{CMP}/complexI_fix/data/guard/cg_proteome.faa"
OUT = "/scratch/afreiburger/biot_poplar/inputs"

BENCH = {
    # label: (46-proteome file stem, KBase genome used in platform rebuild, on-disk genome JSON or None)
    "Klactis": ("Kluyveromyces_lactis_NRRL_Y_1140_GCF_000002515_2", "169876/7/2", "genome_169876_7_2.json"),
    "Egossypii": ("Eremothecium_gossypii_ATCC_10895_GCF_000091025_4", "169876/10/2", None),
    "Kphaffii": ("Komagataella_phaffii_GS115_GCF_000027005_1", "169876/9/2", "genome_169876_9_2.json"),
    "Ylipolytica": ("Yarrowia_lipolytica_CLIB122_GCF_000002525_2", "169876/58/2", None),
    "Scerevisiae": ("Saccharomyces_cerevisiae_S288c_GCF_000146045_2", "169876/61/4", "genome_169876_61_4.json"),
}
REFERENCE = {
    "Laccaria_bicolor": "Laccaria_bicolor",
    "Piromyces_finnis": "Piromyces_finnis",
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def read_fasta(path):
    seqs, h, buf = {}, None, []
    with open(path) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if h is not None:
                    seqs[h] = "".join(buf)
                h = ln[1:].split()[0]
                buf = []
            else:
                buf.append(ln.strip())
    if h is not None:
        seqs[h] = "".join(buf)
    return seqs


def load_json(path):
    with open(path) as fh:
        d = json.load(fh)
    return d["data"] if isinstance(d, dict) and isinstance(d.get("data"), dict) else d


def main():
    for sub in ("cg", "benchmark", "reference"):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)
    rep = {"provenance_note": "copied read-only from janakae project trees; no files there were modified"}

    # ---- CG proteome from the identified 257/2 JSON ----
    cg = load_json(CG_JSON)
    cg_faa = os.path.join(OUT, "cg", "CG_169876_257_2.faa")
    cg_seqs = {}
    with open(cg_faa, "w") as fh:
        for f in cg["features"]:
            s = (f.get("protein_translation") or "").strip()
            if not s:
                continue
            cg_seqs[f["id"]] = s
            fh.write(f">{f['id']}\n{s}\n")
    guard = read_fasta(GUARD_FAA)
    rep["cg"] = {
        "source_json": CG_JSON, "source_json_sha256": sha256(CG_JSON),
        "object": "169876/257/2 ConsolidatedFungalGenome_expanded_v1",
        "n_features": len(cg["features"]), "n_protein_features_written": len(cg_seqs),
        "n_cfx": sum(1 for k in cg_seqs if k.startswith("CFX")),
        "output_faa": cg_faa, "output_faa_sha256": sha256(cg_faa),
        "guard_faa": GUARD_FAA,
        "identical_to_guard_faa": (set(guard) == set(cg_seqs)
                                   and all(guard[k] == cg_seqs[k] for k in cg_seqs)),
    }
    cg_md5 = {k: md5(v) for k, v in cg_seqs.items()}
    cg_md5_set = set(cg_md5.values())
    del cg

    # ---- 46-proteome manifest rows for provenance ----
    manifest = {}
    with open(MANIFEST) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for ln in fh:
            row = dict(zip(hdr, ln.rstrip("\n").split("\t")))
            manifest[row["genome_file"].replace(".fna.gz", "")] = row

    rep["benchmark"] = {}
    for label, (stem, kb_ref, gjson) in BENCH.items():
        src = os.path.join(P46, stem + ".faa")
        dst = os.path.join(OUT, "benchmark", label + ".faa")
        shutil.copyfile(src, dst)
        seqs = read_fasta(dst)
        ids_in_cg = set(seqs) & set(cg_seqs)
        r = {
            "source_faa": src, "sha256": sha256(dst), "output_faa": dst,
            "n_seqs": len(seqs),
            "platform_rebuild_genome_ref": kb_ref,
            "manifest_row": manifest.get(stem),
            "n_ids_also_cg_features": len(ids_in_cg),
            "n_ids_also_cg_identical_seq": sum(1 for k in ids_in_cg if md5(seqs[k]) == cg_md5[k]),
            "n_seqs_with_identical_seq_anywhere_in_cg": sum(1 for s in seqs.values() if md5(s) in cg_md5_set),
        }
        if gjson:
            g = load_json(os.path.join(CMP, "complexI_fix/data", gjson))
            gp = {f["id"]: (f.get("protein_translation") or "").strip()
                  for f in g["features"] if f.get("protein_translation")}
            common = set(gp) & set(seqs)
            r["kbase_genome_json"] = os.path.join(CMP, "complexI_fix/data", gjson)
            r["kbase_genome_n_protein_features"] = len(gp)
            r["kbase_vs_faa_ids_common"] = len(common)
            r["kbase_vs_faa_identical_seq"] = sum(1 for k in common if gp[k] == seqs[k])
            r["kbase_only_ids"] = len(set(gp) - set(seqs))
            r["faa_only_ids"] = len(set(seqs) - set(gp))
        rep["benchmark"][label] = r
        print(label, {k: v for k, v in r.items() if k.startswith("n_") or k.startswith("kbase_vs")}, flush=True)

    rep["reference"] = {}
    for label, stem in REFERENCE.items():
        src = os.path.join(P46, stem + ".faa")
        dst = os.path.join(OUT, "reference", label + ".faa")
        shutil.copyfile(src, dst)
        seqs = read_fasta(dst)
        rep["reference"][label] = {
            "source_faa": src, "sha256": sha256(dst), "output_faa": dst, "n_seqs": len(seqs),
            "manifest_row": manifest.get(stem),
            "n_ids_also_cg_features": len(set(seqs) & set(cg_seqs)),
            "n_seqs_with_identical_seq_anywhere_in_cg": sum(1 for s in seqs.values() if md5(s) in cg_md5_set),
        }
        print(label, rep["reference"][label]["n_seqs"], rep["reference"][label]["n_seqs_with_identical_seq_anywhere_in_cg"])

    with open(os.path.join(OUT, "stage_poplar_inputs.json"), "w") as fh:
        json.dump(rep, fh, indent=2)
    print("wrote", os.path.join(OUT, "stage_poplar_inputs.json"))


if __name__ == "__main__":
    main()
