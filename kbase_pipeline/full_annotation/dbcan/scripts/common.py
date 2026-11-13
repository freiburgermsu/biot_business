"""Shared paths and loaders: copy of kbase_pipeline/cazyme_gating/scripts/common.py, parameterised for the
full-proteome dbCAN V10 run (kbase_pipeline/full_annotation/dbcan).

Differences from the cazyme_gating original (which is NOT edited):
  * OUT / INTERMEDIATE   = $DBCAN_OUT (default: full_annotation/dbcan) and $DBCAN_OUT/intermediate
  * CAZY_HITS            = $DBCAN_HITS (hit table in the CAZY_H100_hits.csv schema, written by hmmsearch_dbcan.py)
  * searched_hmms()      = names listed in $DBCAN_HMM_LIST (default: all 692 dbCAN V10 HMMs)
  * CACHE                = cazyme_gating/cache, read-only (KBase DomainAnnotation objects + CDD descriptions)
  * PFAM_LOCAL           = cazyme_gating/intermediate/pfam_local_<org>.tsv, read-only (local Pfam GA scan of the full
                           JGI proteomes; already covers every gene)
  * DOWNLOADS            = full_annotation/dbcan/downloads_untrusted (Phobius cache seeded with a copy of the
                           cazyme_gating responses, so only new candidate proteins are submitted)
  * KB_TRANSLATION_STATUS = cache/kbase_translation_status.tsv (scripts/fetch_kbase_translations.py)
All repo inputs are read-only.
"""
from __future__ import annotations

import gzip
import os
import json
import re
from pathlib import Path

REPO = Path("/home/freiburger/Documents/biot_business")
HERE = Path(__file__).resolve().parent.parent  # .../kbase_pipeline/full_annotation/dbcan
CAZYME_GATING = REPO / "kbase_pipeline" / "cazyme_gating"
OUT = Path(os.environ.get("DBCAN_OUT", str(HERE))).resolve()
INTERMEDIATE = OUT / "intermediate"
CACHE = CAZYME_GATING / "cache"  # read-only
DOWNLOADS = HERE / "downloads_untrusted"
PFAM_LOCAL = {o: CAZYME_GATING / "intermediate" / f"pfam_local_{o}.tsv" for o in ("Phchr4_2", "Caecom1")}  # read-only
KB_TRANSLATION_STATUS = HERE / "cache" / "kbase_translation_status.tsv"
HMM_LIST = Path(os.environ.get("DBCAN_HMM_LIST", str(HERE / "intermediate" / "hmm_names_dbCAN_V10_all.txt")))

ORGS = ("Phchr4_2", "Caecom1")
KBASEOBJ_TAG = {"Phchr4_2": "[Phchr4_2]", "Caecom1": "[Caecom1]"}

GFF = {
    "Phchr4_2": REPO / "P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_20210419.gff3.gz",
    "Caecom1": REPO / "C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_20171213.gff3",
}
PROTEINS = {
    "Phchr4_2": REPO / "P_chrysosporium/Pchry_genome/Phchr4_2_GeneCatalog_proteins_20210419.aa.fasta.gz",
    "Caecom1": REPO / "C_churrovis/C_churrovis_genome/Caecom1_GeneCatalog_proteins_20171213.aa.fasta.gz",
}
CAZY_HITS = Path(os.environ.get("DBCAN_HITS", str(HERE / "intermediate" / "hits_dbCAN_V10_full.csv")))
HMMER_TAB_DIR = REPO / "HMMER_output_TAB"
TPM_CAZ = REPO / "P_chrysosporium/Pchry_transcriptomics_data/TPM_filtered_DESeq_cazyme_anno_08272025.csv"
DESEQ_FULL = REPO / "P_chrysosporium/Pchry_transcriptomics_data/Pc_DESeq_jgi_08272025.csv"  # 11,811 genes (s06 column only)

# kb_hmmer HMMER_dbCAN_Search defaults (KBase catalog release 1.9.1, git 6c338791):
# e_value 1e-15, bitscore 100, model_cov_perc 35. The filter is applied per DOMAIN row
# (HmmerUtil.py: hit_bitscore_this_dom and (hmm_to-hmm_from+1)/model_len).
KB_BITSCORE = 100.0
KB_MODEL_COV = 0.35


def _open(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def parse_family(hmm_name: str) -> tuple[str, str]:
    """'GH5_22.hmm' -> ('GH5', 'GH5_22'); 'GH5.hmm' -> ('GH5', ''); 'GT2_Chitin_synth_1' -> ('GT2', 'GT2_Chitin_synth_1')."""
    name = hmm_name.replace(".hmm", "")
    m = re.match(r"^([A-Z]+\d+)(?:_(.+))?$", name)
    if not m:
        return name, ""
    parent = m.group(1)
    return parent, (name if m.group(2) else "")


def load_gff_genes(org: str) -> dict:
    """gene_N -> dict(contig,start,end,strand,proteinId,transcriptId,product_name)."""
    genes = {}
    with _open(GFF[org]) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            genes[attrs["ID"]] = {
                "contig": f[0], "start": int(f[3]), "end": int(f[4]), "strand": f[6],
                "proteinId": attrs.get("proteinId", ""),
                "transcriptId": attrs.get("transcriptId", ""),
                "product_name": attrs.get("product_name", ""),
            }
    return genes


def load_proteins_by_pid(org: str) -> dict:
    """proteinId (str) -> sequence (trailing '*' stripped). Header: >jgi|Org|proteinId|name"""
    seqs, pid, buf = {}, None, []
    with _open(PROTEINS[org]) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if pid is not None:
                    seqs[pid] = "".join(buf).rstrip("*")
                parts = line[1:].split("|")
                pid = parts[2] if len(parts) > 2 else parts[0]
                buf = []
            else:
                buf.append(line)
        if pid is not None:
            seqs[pid] = "".join(buf).rstrip("*")
    return seqs


def gene_protein_map(org: str) -> tuple[dict, dict]:
    """Return (gene_N -> proteinId, gene_N -> sequence)."""
    genes = load_gff_genes(org)
    prot = load_proteins_by_pid(org)
    g2p = {g: v["proteinId"] for g, v in genes.items()}
    g2s = {g: prot.get(p) for g, p in g2p.items() if prot.get(p)}
    return g2p, g2s


def searched_hmms() -> set:
    """HMM names searched: one name per line in HMM_LIST ('.hmm' suffix removed)."""
    return {x.strip().replace(".hmm", "") for x in open(HMM_LIST) if x.strip()}


def genes_without_old_kbase_translation(org: str) -> set:
    """gene_N with no protein translation in the old KBase genome (255060/12/1, 255060/3/1) that kb_hmmer and
    DomainAnnotation 255060/27/1, 255060/29/1 were run on."""
    import csv
    with open(KB_TRANSLATION_STATUS) as fh:
        return {r["gene_id"] for r in csv.DictReader(fh, delimiter="\t") if r["org"] == org and r["old_has_translation"] == "N"}


def load_domain_annotation(org: str) -> dict:
    """gene_N -> {domain_id_without_version: [[start,stop,evalue,bitscore,coverage],...]}"""
    data = json.load(open(CACHE / f"domain_{org}.json"))["data"]
    out = {}
    for _contig, feats in data.items():
        for gid, _s, _e, _d, doms in feats:
            dd = out.setdefault(gid, {})
            for did, places in doms.items():
                key = did.split(".")[0] if did.startswith("PF") else did
                dd.setdefault(key, []).extend(places)
    return out


def write_tsv(df, path: Path, header_comment: str | None = None):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        if header_comment:
            for line in header_comment.strip().splitlines():
                fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False)
