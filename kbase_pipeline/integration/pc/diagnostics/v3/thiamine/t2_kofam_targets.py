"""T2 control (poplar): hmmsearch of the thiamine-pathway KOfam profiles (KOfam 2025-11-03, KofamScan adaptive
threshold rule: score_type full -> full-sequence score, domain -> best-domain score; assigned = score >= threshold and
E <= 0.01) against the CG 169876/257/2 proteome (S. cerevisiae systematic names) and the Phchr4_2 gene_N proteome.
usage: python -I t2_kofam_targets.py <out.tsv> <faa> [<faa> ...]"""
import csv, os, sys
import pyhmmer

PROF = "/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03"
KOLIST = "/kb/data/kb_kofam/2025-11-03/profiles/2025-11-03.txt"
KOS = ["K03146", "K18278", "K14153", "K14154", "K00877", "K00941", "K00949", "K03147", "K03149", "K03150", "K03148",
       "K03154", "K03151", "K03153", "K00788", "K00946", "K00878", "K20896", "K22699", "K10810"]
out, faas = sys.argv[1], sys.argv[2:]
kl = {}
with open(KOLIST) as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        kl[r["knum"]] = r
alpha = pyhmmer.easel.Alphabet.amino()
rows = []
for faa in faas:
    with pyhmmer.easel.SequenceFile(faa, digital=True, alphabet=alpha) as sf:
        seqs = sf.read_block()
    Z = len(seqs)
    for ko in KOS:
        with pyhmmer.plan7.HMMFile(os.path.join(PROF, f"{ko}.hmm")) as hf:
            hmm = hf.read()
        thr = kl[ko]["threshold"]
        st = kl[ko]["score_type"]
        for top in pyhmmer.hmmsearch([hmm], seqs, cpus=8, E=0.01, Z=Z):
            for h in top:
                if h.evalue > 0.01 and h.best_domain.i_evalue > 0.01:
                    continue
                full, dom = h.score, h.best_domain.score
                used = full if st == "full" else dom
                t = float(thr) if thr not in ("", "-") else None
                rows.append({"proteome": os.path.basename(faa), "ko": ko, "definition": kl[ko]["definition"][:70],
                             "target": h.name.decode() if isinstance(h.name, bytes) else h.name,
                             "score_type": st, "threshold": thr, "full_score": round(full, 1), "best_dom_score": round(dom, 1),
                             "evalue": f"{h.evalue:.3g}", "ratio": round(used / t, 3) if t else "",
                             "assigned": int(bool(t) and used >= t and h.evalue <= 0.01)})
rows.sort(key=lambda r: (r["proteome"], r["ko"], -(r["ratio"] or 0)))
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)
print(len(rows), "hits")
