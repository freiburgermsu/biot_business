#!/bin/bash
# Proteome-completeness control by homology: housekeeping-KO genes (roles.CONTROL_KOS) of S. cerevisiae, Spizellomyces
# and Gonapodya -> Piromyces and Caecom1 (DIAMOND --ultra-sensitive, 8 threads). Run after run_search.sh.
set -euo pipefail
W=${W:-work/trackB_v2/hydrogenosome}
D=/scratch/afreiburger/bin/diamond
PY="/scratch/afreiburger/venvs/biot/bin/python -I"
CODE=$(cd "$(dirname "$0")" && pwd)
$PY - "$W" "$CODE" <<'PYEOF'
import sqlite3, sys
W, CODE = sys.argv[1], sys.argv[2]
sys.path.insert(0, CODE)
from roles import CONTROL_KOS
DB = "/scratch/fliu/hub_home/janakae/claude_projects/fungi_biochemistry_recon/data/derived/fungi_recon.sqlite"
con = sqlite3.connect(f"file:{DB}?mode=ro&immutable=1", uri=True)
G = ["Saccharomyces_cerevisiae_S288c_GCF_000146045_2", "Spipu1_Spizellomyces_punctatus_DAOM_BR117", "Ganpr1_Gonapodya_prolifera_v1_0"]
want = {}
for g in G:
    for gene, ko in con.execute("select gene_id, ko from independent_annotations where genome_id=? and source='kofam' and confident=1", (g,)):
        for name, k in CONTROL_KOS.items():
            if k in (ko or "").split(";"):
                want[f"{g}|{gene}"] = name
seqs, cur = {}, None
for line in open(f"{W}/combined46.faa"):
    if line.startswith(">"):
        cur = line[1:].strip(); keep = cur in want
        if keep: seqs[cur] = []
    elif keep:
        seqs[cur].append(line.strip())
with open(f"{W}/control_refs.faa", "w") as f:
    for k in sorted(seqs):
        f.write(f">{k}\n{''.join(seqs[k])}\n")
with open(f"{W}/control_refs.tsv", "w") as f:
    for k in sorted(want): f.write(f"{k}\t{want[k]}\n")
print("control refs", len(seqs))
PYEOF
FMT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen"
cd $W
nice $D blastp -q control_refs.faa -d db/piromyces_dmnd --ultra-sensitive -e 1e-5 -k 5 -p 8 --outfmt $FMT -o out/control_refs_vs_piromyces.dmnd.tsv --quiet
nice $D blastp -q control_refs.faa -d db/caecom1_dmnd --ultra-sensitive -e 1e-5 -k 5 -p 8 --outfmt $FMT -o out/control_refs_vs_caecom1.dmnd.tsv --quiet
echo control done
