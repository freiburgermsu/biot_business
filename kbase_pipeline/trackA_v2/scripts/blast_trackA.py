"""BLAST+ 2.2.29 for Track A through trackB_v2 propagate.run_blast (unchanged: chunks of 100, one thread per
chunk, `blastp -query q -db DB -out o -outfmt 6 -evalue 1e-10`), redirected to the Track A root and the
release-genome2 DB (FungalTemplate.genome 25992/104/6, 96,290 proteins in BlastStarter order).
Only ensure_blastdb is replaced, to give the DB file its real name; the command is the same
(`makeblastdb -dbtype prot -in <db fasta>`, as BlastStarter L64-66).
Usage: python -I blast_trackA.py --root R --query FAA --label L [--threads 32]"""
import argparse
import os
import shutil
import subprocess
import sys

TRACKB = os.environ.get("TRACKB_DIR", os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "trackB_v2"))
sys.path.insert(0, TRACKB)
import propagate as P  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
ap.add_argument("--query", required=True)
ap.add_argument("--label", required=True)
ap.add_argument("--threads", type=int, default=32)
a = ap.parse_args()
P.CG_FAA = os.path.join(a.root, "inputs", "FungalTemplate_25992_104_6.db.faa")
P.WORK = os.path.join(a.root, "work")


def ensure_blastdb(engine):
    dbdir = os.path.join(P.WORK, "blastdb", engine)
    os.makedirs(dbdir, exist_ok=True)
    db = os.path.join(dbdir, "FungalTemplate_25992_104_6.faa")
    if not os.path.exists(db + ".pin") and not os.path.exists(db + ".00.pin"):
        shutil.copyfile(P.CG_FAA, db)
        subprocess.run([os.path.join(P.BLAST_BIN[engine], "makeblastdb"), "-dbtype", "prot", "-in", db],
                       check=True, capture_output=True)
    return db


P.ensure_blastdb = ensure_blastdb
P.run_blast(argparse.Namespace(label=a.label, engine="blast229", threads=min(a.threads, 32), chunk=100, query=a.query))
