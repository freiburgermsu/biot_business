#!/usr/bin/env python
"""Step 3: signal-peptide + TM prediction with Phobius for the CAZyme candidate proteins.

Tool    : Phobius (Kall, Krogh & Sonnhammer 2004, J Mol Biol 338:1027) - combined SP + TM HMM, free.
Route   : official Phobius server JSON API  POST https://phobius.sbc.su.se/api/predict
          (limits: 100 sequences and 50,000 residues per request; no e-mail required).
          The EBI JDispatcher Phobius REST service was tried first: it requires an e-mail and, with the
          placeholder anonymous@example.org, answered "temporarily blocked from submitting new jobs"
          (2026-11-12). We did not retry EBI.
Data    : only intermediate/candidates_<org>.faa (public JGI MycoCosm proteins of reaction-group genes).
Caching : each batch response is stored verbatim under downloads_untrusted/phobius/ (with the submitted FASTA);
          reruns reuse every cached per-sequence prediction (id + length check) and submit only new sequences.
          Responses are parsed as JSON data only.
Rule    : secreted = SP predicted AND no TM helix outside the SP. (Phobius models the SP h-region separately,
          so its TM count already excludes the SP; a TM helix starting inside the SP, if ever reported, is not
          counted - the "1 TM overlapping SP" allowance.)
Flags   : C-terminal [KH]DEL (ER retention) is flagged; GPI anchors are NOT predicted by Phobius.
Output  : secretion_<org>.tsv
Usage   : ~/Documents/py_venv/bin/python -I scripts/s03_secretion_phobius.py [--offline]
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DOWNLOADS, INTERMEDIATE, ORGS, OUT, write_tsv

API = "https://phobius.sbc.su.se/api/predict"
MAX_SEQ, MAX_RES = 100, 45000  # stay under the 50,000-residue server limit
RAW = DOWNLOADS / "phobius"


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        elif line:
            buf.append(line)
    if name:
        seqs[name] = "".join(buf)
    return seqs


def batches(seqs):
    cur, res = [], 0
    for k, s in seqs.items():
        if cur and (len(cur) >= MAX_SEQ or res + len(s) > MAX_RES):
            yield cur
            cur, res = [], 0
        cur.append((k, s))
        res += len(s)
    if cur:
        yield cur


def run_batch(org, i, batch, offline=False):
    fasta = "".join(f">{k}\n{s}\n" for k, s in batch)
    sha = hashlib.sha1(fasta.encode()).hexdigest()[:12]
    raw = RAW / f"{org}_batch{i:02d}_{sha}.json"
    (RAW / f"{org}_batch{i:02d}_{sha}.submitted.faa").parent.mkdir(parents=True, exist_ok=True)
    (RAW / f"{org}_batch{i:02d}_{sha}.submitted.faa").write_text(fasta)
    if raw.exists():
        return json.load(open(raw)), raw, "cached"
    if offline:
        raise SystemExit(f"--offline and no cached response for {raw.name}")
    body = json.dumps({"sequence": fasta}).encode()
    for attempt in range(5):
        req = urllib.request.Request(API, data=body, headers={"Content-Type": "application/json"}, method="POST")
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                txt = r.read().decode()
            data = json.loads(txt)
            RAW.mkdir(parents=True, exist_ok=True)
            with open(raw, "w") as fh:
                fh.write(txt)
            time.sleep(2)  # be polite to the server
            return data, raw, "fetched"
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
            wait = 10 * (attempt + 1)
            print(f"  {org} batch {i}: {type(e).__name__} {getattr(e, 'code', '')} -> retry in {wait}s", file=sys.stderr)
            time.sleep(wait)
    raise SystemExit(f"Phobius request failed for {org} batch {i}")


def parse(pred, seq):
    feats = pred.get("features", [])
    sp = bool(pred.get("signal_peptide"))
    cs = pred.get("cleavage_site") or 0
    tms = [(f["start"], f["stop"]) for f in feats if f.get("label") == "M"]
    tm_in_sp = sum(1 for a, _b in tms if sp and a <= cs)
    tm_eff = len(tms) - min(tm_in_sp, 1)
    return {
        "length": pred.get("length"), "signal_peptide": "Y" if sp else "N", "sp_cleavage_after": cs if sp else "",
        "tm_count_phobius": pred.get("transmembrane_count"), "tm_segments": ";".join(f"{a}-{b}" for a, b in tms),
        "tm_overlapping_sp": tm_in_sp, "tm_count_outside_sp": tm_eff,
        "secreted": "Y" if (sp and tm_eff == 0) else "N",
        "topology": pred.get("topology", ""),
        "c_term_ER_retention_KDEL_HDEL": "Y" if re.search(r"[KH]DEL$", seq) else "N",
        "c_term_TM_anchor": "Y" if (tms and tms[-1][1] >= (pred.get("length") or 0) - 40) else "N",
        "n_term_Met": "Y" if seq[:1] == "M" else "N",  # N => likely partial gene model; SP call unreliable
    }


def main():
    offline = "--offline" in sys.argv
    log = {"api": API, "run_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "orgs": {}}
    for org in ORGS:
        seqs = read_fasta(INTERMEDIATE / f"candidates_{org}.faa")
        # per-sequence cache: every stored response for this organism (ids are gene_N of the fixed JGI proteome;
        # the predicted length is checked against the current sequence before reuse)
        cached = {}
        for f in sorted(RAW.glob(f"{org}_batch*.json")):
            for pr in json.load(open(f)).get("predictions", []):
                cached[pr["id"]] = (pr, f.name)
        todo = {k: v for k, v in seqs.items() if k not in cached or cached[k][0].get("length") != len(v)}
        n_prev = len(list(RAW.glob(f"{org}_batch*.json")))
        files = []
        for i, b in enumerate(batches(todo)):
            data, raw, how = run_batch(org, n_prev + i, b, offline)
            files.append(f"{raw.name}({how},{len(b)} seqs)")
            for pr in data.get("predictions", []):
                cached[pr["id"]] = (pr, raw.name)
        rows = []
        for k, s in seqs.items():
            if k not in cached:
                rows.append({"gene_id": k, "status": "MISSING_FROM_RESPONSE"})
                continue
            rows.append({"gene_id": k, "status": "ok", **parse(cached[k][0], s), "raw_file": cached[k][1]})
        df = pd.DataFrame(rows)
        df["method"] = "Phobius (phobius.sbc.su.se JSON API)"
        df["confidence"] = "MEDIUM (Phobius; SignalP6/DeepTMHMM not run)"
        write_tsv(df, OUT / f"secretion_{org}.tsv",
                  f"{org}: Phobius SP/TM predictions for reaction-group candidate proteins (JGI GeneCatalog proteins).\n"
                  "secreted = SP and no TM outside SP. ER retention and C-terminal TM anchor are flags only; GPI anchors not predicted.")
        log["orgs"][org] = {"n_seqs": len(seqs), "n_ok": int((df.status == "ok").sum()),
                            "n_SP": int((df.get("signal_peptide") == "Y").sum()),
                            "n_secreted": int((df.get("secreted") == "Y").sum()),
                            "n_SP_with_TM_outside": int(((df.get("signal_peptide") == "Y") & (df.get("tm_count_outside_sp", 0) > 0)).sum()),
                            "n_KDEL_HDEL": int((df.get("c_term_ER_retention_KDEL_HDEL") == "Y").sum()),
                            "n_reused_from_cache": len(seqs) - len(todo), "new_batches": files}
    json.dump(log, open(INTERMEDIATE / "s03_phobius_log.json", "w"), indent=1)
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
