"""Small helpers: load the local ModelSEED compound table and parse/compare formulas.

The ModelSEED Biochemistry TSVs have some rows with missing trailing columns, so they
are parsed with the csv module (not pandas) and missing fields default to ''.
"""
import csv
import glob
import os
import re
import subprocess

# BIOT_MSDB_DIR (set by ../run_all.sh) points at a pinned snapshot of the ModelSEED DB TSVs; the live checkout below
# is shared with other projects and its branch can change during a run
MSDB_DIR = os.environ.get("BIOT_MSDB_DIR") or os.path.expanduser("~/Documents/ModelSEEDDatabase/Biochemistry")

_FORMULA_RE = re.compile(r"([A-Z][a-z]?)(\d*)")


def load_compounds(msdb_dir=MSDB_DIR):
    """Return {cpd_id: row_dict} from compound_*.tsv (provenance files skipped)."""
    rows = {}
    for f in sorted(glob.glob(os.path.join(msdb_dir, "compound_*.tsv"))):
        if "provenance" in f:
            continue
        with open(f, newline="") as fh:
            r = csv.reader(fh, delimiter="\t")
            header = next(r)
            for row in r:
                if not row:
                    continue
                row = row + [""] * (len(header) - len(row))
                d = dict(zip(header, row))
                rows[d["id"]] = d
    return rows


def msdb_git_rev(msdb_dir=MSDB_DIR):
    rev_file = os.path.join(msdb_dir, "REVISION")   # pinned snapshot made by ../../run_all.sh (no .git there)
    if os.path.exists(rev_file):
        return open(rev_file).read().strip()
    try:
        return subprocess.check_output(
            ["git", "-C", msdb_dir, "log", "-1", "--format=%h %cd"], text=True
        ).strip()
    except Exception:
        return "unknown"


def parse_formula(formula):
    """'C6H12O6' -> {'C': 6, 'H': 12, 'O': 6}. Returns None for unparsable/R-group formulas."""
    if formula is None:
        return None
    f = formula.strip()
    if not f or f in ("null", "none", "*") or "R" in re.sub(r"[A-Z][a-z]", "", f) or "(" in f:
        return None
    out = {}
    pos = 0
    for m in _FORMULA_RE.finditer(f):
        if m.start() != pos:
            return None
        el, n = m.group(1), m.group(2)
        out[el] = out.get(el, 0) + (int(n) if n else 1)
        pos = m.end()
    if pos != len(f):
        return None
    return out


def compare_formulas(expected, msdb_formula, msdb_charge):
    """Compare an expected (neutral or ionic) formula with the ModelSEED formula.

    Returns (status, detail):
      'exact'              identical element counts
      'protonation_only'   non-H elements identical, H differs (ModelSEED stores the
                           major microspecies at pH 7; detail gives dH and the MS charge)
      'MISMATCH'           heavy-atom composition differs
      'unchecked'          one side could not be parsed
    """
    a = parse_formula(expected)
    b = parse_formula(msdb_formula)
    if a is None or b is None:
        return "unchecked", f"expected={expected!r} msdb={msdb_formula!r}"
    if a == b:
        return "exact", ""
    ah = {k: v for k, v in a.items() if k != "H"}
    bh = {k: v for k, v in b.items() if k != "H"}
    if ah == bh:
        dh = b.get("H", 0) - a.get("H", 0)
        return "protonation_only", f"dH={dh:+d}, msdb_charge={msdb_charge}"
    return "MISMATCH", f"expected={expected} msdb={msdb_formula}"


def carbon_count(formula):
    p = parse_formula(formula)
    return 0 if p is None else p.get("C", 0)
