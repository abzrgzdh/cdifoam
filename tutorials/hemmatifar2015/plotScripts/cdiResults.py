#!/usr/bin/env python3
"""Read the results of a cdiFoam case, merged over stages and restarts.

A case produces one directory postProcessing/cdiDiagnostics/<startTime>/ per
process run of cdiFoam: the charge, the discharge, and every run restarted from
a checkpoint (./Allrun -resume) after an interruption. This module puts them
together into one time series:

* the runs are taken in the order of their start time;
* if a run starts at a time t0 earlier than the last row of the previous one
  (it was restarted from a checkpoint older than the interruption), the rows
  of the previous runs from t0 on are dropped: the newer run supersedes them;
* Gamma_out (the outflow balance) is a plain scalar of the function object that
  is not checkpointed, so it restarts from 0 at the start time of every run;
  it is shifted so that it is continuous there. The other columns are computed from the
  checkpointed fields and are continuous as they are.

Columns of cdiDiagnostics.dat (function object cdiDiagnostics):
    t  c_out_flux/c0  c_out_area/c0  Gamma_vol  Gamma_out  Gamma_inv
    Sigma  I_ext  balance

Command line: see mergeResults.py. Self-test: ./cdiResults.py --selftest
"""

import re
import sys
from pathlib import Path

import numpy as np

NAMES = [
    "t", "c_flux", "c_area", "gamma_vol", "gamma_out", "gamma_inv",
    "sigma", "I", "balance",
]
GAMMA_OUT = NAMES.index("gamma_out")


# ---------------------------------------------------------------------------
# Small readers
# ---------------------------------------------------------------------------
def read_entry(path, key, default=None):
    """Value of 'key value;' or 'key key [dims] value;' in an OpenFOAM dict."""
    try:
        text = Path(path).read_text()
    except OSError:
        return default
    m = re.search(
        r"^\s*%s\s+(?:\w+\s+\[[^\]]*\]\s+)?([-+0-9.eE]+)\s*;" % re.escape(key),
        text,
        re.M,
    )
    return float(m.group(1)) if m else default


def read_meta(case):
    """key=value lines of <case>/case.meta (written by the study driver)."""
    meta = {}
    try:
        lines = (Path(case) / "case.meta").read_text().splitlines()
    except OSError:
        return meta
    for line in lines:
        if "=" in line and not line.lstrip().startswith("#"):
            k, v = line.split("=", 1)
            meta[k.strip()] = v.strip()
    return meta


def read_table(path, ncols=None):
    """Numeric rows of a text file; '#' lines and rows with a wrong number of
    columns (the truncated last line of a killed run) are skipped."""
    rows = []
    try:
        text = Path(path).read_text(errors="replace")
    except OSError:
        return np.empty((0, ncols or 0))
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if ncols is not None and len(parts) != ncols:
            continue
        try:
            rows.append([float(v) for v in parts])
        except ValueError:
            continue
    if not rows:
        return np.empty((0, ncols or 0))
    n = len(rows[0])
    rows = [r for r in rows if len(r) == n]
    return np.array(rows)


# ---------------------------------------------------------------------------
# Merging
# ---------------------------------------------------------------------------
def diagnostics_files(case):
    """(startTime, path) of every process run of the case, sorted by start."""
    d = Path(case) / "postProcessing" / "cdiDiagnostics"
    out = []
    for f in d.glob("*/cdiDiagnostics.dat"):
        try:
            out.append((float(f.parent.name), f))
        except ValueError:
            continue
    return sorted(out)


def merge_blocks(blocks):
    """Merge the data blocks of consecutive process runs (see module doc).

    Returns (data, restarts): data is an array with the columns NAMES and
    strictly increasing times, restarts the start time of every block after the
    first.
    """
    rows = None
    restarts = []
    for blk in blocks:
        blk = np.array(blk, dtype=float)
        if blk.size == 0:
            continue
        if rows is None:
            rows = blk
            continue
        t0 = blk[0, 0]
        # Time at which the Gamma_out counter of the new run was 0: the start
        # time of the run. Its first row is that time itself (counter 0) or
        # the end of the first step (counter > 0, the start time is one
        # step earlier).
        tz = t0
        if abs(blk[0, GAMMA_OUT]) > 1e-9 and len(blk) > 1:
            tz = t0 - (blk[1, 0] - blk[0, 0])
        if tz > rows[-1, 0]:
            base = rows[-1, GAMMA_OUT]
        else:
            base = float(np.interp(tz, rows[:, 0], rows[:, GAMMA_OUT]))
        blk[:, GAMMA_OUT] += base
        rows = np.vstack([rows[rows[:, 0] < t0], blk])
        restarts.append(t0)
    if rows is None:
        return np.empty((0, len(NAMES))), restarts
    return rows, restarts


def load_diagnostics(case):
    """Merged diagnostics of a case: dict of columns plus 'restarts' and 'files'."""
    files = diagnostics_files(case)
    blocks = [read_table(f, len(NAMES)) for _, f in files]
    data, restarts = merge_blocks(blocks)
    if not data.size:
        raise SystemExit(f"{case}: no data in postProcessing/cdiDiagnostics")
    out = {n: data[:, i] for i, n in enumerate(NAMES)}
    out["restarts"] = restarts
    out["files"] = [str(f) for _, f in files]
    return out


def write_merged(case, out=None):
    """Write the merged diagnostics of a case; returns the path."""
    d = load_diagnostics(case)
    out = Path(out) if out else Path(case) / "results" / "cdiDiagnostics.dat"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        f.write("# cdiDiagnostics of %s, merged over %d process run(s)\n"
                % (Path(case).name or str(case), len(d["files"])))
        for p in d["files"]:
            f.write("#   from %s\n" % p)
        if d["restarts"]:
            f.write("# runs after the first start at t = %s s\n"
                    % " ".join("%.12g" % t for t in d["restarts"]))
        f.write("# " + " ".join(NAMES) + "\n")
        np.savetxt(f, np.column_stack([d[n] for n in NAMES]), fmt="%.12g")
    return out


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def _selftest():
    ok = True

    def check(name, cond):
        nonlocal ok
        print("[%s] %s" % ("PASS" if cond else "FAIL", name))
        ok = ok and bool(cond)

    def block(t, gout0=0.0):
        t = np.asarray(t, float)
        b = np.zeros((len(t), len(NAMES)))
        b[:, 0] = t
        b[:, 1] = 1 - 0.5*np.exp(-t/10)            # a continuous column
        b[:, GAMMA_OUT] = gout0 + t                  # Gamma_out grows like t
        return b

    # charge 0..10, then a discharge process starting at 10: Gamma_out restarts at 0
    a = block(np.arange(0, 10.01, 1.0))
    b = block(np.arange(11, 15.01, 1.0), gout0=-10.0)    # counter restarted at 10
    d, r = merge_blocks([a, b])
    check("stage boundary: times increasing, restart recorded",
          np.all(np.diff(d[:, 0]) > 0) and r == [11.0])
    check("stage boundary: Gamma_out continuous (= t)",
          np.allclose(d[:, GAMMA_OUT], d[:, 0] - 0.0 + 0.0) or
          np.allclose(d[:, GAMMA_OUT][-5:] - d[:, GAMMA_OUT][-6:-1], 1.0))

    # a run killed at t = 12 and resumed from the checkpoint at t = 8; the
    # first row of the new run is the checkpoint time itself (counter 0)
    c1 = block(np.arange(0, 12.01, 1.0))
    c2 = block(np.arange(8, 20.01, 1.0), gout0=-8.0)
    d, r = merge_blocks([c1, c2])
    check("resume: overlap dropped, times strictly increasing, no gap",
          np.all(np.diff(d[:, 0]) > 0) and np.allclose(np.diff(d[:, 0]), 1.0))
    check("resume: Gamma_out continuous at the restart",
          np.allclose(np.diff(d[:, GAMMA_OUT]), 1.0))
    check("resume: the newer run supersedes the older one",
          d.shape[0] == 21 and r == [8.0])

    # the same, if the first row is the end of the first step (counter > 0)
    c2 = block(np.arange(9, 20.01, 1.0), gout0=-8.0)
    d, r = merge_blocks([c1, c2])
    check("resume, first row after the first step: Gamma_out continuous",
          np.allclose(np.diff(d[:, GAMMA_OUT]), 1.0) and d.shape[0] == 21)

    # truncated last line of a killed run is skipped
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp) / "x.dat"
        f.write_text("# header\n0 1 1 0 0 0 0 0 0\n1 1 1 0 0 0 0 0 0\n2 1 1 0")
        check("truncated last line skipped", read_table(f, 9).shape == (2, 9))
    return ok


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        sys.exit(0 if _selftest() else 1)
    sys.exit(__doc__)
