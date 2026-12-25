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

Also here: the quantities of interest (QoI) of a case, used by studySummary.py.
Times are normalised with tau = Le^2/De (486.7 s), t* = t/tau.

Command line: see mergeResults.py and studySummary.py. Self-test:
./cdiResults.py --selftest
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
# Case information, logs, profiles
# ---------------------------------------------------------------------------
def case_info(case):
    """Parameters of a case needed to normalise its results."""
    case = Path(case)
    tp = case / "constant" / "transportProperties"
    cp = case / "system" / "caseParameters.H"
    De = read_entry(tp, "De", 0.95e-9)
    Le = read_entry(cp, "electrodeThickness", 0.68) * 1e-3          # [mm] -> [m]
    half_gap = read_entry(cp, "halfSpacerThickness", 0.4) * 1e-3    # [mm] -> [m]
    return dict(
        De=De,
        Le=Le,
        half_gap=half_gap,
        c0=read_entry(tp, "c0", 20.0),
        tau=Le**2/De,
        meta=read_meta(case),
    )


def log_stats(case):
    """Statistics of the solver logs log.cdiFoam.* of a case (all attempts).

    The step lines of cdiFoam look like
        outer iters = 4, residual = 1.6e-05 (c ..., V ..., phiE ...), phiE = ... V, I = ... A, clock = 7 s, converged = 1
    The wall-clock time of a log is its last "clock" (the clock restarts with
    every process run); a "ClockTime" line of the time loop is used as well if
    there is one.
    """
    case = Path(case)
    steps = unconv = 0
    iters = []
    clock = 0.0
    pat = re.compile(r"outer iters = (\d+), residual = [-+0-9.eE]+.*converged = ([01])")
    for log in sorted(case.glob("log.cdiFoam.*")):
        last_clock = 0.0
        for line in log.read_text(errors="replace").splitlines():
            m = pat.search(line)
            if m:
                steps += 1
                iters.append(int(m.group(1)))
                unconv += m.group(2) == "0"
                # the step line carries the wall-clock time of the run so far
                mc = re.search(r"clock = ([0-9.]+) s", line)
                if mc:
                    last_clock = max(last_clock, float(mc.group(1)))
                continue
            m = re.search(r"ClockTime = ([0-9.]+) s", line)
            if m:
                last_clock = float(m.group(1))
        clock += last_clock
    cells = None
    try:
        for line in (case / "log.checkMesh").read_text(errors="replace").splitlines():
            m = re.match(r"\s*cells:\s+(\d+)", line)
            if m:
                cells = int(m.group(1))
                break
    except OSError:
        pass
    return dict(
        steps=steps,
        unconverged=unconv,
        mean_iters=float(np.mean(iters)) if iters else float("nan"),
        max_iters=max(iters) if iters else 0,
        wall_s=clock,
        cells=cells,
    )


def sample_times(case):
    """(time, directory) of the profile samples, sorted by time."""
    d = Path(case) / "postProcessing" / "sampleMidline"
    out = []
    for s in d.glob("*"):
        if s.is_dir():
            try:
                out.append((float(s.name), s))
            except ValueError:
                pass
    return sorted(out)


def profile(case, t, tol=60.0):
    """Profile across the cell at x = L/2 at the sample time nearest to t [s].

    Returns (y, {field: values}, t_sample) or None if there is no sample within
    tol [s]. The file name lists the fields (sorted): midLine_V_VD_c_cmCounter.xy
    """
    times = sample_times(case)
    if not times:
        return None
    ts = np.array([x for x, _ in times])
    i = int(np.argmin(np.abs(ts - t)))
    if abs(ts[i] - t) > tol:
        return None
    for f in sorted(times[i][1].glob("midLine_*.xy")):
        fields = f.stem[len("midLine_"):].split("_")
        a = read_table(f, 1 + len(fields))
        if a.size:
            return a[:, 0], {n: a[:, 1 + k] for k, n in enumerate(fields)}, ts[i]
    return None


def front_position(y, cm, y_if, Le, level=20.0, skip=0.06):
    """Position of the micropore charging front in the electrode, as a fraction
    of the electrode thickness from the gap interface: first crossing of
    `level` of the micropore counterion concentration going from the interface
    to the collector (0 = no charged region, 1 = all above `level`). cm and
    level must be in the same unit; level 20 is for cm/c0 (about 30 at the
    interface and 10 at the collector at t* = 1 to 4, SI Fig. S4). The first
    `skip` of the thickness next to the interface is left out: the sampled
    cmCounter is blended with its value in the gap (0) there, as in
    plotProfiles.py."""
    sel = y >= y_if + skip*Le
    yy, cc = y[sel], cm[sel]
    if len(yy) < 2:
        return float("nan")
    if cc[0] < level:
        return 0.0
    below = np.nonzero(cc < level)[0]
    if len(below) == 0:
        return 1.0
    j = below[0]
    yf = yy[j - 1] + (level - cc[j - 1])*(yy[j] - yy[j - 1])/(cc[j] - cc[j - 1])
    return float((yf - y_if)/Le)


def profile_front(case, tstar, info=None):
    """front_position at t* = tstar from the profile of the case (NaN if there is
    none). The sampled cmCounter is in mol/m3: it is divided by c0."""
    info = info or case_info(case)
    pr = profile(case, tstar*info["tau"])
    if not pr or "cmCounter" not in pr[1]:
        return float("nan")
    return front_position(pr[0], pr[1]["cmCounter"]/info["c0"], info["half_gap"], info["Le"])


# ---------------------------------------------------------------------------
# Quantities of interest
# ---------------------------------------------------------------------------
def switch_time(d, meta):
    """End of the charge [s], or None if the run contains only a charge."""
    t = d["t"]
    if meta.get("CHARGE_ONLY") == "1":
        return None                 # the run stops at the end of the charge
    if meta.get("T_CHARGE"):
        tsw = float(meta["T_CHARGE"])
    else:
        # The current changes sign when the cell is short-circuited. The end of
        # the charge is the last row before that: the first row with a negative
        # current is already a time step into the discharge, where the stored
        # salt falls quickly.
        I = d["I"]
        k = int(np.argmax(np.abs(I)))
        neg = np.nonzero(I[k:] < -0.01*abs(I[k]))[0]
        if len(neg) == 0:
            return None
        tsw = t[k + neg[0] - 1]
    return tsw if tsw < t[-1] - 1e-6*max(t[-1], 1.0) else None


def case_qoi(case):
    """Quantities of interest of one case (dict name -> float, NaN if absent).

    c_*      flux-weighted outlet concentration c_out/c0
    gamma_*  Gamma_vol [mg/g] (salt stored in the micropores)
    sigma_*  Sigma [C/g], I_ts* current [A] at t* = 0.01, 0.05, 0.2, 1
    *_tsN    at t* = N;  *_end_charge at the end of the charge
    c_peak_dis  maximum of c_out/c0 after the short circuit
    front_tsN   position of the micropore front (see front_position) at t* = N
    cmin_prof_ts1  minimum of c/c0 across the cell at t* = 1 (starvation)
    balance_max  maximum |global salt balance|
    """
    info = case_info(case)
    d = load_diagnostics(case)
    tau, nan = info["tau"], float("nan")
    t = d["t"]

    def at(key, tstar):
        ts = tstar*tau
        return float(np.interp(ts, t, d[key])) if ts <= t[-1] else nan

    tsw = switch_time(d, info["meta"])
    t_end_charge = tsw if tsw is not None else t[-1]
    ch = t <= t_end_charge
    q = {}

    i = int(np.argmin(d["c_flux"][ch]))
    q["c_min"] = float(d["c_flux"][ch][i])
    q["tstar_c_min"] = float(t[ch][i]/tau)
    for n in (1, 2, 5):
        q[f"c_ts{n}"] = at("c_flux", n)
    q["c_end_charge"] = float(np.interp(t_end_charge, t, d["c_flux"]))
    for n in (1, 5):
        q[f"gamma_ts{n}"] = at("gamma_vol", n)
    q["gamma_end_charge"] = float(np.interp(t_end_charge, t, d["gamma_vol"]))
    q["sigma_end_charge"] = float(np.interp(t_end_charge, t, d["sigma"]))
    # The current at fixed times. Its peak is the first time step, whose value
    # depends on the time step (the current is limited by Rc at t = 0), so the
    # peak is not a quantity to compare between time steps.
    for n, tag in ((0.01, "0p01"), (0.05, "0p05"), (0.2, "0p2"), (1, "1")):
        q[f"I_ts{tag}"] = at("I", n)

    if tsw is not None:
        dis = t > tsw
        i = int(np.argmax(d["c_flux"][dis]))
        q["c_peak_dis"] = float(d["c_flux"][dis][i])
        q["tstar_c_peak_dis"] = float((t[dis][i] - tsw)/tau)   # since the short circuit
        q["gamma_end"] = float(d["gamma_vol"][-1])
        q["c_end"] = float(d["c_flux"][-1])
    else:
        for n in ("c_peak_dis", "tstar_c_peak_dis", "gamma_end", "c_end"):
            q[n] = nan
    q["balance_max"] = float(np.max(np.abs(d["balance"])))

    for n in (2, 4):
        q[f"front_ts{n}"] = nan
    q["cmin_prof_ts1"] = nan
    for n in (2, 4):
        q[f"front_ts{n}"] = profile_front(case, n, info)
    pr = profile(case, tau)
    if pr and "c" in pr[1]:
        sel = pr[0] >= info["half_gap"]
        q["cmin_prof_ts1"] = float(np.min(pr[1]["c"][sel])/info["c0"])
    return q


def curve_difference(case, ref, key="c_flux", n=4000):
    """(rms, max) difference of the outlet concentration curves of two cases over
    their common time range."""
    a, b = load_diagnostics(case), load_diagnostics(ref)
    tmax = min(a["t"][-1], b["t"][-1])
    tt = np.linspace(0.0, tmax, n)
    df = np.interp(tt, a["t"], a[key]) - np.interp(tt, b["t"], b[key])
    return float(np.sqrt(np.mean(df**2))), float(np.max(np.abs(df)))


def profile_difference(case, ref, tstar, field):
    """RMS difference of a profile across the cell (field/c0 for c, else raw) of
    two cases at the same t*; NaN if a profile is missing."""
    ia, ib = case_info(case), case_info(ref)
    pa, pb = profile(case, tstar*ia["tau"]), profile(ref, tstar*ib["tau"])
    if not pa or not pb or field not in pa[1] or field not in pb[1]:
        return float("nan")
    sel = pb[0] >= ib["half_gap"]
    ya, yb = pa[0], pb[0][sel]
    scale = ia["c0"] if field in ("c", "cmCounter") else 1.0
    va = np.interp(yb, ya, pa[1][field])/scale
    vb = pb[1][field][sel]/scale
    return float(np.sqrt(np.mean((va - vb)**2)))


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

    # charging front of the micropores: profile of a real case layout, with the
    # sampled cmCounter in mol/m3 (c0 = 20): 600 at the interface falling
    # linearly to 200 at the collector -> level 20*c0 = 400 at half the electrode
    import tempfile as _tf
    with _tf.TemporaryDirectory() as tmp:
        case = Path(tmp)
        (case / "constant").mkdir()
        (case / "constant/transportProperties").write_text("De 0.95e-09;\nc0 20;\n")
        tau = case_info(case)["tau"]
        d = case / "postProcessing/sampleMidline/960"
        d.mkdir(parents=True)
        y = np.linspace(1e-6, 1.079e-3, 432)
        s = (y - 0.4e-3)/0.68e-3                      # position in the electrode
        # the sample is blended with the gap value (0) within 3 % of the interface
        cm = np.where(y < 0.4e-3, 0.0, (600 - 400*s)*np.minimum(1.0, s/0.03))
        np.savetxt(d / "midLine_V_VD_c_cmCounter.xy",
                   np.column_stack([y, 0*y, 0*y, 0*y + 20, cm]))
        f = profile_front(case, 960/tau)
        check("front position: half of the electrode for cmCounter in mol/m3 (%.3f)" % f,
              abs(f - 0.5) < 0.01)
        check("front position: no sample near t* -> NaN",
              np.isnan(profile_front(case, 5.0)))

    # end of the charge found from the sign of the current: the last row of the
    # charge, not the first row of the discharge
    t_ = np.arange(0.0, 11.0)
    I_ = np.where(t_ <= 5, 0.1, -0.05)
    dd = {"t": t_, "I": I_}
    check("switch time: last charge row (t = 5), not the first discharge row",
          switch_time(dd, {}) == 5.0)
    check("switch time: charge-only run has none", switch_time({"t": t_, "I": 0.1 + 0*t_}, {}) is None)
    check("switch time: CHARGE_ONLY in case.meta has none",
          switch_time(dd, {"CHARGE_ONLY": "1"}) is None)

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
