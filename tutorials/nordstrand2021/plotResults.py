#!/usr/bin/env python3
"""Plot and sanity-check the cdiFoam results.

Reads postProcessing/cdiDiagnostics.dat and the case dictionaries, plots the
effluent concentration, Gamma(t), Sigma(t), current, charge efficiency and
the global salt balance, and compares the end of the charge with the
equilibrium of the improved modified Donnan closure (Nordstrand & Dutta, 2022:
Eqs. 4, 5, 13, 14 at uniform c = c0 and phi_S - V = V_ext/2), solved here
independently of the C++ code.

    ./plotResults.py                      # show the figure + print the checks
    ./plotResults.py --log log.cdiFoam.adsorption --log log.cdiFoam.desorption
    ./plotResults.py --save results.png   # write the figure
    ./plotResults.py --ref reference/hemmatifar2015_fig4_experiment.csv   # overlay the experiment

A reference CSV has the columns t_star,V0.4,V0.6,V0.8,V1.0 (or just t_star,c_over_c0);
the column for V_cell = 2*VE is used unless --ref-col names another one.

The measured effluent concentration, Gamma(t) and Sigma(t) of the cell (reference/
nordstrand2021_supp_experiment.csv, from the Supplementary Information of Nordstrand & Dutta) are compared
with the run at the time it has reached (the end of the charge, or the last time of a run that was stopped
earlier) and drawn in the figure; --exp FILE uses another table of the same columns, --no-exp switches this
off. The experimental Gamma comes from the effluent (Hemmatifar et al., Eq. 21), so the like-for-like
model quantity is Gamma_out, not the volume integral Gamma_vol.

Constant/circuitProperties holds Vext = 0 while the discharge stage runs, so the voltage of the charge, which the
equilibrium lines and the experiment belong to, is then taken from the solver log (log.cdiFoam.adsorption, or
--log, or --VE). The effluent concentration is also compared with the COMSOL solution of the supplementary
information (reference/nordstrand2021_supp_model.csv, --model FILE): the charge on the common time axis, the
discharge counted from the switch of either; the experiment and that solution are drawn in the discharge too.

The comparison with the equilibrium of the closure (Gamma/Gamma_eq, Sigma/Sigma_eq at the end of the charge)
is only made when the charge has been run to its end (t_charge, 14.4 tau by default; --t-charge). A run that
was stopped earlier cannot be at equilibrium: it is reported as such, with the comparison with the
experiment, and the end-of-charge items are not judged.

Columns of cdiDiagnostics.dat:
    time  c_out_flux/c0  c_out_area/c0  Gamma_vol  Gamma_out  Gamma_inv
    Sigma  I_ext  phiE  balance  nIter  residual
(first solver version), or the 9 columns written by the function object
cdiDiagnostics (no phiE / nIter / residual; use --log for the iteration counts).
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np

# Faraday constant [C/mol]: the value of OpenFOAM v2606,
# constant::physicoChemical::F = NA*e with the defaults of etc/controlDict
# (NA = 6.022141793e23, e = 1.60218e-19), as used by cdiFoam
F = 96485.5514


# ---------------------------------------------------------------------------
# Case parameters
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


def case_parameters(case, args):
    cp = Path(case) / "constant/circuitProperties"
    edl = Path(case) / "constant/edlProperties"
    tp = Path(case) / "constant/transportProperties"
    p = dict(
        # electrode potential = half of the external (cell) voltage
        VE=0.5 * read_entry(cp, "Vext", 1.0),
        VT=read_entry(tp, "VT", 25.85e-3),
        Cm0=read_entry(edl, "Cm0", 146e6),
        E=read_entry(edl, "E", 10.0),
        alpha=read_entry(edl, "alpha", 0.0),
        De=read_entry(tp, "De", 0.95e-9),
        pm=read_entry(tp, "pm", 0.3),
        c0=read_entry(tp, "c0", 20.0),
        W=read_entry(tp, "W", 0.02),
        mtot=read_entry(tp, "mtot", 1.42e-3),
        Mw=read_entry(tp, "Mw", 74.55e-3),
        Rc=read_entry(cp, "Rc", 0.0),
        Le=0.68e-3,
        L=0.1,
    )
    for k in ("VE", "Le", "L"):
        v = getattr(args, k)
        if v is not None:
            p[k] = v
    p["tau"] = p["Le"] ** 2 / p["De"]
    p["pM"] = read_entry(tp, "pTot", 0.7) - p["pm"]       # pM of transportProperties is the expression pTot - pm
    return p


def imd_equilibrium(p, VE):
    """Equilibrium of the imD/SmD closure at c = c0 and phi_S - V = VE.

    w exp(-E/w) = c cosh(x),  q = -w tanh(x),
    x + (2F/VT) Q/(Cm0 + alpha Q^2) = VE/VT,  Q = -q,
    root on the physical branch Q <= sqrt(Cm0/alpha) (bisection).
    """
    E, Cm0, al, c0, VT = p["E"], p["Cm0"], p["alpha"], p["c0"], p["VT"]
    q_lim = np.sqrt(Cm0 / al) if al > 0 else np.inf

    def salt(lnK):
        """w with w exp(-E/w) = exp(lnK): u + ln u = ln(E/K), u = E/w."""
        if E <= 0:
            return np.exp(lnK)
        M = np.log(E) - lnK
        z = np.log(M) if M > 1 else M
        for _ in range(100):
            ez = np.exp(z)
            dz = -(ez + z - M) / (ez + 1)
            z += dz
            if abs(dz) < 1e-14 * (1 + abs(z)):
                break
        return E * np.exp(-z)

    def state(x):
        lncosh = abs(x) + np.log1p(np.exp(-2 * abs(x))) - np.log(2)
        w = salt(np.log(c0) + lncosh)
        return w, w * np.tanh(x)

    target = VE / VT
    lo, hi = 0.0, target
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        w, Q = state(mid)
        if Q > q_lim or mid + 2 * F / VT * Q / (Cm0 + al * Q * Q) > target:
            hi = mid
        else:
            lo = mid
    x = 0.5 * (lo + hi)
    w, Q = state(x)
    w0 = salt(np.log(c0))
    Ve = p["L"] * p["Le"] * p["W"]  # one electrode
    gamma = 2 * p["pm"] * Ve * (w - w0) * p["Mw"] / p["mtot"] * 1e3   # mg/g (two electrodes)
    sigma = 2 * F * Q * p["pm"] * Ve / (p["mtot"] * 1e3)             # C/g
    eff = F * (gamma / 1e3 / (p["Mw"] * 1e3)) / sigma if sigma > 0 else np.nan
    return dict(x=x, dphiD=x * VT, gamma=gamma, sigma=sigma, eff=eff, q=Q, w=w, w0=w0)


# ---------------------------------------------------------------------------
# Data
# ---------------------------------------------------------------------------
NAMES9 = [   # function object cdiDiagnostics
    "t", "c_flux", "c_area", "gamma_vol", "gamma_out", "gamma_inv",
    "sigma", "I", "balance",
]
NAMES12 = [  # first solver version (single file written by the solver)
    "t", "c_flux", "c_area", "gamma_vol", "gamma_out", "gamma_inv",
    "sigma", "I", "phiE", "balance", "nIter", "resid",
]


def load(path):
    """Diagnostics of one or more stages.

    path is the directory postProcessing/cdiDiagnostics (one sub-directory per
    start time, written by the function object) or a single data file.
    """
    path = Path(path)
    if path.is_dir():
        files = sorted(path.glob("*/cdiDiagnostics.dat"), key=lambda f: float(f.parent.name))
        starts = [float(f.parent.name) for f in files]
    else:
        files, starts = [path], []
    blocks = []
    for f in files:
        try:
            blk = np.loadtxt(f, comments="#", ndmin=2)
        except (ValueError, OSError):
            continue
        if blk.size:
            blocks.append(blk)
    if not blocks:
        sys.exit(f"no data found in {path}")
    data = np.vstack(blocks)
    names = NAMES9 if data.shape[1] == 9 else NAMES12 if data.shape[1] == 12 else None
    if names is None:
        sys.exit(f"{path}: expected 9 or 12 columns, found {data.shape[1]}")

    # Every file after the first is a separate process run against the same
    # postProcessing/cdiDiagnostics tree: either a new stage (VE changes,
    # e.g. the start of the discharge) or, now that ./Allrun -resume exists,
    # a run resumed from a checkpoint after an interruption, which does not
    # change VE. Both kinds reset GammaOut_ to 0 in the new process (it is a
    # plain scalar, not checkpointed), which is what go_offset corrects for
    # display; I is computed from the checkpointed q, p fields and is
    # continuous across either kind, so restarts (plural, every such
    # boundary) is used only to keep the spike check below from flagging
    # these rows, however many of them there are. restart/first_end/
    # go_offset (singular) still refer to the first boundary only, as
    # before, for t_charge's default and the Gamma_out display offset.
    restart = None
    first_end = None                            # last row of the first run before the restart
    go_offset = 0.0                             # Gamma_out of the first run at the restart time
    restarts = []                                # first row of every block after the first
    seg = blocks[0]                              # the block(s) read so far, trimmed of overlap
    for blk in blocks[1:]:
        t0 = blk[0, 0]
        overlap = seg[:, 0] >= t0                # startFrom latestTime repeated some rows
        seg_before = seg[~overlap] if overlap.any() else seg
        base = (
            float(np.interp(t0, seg[:, 0], seg[:, 4])) if overlap.any()
            else float(seg[-1, 4])
        )
        restarts.append(t0)
        if restart is None:
            restart = t0
            first_end = {n: seg_before[-1, i] for i, n in enumerate(names)}
            go_offset = base
        seg = blk
    _, idx = np.unique(data[::-1, 0], return_index=True)
    data = data[::-1][idx]
    out = {n: data[:, i] for i, n in enumerate(names)}
    for n in ("phiE", "nIter", "resid"):        # not written by the function object
        out.setdefault(n, np.full(len(data), np.nan))
    out["restart"] = restart
    out["restarts"] = restarts
    out["first_end"] = first_end
    out["go_offset"] = go_offset
    return out


def parse_logs(paths):
    """Outer iterations and residuals from the solver logs ('outer iters = N, residual = R')."""
    n, r = [], []
    pat = re.compile(r"outer iters = (\d+), residual = ([-+0-9.eE]+)")
    for pth in paths:
        for line in Path(pth).read_text(errors="replace").splitlines():
            m = pat.search(line)
            if m:
                n.append(int(m.group(1)))
                r.append(float(m.group(2)))
    return np.array(n), np.array(r)


def read_table(path):
    """CSV with '#' comment lines and a header row -> (names, 2-D array); an empty field is NaN."""
    lines = [l.strip() for l in Path(path).read_text().splitlines()]
    lines = [l for l in lines if l and not l.startswith("#")]
    names = [n.strip() for n in lines[0].split(",")]
    data = np.array([[float(v) if v.strip() else np.nan for v in l.split(",")] for l in lines[1:]])
    return names, data


def read_meta(path, key, default=None):
    """The value of a '# key = value' comment line of a reference table."""
    for l in Path(path).read_text().splitlines():
        m = re.match(r"#\s*%s\s*=\s*([-+0-9.eE]+)\s*$" % re.escape(key), l)
        if m:
            return float(m.group(1))
    return default


def charge_voltage_from_logs(case, logs):
    """V_cell of the charge stage from the 'voltageSource: Vext = 1 V' line that the solver prints at its start
    (the first positive one of the logs given, log.cdiFoam.adsorption or log.cdiFoam of the case)."""
    pat = re.compile(r"voltageSource: Vext = ([-+0-9.eE]+) V")
    for f in [Path(x) for x in logs] + [Path(case) / "log.cdiFoam.adsorption", Path(case) / "log.cdiFoam"]:
        try:
            with open(f, errors="replace") as fh:
                head = fh.read(300000)            # the operating point is printed at the start
        except OSError:
            continue
        for m in pat.finditer(head):
            if float(m.group(1)) > 0:
                return float(m.group(1)), f
    return None, None


def on_run_axis(t, y, t_sw_ref, t_sw_run, t_end=np.inf):
    """A reference series on the time axis of the run: the charge as it is (up to the switch of the run), the
    discharge counted from the switch (their charge lasts t_sw_ref, that of the run t_sw_run)."""
    ch = t <= min(t_sw_ref, t_sw_run)
    di = t >= t_sw_ref
    tt = np.concatenate([t[ch], [np.nan], t[di] - t_sw_ref + t_sw_run])
    yy = np.concatenate([y[ch], [np.nan], y[di]])
    keep = ~(tt > t_end)                         # not beyond the last time of the run (NaN stays: it breaks the line)
    return tt[keep], yy[keep]


def compare_with_model(d, p, model, t_sw_run, t_last):
    """[INFO] lines: the effluent concentration of the run against the COMSOL solution of the supplementary
    information, the charge on the common time axis and the discharge counted from the switch."""
    print(f"\ncomparison with the COMSOL solution of the supplementary information ({model['tag']}, "
          f"{Path(model['path']).name}, pm = {model['pm']}):")
    tc = np.arange(0.0, min(t_last, t_sw_run, model["t"][-1]), 10.0)
    if len(tc) > 10:
        dc = np.interp(tc, d["t"], d["c_flux"]) - np.interp(tc, model["t"], model["c"])
        k = int(np.argmax(np.abs(dc)))
        print(f"[INFO] charge, 0 ... {tc[-1]:.0f} s: rms(c_out/c0 difference) = {np.sqrt(np.mean(dc**2)):.3f}, "
              f"largest {dc[k]:+.3f} at t = {tc[k]:.0f} s")
        ch = d["t"] <= t_sw_run
        mc = model["t"] <= model["t_switch"]
        print(f"[INFO] lowest c_out/c0: run {d['c_flux'][ch].min():.3f} at {d['t'][ch][np.argmin(d['c_flux'][ch])]:.0f} s, "
              f"COMSOL {model['c'][mc].min():.3f} at {model['t'][mc][np.argmin(model['c'][mc])]:.0f} s")
    if t_last > t_sw_run + 20:
        sd = np.arange(0.0, min(t_last - t_sw_run, model["t"][-1] - model["t_switch"]), 10.0)
        dd = np.interp(t_sw_run + sd, d["t"], d["c_flux"]) - np.interp(model["t_switch"] + sd, model["t"], model["c"])
        k = int(np.argmax(np.abs(dd)))
        print(f"[INFO] discharge, 0 ... {sd[-1]:.0f} s after the switch: rms = {np.sqrt(np.mean(dd**2)):.3f}, "
              f"largest {dd[k]:+.3f} at {sd[k]:.0f} s")
        di = d["t"] > t_sw_run
        md = model["t"] > model["t_switch"]
        kr, km = np.argmax(d["c_flux"][di]), np.argmax(model["c"][md])
        print(f"[INFO] discharge maximum: run {d['c_flux'][di][kr]:.3f} at {d['t'][di][kr] - t_sw_run:.0f} s after the switch, "
              f"COMSOL {model['c'][md][km]:.3f} at {model['t'][md][km] - model['t_switch']:.0f} s")
    notes = []
    if model["pm"] is not None and abs(p["pm"] - model["pm"]) > 0.005:
        notes.append(f"the run has pm = {p['pm']:g}, the solution {model['pm']:g} (PARAMS=supp0575 for a like-for-like run)")
    if abs(t_sw_run - model["t_switch"]) > 1.0:
        notes.append(f"the charge of the run lasts {t_sw_run:.0f} s, theirs {model['t_switch']:.0f} s "
                     f"(T_CHARGE={model['t_switch']:.0f} T_DISCHARGE=14400 ./Allrun for the same protocol)")
    for n in notes:
        print(f"       note: {n}")


def at(d, t, key):
    return np.interp(t, d["t"], d[key])


# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", default=".", help="case directory (default .)")
    ap.add_argument("--dat", default=None,
                    help="diagnostics directory or file (default postProcessing/cdiDiagnostics)")
    ap.add_argument("--log", action="append", default=[],
                    help="solver log(s) for the outer-iteration statistics (repeatable), e.g. log.cdiFoam.adsorption")
    ap.add_argument("--VE", type=float, default=None, help="charge electrode potential = Vext/2 [V] (default: constant/circuitProperties)")
    ap.add_argument("--Le", type=float, default=None, help="electrode thickness [m] (default 0.68e-3)")
    ap.add_argument("--L", type=float, default=None, help="electrode length [m] (default 0.1)")
    ap.add_argument("--t-charge", type=float, default=None,
                    help="end of the charge stage [s] (default: start of the restarted run, else 14.4 tau)")
    ap.add_argument("--legacy-balance", action="store_true",
                    help="recompute the balance for diagnostics written by the first cdiFoam version")
    ap.add_argument("--seconds", action="store_true", help="plot against t [s] instead of t* = t De/Le^2")
    ap.add_argument("--ref", action="append", default=[], help="reference CSV to overlay on the effluent plot (repeatable)")
    ap.add_argument("--ref-col", default=None, help="column of the reference CSV (default V<2*VE>, e.g. V1.0)")
    ap.add_argument("--exp", default=None,
                    help="measured effluent, Gamma(t), Sigma(t): CSV with columns t [s], c_V<V>, Gamma_V<V>, Sigma_V<V> "
                         "(default: reference/nordstrand2021_supp_experiment.csv)")
    ap.add_argument("--no-exp", action="store_true", help="no comparison with the measured time series and the COMSOL solution")
    ap.add_argument("--model", default=None,
                    help="COMSOL solution of the supplementary information: CSV with t and c_V<V> (default: "
                         "reference/nordstrand2021_supp_model.csv)")
    ap.add_argument("--save", default=None, help="write the figure to this file")
    ap.add_argument("--no-show", action="store_true", help="do not open a window")
    args = ap.parse_args()

    case = Path(args.case)
    if args.dat:
        dat = Path(args.dat)
    elif (case / "postProcessing/cdiDiagnostics").is_dir():
        dat = case / "postProcessing/cdiDiagnostics"
    else:
        dat = case / "postProcessing/cdiDiagnostics.dat"      # first solver version
    if not dat.exists():
        sys.exit(f"{dat} not found - run the case first")

    p = case_parameters(case, args)
    ve_note = None
    if args.VE is None and p["VE"] == 0.0:
        # constant/circuitProperties holds Vext = 0 while the discharge stage runs (and after a run that did not
        # end through Allrun): the equilibrium and the experiment belong to the voltage of the charge
        v, vlog = charge_voltage_from_logs(case, args.log)
        if v is not None:
            p["VE"] = 0.5 * v
            ve_note = f"constant/circuitProperties holds Vext = 0: the charge voltage, {v:g} V, is taken from {vlog}"
        else:
            ve_note = ("constant/circuitProperties holds Vext = 0 (the discharge) and no solver log with the charge "
                       "voltage was found: pass --VE (= Vext/2 of the charge); equilibrium and experiment are not shown")
    d = load(dat)
    if args.t_charge:
        t_charge = args.t_charge
    elif d["restart"] is not None:
        t_charge = d["restart"]               # the discharge run starts here
    else:
        t_charge = 14.4 * p["tau"]
    if args.legacy_balance:
        # files written before the balance fix: Gamma_inv and Gamma_out were half-cell values
        # (and Gamma_out restarted from zero in the discharge run)
        off = np.where(d["t"] >= (d["restart"] if d["restart"] is not None else np.inf), d["go_offset"], 0.0)
        d["gamma_out"] = 2 * (d["gamma_out"] + off)
        d["gamma_inv"] = 2 * d["gamma_inv"]
        d["balance"] = d["gamma_vol"] + d["gamma_inv"] - d["gamma_out"]
    eq = imd_equilibrium(p, p["VE"])

    here = Path(__file__).resolve().parent
    exp = None                                  # measured time series at V_cell = 2 VE: t, c/c0, Gamma, Sigma
    exp_path = Path(args.exp) if args.exp else here / "reference/nordstrand2021_supp_experiment.csv"
    vtag = f"V{2 * p['VE']:.1f}"
    if not args.no_exp and p["VE"] > 0 and exp_path.is_file():
        en, et = read_table(exp_path)
        if all(f"{k}_{vtag}" in en for k in ("c", "Gamma", "Sigma")):
            exp = dict(path=exp_path, tag=vtag, t=et[:, 0], t_switch=read_meta(exp_path, "t_switch", 7500.0),
                       **{k: et[:, en.index(f"{k}_{vtag}")] for k in ("c", "Gamma", "Sigma")})
        elif args.exp:
            sys.exit(f"{exp_path}: no columns c_{vtag}, Gamma_{vtag}, Sigma_{vtag}")
    model = None                                # COMSOL solution of the supplementary information: t, c/c0
    model_path = Path(args.model) if args.model else here / "reference/nordstrand2021_supp_model.csv"
    if not args.no_exp and p["VE"] > 0 and model_path.is_file():
        mn, mt = read_table(model_path)
        if f"c_{vtag}" in mn:
            model = dict(path=model_path, tag=vtag, t=mt[:, 0], c=mt[:, mn.index(f"c_{vtag}")],
                         t_switch=read_meta(model_path, "t_switch", 7500.0), pm=read_meta(model_path, "pm"))
        elif args.model:
            sys.exit(f"{model_path}: no column c_{vtag}")
    t_sw_run = d["restart"] if d["restart"] is not None else t_charge   # switch to the discharge of the run

    scale = 1.0 if args.seconds else 1.0 / p["tau"]
    xlabel = "t [s]" if args.seconds else r"$t^* = t\,D_e/L_e^2$"
    x = d["t"] * scale
    xc = t_charge * scale

    # charge efficiency  Lambda = F * (mol salt) / (charge) = F*Gamma/(Mw*Sigma)
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = F * (d["gamma_vol"] / 1e3 / (p["Mw"] * 1e3)) / d["sigma"]
    eff[d["sigma"] < 0.02 * np.max(d["sigma"])] = np.nan     # undefined when (almost) no charge is stored
    eff[d["t"] > t_charge] = np.nan                           # defined for the charging process only

    # ---- checks -----------------------------------------------------------
    print(f"tau = Le^2/De = {p['tau']:.1f} s;  VE = {p['VE']} V (V_cell = {2*p['VE']} V), Rc = {p['Rc']} ohm")
    if ve_note:
        print(f"note: {ve_note}")
    print(f"equilibrium of the closure (E = {p['E']:g} mol/m3, Cm0 = {p['Cm0']:.4g} F/m3, alpha = {p['alpha']:g}): "
          f"dphi_D = {eq['dphiD']*1e3:.1f} mV, q = {eq['q']:.1f} mol/m3, "
          f"Gamma = {eq['gamma']:.2f} mg/g, Sigma = {eq['sigma']:.2f} C/g, charge efficiency = {eq['eff']:.3f}")
    print()

    ok = True

    def report(name, passed, text):
        nonlocal ok
        ok &= bool(passed)
        print(f"[{'PASS' if passed else 'FAIL'}] {name}: {text}")

    eq0 = imd_equilibrium(p, p["VE"])
    report("response", np.max(d["gamma_vol"]) > 0.01 * eq0["gamma"],
           f"max Gamma_vol = {np.max(d['gamma_vol']):.3g} mg/g (a charge at VE = {p['VE']} V should reach about "
           f"{eq0['gamma']:.1f}); if ~0 check Vext in constant/circuitProperties")
    finite = all(
        np.all(np.isfinite(v))
        for k, v in d.items()
        if k not in ("restart", "first_end", "go_offset") and not np.all(np.isnan(v))   # skip absent columns
    )
    report("finite values", finite, "no NaN/Inf in the diagnostics")

    scaleG = max(np.max(np.abs(d["gamma_vol"])), 1e-3)     # floor: roundoff is not an error
    berr = np.max(np.abs(d["balance"])) / scaleG
    report("global salt balance", berr < 1e-4,
           f"max |Gamma_vol + Gamma_inv - Gamma_out| = {berr*100:.4f} % of the largest Gamma (limit 0.01 %)")

    # a single-point outlier of the current (beyond both neighbours by more
    # than 30 %) means that a diagnostic used a wrong time step, e.g. at a
    # change of deltaTSchedule. Every row where a new process run starts
    # (d["restarts"], set by load(); a new stage such as the onset of the
    # discharge, or a run resumed with ./Allrun -resume) is excluded: I is
    # expected to jump there (a stage change) or stay smooth (a mere
    # resume), but never to look like a single-step artifact one way or the
    # other, so neither kind should be flagged by this check
    tt, ii, restarts = d["t"], d["I"], d["restarts"]
    spikes = []
    for k in range(1, len(ii) - 1):
        if any(abs(tt[k] - r) < 1e-6 * max(abs(r), 1) for r in restarts):
            continue
        nb = 0.5 * (ii[k - 1] + ii[k + 1])
        if (
            (ii[k] - ii[k - 1]) * (ii[k] - ii[k + 1]) > 0
            and abs(ii[k] - nb) > 0.3 * abs(nb)
        ):
            spikes.append(k)
    report("current without single-step spikes", not spikes,
           "none" if not spikes else
           f"{len(spikes)} at t* = " + ", ".join(f"{tt[k] / p['tau']:.3f}" for k in spikes[:6]))

    nit, res = parse_logs(args.log) if args.log else (d["nIter"][~np.isnan(d["nIter"])], d["resid"][~np.isnan(d["resid"])])
    if len(nit):
        nOuter = 30                                      # default of cdiControl
        fvs = case / "system/fvSolution"
        if fvs.is_file():
            m = re.search(r"^\s*nOuter\s+(\d+)\s*;", fvs.read_text(), re.M)
            if m:
                nOuter = int(m.group(1))
        hit = np.mean(nit >= nOuter) * 100
        report("outer iterations", hit < 1.0,
               f"max {int(nit.max())}, mean {nit.mean():.1f}; steps at the {nOuter}-iteration cap: {hit:.1f} %")
    else:
        print("[ -- ] outer iterations: pass the solver log(s) with --log to check them")

    i_end = np.searchsorted(d["t"], t_charge, side="right") - 1
    t_last = d["t"][-1]
    # the charge has been run to its end: the discharge run has started (restart) or the last time is t_charge
    # (one time step of tolerance). Before that the cell is not at equilibrium and Gamma/Gamma_eq, Sigma/Sigma_eq
    # below 1 say nothing about the model
    charge_done = d["restart"] is not None or t_last >= t_charge - 2.0
    if i_end >= 0 and not charge_done:
        print(f"\nthe run stopped at t = {t_last:.0f} s = {t_last / p['tau']:.1f} tau, {100 * t_last / t_charge:.1f} % of the "
              f"charge (t_charge = {t_charge:.0f} s = {t_charge / p['tau']:.1f} tau):")
        print(f"[ -- ] end of charge: not reached, the comparison with the equilibrium of the closure "
              f"(Gamma_eq = {eq['gamma']:.2f} mg/g, Sigma_eq = {eq['sigma']:.2f} C/g) is not made")
        print(f"       now Gamma_vol = {d['gamma_vol'][-1]:.2f} mg/g, Sigma = {d['sigma'][-1]:.2f} C/g, "
              f"charge efficiency {eff[-1]:.3f} (closure {eq['eff']:.3f})")
    if i_end >= 0 and charge_done:
        if d["first_end"] is not None:            # state just before the restart
            fe = d["first_end"]
            te, g, s = fe["t"], fe["gamma_vol"], fe["sigma"]
            e = F * (g / 1e3 / (p["Mw"] * 1e3)) / s if s > 0 else float("nan")
        else:
            te, g, s, e = d["t"][i_end], d["gamma_vol"][i_end], d["sigma"][i_end], eff[i_end]
        print(f"\nend of charge (t = {te:.0f} s = {te/p['tau']:.1f} tau):")
        # A cell must not be above the equilibrium of the closure, and it is either at it or still charging. How far it
        # has got in 14.4 tau is the kinetics (pm, the diffusion into the electrode), not a check of the code: the
        # COMSOL solution of the supplementary information is at about 70 % of it at that time
        def rise(key):                              # relative rise over the last 5 % of the charge
            a0, a1 = np.interp([0.95 * te, te], d["t"], d[key])
            return (a1 - a0) / max(abs(a1), 1e-12)
        rg, rs = rise("gamma_vol"), rise("sigma")
        for name, val, ref, unit, r in (("Gamma_vol / Gamma_eq", g, eq["gamma"], "mg/g", rg), ("Sigma / Sigma_eq", s, eq["sigma"], "C/g", rs)):
            frac = val / ref
            ok_r = frac <= 1.02 and (frac >= 0.98 or r > 0.005)
            tail = "at equilibrium" if frac >= 0.98 else f"still rising, {100 * r:.1f} % in the last 5 % of the charge" if r > 0.005 else "not rising: stalled below the equilibrium"
            report(name, ok_r, f"{val:.2f} / {ref:.2f} {unit} = {frac:.3f} ({tail})")
        rising = max(rg, rs) > 0.005
        report("charge efficiency", (e - eq["eff"]) < 0.05 and (abs(e - eq["eff"]) < 0.05 or rising),
               f"{e:.3f} vs equilibrium {eq['eff']:.3f}")
        print("      (ratios below 1 that still rise are not a failure: the cell is still charging;"
              " ratios above 1 are, and so is a charge that stops below 1)")

    ch = d["t"] <= t_charge
    if ch.any():
        k = np.argmin(d["c_flux"][ch])
        print(f"\nmin c_out/c0 during charge: {d['c_flux'][ch][k]:.3f} at t* = {d['t'][ch][k]/p['tau']:.2f}")
        if exp is not None:
            ke = np.argmin(exp["c"][exp["t"] <= t_charge])
            print(f"      experiment ({exp['tag']}): {exp['c'][ke]:.3f} at t* = {exp['t'][ke] / p['tau']:.2f}"
                  f"   (model / experiment = {d['c_flux'][ch][k] / exp['c'][ke]:.2f}; the depth of the dip is set by pm)")
    if exp is not None and ch.any():
        tc = min(t_last, t_charge)
        fin = np.isfinite(exp["Gamma"]) & np.isfinite(exp["Sigma"])
        te = min(tc, exp["t"][fin][-1])             # Gamma(t) and Sigma(t) of the experiment end at 2 h
        gm, gv, sm = at(d, te, "gamma_out"), at(d, te, "gamma_vol"), at(d, te, "sigma")
        ge, se = np.interp(te, exp["t"], exp["Gamma"]), np.interp(te, exp["t"], exp["Sigma"])
        print(f"\ncomparison with the experiment ({exp['tag']}, {Path(exp['path']).name}) at t = {te:.0f} s = {te / p['tau']:.1f} tau"
              f"{'' if charge_done else ' (last time of the run)'}:")
        print(f"[INFO] Gamma_out: model {gm:.2f} / experiment {ge:.2f} mg/g = {gm / ge:.2f}   (Gamma_vol {gv:.2f}, the salt in the cell, is not measured)")
        print(f"[INFO] Sigma:     model {sm:.2f} / experiment {se:.2f} C/g  = {sm / se:.2f}")
        print(f"[INFO] equilibrium of the closure / experiment at the end of the 2 h charge: "
              f"Gamma {eq['gamma']:.2f} / {exp['Gamma'][fin][-1]:.2f}, Sigma {eq['sigma']:.2f} / {exp['Sigma'][fin][-1]:.2f}"
              f" (the 2 h values of the second cycle: close to, not the same as, the equilibrium dots of Fig. 6)")
    dis = d["t"] > t_charge
    if dis.any():
        k = np.argmax(d["c_flux"][dis])
        print(f"max c_out/c0 during discharge: {d['c_flux'][dis][k]:.3f} at t* = {d['t'][dis][k]/p['tau']:.2f}")
        if exp is not None:
            xd = (exp["t"] >= exp["t_switch"]) & np.isfinite(exp["c"])
            ke = np.argmax(exp["c"][xd])
            print(f"      experiment ({exp['tag']}): {exp['c'][xd][ke]:.3f} at {exp['t'][xd][ke] - exp['t_switch']:.0f} s after the switch; "
                  f"the run: {d['t'][dis][k] - t_sw_run:.0f} s after the switch")
    if model is not None:
        compare_with_model(d, p, model, t_sw_run, t_last)
    print(f"max current {np.max(np.abs(d['I'])):.3f} A (limited by Rc = {p['Rc']} ohm if > 0)")
    print("\nOverall:", "PASS" if ok else "CHECK THE FAILED ITEMS",
          "" if charge_done or i_end < 0 else "(the charge was not run to its end: the end-of-charge items were not judged)")

    # ---- figure -----------------------------------------------------------
    import matplotlib

    if args.no_show or args.save:
        matplotlib.use("Agg") if args.no_show else None
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 3, figsize=(14, 7.5), constrained_layout=True)
    ax = ax.ravel()

    a = ax[0]
    a.plot(x, d["c_flux"], label="flux-weighted")
    a.plot(x, d["c_area"], "--", lw=1, label="area average")
    marks = ["k.", "kx", "k+"]
    for n, rf in enumerate(args.ref):
        names, tab = read_table(rf)
        col = args.ref_col or f"V{2 * p['VE']:.1f}"
        if col not in names:
            col = names[1]
        rx = tab[:, 0] * (p["tau"] if args.seconds else 1.0)
        label = Path(rf).stem.replace("hemmatifar2015_", "").replace("_", " ") + f" ({col})"
        a.plot(rx, tab[:, names.index(col)], marks[n % len(marks)], ms=3, alpha=0.7, label=label)
    if model is not None:
        mx, my = on_run_axis(model["t"], model["c"], model["t_switch"], t_sw_run, t_last)
        a.plot(mx * scale, my, "--", color="tab:red", lw=1, alpha=0.7,
               label=f"COMSOL, supp. info" + (f" (pm {model['pm']:g})" if model["pm"] is not None else ""))
    if exp is not None:
        ex, ey = on_run_axis(exp["t"], exp["c"], exp["t_switch"], t_sw_run, t_last)
        a.plot(ex * scale, ey, "k-", lw=1, alpha=0.6, label=f"experiment ({exp['tag']}, supp. info)")
    a.axvline(xc, color="gray", ls=":")
    a.set_ylabel(r"$c_{out}/c_0$")
    a.set_title("effluent concentration")
    a.legend()

    a = ax[1]
    a.plot(x, d["gamma_vol"], label=r"$\Gamma$ (micropores)")
    a.plot(x, d["gamma_out"], "--", label=r"$\Gamma$ (outflow balance)")
    if exp is not None:
        a.plot(exp["t"] * scale, exp["Gamma"], "k-", lw=1, alpha=0.6, label="experiment")
    a.axhline(eq["gamma"], color="gray", ls="-.", lw=1, label="equilibrium of the closure")
    a.axvline(xc, color="gray", ls=":")
    a.set_ylabel("mg/g")
    a.set_title("adsorbed salt")
    a.legend(loc="center right", fontsize=8)

    a = ax[2]
    a.plot(x, d["sigma"], label="model")
    if exp is not None:
        a.plot(exp["t"] * scale, exp["Sigma"], "k-", lw=1, alpha=0.6, label="experiment")
    a.axhline(eq["sigma"], color="gray", ls="-.", lw=1, label="equilibrium of the closure")
    a.axvline(xc, color="gray", ls=":")
    a.set_ylabel("C/g")
    a.set_title(r"transferred charge $\Sigma$")
    a.legend()

    a = ax[3]
    a.plot(x, d["I"])
    a.axhline(0, color="k", lw=0.5)
    a.axvline(xc, color="gray", ls=":")
    a.set_ylabel("A")
    a.set_title("external current")
    a.set_yscale("symlog", linthresh=1e-4)

    a = ax[4]
    a.plot(x, eff)
    a.axhline(eq["eff"], color="gray", ls="-.", lw=1, label="equilibrium of the closure")
    a.axvline(xc, color="gray", ls=":")
    a.set_ylim(0, 1.05)
    a.set_title(r"charge efficiency $\Lambda = F\Gamma/(M_w\Sigma)$")
    a.legend()

    a = ax[5]
    a.plot(x, d["balance"], label="balance")
    a.plot(x, d["gamma_inv"], "--", lw=1, label=r"$\Gamma_{inv}$ (gap + macropores)")
    a.axvline(xc, color="gray", ls=":")
    a.set_ylabel("mg/g")
    a.set_title(r"$\Gamma_{vol}+\Gamma_{inv}-\Gamma_{out}$ (should be $\approx 0$)")
    a.legend()

    for a in ax:
        a.set_xlabel(xlabel)
        a.grid(alpha=0.3)

    if args.save:
        fig.savefig(args.save, dpi=200)
        print(f"figure written to {args.save}")
    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
