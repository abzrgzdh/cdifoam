#!/usr/bin/env python3
"""Summary of the verification studies of a run directory (../Allrun).

    studySummary.py RUN_DIR                    # every study found in RUN_DIR
    studySummary.py RUN_DIR --study timeStep   # one study
    studySummary.py RUN_DIR --ref meshX.2      # another reference case
    studySummary.py RUN_DIR --qoi c_min,gamma_end_charge
    studySummary.py --selftest

The cases of a study are the sub-directories of RUN_DIR whose case.meta has
STUDY=<study>. A case whose case.meta has ALIAS=<other case> was not run again
because another case has the same parameters (the driver does this for the
baseline, which belongs to every study); its results are those of <other case>.

    study      varies        reference case        h of the GCI
    outerTol   OUTER_TOL     smallest tolerance    OUTER_TOL
    timeStep   DT_FACTOR     smallest factor       DT_FACTOR
    meshX      X_REFINE      largest factor        cells^(-1)   (1/factor without checkMesh log)
    meshY      Y_REFINE      largest factor        cells^(-1)
    mesh       REFINE        largest factor        cells^(-1/2)

For every case it prints the quantities of interest (cdiResults.case_qoi), the
number of time steps, of steps that stopped at nOuter without converging and the
wall-clock time, and the difference to the reference case: of each quantity, of
the outlet concentration curve over the whole run (RMS and maximum) and of the
profiles across the cell. The mesh and time-step studies also get the grid
convergence index of Celik et al., J. Fluids Eng. 130 (2008) 078001 (for the outer
tolerance with h = OUTER_TOL: the observed order of the convergence of a quantity
with the tolerance and an estimate of what is left at the reference): the
observed order p, the extrapolated value, the approximate relative error e_a,
the GCI of the fine grid (safety factor 1.25) and the asymptotic-range check
GCI32/(r^p GCI21) (about 1) from the three finest cases; with four or more
cases also p of the next triple.

Files written to RUN_DIR: summary.<study>.csv (one row per case) and
gci.<study>.csv (one row per quantity).
"""

import argparse
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cdiResults as R  # noqa: E402

# study -> (meta key of the varied parameter, dimension of the refinement or
# None, use cells for h)
STUDIES = {
    "outerTol": ("OUTER_TOL", "tol"),
    "timeStep": ("DT_FACTOR", "dt"),
    "meshX": ("X_REFINE", 1),
    "meshY": ("Y_REFINE", 1),
    "mesh": ("REFINE", 2),
}

NAN = float("nan")


# ---------------------------------------------------------------------------
# Grid convergence index (Celik et al. 2008)
# ---------------------------------------------------------------------------
def gci(phi, h, Fs=1.25):
    """Observed order and GCI from three solutions, ordered fine, medium, coarse.

    phi: values; h: representative grid sizes (fine < medium < coarse).
    """
    f1, f2, f3 = (float(x) for x in phi)
    h1, h2, h3 = (float(x) for x in h)
    r21, r32 = h2/h1, h3/h2
    out = dict(r21=r21, r32=r32, p=NAN, ext21=NAN, ea21=NAN, eext21=NAN,
               gci21=NAN, gci32=NAN, asym=NAN, note="")
    e21, e32 = f2 - f1, f3 - f2
    scale = max(abs(f1), abs(f2), abs(f3))
    if not np.isfinite([f1, f2, f3]).all():
        out["note"] = "missing value"
        return out
    if scale == 0 or abs(e21) <= 1e-12*scale or abs(e32) <= 1e-12*scale:
        out["note"] = "no change (converged to round-off)"
        return out
    ratio = e32/e21
    if abs(ratio) < 1:
        out["note"] = "diverging (|e32| < |e21|)"
        return out
    s = math.copysign(1.0, ratio)
    if s < 0:
        out["note"] = "oscillatory"
    p = abs(math.log(abs(ratio)))/math.log(r21)
    for _ in range(200):
        a, b = r21**p - s, r32**p - s
        if a <= 0 or b <= 0:
            out["note"] = (out["note"] + " no fixed point").strip()
            return out
        pn = abs(math.log(abs(ratio)) + math.log(a/b))/math.log(r21)
        if abs(pn - p) < 1e-10:
            p = pn
            break
        p = pn
    if p < 1e-6:
        out["note"] = (out["note"] + " p = 0").strip()
        return out
    out["p"] = p
    out["ext21"] = (r21**p*f1 - f2)/(r21**p - 1)
    out["ea21"] = abs((f1 - f2)/f1) if f1 != 0 else NAN
    out["eext21"] = abs((out["ext21"] - f1)/out["ext21"]) if out["ext21"] != 0 else NAN
    out["gci21"] = Fs*out["ea21"]/(r21**p - 1)
    ea32 = abs((f2 - f3)/f2) if f2 != 0 else NAN
    out["gci32"] = Fs*ea32/(r32**p - 1)
    if out["gci21"] not in (0.0, NAN):
        out["asym"] = out["gci32"]/(r21**p*out["gci21"])
    return out


# ---------------------------------------------------------------------------
# Discovery
# ---------------------------------------------------------------------------
def find_cases(run_dir):
    cases = []
    for d in sorted(Path(run_dir).iterdir()):
        if d.is_dir() and (d / "case.meta").is_file():
            cases.append(d)
    return cases


def status(case):
    case = data_dir(case)
    if (case / ".done").exists():
        return "done"
    n = len(R.diagnostics_files(case))
    return "partial" if n else "pending"


def data_dir(case):
    """Directory with the results of a case: the case itself, or the case its
    case.meta names with ALIAS."""
    alias = R.read_meta(case).get("ALIAS")
    if alias and (case.parent / alias).is_dir():
        return case.parent / alias
    return case


def solver_shas(case):
    """Checksums of the solver binaries that ran the case (build.info, written by
    the driver before every process run); empty if there is no build.info."""
    shas = []
    try:
        for line in (data_dir(case) / "build.info").read_text().splitlines():
            if line.startswith("SOLVER_SHA="):
                shas.append(line.split("=", 1)[1].strip())
    except OSError:
        pass
    return shas


def target_end_time(case):
    """The end time the run was asked for (case.meta), or None."""
    m = R.read_meta(data_dir(case))
    key = "T_CHARGE" if m.get("CHARGE_ONLY") == "1" else "T_DISCHARGE"
    return fnum(m.get(key)) if m.get(key) else None


def fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return NAN


# ---------------------------------------------------------------------------
# One study
# ---------------------------------------------------------------------------
def study_cases(run_dir, study):
    key, _ = STUDIES[study]
    cases = []
    for c in find_cases(run_dir):
        m = R.read_meta(c)
        if m.get("STUDY") == study and np.isfinite(fnum(m.get(key))):
            cases.append((fnum(m[key]), c))
    return cases


def analyse(run_dir, study, ref_name=None, qoi_filter=None, out=sys.stdout):
    key, kind = STUDIES[study]
    cases = study_cases(run_dir, study)
    done = [(v, c) for v, c in cases if status(c) != "pending"]
    print(f"\n=== study {study} ({key}): {len(cases)} case(s), "
          f"{sum(status(c) == 'done' for _, c in cases)} done", file=out)
    for v, c in cases:
        print(f"    {c.name:24s} {key} = {v:<10g} {status(c)}", file=out)
    done = [(v, c) for v, c in done if status(c) == "done"]
    if len(done) < 2:
        print("    fewer than two finished cases: nothing to compare", file=out)
        return None

    # order: coarse -> fine
    if study in ("outerTol", "timeStep"):
        done.sort(key=lambda x: -x[0])
    else:
        done.sort(key=lambda x: x[0])
    names = [c.name for _, c in done]
    ref = ref_name if ref_name in names else names[-1]
    refcase = dict((c.name, c) for _, c in done)[ref]

    rows = []
    refdata = data_dir(refcase)
    for v, c in done:
        cd = data_dir(c)
        q = R.case_qoi(cd)
        ls = R.log_stats(cd)
        d = R.load_diagnostics(cd)
        row = dict(case=c.name, value=v, status="done", t_end=float(d["t"][-1]), **ls, **q)
        if cd != refdata:
            row["curve_rms"], row["curve_max"] = R.curve_difference(cd, refdata)
            row["prof_c_ts1"] = R.profile_difference(cd, refdata, 1, "c")
            row["prof_cm_ts2"] = R.profile_difference(cd, refdata, 2, "cmCounter")
        else:
            row["curve_rms"] = row["curve_max"] = row["prof_c_ts1"] = row["prof_cm_ts2"] = 0.0
        rows.append(row)

    # representative grid size h
    cells = [r["cells"] for r in rows]
    if kind == "tol":
        h = [r["value"] for r in rows]
        h_name = "outer tolerance"
    elif kind == "dt":
        h = [r["value"] for r in rows]
        h_name = "dt factor"
    elif kind in (1, 2):
        if all(c is not None for c in cells):
            h = [float(c)**(-1.0/kind) for c in cells]
            h_name = f"cells^(-1/{kind})"
        else:
            h = [1.0/r["value"] for r in rows]
            h_name = "1/factor (no log.checkMesh)"
    else:
        h, h_name = None, None

    qnames = [k for k in rows[0] if k not in
              ("case", "value", "status", "t_end", "steps", "unconverged", "mean_iters",
               "max_iters", "wall_s", "cells", "curve_rms", "curve_max",
               "prof_c_ts1", "prof_cm_ts2")]
    if qoi_filter:
        qnames = [k for k in qnames if k in qoi_filter]

    # ---- table ----------------------------------------------------------
    w = 14
    head = f"{'':22s}" + "".join(f"{r['case'][-w+1:]:>{w}s}" for r in rows)
    print(f"\nreference: {ref}", file=out)
    print(head, file=out)

    def line(label, vals, fmt="{:.6g}"):
        print(f"{label:22s}" + "".join(f"{fmt.format(x):>{w}s}" if x is not None and np.isfinite(x) else f"{'-':>{w}s}" for x in vals), file=out)

    line(key, [r["value"] for r in rows])
    line("cells", [r["cells"] if r["cells"] else NAN for r in rows], "{:.0f}")
    line("last time [s]", [r["t_end"] for r in rows], "{:.6g}")
    line("time steps", [r["steps"] for r in rows], "{:.0f}")
    line("not converged", [r["unconverged"] for r in rows], "{:.0f}")
    line("outer iters, mean", [r["mean_iters"] for r in rows], "{:.2f}")
    line("wall clock [h]", [r["wall_s"]/3600 for r in rows], "{:.3f}")
    # the run ends exactly at its end time (cdiControl), else it is an old solver
    late = []
    for (v, c), r in zip(done, rows):
        target = target_end_time(c)
        if target is not None and abs(r["t_end"] - target) > 1e-6*target:
            late.append(f"{c.name} ends at {r['t_end']:.6g} s, not at {target:g} s")
    if late:
        print("WARNING: " + "; ".join(late) + ". A solver built before 'cdiControl: end the "
              "run exactly at endTime' stops up to half a time step early or late, which "
              "adds a spurious difference to the end-of-charge quantities.", file=out)
    shas = [solver_shas(c) for _, c in done]
    known = sorted({s for ss in shas for s in ss})
    if len(known) > 1 or (known and any(not ss for ss in shas)):
        print("WARNING: the cases were not all run with the same solver binary: "
              + ", ".join(f"{s} ({sum(s in ss for ss in shas)} case(s))" for s in known)
              + (f", unknown ({sum(not ss for ss in shas)} case(s))" if any(not ss for ss in shas) else ""),
              file=out)
    elif known:
        print(f"solver binary {known[0]} for all cases", file=out)
    print("-- quantities of interest", file=out)
    for k in qnames:
        line(k, [r[k] for r in rows])
    print("-- difference to the reference", file=out)
    line("curve c_out RMS", [r["curve_rms"] for r in rows], "{:.3e}")
    line("curve c_out max", [r["curve_max"] for r in rows], "{:.3e}")
    line("profile c, t*=1", [r["prof_c_ts1"] for r in rows], "{:.3e}")
    line("profile cm, t*=2", [r["prof_cm_ts2"] for r in rows], "{:.3e}")
    print("-- relative difference to the reference [%]", file=out)
    iref = names.index(ref)
    for k in qnames:
        if k.startswith("tstar") or k.startswith("front"):
            continue
        r0 = rows[iref][k]
        line(k, [100*(r[k] - r0)/r0 if np.isfinite(r0) and r0 != 0 else NAN for r in rows], "{:.3g}")

    # ---- csv ------------------------------------------------------------
    path = Path(run_dir) / f"summary.{study}.csv"
    fields = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=fields)
        wr.writeheader()
        wr.writerows(rows)
    print(f"\nwritten {path}", file=out)

    # ---- GCI ------------------------------------------------------------
    if h is None:
        return rows
    if len(rows) < 3:
        print("fewer than three cases: no GCI", file=out)
        return rows
    order = np.argsort(h)               # fine -> coarse
    fine3 = order[:3]
    nxt = order[1:4] if len(order) >= 4 else None
    print(f"\ngrid convergence index (Celik et al. 2008), h = {h_name}", file=out)
    print(f"finest three: {', '.join(rows[i]['case'] for i in fine3)}", file=out)
    print(f"{'quantity':22s}{'p':>8s}{'p(next)':>9s}{'phi_ext':>13s}{'e_a21 [%]':>11s}{'GCI21 [%]':>11s}{'asym':>7s}  note", file=out)
    grows = []
    for k in qnames:
        if k.startswith("tstar"):
            continue
        g = gci([rows[i][k] for i in fine3], [h[i] for i in fine3])
        pn = NAN
        if nxt is not None:
            pn = gci([rows[i][k] for i in nxt], [h[i] for i in nxt])["p"]

        def f(x, fmt):
            return fmt.format(x) if np.isfinite(x) else "-"
        print(f"{k:22s}{f(g['p'], '{:8.2f}'):>8s}{f(pn, '{:9.2f}'):>9s}{f(g['ext21'], '{:13.6g}'):>13s}"
              f"{f(100*g['ea21'], '{:11.3g}'):>11s}{f(100*g['gci21'], '{:11.3g}'):>11s}"
              f"{f(g['asym'], '{:7.2f}'):>7s}  {g['note']}", file=out)
        grows.append(dict(quantity=k, p=g["p"], p_next=pn, phi_ext=g["ext21"],
                          ea21=g["ea21"], gci21=g["gci21"], asym=g["asym"],
                          r21=g["r21"], r32=g["r32"], note=g["note"]))
    path = Path(run_dir) / f"gci.{study}.csv"
    with open(path, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(grows[0].keys()))
        wr.writeheader()
        wr.writerows(grows)
    print(f"written {path}", file=out)
    return rows


# ---------------------------------------------------------------------------
# Self-test
# ---------------------------------------------------------------------------
def _selftest():
    import io
    import tempfile

    ok = True

    def check(name, cond):
        nonlocal ok
        print("[%s] %s" % ("PASS" if cond else "FAIL", name))
        ok = ok and bool(cond)

    # Celik et al. (2008), the worked example: phi = 6.063, 5.972, 5.863 on
    # grids with r21 = 1.5, r32 = 1.33 -> p = 1.53, phi_ext21 = 6.1685
    g = gci([6.063, 5.972, 5.863], [1.0, 1.5, 2.0])
    check("Celik example: p = 1.53", abs(g["p"] - 1.53) < 0.02)
    check("Celik example: phi_ext21 = 6.168", abs(g["ext21"] - 6.168) < 0.01)

    # exact second-order data
    h = [0.25, 0.5, 1.0]
    g = gci([3.0 + 0.7*x**2 for x in h], h)
    check("exact p = 2 recovered, phi_ext = 3", abs(g["p"] - 2) < 1e-6 and abs(g["ext21"] - 3.0) < 1e-6)
    g = gci([3.0 + 0.7*x for x in h], [0.25, 0.5, 1.0])
    check("exact p = 1 recovered", abs(g["p"] - 1) < 1e-6)
    g = gci([1.0, 1.1, 1.0], h)
    check("oscillatory / diverging flagged", g["note"] != "")
    g = gci([1.0, 1.0, 1.0], h)
    check("round-off convergence flagged", "round-off" in g["note"])

    # a synthetic study: gamma_end(dt) = 10 + 2 dt, c(t) smooth
    with tempfile.TemporaryDirectory() as tmp:
        run = Path(tmp)
        def make(run, study, key, f, dt):
            c = run / f"{study}.{f}"
            (c / "postProcessing/cdiDiagnostics/0").mkdir(parents=True)
            (c / "constant").mkdir()
            (c / "constant/transportProperties").write_text("De 0.95e-09;\nc0 20;\n")
            (c / "case.meta").write_text(
                f"STUDY={study}\nNAME={c.name}\n{key}={f}\nT_CHARGE=3000\n")
            (c / ".done").write_text("")
            t = np.arange(0, 6000.1, dt)
            if t[-1] < 6000:
                t = np.append(t, 6000.0)
            b = np.zeros((len(t), 9))
            b[:, 0] = t
            chg = t <= 3000
            b[:, 1] = np.where(chg, 1 - 0.3*np.exp(-t/500), 1 + 0.5*np.exp(-(t - 3000)/300)) + 0.01*f
            b[:, 3] = np.where(chg, 10*(1 - np.exp(-t/800)), 10*np.exp(-(t - 3000)/500)) + 2.0*f*chg
            b[:, 6] = 2*b[:, 3]
            b[:, 7] = np.where(chg, 0.1*np.exp(-t/300), -0.02*np.exp(-(t - 3000)/200))
            np.savetxt(c / "postProcessing/cdiDiagnostics/0/cdiDiagnostics.dat", b)
            # step lines as written by cdiFoam
            (c / "log.cdiFoam.adsorption").write_text(
                "".join("outer iters = 5, residual = 1e-5 (c 1e-5, V 1e-6, phiE 0), "
                        "phiE = 0.1 V, I = 0.1 A, clock = %d s, converged = 1\n" % (k + 1)
                        for k in range(3)))

        for f in (4, 2, 1, 0.5):
            make(run, "timeStep", "DT_FACTOR", f, 10.0*f)
        for f in (1e-3, 1e-4, 1e-5):
            make(run, "outerTol", "OUTER_TOL", f, 10.0)

        # end time: a case that stops at 3000.34 s although 3000 s was asked for,
        # and solver binaries
        for c in (run / "timeStep.1", run / "timeStep.2"):
            m = (c / "case.meta").read_text() + "CHARGE_ONLY=1\n"
            (c / "case.meta").write_text(m)
        (run / "timeStep.1/build.info").write_text("SOLVER_SHA=aaaaaaaaaaaa\n")
        (run / "timeStep.2/build.info").write_text("SOLVER_SHA=bbbbbbbbbbbb\n")
        buf0 = io.StringIO()
        analyse(run, "timeStep", out=buf0)
        txt0 = buf0.getvalue()
        check("warns about a case that does not end at its end time",
              "WARNING: " in txt0 and "not at 3000 s" in txt0)
        check("warns about different solver binaries",
              "not all run with the same solver binary" in txt0 and "aaaaaaaaaaaa" in txt0)
        check("last time row printed", "last time [s]" in txt0)
        for c in (run / "timeStep.1", run / "timeStep.2"):
            m = (c / "case.meta").read_text().replace("CHARGE_ONLY=1\n", "")
            (c / "case.meta").write_text(m)
            (c / "build.info").unlink()
        # a case that was not run again: same results as timeStep.1, in the study meshX
        (run / "meshX.1").mkdir()
        (run / "meshX.1/case.meta").write_text("STUDY=meshX\nX_REFINE=1\nALIAS=timeStep.1\n")
        buf = io.StringIO()
        rows = analyse(run, "timeStep", out=buf)
        txt = buf.getvalue()
        if "-v" in sys.argv or "--verbose" in sys.argv:
            print(txt)
        check("study runs on four synthetic cases", rows is not None and len(rows) == 4)
        gg = list(csv.DictReader(open(run / "gci.timeStep.csv")))
        ge = [r for r in gg if r["quantity"] == "gamma_end_charge"][0]
        check("study: gamma_end_charge p = 1 and phi_ext = 10 (dt -> 0)",
              abs(float(ge["p"]) - 1) < 1e-3 and abs(float(ge["phi_ext"]) - (10*(1 - math.exp(-3000/800))))
              < 1e-1)
        check("study: switch time from case.meta, discharge peak found",
              any(r["quantity"] == "c_peak_dis" for r in gg))
        check("study: log statistics (steps, not converged, wall clock)",
              rows[0]["steps"] == 3 and rows[0]["unconverged"] == 0 and rows[0]["wall_s"] == 3)
        rows = analyse(run, "outerTol", out=io.StringIO())
        gg = list(csv.DictReader(open(run / "gci.outerTol.csv")))
        ge = [r for r in gg if r["quantity"] == "gamma_end_charge"][0]
        check("outerTol study: error proportional to the tolerance -> p = 1",
              rows is not None and abs(float(ge["p"]) - 1) < 1e-3)
        check("alias: a case without results of its own takes those of its target",
              status(run / "meshX.1") == "done"
              and data_dir(run / "meshX.1") == run / "timeStep.1")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir", nargs="?")
    ap.add_argument("--study", choices=sorted(STUDIES), help="one study (default: all found)")
    ap.add_argument("--ref", help="name of the reference case (default: finest / tightest)")
    ap.add_argument("--qoi", help="comma-separated quantities to print")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("-v", "--verbose", action="store_true", help="with --selftest: print the synthetic study table")
    args = ap.parse_args()
    if args.selftest:
        sys.exit(0 if _selftest() else 1)
    if not args.run_dir:
        ap.error("RUN_DIR is required")
    found = sorted({R.read_meta(c).get("STUDY") for c in find_cases(args.run_dir)} - {None})
    studies = [args.study] if args.study else [s for s in STUDIES if s in found]
    if not studies:
        sys.exit(f"{args.run_dir}: no case with a STUDY in case.meta (studies: {', '.join(found) or 'none'})")
    qf = set(args.qoi.split(",")) if args.qoi else None
    for s in studies:
        analyse(args.run_dir, s, args.ref, qf)


if __name__ == "__main__":
    main()
