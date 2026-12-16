#!/usr/bin/env python3
"""Compare the results of two cases of the same setup.

    compareCases.py CASE_A CASE_B                 # over their common time range
    compareCases.py CASE_A CASE_B --tmax 1450     # only up to t = 1450 s
    compareCases.py --selftest

For: two builds of the solver (the steps before the end time must agree), a serial
and a decomposed run, a restarted and an uninterrupted run, ...

It compares the merged diagnostics (cdiResults.load_diagnostics) of the cases for
t <= tmax column by column (largest absolute difference, and relative to the largest
value of the column in the window, and the time at which it occurs), and the
profiles of the sample times that both cases have (field by field, relative to the
largest value of the field). The time steps of the two cases are compared; if they
differ, B is interpolated to the times of A. The verdict is PASS if the relative
difference of every quantity is at most --rtol (default 1e-9); "balance" (a
round-off sum) and "gamma_out" (not checkpointed, see cdiResults) are shown but not
part of the verdict. Exit status 0 for PASS, 1 for FAIL.
"""

import argparse
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cdiResults as R  # noqa: E402

NOT_IN_VERDICT = ("balance", "gamma_out")


def compare_diagnostics(a, b, tmax, rtol):
    ta, tb = a["t"], b["t"]
    ma = ta <= tmax
    mb = tb <= tmax
    same_grid = ma.sum() == mb.sum() and np.allclose(ta[ma], tb[mb], rtol=0, atol=1e-9)
    rows, ok = [], True
    for k in R.NAMES[1:]:
        if same_grid:
            va, vb = a[k][ma], b[k][mb]
        else:
            va, vb = a[k][ma], np.interp(ta[ma], tb, b[k])
        diff = np.abs(va - vb)
        scale = max(float(np.max(np.abs(va))), 1e-300)
        i = int(np.argmax(diff))
        rel = float(diff[i]/scale)
        rows.append((k, float(diff[i]), rel, float(ta[ma][i])))
        if k not in NOT_IN_VERDICT and rel > rtol:
            ok = False
    return same_grid, int(ma.sum()), int(mb.sum()), rows, ok


def compare_profiles(case_a, case_b, tmax, rtol):
    ta = dict(R.sample_times(case_a))
    tb = dict(R.sample_times(case_b))
    common = sorted(t for t in ta if t in tb and t <= tmax)
    worst, n, ok = {}, 0, True
    for t in common:
        fa = {f.name: f for f in ta[t].glob("midLine_*.xy")}
        fb = {f.name: f for f in tb[t].glob("midLine_*.xy")}
        for name in sorted(set(fa) & set(fb)):
            xa, xb = R.read_table(fa[name]), R.read_table(fb[name])
            if xa.shape != xb.shape or not xa.size:
                ok = False
                worst["shape " + name] = (float("inf"), t)
                continue
            fields = name[len("midLine_"):-len(".xy")].split("_")
            n += 1
            for j, f in enumerate(fields, start=1):
                scale = max(float(np.max(np.abs(xa[:, j]))), 1e-300)
                rel = float(np.max(np.abs(xa[:, j] - xb[:, j]))/scale)
                if rel > worst.get(f, (0.0, 0.0))[0]:
                    worst[f] = (rel, t)
                if rel > rtol:
                    ok = False
    return len(common), n, worst, ok


def run(case_a, case_b, tmax=None, rtol=1e-9, out=sys.stdout):
    a, b = R.load_diagnostics(case_a), R.load_diagnostics(case_b)
    tend = min(a["t"][-1], b["t"][-1])
    tmax = tend if tmax is None else min(tmax, tend)
    print(f"A = {case_a}: last time {a['t'][-1]:.10g} s, {len(a['t'])} rows", file=out)
    print(f"B = {case_b}: last time {b['t'][-1]:.10g} s, {len(b['t'])} rows", file=out)
    print(f"compared for t <= {tmax:g} s, relative tolerance {rtol:g}", file=out)
    same, na, nb, rows, ok = compare_diagnostics(a, b, tmax, rtol)
    print(f"time steps in the window: A {na}, B {nb}; "
          + ("same times" if same else "DIFFERENT times: B interpolated to A"), file=out)
    print(f"{'column':12s}{'max |A-B|':>14s}{'relative':>12s}{'at t [s]':>12s}", file=out)
    for k, d, rel, t in rows:
        flag = "   (not in the verdict)" if k in NOT_IN_VERDICT else ("   <-- above tolerance" if rel > rtol else "")
        print(f"{k:12s}{d:14.3e}{rel:12.3e}{t:12.5g}{flag}", file=out)
    ns, nf, worst, okp = compare_profiles(case_a, case_b, tmax, rtol)
    if nf:
        print(f"profiles: {ns} common sample times, {nf} files", file=out)
        for f, (rel, t) in sorted(worst.items()):
            print(f"  {f:12s} largest relative difference {rel:.3e} (t = {t:g} s)"
                  + ("   <-- above tolerance" if rel > rtol else ""), file=out)
    else:
        print("profiles: no common sample times", file=out)
        okp = True
    verdict = ok and okp
    print("PASS" if verdict else "FAIL", file=out)
    return verdict


def _selftest():
    import io
    ok = True

    def check(name, cond):
        nonlocal ok
        print("[%s] %s" % ("PASS" if cond else "FAIL", name))
        ok = ok and bool(cond)

    def make(root, name, tail_shift=0.0, perturb=0.0):
        c = root / name
        (c / "postProcessing/cdiDiagnostics/0").mkdir(parents=True)
        t = np.arange(0, 100.1, 1.0)
        t[-1] += tail_shift
        b = np.zeros((len(t), len(R.NAMES)))
        b[:, 0] = t
        b[:, 1] = 1 - 0.5*np.exp(-t/20)
        b[:, 3] = 5*(1 - np.exp(-t/30))
        b[:, 6] = 2*b[:, 3]
        b[:, 7] = 0.1*np.exp(-t/10)
        b[:, 3] += perturb*(t > 50)
        np.savetxt(c / "postProcessing/cdiDiagnostics/0/cdiDiagnostics.dat", b)
        for ts in (30, 60):
            d = c / f"postProcessing/sampleMidline/{ts}"
            d.mkdir(parents=True)
            y = np.linspace(0, 1, 11)
            np.savetxt(d / "midLine_V_c.xy", np.column_stack([y, np.sin(y), 1 + y + perturb*(ts > 50)]))
        return c

    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        a = make(root, "a")
        b = make(root, "b", tail_shift=0.3)          # only the last row differs in time
        c = make(root, "c", perturb=1e-6)            # differs from t = 50 s on
        buf = io.StringIO()
        check("identical up to the last step: PASS with --tmax", run(a, b, tmax=98, out=buf))
        check("a perturbation of 1e-6 above tolerance 1e-9: FAIL", not run(a, c, out=io.StringIO()))
        check("the same perturbation below tolerance 1e-3: PASS", run(a, c, rtol=1e-3, out=io.StringIO()))
        check("perturbation before tmax is not seen with --tmax 40",
              run(a, c, tmax=40, out=io.StringIO()))
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case_a", nargs="?")
    ap.add_argument("case_b", nargs="?")
    ap.add_argument("--tmax", type=float, help="compare up to this time [s]")
    ap.add_argument("--rtol", type=float, default=1e-9, help="relative tolerance of the verdict")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        sys.exit(0 if _selftest() else 1)
    if not (args.case_a and args.case_b):
        ap.error("two cases are required")
    sys.exit(0 if run(args.case_a, args.case_b, args.tmax, args.rtol) else 1)


if __name__ == "__main__":
    main()
