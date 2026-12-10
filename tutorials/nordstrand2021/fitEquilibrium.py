#!/usr/bin/env python3
"""Fit the equilibrium parameters of the improvedModifiedDonnan model to the equilibrium
charge and salt adsorption of an experiment, for a given microporosity pm.

    ./fitEquilibrium.py                              # reference/nordstrand2021_fig6_dots.csv, pm of the case
    ./fitEquilibrium.py --pm 0.55 --data mydata.csv
    ./fitEquilibrium.py --pm 0.3 --no-alpha          # imD with a constant capacitance (alpha = 0)
    ./fitEquilibrium.py --method supp --pm 0.55      # the fit of the paper's supplementary information

The data file has the columns V (cell voltage), Sigma [C/g] and Gamma [mg/g] (comments with #), at the
inlet concentration c0 of the case. For every voltage the electrode potential is V/2 and
the equilibrium of the closure is the one of plotResults.py (Nordstrand & Dutta, Eqs. 4, 5, 13, 14),
solved here without the C++ code. The residuals are relative, (model - data)/data, of Sigma and Gamma
together; E, Cm0 and alpha are fitted (their logarithms: they stay positive) by
Levenberg-Marquardt from several starting points and the best is reported. The pm is not fitted:
it only fixes the micropore volume (the charge per micropore volume is Sigma/pm), and the
time-dependent run decides it. Look at the residuals: the closure has a smooth, monotone charge
efficiency Gamma F/(Sigma Mw), and data whose efficiency is not monotone with the voltage (the
dots of Fig. 6: 0.64, 0.71, 0.89, 0.80) leave a residual of a few percent whatever the parameters,
the last point being probably not at equilibrium.

--method supp is the procedure of getParsCOMSOL.m of the Supplementary Information of Nordstrand & Dutta
(S-5, S-8 and S-10), which produces the E, C and alpha that go with the pm of their COMSOL runs (pm = 0.55 in
S-8, 0.575 in the multi-voltage fit S-10; the numbers of their Table 1 are only the defaults saved in the
model file). It differs from the default fit in three ways: it uses the supplementary data
(reference/nordstrand2021_supp_equilibrium.csv, voltages 0.393 ... 1.000 V), the Donnan potential of every
voltage is fixed by the measured charge Sigma (the Gamma residual of their code is weighted so lightly
against the Sigma residual that it plays no part there), E is the value that makes the adsorption Gamma
fit best with those potentials (squared absolute errors), and Cm0 and alpha are then the linear
least-squares fit of Cm = 2 F Q/(V/2 - x VT) = Cm0 + alpha Q^2 through the four voltages. The
model prediction printed in the table is therefore the one of the closure itself (it
solves the equilibrium again with the fitted E, Cm0 and alpha), not the data that were used to
fit it.

Prints the entries to copy into constant/edlProperties and constant/transportProperties."""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plotResults as pr  # noqa: E402  (case_parameters, imd_equilibrium)


def load_data(path):
    rows = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("V"):
            continue
        rows.append([float(x) for x in s.split(",")[:3]])
    a = np.array(rows)
    return a[:, 0], a[:, 1], a[:, 2]


def model(p, V, E, Cm0, alpha):
    q = dict(p, E=E, Cm0=Cm0, alpha=alpha)
    out = [pr.imd_equilibrium(q, 0.5 * v) for v in V]
    return np.array([o["sigma"] for o in out]), np.array([o["gamma"] for o in out])


def residuals(theta, p, V, S, G, fit_alpha):
    E, Cm0 = np.exp(theta[0]), np.exp(theta[1])
    alpha = np.exp(theta[2]) if fit_alpha else 0.0
    s, g = model(p, V, E, Cm0, alpha)
    return np.r_[(s - S) / S, (g - G) / G]


def levenberg_marquardt(fun, x0, iters=200):
    x = np.array(x0, float)
    r = fun(x)
    lam = 1e-2
    for _ in range(iters):
        J = np.empty((len(r), len(x)))
        for j in range(len(x)):
            h = 1e-6
            xp = x.copy()
            xp[j] += h
            J[:, j] = (fun(xp) - r) / h
        A = J.T @ J
        g = J.T @ r
        improved = False
        for _ in range(12):
            try:
                step = np.linalg.solve(A + lam * np.diag(np.diag(A) + 1e-12), -g)
            except np.linalg.LinAlgError:
                lam *= 10
                continue
            xn = x + np.clip(step, -1.5, 1.5)
            rn = fun(xn)
            if np.sum(rn**2) < np.sum(r**2):
                x, r, lam, improved = xn, rn, max(lam / 5, 1e-9), True
                break
            lam *= 5
        if not improved or np.linalg.norm(step) < 1e-10:
            break
    return x, r


def salt_of(E, c0, x):
    """w with w exp(-E/w) = c0 cosh(x) (monotone in w; solved in ln w)."""
    lncosh = abs(x) + np.log1p(np.exp(-2 * abs(x))) - np.log(2)
    rhs = np.log(c0) + lncosh
    lo, hi = np.log(1e-9), np.log(max(c0, E) * 1e3 * np.exp(lncosh))
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid - E / np.exp(mid) < rhs:
            lo = mid
        else:
            hi = mid
    return np.exp(0.5 * (lo + hi))


def supp_fit(p, V, S, G):
    """E, Cm0 and alpha by the procedure of getParsCOMSOL.m of the Supplementary Information (see __doc__)."""
    c0, VT = p["c0"], p["VT"]
    Ve = p["L"] * p["Le"] * p["W"]                            # one electrode
    kS = 2 * pr.F * p["pm"] * Ve / (p["mtot"] * 1e3)           # Sigma [C/g]    = kS Q
    kG = 2 * p["pm"] * Ve * p["Mw"] / p["mtot"] * 1e3          # Gamma [mg/g]   = kG (w - w0)

    def donnan(E, sigma):
        """Dimensionless Donnan potential x, w and Q = w tanh(x) that carry the charge sigma (Q grows with x)."""
        lo, hi = 0.0, 60.0
        for _ in range(100):
            mid = 0.5 * (lo + hi)
            if kS * salt_of(E, c0, mid) * np.tanh(mid) < sigma:
                lo = mid
            else:
                hi = mid
        x = 0.5 * (lo + hi)
        w = salt_of(E, c0, x)
        return x, w, w * np.tanh(x)

    def cost(E):
        w0 = salt_of(E, c0, 0.0)
        return float(sum((kG * (donnan(E, s)[1] - w0) - g) ** 2 for s, g in zip(S, G)))

    lnE = np.linspace(np.log(0.1), np.log(500.0), 300)
    k = int(np.argmin([cost(np.exp(t)) for t in lnE]))
    a, b = lnE[max(k - 1, 0)], lnE[min(k + 1, len(lnE) - 1)]
    g = 0.5 * (np.sqrt(5) - 1)
    for _ in range(80):                                     # golden section on ln E
        c1, c2 = b - g * (b - a), a + g * (b - a)
        if cost(np.exp(c1)) < cost(np.exp(c2)):
            b = c2
        else:
            a = c1
    E = float(np.exp(0.5 * (a + b)))
    st = [donnan(E, s) for s in S]
    Q = np.array([t[2] for t in st])
    x = np.array([t[0] for t in st])
    y = 2 * pr.F * Q / (np.asarray(V) / 2 - x * VT)           # Cm of every voltage [F/m3]
    Cm0, alpha = np.linalg.lstsq(np.c_[np.ones_like(Q), Q**2], y, rcond=None)[0]
    return E, float(Cm0), float(alpha)


def report(p, V, S, G, E, Cm0, alpha):
    """Model against data at every voltage, with the equilibrium of the closure solved again."""
    s, g = model(p, V, E, Cm0, alpha)
    print(f"\nE = {E:.4g} mol/m3, Cm0 = {Cm0:.4g} F/m3, alpha = {alpha:.4g} F m3/mol2")
    print("\n   V [V]   Sigma model/data [C/g]    Gamma model/data [mg/g]   charge efficiency model/data")
    for i, v in enumerate(V):
        lam_m = pr.F * (g[i] / 1e3 / (p["Mw"] * 1e3)) / s[i]
        lam_d = pr.F * (G[i] / 1e3 / (p["Mw"] * 1e3)) / S[i]
        print(f"   {v:5.3f}   {s[i]:7.2f} / {S[i]:7.2f}        {g[i]:7.2f} / {G[i]:7.2f}        {lam_m:.3f} / {lam_d:.3f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", default=".", help="case with constant/{edl,transport,circuit}Properties")
    ap.add_argument("--data", default=None,
                    help="CSV with V, Sigma, Gamma (default: reference/nordstrand2021_fig6_dots.csv, "
                         "reference/nordstrand2021_supp_equilibrium.csv for --method supp)")
    ap.add_argument("--method", choices=("fit", "supp"), default="fit",
                    help="fit: relative least squares of Sigma and Gamma (default); supp: the procedure of the "
                         "paper's supplementary information")
    ap.add_argument("--pm", type=float, default=None, help="microporosity (default: pm of transportProperties)")
    ap.add_argument("--no-alpha", action="store_true", help="alpha = 0: constant Stern capacitance (imD)")
    args = ap.parse_args()
    args.VE = args.Le = args.L = None

    p = pr.case_parameters(args.case, args)
    if args.pm is not None:
        p["pm"] = args.pm
    ref = Path(__file__).resolve().parent / "reference"
    if args.data is None:
        args.data = str(ref / ("nordstrand2021_supp_equilibrium.csv" if args.method == "supp" else "nordstrand2021_fig6_dots.csv"))
    V, S, G = load_data(args.data)
    fit_alpha = not args.no_alpha
    if args.method == "supp":
        if not fit_alpha:
            sys.exit("--method supp fits E, Cm0 and alpha: --no-alpha is not available")
        print(f"pm = {p['pm']}, c0 = {p['c0']} mol/m3, {len(V)} voltages from {args.data}")
        E, Cm0, alpha = supp_fit(p, V, S, G)
        report(p, V, S, G, E, Cm0, alpha)
        print(f"\nconstant/transportProperties:   pm {p['pm']};     (pM = pTot - pm follows)")
        print("constant/edlProperties, improvedModifiedDonnanCoeffs:")
        print(f"    Cm0     {Cm0:.4g};\n    E       {E:.4g};\n    alpha   {alpha:.4g};")
        return
    print(f"pm = {p['pm']}, c0 = {p['c0']} mol/m3, {len(V)} voltages from {args.data}")

    # starting points: Cm0 scales as 1/pm (charge per micropore volume), E and alpha over their range
    Cs = 146e6 * 0.3 / p["pm"]
    best = None
    results = []
    for E0 in (3.0, 10.0, 25.0, 60.0):
        for a0 in ((100.0, 300.0, 800.0) if fit_alpha else (1.0,)):
            x0 = [np.log(E0), np.log(Cs), np.log(a0)]
            try:
                x, r = levenberg_marquardt(lambda th: residuals(th, p, V, S, G, fit_alpha), x0)
            except Exception:
                continue
            cost = float(np.sqrt(np.mean(r**2)))
            results.append((cost, np.exp(x[0]), np.exp(x[1]), np.exp(x[2]) if fit_alpha else 0.0))
            if best is None or cost < best[0]:
                best = (cost, x, r)
    if best is None:
        sys.exit("no fit converged")
    cost, x, r = best
    E, Cm0 = np.exp(x[0]), np.exp(x[1])
    alpha = np.exp(x[2]) if fit_alpha else 0.0
    print(f"\nbest fit: E = {E:.3g} mol/m3, Cm0 = {Cm0:.4g} F/m3, alpha = {alpha:.4g} F m3/mol2, "
          f"rms relative residual = {cost:.3f}")
    s, g = model(p, V, E, Cm0, alpha)
    print("\n   V [V]   Sigma model/data [C/g]    Gamma model/data [mg/g]   charge efficiency model/data")
    for i, v in enumerate(V):
        lam_m = pr.F * (g[i] / 1e3 / (p["Mw"] * 1e3)) / s[i]
        lam_d = pr.F * (G[i] / 1e3 / (p["Mw"] * 1e3)) / S[i]
        print(f"   {v:5.2f}   {s[i]:7.2f} / {S[i]:7.2f}        {g[i]:7.2f} / {G[i]:7.2f}        {lam_m:.3f} / {lam_d:.3f}")
    q = pr.imd_equilibrium(dict(p, E=E, Cm0=Cm0, alpha=alpha), 0.5 * V.max())
    if alpha > 0:
        print(f"\nlargest micropore charge {q['q']:.0f} mol/m3 at V = {V.max():g} V; the closure is monotone "
              f"below sqrt(Cm0/alpha) = {np.sqrt(Cm0 / alpha):.0f} mol/m3")
    distinct = sorted({(round(float(c), 4), round(float(e), 2)) for c, e, cm, al in results})
    print(f"\n{len(results)} starting points converged to {len(distinct)} distinct minimum(s) (rms, E): {distinct[:4]}")
    print(f"\nconstant/transportProperties:   pm {p['pm']};     (pM = pTot - pm follows)")
    print("constant/edlProperties, improvedModifiedDonnanCoeffs:")
    print(f"    Cm0     {Cm0:.4g};\n    E       {E:.4g};\n    alpha   {alpha:.4g};")


if __name__ == "__main__":
    main()
