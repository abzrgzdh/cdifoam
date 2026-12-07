#!/usr/bin/env python3
"""Profiles across the cell at x = L/2, in the style of the Supporting Information of
Hemmatifar et al. (2015): Fig. S2 (macropore/gap concentration), S4 (micropore counterion
concentration) and S6 (macropore potential), with the times of the paper.

The profiles are sampled during the run by the function objects sampleGap, sampleAnode, sampleCathode
(postProcessing/sample{Gap,Anode,Cathode}/<time>/<set>_<fields>.xy).

    ./plotProfiles.py                       # figure + checks
    ./plotProfiles.py --save profiles.png --no-show

Conventions
  * ybar = y/Le; the gap/electrode interface is at ybar = Ls/(2 Le), the collector at 1 + Ls/(2 Le).
  * The columns of the sampled files are named in the file name (OpenFOAM sorts the fields
    alphabetically, e.g. midLine_V_VD_c_cmCounter.xy); they are NOT in the order of 'fields'.
  * Paper times: the SI shows the discharge profiles at t* = 14 + (time after the short circuit)/tau.
    The switch time is taken from the stage directories of postProcessing/cdiDiagnostics
    (or --t-switch), so a run that switches at 14.4 tau is still compared at the right times.
  * Potential sign: the paper models the negatively biased electrode (potential < 0 while charging),
    cdiFoam the positive one. By the antisymmetry of the symmetric electrolyte the profiles are
    mirror images, so by default phi is plotted with the paper's sign (--keep-sign keeps cdiFoam's).
"""
import argparse
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from plotResults import case_parameters, donnan_equilibrium  # noqa: E402

CHARGE_EARLY = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
CHARGE_LATE = [1, 2, 3, 4, 5, 6, 7, 8]
DISCH_EARLY = [14.1, 14.2, 14.4, 14.6]
DISCH_LATE = [16, 17, 19]


def read_xy(directory):
    """{'y':..., '<field>':...} of the first *.xy file of a time directory, or None."""
    files = sorted(Path(directory).glob("*.xy"))
    if not files:
        return None
    data = np.loadtxt(files[0], ndmin=2)
    names = files[0].stem.split("_")[1:]            # <set>_<field1>_<field2>...
    if len(names) != data.shape[1] - 1:
        return None
    data = data[np.argsort(data[:, 0], kind="stable")]
    return {"y": data[:, 0], **{n: data[:, i + 1] for i, n in enumerate(names)}}


def read_profiles(post, fallback_columns=None):
    """{time [s]: {'y','c','cmCounter','V','VD'}} of the half cell of the positive electrode.

    The cell is sampled region by region (postProcessing/sampleGap and sampleAnode); the profile
    of the half cell of the paper is the upper half of the gap (y >= 0) and the positive electrode:
    c = (c.K + c.Cl)/2 is the salt concentration and cmCounter = cm.Cl the micropore
    concentration of the counter-ion of the positive electrode (anions).
    """
    post = Path(post)
    out = {}
    anode_dir = post / "sampleAnode"
    if not anode_dir.is_dir():
        return out
    for tdir in anode_dir.iterdir():
        try:
            t = float(tdir.name)
        except ValueError:
            continue
        a = read_xy(tdir)
        g = read_xy(post / "sampleGap" / tdir.name)
        if a is None or g is None:
            continue
        up = g["y"] >= 0
        zeros = np.zeros(up.sum())
        out[t] = {
            "y": np.concatenate([g["y"][up], a["y"]]),
            "c": np.concatenate([0.5 * (g["c.K"] + g["c.Cl"])[up], 0.5 * (a["c.K"] + a["c.Cl"])]),
            "V": np.concatenate([g["V"][up], a["V"]]),
            "VD": np.concatenate([zeros, a["VD"]]),
            "cmCounter": np.concatenate([zeros, a["cm.Cl"]]),
        }
    return out


def switch_time(case, tau):
    d = Path(case) / "postProcessing/cdiDiagnostics"
    if d.is_dir():
        starts = sorted(float(p.name) for p in d.iterdir() if re.fullmatch(r"[0-9.eE+-]+", p.name))
        if len(starts) > 1:
            return starts[1]
    return 14.0 * tau


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", default=".")
    ap.add_argument("--dir", default=None, help="default: <case>/postProcessing (sampleGap, sampleAnode)")
    ap.add_argument("--columns", default="c,cmCounter,V,VD", help="(unused)")
    ap.add_argument("--t-switch", type=float, default=None, help="time of the short circuit [s]")
    ap.add_argument("--Ls", type=float, default=0.8e-3, help="gap height [m]")
    ap.add_argument("--keep-sign", action="store_true", help="plot phi with cdiFoam's sign (positive electrode)")
    ap.add_argument("--save", default=None)
    ap.add_argument("--no-show", action="store_true")
    args = ap.parse_args()

    case = Path(args.case)
    d = Path(args.dir) if args.dir else case / "postProcessing"
    if not d.exists():
        sys.exit(f"{d} not found - the function objects sampleGap/sampleAnode write it during the run")

    class A:
        VE = None
        Le = None
        L = None

    P = case_parameters(case, A)
    tau, Le, VT, c0 = P["tau"], P["Le"], P["VT"], P["c0"]
    prof = read_profiles(d, args.columns.split(","))
    if not prof:
        sys.exit("no *.xy files found")
    t_sw = args.t_switch if args.t_switch else switch_time(case, tau)
    sign = 1.0 if args.keep_sign else -np.sign(P["VE"] if P["VE"] != 0 else 1.0)

    # map written times to paper times
    ts = np.array(sorted(prof))
    tp = np.where(ts < t_sw, ts / tau, 14.0 + (ts - t_sw) / tau)

    def pick(paper_time, charge):
        sel = (ts < t_sw) if charge else (ts >= t_sw)
        if not sel.any():
            return None
        i = np.where(sel)[0][np.argmin(np.abs(tp[sel] - paper_time))]
        return None if abs(tp[i] - paper_time) > 0.2 else i

    yi = args.Ls / 2 / Le
    eq = donnan_equilibrium(P, P["VE"])
    cm_eq = P["c0"] * np.exp(P["mu"]) * np.exp(eq["x"]) / c0

    def electrode(pr):
        m = pr["y"] / Le >= yi
        return {k: v[m] for k, v in pr.items()}

    print(f"VE = {P['VE']} V (VE/VT = {P['VE']/VT:.1f}), tau = {tau:.1f} s, switch at {t_sw:.0f} s "
          f"(t* = {t_sw/tau:.2f}); {len(ts)} sampled times")
    n_pts = np.array([len(prof[t]["y"]) for t in ts])
    print(f"points per profile: {n_pts.min()} ... {n_pts.max()}")
    print(f"equilibrium counterion concentration cm/c0 = {cm_eq:.1f} (SI Fig. S4: ~35)\n")

    ok = True

    def report(name, passed, text):
        nonlocal ok
        ok &= bool(passed)
        print(f"[{'PASS' if passed else 'FAIL'}] {name}: {text}")

    # ---- checks against the statements of the SI (sign independent) ------------------
    i1 = pick(1.0, True)
    if i1 is not None:
        e1 = electrode(prof[ts[i1]])
        report("starvation (S2a)", e1["c"].min() / c0 < 0.02,
               f"min macropore c/c0 at t* = {tp[i1]:.2f}: {e1['c'].min()/c0:.4f} (paper: ~1e-3)")
        # skip the first 0.06 Le: cellPoint interpolation blends the gap cell into the points
        # right at the interface (cmCounter is meaningless in the gap)
        near = e1["cmCounter"][(e1["y"] / Le >= yi + 0.06)][:20]
        report("near-interface micropores (S4a)", 26 < near.max() / c0 < 36,
               f"cm/c0 next to the interface at t* = {tp[i1]:.2f}: {near.max()/c0:.1f} (paper: ~30)")
    for tt in (1.0, 2.0, 4.0):
        i = pick(tt, True)
        if i is None:
            continue
        e = electrode(prof[ts[i]])
        print(f"        collector at t* = {tp[i]:.2f}: cm/c0 = {e['cmCounter'][-1]/c0:.1f} (paper ~10), "
              f"|phi|/VT = {abs(e['V'][-1])/VT:.1f} (paper ~7)")
    pin = [abs(electrode(prof[ts[pick(tt, True)]])["V"][-1]) / VT for tt in (2.0, 4.0) if pick(tt, True) is not None]
    if pin:
        report("pinned collector potential (S6a)", all(5.5 < v < 9.5 for v in pin),
               "|phi|/VT at the collector for t* = 2, 4: " + ", ".join(f"{v:.1f}" for v in pin) + " (paper ~7)")
    i8 = pick(8.0, True)
    if i8 is not None:
        e8 = electrode(prof[ts[i8]])
        report("potential relaxed (S6a)", np.abs(e8["V"]).max() / VT < 0.6,
               f"max |phi|/VT in the electrode at t* = {tp[i8]:.2f}: {np.abs(e8['V']).max()/VT:.2f} (paper: ~0 at t* ~ 8)")
    i14 = pick(13.9, True)
    if i14 is not None:
        e14 = electrode(prof[ts[i14]])
        report("equilibrium counterion concentration (S4a)", abs(e14["cmCounter"].mean() / c0 - cm_eq) / cm_eq < 0.03,
               f"mean cm/c0 at t* = {tp[i14]:.2f}: {e14['cmCounter'].mean()/c0:.1f} vs {cm_eq:.1f}")
    idis = [i for i in (pick(t, False) for t in (14.2, 14.4, 14.6, 15.0)) if i is not None]
    if idis:
        cmax = max(prof[ts[i]]["c"].max() / c0 for i in idis)
        report("discharge peak concentration (Fig. 6 text)", 2.4 < cmax < 3.6,
               f"max c/c0 during the first 1 tau of the discharge: {cmax:.2f} (paper: about 3)")
        pmax = max(np.abs(prof[ts[i]]["V"]).max() / VT for i in idis)
        print(f"        max |phi|/VT during the discharge start: {pmax:.1f} (paper S6b: positive, up to ~10 at t* = 14.1)")
    print("\nOverall:", "PASS" if ok else "CHECK THE FAILED ITEMS")

    # ---- figure (paper layout: rows c, cm, phi; columns charging, discharging) -------------
    import matplotlib

    if args.no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(3, 2, figsize=(11, 10), constrained_layout=True)
    rows = [("c", 1.0 / c0, r"$\bar c = c/c_0$", None),
            ("cmCounter", 1.0 / c0, r"$\bar c_m^{+} = c_m/c_0$", None),
            ("V", sign / VT, r"$\bar\phi = \phi/V_T$", None)]

    def draw(col, charge, early, late):
        for group, color in ((early, "0.65"), (late, "k")):
            for tt in group:
                i = pick(tt, charge)
                if i is None:
                    continue
                pr = prof[ts[i]]
                yb = pr["y"] / Le
                for r, (key, scale, _, _) in enumerate(rows):
                    a = ax[r, col]
                    a.plot(yb, pr[key] * scale, color=color, lw=1.2)
                    a.annotate(f"{tt:g}", (yb[-1], pr[key][-1] * scale), fontsize=7, color=color,
                               xytext=(2, 0), textcoords="offset points", va="center")

    draw(0, True, CHARGE_EARLY, CHARGE_LATE)
    draw(1, False, DISCH_EARLY, DISCH_LATE)
    i14 = pick(14.0, False)
    for r, (key, scale, ylab, _) in enumerate(rows):
        ax[r, 0].set_ylabel(ylab)
        for col in (0, 1):
            a = ax[r, col]
            a.axvline(yi, color="gray", ls="--", lw=0.8)
            a.grid(alpha=0.25)
            a.set_xlim(0, 1 + yi + 0.06)
            if r == 2:
                a.set_xlabel(r"$\bar y = y/L_e$   (interface at $L_s/2L_e$, collector at $1+L_s/2L_e$)")
    ax[0, 0].set_title("(a) charging  (grey: t* = 0.1-0.6, black: 1-8)")
    ax[0, 1].set_title("(b) discharging  (grey: t* = 14.1-14.6, black: 16, 17, 19)")
    ax[1, 0].axhline(cm_eq, color="gray", ls="-.", lw=0.8)
    if args.save:
        fig.savefig(args.save, dpi=200)
        print(f"figure written to {args.save}")
    if not args.no_show:
        plt.show()


if __name__ == "__main__":
    main()
