#!/usr/bin/env python3
"""Check the porousSimpleFoam solution of the flow case against plane Poiseuille
flow: open gap (parabolic profile of mean velocity Uavg, half height h), electrode
with negligible flow. Reads postProcessing/{midProfile,inletFlux,outletFlux} of the
flow case (system/controlDict of flow/); prints and writes <case>/flowCheck.txt.

    python3 checkFlow.py                      # case "flow"
    python3 checkFlow.py --case flow --mode porousBlocked

The comparison with plane Poiseuille flow applies to an open gap and a blocked
electrode (FLOW=porousBlocked). On this mesh (14 cells over the half gap, 24 over the
electrode) the first electrode cell moves the effective no-slip wall by half a cell
(dy_e/2 = 14 um, 3.5 % of h), so umax is 0.966 of the analytic value and the relative
L2 error of u(y) is 4e-2 at the cell centres, 4e-2 to 5e-2 on the sampled line (a 1D
solution of the same discretisation; first order in the mesh size: 2e-2 for a mesh
twice as fine). For the other modes the numbers are a
summary of the profile: the porous electrode lets a flux fraction of about
3 K h_e/h^3 through (4.6e-5 for K = 1e-12 m2); with the porous spacer of
FLOW=porousSpacerElectrode the profile is flat (umax/(1.5 Uavg) about 0.70)."""
import argparse
import glob
import os
import sys

import numpy as np

ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
ap.add_argument("--case", default="flow")
ap.add_argument("--mode", default="", help="FLOW mode of the run (only printed; the numbers are the same)")
ap.add_argument("--Uavg", type=float, default=4.38e-4, help="mean velocity of the inflow [m/s]")
ap.add_argument("--h", type=float, default=0.4e-3, help="half gap height = y of the electrode surface [m]")
ap.add_argument("--ht", type=float, default=1.08e-3, help="y of the current collector [m]")
ap.add_argument("--depth", type=float, default=2e-4, help="z-extent of the mesh [m]")
args = ap.parse_args()

NCOL = {"U": 3, "p": 1}


def integrate(f, x):
    """Trapezoidal rule (np.trapz was renamed np.trapezoid in NumPy 2)."""
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))


def latest_time_dir(base):
    dirs = [d for d in glob.glob(os.path.join(base, "*")) if os.path.isdir(d)]
    if not dirs:
        sys.exit(f"nothing in {base}: run the flow solve first")
    return max(dirs, key=lambda d: float(os.path.basename(d)))


def last_flux(name):
    files = glob.glob(os.path.join(args.case, "postProcessing", name, "*", "surfaceFieldValue.dat"))
    if not files:
        return None
    f = max(files, key=lambda p: float(os.path.basename(os.path.dirname(p))))
    rows = [l.split() for l in open(f) if l.strip() and not l.startswith("#")]
    return float(rows[-1][1]) if rows else None


tdir = latest_time_dir(os.path.join(args.case, "postProcessing", "midProfile"))
files = glob.glob(os.path.join(tdir, "midLine_*.xy"))
if not files:
    sys.exit(f"no midLine_*.xy in {tdir}")
fields = os.path.basename(files[0])[len("midLine_"):-len(".xy")].split("_")
data = np.loadtxt(files[0])
col = 1
cols = {}
for fld in fields:
    cols[fld] = col
    col += NCOL[fld]
y = data[:, 0]
ux = data[:, cols["U"]]
uy = data[:, cols["U"] + 1]

U, h = args.Uavg, args.h
gap = y <= h
ele = y > h
ua = 1.5 * U * (1.0 - (y / h) ** 2)

qa = U * h                                  # analytic flux per unit depth, half gap
# numerical flux over (0, h): the sampled line starts just above y = 0 (u is flat
# there by symmetry) and ends just below the electrode surface (u(h) = 0, no slip)
qg = integrate(np.r_[ux[gap][0], ux[gap], 0.0], np.r_[0.0, y[gap], h])
qe = integrate(ux[ele], y[ele])
l2 = np.sqrt(np.sum((ux[gap] - ua[gap]) ** 2) / np.sum(ua[gap] ** 2))

lines = []
lines.append(f"flow check: {tdir}  (fields {fields})")
if args.mode:
    lines.append(f"FLOW = {args.mode}")
lines.append(f"Uavg = {U:g} m/s, half gap h = {h:g} m, collector at {args.ht:g} m")
lines.append("")
lines.append("profile at x = L/2 (plane Poiseuille: u = 1.5 Uavg (1 - (y/h)^2))")
lines.append(f"  gap:       umax = {ux[gap].max():.6g} m/s  (analytic {1.5 * U:.6g}, ratio {ux[gap].max() / (1.5 * U):.5f})")
lines.append(f"             relative L2 error of u(y) = {l2:.3e}")
if args.mode == "porousBlocked":
    lines.append("             (expected for this mesh: umax ratio 0.966, L2 error 4e-2 to 5e-2, see the docstring)")
elif args.mode:
    lines.append("             (the comparison with plane Poiseuille flow applies to porousBlocked only)")
lines.append(f"             flux int u dy = {qg:.6g} m2/s  (analytic Uavg h = {qa:.6g}, ratio {qg / qa:.5f})")
lines.append(f"  electrode: max |ux|/Uavg = {np.abs(ux[ele]).max() / U:.3e},  max |uy|/Uavg = {np.abs(uy).max() / U:.3e}")
lines.append(f"             flux fraction int_electrode u dy / gap flux = {qe / qg:.3e}")

qin, qout = last_flux("inletFlux"), last_flux("outletFlux")
if qin is not None and qout is not None:
    qexp = U * h * args.depth
    lines.append("")
    lines.append("face fluxes (surfaceFieldValue, per mesh depth)")
    lines.append(f"  inlet  {-qin:.6g} m3/s   (expected Uavg h depth = {qexp:.6g}, ratio {-qin / qexp:.5f})")
    lines.append(f"  outlet {qout:.6g} m3/s   (outlet/inlet = {qout / -qin:.6f})")

out = "\n".join(lines)
print(out)
with open(os.path.join(args.case, "flowCheck.txt"), "w") as fh:
    fh.write(out + "\n")
