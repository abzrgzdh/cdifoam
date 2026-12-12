#!/usr/bin/env python3
"""Merge the diagnostics of a case over stages and restarts.

    mergeResults.py CASE [CASE ...]        # writes CASE/results/cdiDiagnostics.dat
    mergeResults.py CASE -o merged.dat     # one case, another output file

./Allrun -resume starts cdiFoam again after an interruption, and every process
run writes its own postProcessing/cdiDiagnostics/<startTime>/cdiDiagnostics.dat.
The merged file is one continuous time series: see cdiResults.py for the rules
(the newer run supersedes the rows of an older one from its start time on, and
Gamma_out, which restarts from 0 in every run, is made continuous).
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cdiResults import load_diagnostics, write_merged  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", nargs="+", help="case directory")
    ap.add_argument("-o", "--output", help="output file (only with one case)")
    args = ap.parse_args()
    if args.output and len(args.case) > 1:
        ap.error("-o needs exactly one case")

    for case in args.case:
        d = load_diagnostics(case)
        out = write_merged(case, args.output)
        t = d["t"]
        print(
            f"{case}: {len(d['files'])} run(s), {len(t)} rows, t = {t[0]:g} .. {t[-1]:g} s"
            + (f", restarts at {', '.join('%g' % x for x in d['restarts'])} s" if d["restarts"] else "")
            + f" -> {out}"
        )
        if not np.all(np.isfinite(np.column_stack([d[k] for k in ("c_flux", "gamma_vol", "sigma", "I")]))):
            print(f"  WARNING: non-finite values in {case}", file=sys.stderr)


if __name__ == "__main__":
    main()
