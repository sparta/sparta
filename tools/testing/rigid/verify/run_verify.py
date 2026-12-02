#!/usr/bin/env python3
"""Verification measurements for fix rigid, each against an exact or
closed-form result.  See README for what every step checks and how.

Usage:
  python3 run_verify.py --exe /path/to/spa_mpi --mpi "mpirun -np 4"
  python3 run_verify.py --exe ... --steps 1,4,7      (a subset)
  python3 run_verify.py --list

Writes results.json and plots/NN_*.png next to this script.  The exit
code is the number of steps that missed their acceptance criterion.
"""

import argparse
import json
import math
import os
import shlex
import sys
import time

import vlib
import m_contact
import m_dynamic
import m_force
import m_freerot
import m_gas

# (number, title, function, acceptance test on the returned figure)
STEPS = [
    (1, "Torque-free polhode period vs Jacobi elliptic solution",
     m_freerot.rotation, lambda r, x: x < 1e-6),
    (2, "Torque-free angular momentum is exactly constant",
     m_freerot.angmom, lambda r, x: x < 1e-13),
    (3, "Order of the orientation update (euler 1, richardson 2)",
     m_freerot.order, lambda r, x: x < 0.05),
    (4, "Damped contact restitution vs closed form",
     m_contact.restitution,
     lambda r, x: x < 1e-3 and
     abs(r["force_law"]["k_eff"] / r["force_law"]["expected_k_eff"] - 1)
     < 1e-9 and
     abs(r["force_law"]["gamma_eff"] /
         r["force_law"]["expected_gamma_eff"] - 1) < 1e-9),
    (5, "Elastic contact energy error is second order in dt",
     m_contact.energy, lambda r, x: x < 0.3),
    (6, "Free-molecular force and torque, 2d, vs closed form",
     m_force.force, lambda r, x: x < 3.0),
    (7, "Gas + body linear momentum is an exact invariant",
     m_gas.momentum, lambda r, x: x < 1e-12),
    (8, "Gas + body + wall angular momentum exchange is exact",
     m_gas.angmom, lambda r, x: x < 1e-10),
    (9, "Per-step body update has the velocity Verlet form",
     m_gas.pusher, lambda r, x: x < 1e-8),
    (10, "Free-molecular force, 3d cube and axisymmetric sphere",
     m_force.force_extra, lambda r, x: x < 3.0),
    (11, "Free plate driven by a beam vs exact trajectory",
     m_dynamic.plate, lambda r, x: x < 1e-2),
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", help="SPARTA executable")
    ap.add_argument("--mpi", default="", help='e.g. "mpirun -np 4"')
    ap.add_argument("--args", default="", help="extra SPARTA arguments")
    ap.add_argument("--steps", default="", help="comma-separated subset")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()

    if a.list:
        for n, title, _, _ in STEPS:
            print("%2d  %s" % (n, title))
        return 0
    if not a.exe:
        ap.error("--exe is required")

    exe = shlex.split(a.mpi) + [os.path.abspath(a.exe)] + shlex.split(a.args)
    want = {int(x) for x in a.steps.split(",") if x} or None
    plt = vlib.setup_mpl()

    path = os.path.join(vlib.THISDIR, "results.json")
    results = json.load(open(path)) if os.path.exists(path) else {}
    results["_run"] = {"exe": a.exe, "mpi": a.mpi, "args": a.args,
                       "date": time.strftime("%Y-%m-%d %H:%M:%S")}
    nfail = 0
    for n, title, fn, ok in STEPS:
        if want and n not in want:
            continue
        t0 = time.time()
        print("[%2d] %s ..." % (n, title), flush=True)
        try:
            r, figure = fn(exe, plt)
            passed = bool(ok(r, figure))
        except Exception as e:                         # report, go on
            r, figure, passed = {"error": str(e)[-3000:]}, float("nan"), False
        r["title"] = title
        r["passed"] = passed
        r["seconds"] = round(time.time() - t0, 1)
        results["step%02d" % n] = r
        json.dump(results, open(path, "w"), indent=1, default=float)
        print("     %s  (%s)  %.0f s" % ("PASS" if passed else "FAIL",
                                         r.get("detail", r.get("error", "")),
                                         r["seconds"]), flush=True)
        nfail += not passed
    print("%d step(s) missed their criterion" % nfail)
    return nfail


if __name__ == "__main__":
    sys.exit(main())
