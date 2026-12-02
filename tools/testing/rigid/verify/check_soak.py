#!/usr/bin/env python3
"""Check the log of an in.soak run.

Usage:
  python3 check_soak.py log.sparta [--energy-tol 0.01]

Pass criteria:
  - the run finished (a Loop line) and printed no ERROR
  - no particle was deleted inside the body (f_1 stays 0)
  - the particle count is exactly constant (periodic box, VSS collisions)
  - the total kinetic energy of gas + body changed by less than
    --energy-tol relative (diffuse walls at the gas temperature exchange
    energy with the gas, so this is a bound, not an invariant)
Also reported: how far the body travelled, its largest contact force
(to show the contacts with the sphere happened), and the time per step.
Exit code 0 on pass, 1 on fail.
"""
import argparse
import math
import sys


def stats(path):
    header, rows, loop, errors = None, [], None, []
    for line in open(path, errors="replace"):
        w = line.split()
        if not w:
            continue
        if line.startswith("ERROR"):
            errors.append(line.strip())
        if w[0] == "Step":
            header, rows = w, []
            continue
        if w[0] == "Loop":
            loop = line.strip()
            header = None
            continue
        if header:
            try:
                v = [float(x) for x in w]
            except ValueError:
                continue
            if len(v) == len(header):
                rows.append(dict(zip(header, v)))
    return rows, loop, errors


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("log")
    ap.add_argument("--energy-tol", type=float, default=0.01)
    a = ap.parse_args()
    rows, loop, errors = stats(a.log)
    fails = []
    if errors:
        fails.append("ERROR in log: " + errors[0])
    if not loop:
        fails.append("run did not finish (no Loop line)")
    if not rows:
        print("FAIL: no stats rows")
        return 1
    ndel = rows[-1]["f_1"] - rows[0]["f_1"]
    if ndel != 0:
        fails.append("%g particles deleted inside the body" % ndel)
    nps = [r["Np"] for r in rows]
    if min(nps) != max(nps):
        fails.append("particle count changed: %g to %g" % (min(nps), max(nps)))
    e = [r["v_keg"] + r["v_keb"] for r in rows]
    drift = (e[-1] - e[0]) / e[0]
    if abs(drift) > a.energy_tol:
        fails.append("energy changed by %.2e (tol %.1e)" % (drift, a.energy_tol))
    travel = math.dist([rows[0]["f_1[%d]" % k] for k in (1, 2, 3)],
                       [rows[-1]["f_1[%d]" % k] for k in (1, 2, 3)])
    fpush = max(math.sqrt(sum(r["f_1[%d]" % k] ** 2 for k in (20, 21, 22)))
                for r in rows)
    print("steps %d, particles %d, deleted %g, energy change %.2e "
          "(max excursion %.2e), body moved %.3f m, largest contact force "
          "%.3e N (sampled every stats step)"
          % (rows[-1]["Step"], nps[0], ndel, drift,
             max(abs(x - e[0]) for x in e) / e[0], travel, fpush))
    if loop:
        print(loop)
    if fails:
        for f in fails:
            print("FAIL:", f)
        return 1
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
