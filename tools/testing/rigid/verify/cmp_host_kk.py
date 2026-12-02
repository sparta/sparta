#!/usr/bin/env python3
"""Compare the stats tables of the deterministic regression decks between
a host (non-KOKKOS) and a KOKKOS executable.

Usage (from tools/testing/rigid, where the decks are):
  python3 verify/cmp_host_kk.py --host /path/spa_mpi --kk /path/spa_kokkos_x \
      [--kkargs "-k on g 1 -sf kk"] [--mpirun "mpirun -np 1"]

The decks contain no gas, or a single particle, so their trajectories do
not depend on random numbers.  With SPARTA_KOKKOS_EXACT and the Serial
backend they are bitwise identical to the host build; on a GPU the
floating-point operations can be ordered differently, so the largest
relative difference of any value is reported.  The CPU column is ignored.
"""
import argparse
import re
import shlex
import subprocess

DECKS = ["in.test.ballistic", "in.test.rotation", "in.test.twobody",
         "in.test.pushpair", "in.test.recoil", "in.test.facetbounce"]


def table(cmd):
    out = subprocess.run(cmd, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True).stdout
    rows, cpu, on = [], None, False
    for line in out.splitlines():
        w = line.split()
        if w and w[0] == "Step":
            cpu = w.index("CPU") if "CPU" in w else None
            on = True
            continue
        if w and w[0].startswith("Loop"):
            on = False
            continue
        if on and w and re.match(r"^-?\d", w[0]):
            try:
                v = [float(x) for x in w]
            except ValueError:
                continue
            if cpu is not None:
                v.pop(cpu)
            rows.append(v)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--host", required=True)
    ap.add_argument("--kk", required=True)
    ap.add_argument("--kkargs", default="-k on -sf kk")
    ap.add_argument("--mpirun", default="mpirun -np 1")
    a = ap.parse_args()
    mpi = shlex.split(a.mpirun)
    worst_all = 0.0
    for deck in DECKS:
        h = table(mpi + [a.host, "-in", deck])
        k = table(mpi + [a.kk] + shlex.split(a.kkargs) + ["-in", deck])
        if not h or len(h) != len(k):
            print("%-22s FAIL: host %d rows, kokkos %d rows"
                  % (deck, len(h), len(k)))
            worst_all = float("inf")
            continue
        worst = 0.0
        for rh, rk in zip(h, k):
            for x, y in zip(rh, rk):
                if x != y:
                    s = max(abs(x), abs(y))
                    worst = max(worst, abs(x - y) / s if s else abs(x - y))
        worst_all = max(worst_all, worst)
        print("%-22s %4d rows  %s" % (deck, len(h), "bitwise identical"
              if worst == 0.0 else "max relative difference %.2e" % worst))
    print("overall max relative difference %.2e" % worst_all)


if __name__ == "__main__":
    main()
