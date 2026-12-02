#!/usr/bin/env python3
"""Run every examples/rigid deck and compare its stats with the log
shipped next to it, on 1 and on 4 procs.

Usage:
  python3 check_examples.py --exe /path/to/spa_mpi [--mpirun mpirun]
                            [--procs 1,4] [--timeout 600]

Every column but CPU (wall time) must match the shipped log exactly;
warning lines inside the table are skipped, since they name the source
file and line of the build that wrote them.  A
deck that does not finish within the timeout is reported as a hang.
Writes examples.json next to this script; exit code = number of
mismatches and hangs.
"""

import argparse
import glob
import json
import os
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
EXDIR = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..",
                                      "examples", "rigid"))


def stats_block(text):
    """Rows of the stats table, the CPU column blanked."""
    rows, on, cpu = [], False, None
    for line in text.splitlines():
        w = line.split()
        if line.startswith("Step "):
            on, cpu = True, (w.index("CPU") if "CPU" in w else None)
            rows.append(" ".join(w))
            continue
        if on and line.startswith("Loop time"):
            on = False
            continue
        if on:
            # a warning printed mid-run carries the source file and line
            #   of the build, which is not part of the result
            if line.startswith("WARNING"):
                continue
            if cpu is not None and len(w) > cpu:
                w[cpu] = "-"
            rows.append(" ".join(w))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--mpirun", default="mpirun")
    ap.add_argument("--procs", default="1,4")
    ap.add_argument("--timeout", type=int, default=600)
    a = ap.parse_args()
    exe = os.path.abspath(a.exe)

    work = tempfile.mkdtemp(prefix="rigid_examples_")
    for f in glob.glob(os.path.join(EXDIR, "*")):
        shutil.copy(f, work)

    results, nbad = [], 0
    for np_ in [int(x) for x in a.procs.split(",")]:
        for deck in sorted(glob.glob(os.path.join(work, "in.*"))):
            name = os.path.basename(deck)[3:]
            refs = sorted(glob.glob(os.path.join(work, "log.*.mpi_%d.%s"
                                                 % (np_, name))))
            if not refs:
                continue
            cmd = [a.mpirun, "-np", str(np_), exe, "-in",
                   os.path.basename(deck), "-log", "log.check"]
            status = "MATCH"
            try:
                subprocess.run(cmd, cwd=work, stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL, timeout=a.timeout)
                new = stats_block(open(os.path.join(work, "log.check")).read())
                ref = stats_block(open(refs[-1]).read())
                if new != ref:
                    status = "DIFFER"
            except subprocess.TimeoutExpired:
                subprocess.run(["pkill", "-x", os.path.basename(exe)])
                status = "HANG"
            nbad += status != "MATCH"
            results.append({"procs": np_, "deck": name,
                            "reference": os.path.basename(refs[-1]),
                            "status": status})
            print("%-4s np %d  %-16s vs %s" % (status, np_, name,
                                                os.path.basename(refs[-1])),
                  flush=True)
    # finding nothing to compare is a failure, not a clean pass
    if not results:
        print("no examples/rigid decks with logs found in %s" % EXDIR)
        return 1
    json.dump(results, open(os.path.join(HERE, "examples.json"), "w"),
              indent=1)
    shutil.rmtree(work, ignore_errors=True)
    print("%d mismatch(es) or hang(s)" % nbad)
    return nbad


if __name__ == "__main__":
    sys.exit(main())
