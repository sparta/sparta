#!/usr/bin/env python3
"""Check a macro grid dump against the dump of the collision grid.

Usage: check_macro.py grid.dump macro.dump fnum nsamples
                      [xmax nrho temp]

Both dumps are the last snapshot of dump grid with the columns
  id xlo ylo [zlo] xhi yhi [zhi] vol f_ave[*]
of one fix ave/grid of compute grid n nrho and its velocities, then
compute thermal/grid temp, one dump with dump_modify macro yes, for a
single species gas.  nsamples is the number of samples the fix averaged.
With xmax, nrho, temp, macro cells with xhi <= xmax are compared to a
gas at rest with this density and temperature, e.g. a reservoir.

Checks:
  1. the macro cells tile the flow volume: each grid cell lies in exactly
     one macro cell
  2. the totals of particles and of the flow volume are the same on both
     grids, and each macro cell holds the summed particles of its grid
     cells: n, nrho = fnum n / vol and the count-weighted mean velocity
  3. the temperature of a macro cell is not below the count-weighted mean
     temperature of its grid cells, as it includes the velocity variation
  4. how closely the grid cells of merged macro cells follow their macro
     cell: within the tolerance of fix adapt/macro in in.macro.slit,
     5% or 3 sigma of noise, also 10 m/s for the velocity
  5. the collision grid resolves the flow: particles per cell and the
     cell Knudsen number, mean free path / mean edge length (as compute
     lambda/grid knall), for the VSS argon of ar.vss
Prints the reduction from grid cells to macro cells.  Exits 1 if one of
checks 1-3 fails.
"""

import math
import sys
from collections import defaultdict

# VSS argon, ar.vss: dref, omega, tref
DREF, OMEGA, TREF = 4.11e-10, 0.81, 273.15


def read_dump(path):
  """Return the column names and rows of the last snapshot."""
  rows, cols, incells = [], None, False
  with open(path) as f:
    for line in f:
      if line.startswith("ITEM:"):
        incells = line.startswith("ITEM: CELLS")
        if line.startswith("ITEM: TIMESTEP"):
          rows = []
        if incells:
          cols = line.split()[2:]
        continue
      if incells:
        rows.append([float(x) for x in line.split()])
  return cols, rows


def pct(sorted_vals, p):
  return sorted_vals[min(len(sorted_vals) - 1, int(p * len(sorted_vals)))]


class Layout:
  """Column indices of a dump, for 2d or 3d."""

  def __init__(self, cols):
    self.dim = 3 if "zlo" in cols else 2
    axes = "xyz"[:self.dim]
    want = ["id"] + [a + "lo" for a in axes] + [a + "hi" for a in axes] \
        + ["vol"]
    nave = len(cols) - len(want)
    if cols[:len(want)] != want or nave != self.dim + 3 or \
       cols[len(want):] != ["f_ave[%d]" % (i + 1) for i in range(nave)]:
      sys.exit("columns %s, expected %s f_ave[1..%d]"
               % (cols, " ".join(want), self.dim + 3))
    self.lo = [1 + d for d in range(self.dim)]
    self.hi = [1 + self.dim + d for d in range(self.dim)]
    self.vol = 1 + 2 * self.dim
    self.n = self.vol + 1
    self.nrho = self.vol + 2
    self.vel = [self.vol + 3 + d for d in range(self.dim)]
    self.temp = self.vol + 3 + self.dim


def main():
  if len(sys.argv) not in (5, 8):
    sys.exit(__doc__)
  gcols, grid = read_dump(sys.argv[1])
  mcols, macro = read_dump(sys.argv[2])
  if gcols != mcols:
    sys.exit("the dumps have different columns")
  L = Layout(gcols)
  dim = L.dim
  fnum = float(sys.argv[3])
  nsamples = float(sys.argv[4])
  ok = True

  # bin the macro cells to find the macro cell of each grid cell

  BIN = 4.0 * min(r[L.hi[0]] - r[L.lo[0]] for r in macro)
  bins = defaultdict(list)
  for m, r in enumerate(macro):
    lo = [int(math.floor(r[L.lo[d]] / BIN + 1e-9)) for d in range(dim)]
    hi = [int(math.ceil(r[L.hi[d]] / BIN - 1e-9)) for d in range(dim)]
    keys = [()]
    for d in range(dim):
      keys = [k + (i,) for k in keys for i in range(lo[d], hi[d])]
    for k in keys:
      bins[k].append(m)

  owner = []
  for r in grid:
    c = [0.5 * (r[L.lo[d]] + r[L.hi[d]]) for d in range(dim)]
    key = tuple(int(math.floor(c[d] / BIN)) for d in range(dim))
    hits = [m for m in bins[key]
            if all(macro[m][L.lo[d]] <= c[d] < macro[m][L.hi[d]]
                   for d in range(dim))]
    if len(hits) != 1:
      print("FAIL: grid cell %d lies in %d macro cells" % (r[0], len(hits)))
      ok = False
      owner.append(-1)
    else:
      owner.append(hits[0])

  children = defaultdict(list)
  for g, m in enumerate(owner):
    if m >= 0:
      children[m].append(g)
  empty = [m for m in range(len(macro)) if m not in children]
  if empty:
    print("FAIL: %d macro cells hold no grid cell" % len(empty))
    ok = False

  # 1 + 2: totals and summed tallies per macro cell

  vol_g = sum(r[L.vol] for r in grid)
  vol_m = sum(r[L.vol] for r in macro)
  n_g = sum(r[L.n] for r in grid)
  n_m = sum(r[L.n] for r in macro)
  print("flow volume:     grid %.9e  macro %.9e  rel diff %.1e"
        % (vol_g, vol_m, abs(vol_m - vol_g) / vol_g))
  print("particles/step:  grid %.6f  macro %.6f  rel diff %.1e"
        % (n_g, n_m, abs(n_m - n_g) / n_g))
  # the dump writes 6 digits, so sums over many cells agree to ~1e-7
  if abs(vol_m - vol_g) > 1e-6 * vol_g or abs(n_m - n_g) > 1e-6 * n_g:
    print("FAIL: totals differ")
    ok = False

  vmax = max(math.sqrt(sum(r[L.vel[d]] ** 2 for d in range(dim)))
             for r in macro)
  worst = defaultdict(float)
  tbelow = 0
  for m, gs in children.items():
    r = macro[m]
    vol = sum(grid[g][L.vol] for g in gs)
    n = sum(grid[g][L.n] for g in gs)
    worst["vol"] = max(worst["vol"],
                       abs(vol - r[L.vol]) / max(r[L.vol], 1e-300))
    worst["n"] = max(worst["n"], abs(n - r[L.n]) / max(r[L.n], 1e-300))
    if n > 0 and vol > 0:
      nrho = fnum * n / vol
      worst["nrho"] = max(worst["nrho"], abs(nrho - r[L.nrho]) / r[L.nrho])
      for d in range(dim):
        v = sum(grid[g][L.n] * grid[g][L.vel[d]] for g in gs) / n
        worst["vel"] = max(worst["vel"], abs(v - r[L.vel[d]]) / vmax)
      tmean = sum(grid[g][L.n] * grid[g][L.temp] for g in gs) / n
      if r[L.temp] < tmean * (1.0 - 1e-5):
        tbelow += 1
  print("max rel diff of macro cell vs sum of its grid cells: "
        + "  ".join("%s %.1e" % (k, worst[k])
                    for k in ("vol", "n", "nrho", "vel"))
        + "  (vel vs max speed)")
  print("macro cells with T below count-weighted mean T of grid cells: %d"
        % tbelow)
  # sums of averaged values agree to the precision of the dump (6 digits)
  if max(worst.values()) > 1e-4 or tbelow:
    print("FAIL: macro cell values are not the summed tallies of its cells")
    ok = False

  # 4: deviation of grid cells from their merged macro cell

  merged = [m for m, gs in children.items() if len(gs) > 1]
  inmerged = [g for m in merged for g in children[m]]
  print("\nmerged macro cells: %d, holding %d grid cells"
        % (len(merged), len(inmerged)))
  for name, col in (("nrho", L.nrho), ("temp", L.temp)):
    within, devs = 0, []
    for g in inmerged:
      r, mr = grid[g], macro[owner[g]]
      if r[L.n] <= 0 or mr[col] == 0:
        continue
      dev = abs(r[col] - mr[col])
      sigma = abs(r[col]) / math.sqrt(r[L.n] * nsamples)
      if dev <= max(0.05 * abs(mr[col]), 3.0 * sigma):
        within += 1
      devs.append(dev / abs(mr[col]))
    devs.sort()
    print("  %-5s grid cells within 5%% or 3 sigma of their macro cell: "
          "%.4f   |rel dev| p50 %.4f p99 %.4f"
          % (name, within / len(devs), pct(devs, 0.5), pct(devs, 0.99)))
  within, devs = 0, []
  for g in inmerged:
    r, mr = grid[g], macro[owner[g]]
    if r[L.n] <= 0:
      continue
    good = True
    for d in range(dim):
      dev = abs(r[L.vel[d]] - mr[L.vel[d]])
      sigma = abs(r[L.vel[d]]) / math.sqrt(r[L.n] * nsamples)
      if dev > max(0.05 * abs(mr[L.vel[d]]), 10.0, 3.0 * sigma):
        good = False
      devs.append(dev)
    if good:
      within += 1
  devs.sort()
  print("  vel   grid cells within 5%%, 10 m/s or 3 sigma:              "
        "%.4f   |dev| p50 %.1f p99 %.1f m/s"
        % (within / len(inmerged), pct(devs, 0.5), pct(devs, 0.99)))

  # reference state, e.g. a reservoir

  if len(sys.argv) == 8:
    xmax, nref, tref = map(float, sys.argv[5:8])
    ref = [r for r in macro if r[L.hi[0]] <= xmax and r[L.vol] > 0]
    if ref:
      print("  %d macro cells with x < %g: nrho/nrho_ref %.4f..%.4f  "
            "T/T_ref %.4f..%.4f  speed max %.1f m/s"
            % (len(ref), xmax, min(r[L.nrho] for r in ref) / nref,
               max(r[L.nrho] for r in ref) / nref,
               min(r[L.temp] for r in ref) / tref,
               max(r[L.temp] for r in ref) / tref,
               max(math.sqrt(sum(r[L.vel[d]] ** 2 for d in range(dim)))
                   for r in ref)))

  # 5: resolution of the collision grid

  ppc, kn = [], []
  for r in grid:
    ppc.append(r[L.n])
    if r[L.nrho] > 0 and r[L.temp] > 0:
      lam = 1.0 / (math.pi * math.sqrt(2.0) * DREF ** 2 * r[L.nrho]
                   * (TREF / r[L.temp]) ** (OMEGA - 0.5))
      edge = sum(r[L.hi[d]] - r[L.lo[d]] for d in range(dim)) / dim
      kn.append(lam / edge)
  ppc.sort()
  kn.sort()
  print("\ncollision grid: particles per cell  p1 %.1f p5 %.1f p50 %.1f"
        "  (%.2f%% of cells below 10)"
        % (pct(ppc, 0.01), pct(ppc, 0.05), pct(ppc, 0.5),
           100.0 * sum(x < 10 for x in ppc) / len(ppc)))
  print("                cell Kn = lambda/edge  p1 %.2f p5 %.2f p50 %.2f"
        "  (%.2f%% of cells below 1)"
        % (pct(kn, 0.01), pct(kn, 0.05), pct(kn, 0.5),
           100.0 * sum(x < 1 for x in kn) / len(kn)))

  # reduction

  medges = defaultdict(lambda: [0, 0.0])
  for r in macro:
    e = round(r[L.hi[0]] - r[L.lo[0]], 12)
    medges[e][0] += 1
    medges[e][1] += r[L.vol]
  gedges = defaultdict(int)
  for r in grid:
    gedges[round(r[L.hi[0]] - r[L.lo[0]], 12)] += 1
  print("\ngrid cells %d -> macro cells %d: %.1f times fewer"
        % (len(grid), len(macro), len(grid) / len(macro)))
  print("cell edge      grid cells  macro cells  (macro share of flow volume)")
  for e in sorted(set(medges) | set(gedges), reverse=True):
    c, v = medges[e] if e in medges else (0, 0.0)
    print("  %.6f m  %10d  %10d  (%5.1f%%)"
          % (e, gedges.get(e, 0), c, 100.0 * v / vol_m))

  print("\nPASS" if ok else "\nFAIL")
  return 0 if ok else 1


if __name__ == "__main__":
  sys.exit(main())
