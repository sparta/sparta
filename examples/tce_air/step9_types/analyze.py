"""Step 9 analysis: reaction types beyond dissociation.

Produces, in results/step9_types/:
  fig_types.pdf          top: forward equilibrium rate relative to the input
                         Arrhenius rate, per reaction type, for the
                         microcanonical factor and the earlier treatments;
                         bottom: derived reverse rate relative to k_f/K_eq
  table_types.tex/.txt   the same numbers
  table_percell.txt      forward and reverse exchange rates against the
                         number of particles per cell, with the bias of a
                         rate evaluated at the cell's own temperature
  fig_percell.pdf        the same: the derived reverse (measured) and the
                         cell-temperature rate (computed) against the
                         number of particles per cell
  numbers.json, results.txt, checks.json, summary.pdf

References (tce_ref.py, from the data files only):
  micro forward   the capped fraction <min(P,1)>/<P> of the forward
                  microcanonical probability (ExchangeReverse, forward=True),
                  1 where nothing is capped
  incl            R_inclusion: electronic energy added to the collision
                  energy, Eq. (5) of the paper, vibration left out
  inst            R_instdof: Bird's instantaneous vibrational DOF, no
                  electronic states
  reverse         k_f/K_eq times the capped fraction of the derived reverse
                  probability (ExchangeReverse), 1 where nothing is capped;
                  dissociative recombination is capped below about 15 kK
                  (the low-temperature limit of the paper)
Every reference is evaluated at the run's measured mean temperature, and
the rates use the composition the sample actually has.

The error of each mean is the counting error or the spread over seeds,
whichever is larger.  For the ionization pair the spread wins by an order
of magnitude (1-1.5% against 0.1%): as in step7_cap, a frozen reservoir
keeps its initial sample of spin states (non-reacting collisions conserve
spin and no reaction is performed), for example the NO+ triplets, about 7%
of NO+ at 20 kK, which carry their own share of the recombination.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import pkg                 # noqa: E402
import tce_ref as R        # noqa: E402
sys.modules.pop("runs", None)  # this step's runs.py, not another step's
from runs import (runs, STEP, PAIRS, TYPES_T, treatments, OCC_T,  # noqa: E402
                  PER_CELL)

V = (1.0e-4) ** 3
DT = 1.0e-9
TOL = 0.01


def stats_array(run):
    head, rows = pkg.stats(run.log)
    a = np.array(rows)
    return {h: a[:, i] for i, h in enumerate(head)}


def measure(run, label, species):
    """rate coefficient of reaction label from its tally, the realized
    composition and the run time; with the relative counting error and the
    mean temperature"""
    st = stats_array(run)
    Tm = float(np.mean(st["c_temp"][1:]))
    cnt = [st["c_spc[%d]" % (i + 1)][0] for i in range(4)]
    x = dict(zip(_species(run), [c / sum(cnt) for c in cnt]))
    n = run.variables["NRHO"]
    fnum = n * V / run.variables["NP"]
    t = run.variables["NSTEP"] * DT
    F = pkg.tallies(run.log).get(label, 0)
    if F == 0:
        return None
    a, b = species
    k = F * fnum / (x[a] * n * x[b] * n * V * t)
    return k, 1.0 / math.sqrt(F), Tm, F


def _species(run):
    return [run.variables["S%d" % (i + 1)] for i in range(4)]


def ladder(D, s):
    return D.elec.get(s) or [(0.0, 1.0)]


def mean_err(vals):
    """mean of per-seed ratios; error from counting or the seed spread,
    whichever is larger"""
    y = [v[0] for v in vals]
    m = float(np.mean(y))
    e = math.sqrt(sum((v[0] * v[1]) ** 2 for v in vals)) / len(y)
    if len(y) > 1:
        e = max(e, float(np.std(y, ddof=1)) / math.sqrt(len(y)))
    return m, e


def analyze(size="quick"):
    rep = pkg.Report(STEP + " (" + size + ")")
    out = os.path.join(pkg.results_dir(), STEP)
    os.makedirs(out, exist_ok=True)
    rl = runs(size)
    D = R.Data()
    num, rows = {}, []
    refs = {}
    for pair, (sp, x, flab, blab, lab) in PAIRS.items():
        fwd = D.reaction(flab)
        A, B = fwd["reac"]
        z0, om = D.zrot(A, B), D.pair(A, B)[1]
        th = (D.sp[A]["vibtemp"], D.sp[B]["vibtemp"])
        fw = R.ExchangeReverse(D, fwd, forward=True)
        rv = R.ExchangeReverse(D, fwd)
        refs[pair] = dict(
            micro=lambda T, fw=fw: fw.mean_p(T) / fw.mean_p(T, cap=False),
            incl=lambda T, A=A, B=B, z0=z0, om=om, f=fwd: R.R_inclusion(
                T, ladder(D, A), ladder(D, B), z0, om, f["eta"], f["Ea"]),
            inst=lambda T, th=th, z0=z0, om=om, f=fwd: R.R_instdof(
                T, th[0], th[1], z0, om, f["eta"], f["Ea"]),
            rev=lambda T, rv=rv: rv.mean_p(T) / rv.mean_p(T, cap=False))
        rep.info("%s: %s (Ea %.3f eV, eta %+.2f); reverse %s"
                 % (lab, flab, fwd["Ea"] / R.EV, fwd["eta"], blab))
        for tr in treatments(pair):
            for T in TYPES_T:
                sel = [r for r in rl if r.tag.startswith(
                    "%s_%s_T%d_s" % (pair, tr, T)) and r.done()]
                if not sel:
                    continue
                f_vals, b_vals, Tms, nF, nB = [], [], [], 0, 0
                for r in sel:
                    mf = measure(r, flab, fwd["reac"])
                    if mf is None:
                        continue
                    k, e, Tm, F = mf
                    Tms.append(Tm)
                    nF += F
                    f_vals.append((k / R.arrhenius(fwd, Tm), e))
                    if tr == "micro":
                        mb = measure(r, blab, fwd["prod"])
                        if mb is not None:
                            kb, eb, _, Bn = mb
                            kdb = R.arrhenius(fwd, Tm) / D.keq(fwd, Tm)
                            b_vals.append((kb / kdb, eb))
                            nB += Bn
                if not f_vals:
                    rep.check(False, "%s %s T=%d K: no forward tallies"
                              % (lab, tr, T))
                    continue
                Tm = float(np.mean(Tms))
                m, e = mean_err(f_vals)
                ref = refs[pair][tr](Tm)
                key = "%s_%s_%d" % (pair, tr, T)
                num[key] = dict(forward=[m, 2 * e, ref], T=Tm, tallies=nF)
                rep.check(abs(m - ref) <= 3 * e + TOL * ref,
                          "%s, %s, T=%5.0f K: k/k_Arr %.3f +/- %.3f (2 sd, "
                          "%d tallies), reference %.3f"
                          % (lab, tr, Tm, m, 2 * e, nF, ref),
                          meas=m, ref=ref, sd=e, tol=TOL * ref,
                          label="%s, %s, %.0f K" % (pair, tr, T))
                row = [pair, tr, Tm, m, e, ref, None, None, None]
                if b_vals:
                    mb, eb = mean_err(b_vals)
                    refb = refs[pair]["rev"](Tm)
                    num[key]["reverse"] = [mb, 2 * eb, refb]
                    num[key]["reverse_tallies"] = nB
                    rep.check(abs(mb - refb) <= 3 * eb + TOL * refb,
                              "%s reverse, T=%5.0f K: k_b/(k_f/K_eq) %.3f "
                              "+/- %.3f (2 sd, %d tallies), capped fraction "
                              "%.3f" % (lab, Tm, mb, 2 * eb, nB, refb),
                              meas=mb, ref=refb, sd=eb, tol=TOL * refb,
                              label="%s, reverse, %.0f K" % (pair, T))
                    row[6:] = [mb, eb, refb]
                rows.append(row)
    _occupancy(rep, rl, D, num, out)
    _table(out, rows)
    if rows:
        _fig(out, rows, refs)
    with open(os.path.join(out, "numbers.json"), "w") as fh:
        json.dump(num, fh, indent=1, default=float)
    return rep.write()


def _occupancy(rep, rl, D, num, out):
    """particles per cell: the derived reverse of the exchange pair against
    k_f/K_eq with the same particles in more cells, and the bias a rate
    evaluated at the cell's own temperature would have"""
    sp, x, flab, blab, lab = PAIRS["exch"]
    fwd = D.reaction(flab)
    groups = [("exch_micro_T%d_s" % OCC_T, None)] + [
        ("occ_pc%d_s" % pc, pc) for pc in PER_CELL]
    res = []
    for prefix, pc in groups:
        sel = [r for r in rl if r.tag.startswith(prefix) and r.done()]
        f_vals, b_vals, Tms = [], [], []
        for r in sel:
            mf, mb = measure(r, flab, fwd["reac"]), measure(r, blab,
                                                            fwd["prod"])
            if mf is None or mb is None:
                continue
            Tms.append(mf[2])
            f_vals.append((mf[0] / R.arrhenius(fwd, mf[2]), mf[1]))
            b_vals.append((mb[0] * D.keq(fwd, mb[2])
                           / R.arrhenius(fwd, mb[2]), mb[1]))
        if not b_vals:
            continue
        NP = sel[0].variables["NP"]
        ncell = sel[0].variables.get("NG", 2) ** 3
        res.append((NP / ncell, mean_err(f_vals), mean_err(b_vals),
                    float(np.mean(Tms))))
    if len(res) < 2:
        return
    rep.info("particles per cell: %s and its derived reverse at %.0f K"
             % (flab, OCC_T))
    ref_f, ref_b = res[0][1][0], res[0][2][0]
    L = ["particles per cell | k_f/k_Arr | k_b/(k_f/K_eq) | "
         "k_f(T_cell)/K_eq(T_cell), mean over cells"]
    for N, (mf, ef), (mb, eb), Tm in res:
        bias = R.cell_temperature_bias(D, fwd, Tm, N)
        num["occ_%d" % round(N)] = dict(per_cell=N, forward=[mf, 2 * ef],
                                        reverse=[mb, 2 * eb],
                                        cell_temperature=bias, T=Tm)
        L.append("%8.1f | %.3f +/- %.3f | %.3f +/- %.3f | %.3f"
                 % (N, mf, 2 * ef, mb, 2 * eb, bias))
        if N == res[0][0]:
            rep.info("%.0f per cell (reference): forward %.3f, reverse %.3f"
                     % (N, mf, mb))
            continue
        e0 = res[0][2][1]
        rep.check(abs(mb - ref_b) <= 3 * math.hypot(eb, e0) + TOL,
                  "%5.1f per cell: reverse k_b/(k_f/K_eq) %.3f +/- %.3f "
                  "(2 sd), %.3f at %.0f per cell; a cell-temperature rate "
                  "would be %.3f" % (N, mb, 2 * eb, ref_b, res[0][0], bias),
                  meas=mb, ref=ref_b, sd=math.hypot(eb, e0), tol=TOL,
                  label="reverse, %.0f per cell" % N)
        e0 = res[0][1][1]
        rep.check(abs(mf - ref_f) <= 3 * math.hypot(ef, e0) + TOL,
                  "%5.1f per cell: forward k_f/k_Arr %.3f +/- %.3f (2 sd), "
                  "%.3f at %.0f per cell" % (N, mf, 2 * ef, ref_f, res[0][0]),
                  meas=mf, ref=ref_f, sd=math.hypot(ef, e0), tol=TOL,
                  label="forward, %.0f per cell" % N)
    open(os.path.join(out, "table_percell.txt"), "w").write("\n".join(L)
                                                            + "\n")
    _fig_percell(out, res, D, fwd, blab)


def _fig_percell(out, res, D, fwd, blab):
    """rate over k_f/K_eq against particles per cell: the derived reverse
    as measured, and k_f/K_eq evaluated at the cell's own temperature"""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import paper_style as ps
    ps.apply()
    fig, ax = plt.subplots(figsize=ps.SINGLE)
    Tm = float(np.mean([r[3] for r in res]))
    Ng = np.geomspace(4.0, 8000.0, 60)
    ax.plot(Ng, [R.cell_temperature_bias(D, fwd, Tm, n) for n in Ng],
            color=ps.VERM, lw=ps.LW,
            label="$k_f/K_{\\mathrm{eq}}$ at the cell's own temperature")
    ax.errorbar([r[0] for r in res], [r[2][0] for r in res],
                yerr=[2 * r[2][1] for r in res], fmt="o", color=ps.BLUE,
                mfc="white", ls="none", elinewidth=ps.LW_THIN,
                label="derived reverse, SPARTA (2 sd)")
    ax.axhline(1.0, color=ps.GRAY, lw=0.7, ls=":")
    ax.set_xscale("log")
    ax.set_xlim(3.0, 1.0e4)
    ax.set_ylim(0.9, 1.5)
    ax.set_xlabel("particles per cell")
    ax.set_ylabel("rate / ($k_f/K_{\\mathrm{eq}}$)")
    ax.text(0.97, 0.52, "%s\n%.0f kK, all modes at $T$"
            % (ps.chem(blab), Tm / 1e3), transform=ax.transAxes, ha="right",
            va="center", fontsize=7)
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_percell.pdf"))
    plt.close(fig)


def _table(out, rows):
    L = ["reaction & treatment & $T$ (K) & $k/k_{\\mathrm{Arr}}$ & "
         "reference & $k_b/(k_f/K_{eq})$ & reference \\\\", "\\hline"]
    T = ["%-5s %-6s %7s %16s %8s %16s %8s" % ("pair", "treat", "T", "k/k_Arr",
                                              "ref", "kb/(kf/Keq)", "ref")]
    for pair, tr, Tm, m, e, ref, mb, eb, refb in rows:
        rv = ("%.3f $\\pm$ %.3f & %.3f" % (mb, 2 * eb, refb)
              if mb is not None else "& ")
        L.append("%s & %s & %.0f & %.3f $\\pm$ %.3f & %.3f & %s \\\\"
                 % (PAIRS[pair][2].replace("-->", "$\\to$"), tr, Tm, m,
                    2 * e, ref, rv))
        T.append("%-5s %-6s %7.0f %9.3f +/-%5.3f %8.3f %s"
                 % (pair, tr, Tm, m, 2 * e, ref,
                    "%9.3f +/-%5.3f %8.3f" % (mb, 2 * eb, refb)
                    if mb is not None else ""))
    open(os.path.join(out, "table_types.tex"), "w").write("\n".join(L) + "\n")
    open(os.path.join(out, "table_types.txt"), "w").write("\n".join(T) + "\n")


def _fig(out, rows, refs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import paper_style as ps
    ps.apply()
    pairs = list(PAIRS)
    fig, axs = plt.subplots(2, len(pairs), figsize=(ps.PAGE, 4.3), sharex=True)
    Tg = np.linspace(min(TYPES_T) * 0.92, max(TYPES_T) * 1.04, 25)
    style = {"micro": (ps.BLUE, "o", "microcanonical factor"),
             "incl": (ps.OTHER, "s", "electronic energy added"),
             "inst": (ps.LEGACY, "^", "instantaneous vibrational DOF")}
    for j, pair in enumerate(pairs):
        ax, bx = axs[0, j], axs[1, j]
        trs = sorted({r[1] for r in rows if r[0] == pair},
                     key=list(style).index)
        for tr in trs:
            col, mk, lab = style[tr]
            ax.plot(Tg / 1e3, [refs[pair][tr](t) for t in Tg], color=col,
                    lw=ps.LW)
            pts = [r for r in rows if r[0] == pair and r[1] == tr]
            ax.errorbar([p[2] / 1e3 for p in pts], [p[3] for p in pts],
                        yerr=[2 * p[4] for p in pts], fmt=mk, color=col,
                        mfc="white", ls="none", elinewidth=ps.LW_THIN,
                        label=lab)
        ax.axhline(1.0, color=ps.GRAY, lw=0.7, ls=":")
        flab = ps.chem(PAIRS[pair][2])
        ax.set_title("%s\n%s" % (PAIRS[pair][4], flab), fontsize=7)
        if j == 0:
            ax.set_ylabel("$k/k_{\\mathrm{Arr}}$ (forward)")
        bx.plot(Tg / 1e3, [refs[pair]["rev"](t) for t in Tg], color=ps.BLUE,
                lw=ps.LW, label="capped fraction (prediction)")
        pts = [r for r in rows if r[0] == pair and r[6] is not None]
        bx.errorbar([p[2] / 1e3 for p in pts], [p[6] for p in pts],
                    yerr=[2 * p[7] for p in pts], fmt="o", color=ps.BLUE,
                    mfc="white", ls="none", elinewidth=ps.LW_THIN,
                    label="SPARTA (2 sd)")
        bx.axhline(1.0, color=ps.GRAY, lw=0.7, ls=":")
        blab = ps.chem(PAIRS[pair][3])
        lo, hi = bx.get_ylim()
        bx.set_ylim(lo, hi + 0.32 * (hi - lo))     # headroom for the label
        bx.text(0.04, 0.95, "reverse " + blab, transform=bx.transAxes, va="top",
                fontsize=7)
        bx.set_xlabel("$T$ (kK)")
        ps.ticks(bx, 4)
        if j == 0:
            bx.set_ylabel("$k_b/(k_f/K_{\\mathrm{eq}})$ (derived reverse)")
        ps.panel(ax, "(%s)" % "abc"[j])
        ps.panel(bx, "(%s)" % "def"[j])
    # legends where the panels are empty: forward in (b), reverse in (e)
    h, l = [], []
    for ax in axs[0]:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh)
                l.append(ll)
    axs[0, 1].legend(h, l, loc="lower left", bbox_to_anchor=(0.0, 0.18),
                     fontsize=6)
    axs[1, 1].legend(loc="lower right", fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig_types.pdf"))
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(analyze(sys.argv[1] if len(sys.argv) > 1 else "quick"))
