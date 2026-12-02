"""A free plate accelerated by a cold beam (in.verify.plate).

The exact solution of M dv/dt = 2 rho h (U-v)^2 is compared with the
simulated trajectory, over a timestep sweep and several seeds, which
separates the systematic error of the gas-body coupling (it shrinks
with dt) from the statistical error (it shrinks with seeds).
"""

import math
import numpy as np
import vlib

MASS_N = 2.325e-26
RHO, H, U, T, M, X0 = 1.0e18 * MASS_N, 1.0, 100.0, 0.065, 3.0225e-7, 0.55
KAPPA = 2.0 * RHO * H / M


def v_exact(t):
    return U - U / (1.0 + KAPPA * U * t)


def x_exact(t):
    return X0 + U * t - np.log1p(KAPPA * U * t) / KAPPA


NSTEPS = [125, 250, 500, 1000, 2000]
SEEDS = [12345, 23456, 34567, 45678]


def plate(exe, plt):
    res = {}
    traj = None
    for n in NSTEPS:
        vs, xs = [], []
        for sd in SEEDS:
            rc, out = vlib.run(exe, "in.verify.plate",
                               {"nsteps": n, "sd": sd,
                                "nout": max(1, n // 125)}, timeout=7200)
            if rc:
                raise RuntimeError(out[-2000:])
            s = vlib.stats(out)
            vs.append(s["f_1[4]"][-1])
            xs.append(s["f_1[1]"][-1])
            if n == NSTEPS[-1] and sd == SEEDS[0]:
                traj = s
        res[n] = (np.array(vs), np.array(xs))

    vT, xT = v_exact(T), x_exact(T)
    dts = np.array([T / n for n in NSTEPS])
    ev = np.array([res[n][0].mean() - vT for n in NSTEPS]) / vT
    sv = np.array([res[n][0].std(ddof=1) / math.sqrt(len(SEEDS))
                   for n in NSTEPS]) / vT
    ex = np.array([res[n][1].mean() - xT for n in NSTEPS]) / (xT - X0)
    sx = np.array([res[n][1].std(ddof=1) / math.sqrt(len(SEEDS))
                   for n in NSTEPS]) / (xT - X0)
    # fit error = a dt^p + noise using the points resolved above 2 sigma
    good = np.abs(ex) > 2 * sx
    order_x = vlib.fit_order(dts[good], np.abs(ex[good])) \
        if good.sum() >= 3 else float("nan")
    good_v = np.abs(ev) > 2 * sv
    order_v = vlib.fit_order(dts[good_v], np.abs(ev[good_v])) \
        if good_v.sum() >= 3 else float("nan")

    dtr = T / NSTEPS[-1]
    t = traj["Step"] * dtr
    fig, ax = plt.subplots(1, 3, figsize=(13.0, 3.8))
    ax[0].plot(t, traj["f_1[4]"], lw=0.8, label="simulated (dt = %.2g s)" % dtr)
    ax[0].plot(t, v_exact(t), "--", color="C3", label="exact")
    ax[0].set_xlabel("time (s)")
    ax[0].set_ylabel("plate velocity (m/s)")
    ax[0].set_title("Plate accelerated by the beam")
    ax[0].legend(fontsize=8)
    ax[1].plot(t, traj["f_1[4]"] - v_exact(t), lw=0.6)
    ax[1].axhline(0.0, color="gray", lw=0.6)
    ax[1].set_xlabel("time (s)")
    ax[1].set_ylabel("simulated - exact (m/s)")
    ax[1].set_title("Velocity error along the trajectory (one seed)")
    ax[2].errorbar(dts, np.abs(ev), yerr=2 * sv, fmt="o-", ms=4, capsize=2,
                   label="velocity at T (order %.2f)" % order_v)
    ax[2].errorbar(dts, np.abs(ex), yerr=2 * sx, fmt="s-", ms=4, capsize=2,
                   label="displacement at T (order %.2f)" % order_x)
    ax[2].set_xscale("log")
    ax[2].set_yscale("log")
    ax[2].set_xlabel("timestep (s)")
    ax[2].set_ylabel("|mean of %d seeds - exact| / exact" % len(SEEDS))
    ax[2].set_title("Coupling error vs timestep (bars: 2 sigma)")
    ax[2].legend(fontsize=7)
    path = vlib.savefig(plt, fig, "11_free_plate_dynamics.png")

    table = [{"nsteps": n, "dt": T / n,
              "v_rel_error": float(a), "v_rel_se": float(b),
              "x_rel_error": float(c), "x_rel_se": float(d)}
             for n, a, b, c, d in zip(NSTEPS, ev, sv, ex, sx)]
    return {
        "quantity": "trajectory of a free plate driven by a cold beam",
        "ground_truth": "exact solution of M dv/dt = 2 rho h (U - v)^2",
        "analytic": {"v_T": vT, "x_T": xT},
        "measured": {"v_T_finest": float(res[NSTEPS[-1]][0].mean()),
                     "x_T_finest": float(res[NSTEPS[-1]][1].mean())},
        "rel_error": float(abs(ev[-1])),
        "order_velocity": order_v, "order_displacement": order_x,
        "table": table,
        "detail": "%d seeds per timestep; observed orders: velocity %.2f, "
                  "displacement %.2f (fit over points resolved above 2 "
                  "sigma)" % (len(SEEDS), order_v, order_x),
        "plot": path,
    }, float(abs(ev[-1]))
