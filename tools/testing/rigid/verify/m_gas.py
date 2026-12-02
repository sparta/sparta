"""Gas-body conservation (in.verify.momentum, in.verify.angmom).

  momentum  gas + body linear momentum, with the half-step impulse
  angmom    gas + body + wall angular momentum in a closed container
  pusher    the per-step update identity of the body integrator
"""

import math
import numpy as np
import vlib

MASS_N = 2.325e-26


def momentum(exe, plt):
    fnum, M, dt = 0.001, 1.0e-22, 1.0e-4
    nsteps = 20000
    rc, out = vlib.run(exe, "in.verify.momentum",
                       {"nsteps": nsteps, "nout": 10}, timeout=7200)
    if rc:
        raise RuntimeError(out[-2000:])
    s = vlib.stats(out)
    pg = MASS_N * fnum * s["c_r"]
    pb = M * s["f_1[4]"]
    half = 0.5 * dt * s["f_1[7]"]
    raw = pg + pb
    exact = raw + half
    full = raw + 2.0 * half
    p0 = exact[0]
    t = s["Step"] * dt
    share = pb[-1] / p0

    def dev(x):
        return np.abs(x - x[0]) / abs(p0)

    fig, ax = plt.subplots(1, 2, figsize=(12.0, 4.0))
    ax[0].plot(t, pg / p0, label="gas")
    ax[0].plot(t, pb / p0, label="body")
    ax[0].set_xlabel("time (s)")
    ax[0].set_ylabel("x momentum / total")
    ax[0].set_title("Momentum exchange: the body ends with %.0f%%" %
                    (100 * share))
    ax[0].legend(fontsize=8)
    for y, lab in ((dev(raw), "gas + body"),
                   (dev(full), "+ a full step of impulse"),
                   (dev(exact), "+ half a step of impulse (the invariant)")):
        ax[1].semilogy(t, np.maximum(y, 1e-18), lw=0.8, label=lab)
    ax[1].axhline(2.2e-16, color="gray", ls=":", lw=0.7)
    ax[1].set_xlabel("time (s)")
    ax[1].set_ylabel("|P(t) - P(0)| / P(0)")
    ax[1].set_title("Only the half-step form is conserved to roundoff")
    ax[1].legend(fontsize=7)
    path = vlib.savefig(plt, fig, "07_momentum_invariant.png")

    worst = float(dev(exact).max())
    return {
        "quantity": "gas + body linear momentum",
        "ground_truth": "exactly conserved once the half step of impulse "
                        "in flight is counted",
        "analytic": 0.0, "measured": worst, "rel_error": worst,
        "detail": "body absorbs %.0f%% of the total; max drift: bare sum "
                  "%.1e, full-step correction %.1e, half-step %.1e"
                  % (100 * share, dev(raw).max(), dev(full).max(), worst),
        "plot": path,
    }, worst


def _angmom_run(exe, nsteps=5000):
    rc, out = vlib.run(exe, "in.verify.angmom", {"nsteps": nsteps},
                       timeout=7200)
    if rc:
        raise RuntimeError(out[-2000:])
    return vlib.stats(out)


IZZ, W0, DT, FNUM = 2.0e-5, 100.0, 2.0e-4, 2.0e15
_CACHE = {}


def angmom(exe, plt):
    s = _CACHE.setdefault("run", _angmom_run(exe))
    lg = MASS_N * FNUM * s["c_lg"]
    lb = IZZ * s["f_1[15]"]
    # orbital part of the body about the centre; the body barely moves
    M = 1.0e6
    lorb = M * ((s["f_1[1]"] - 5.0) * s["f_1[5]"] -
                (s["f_1[2]"] - 5.0) * s["f_1[4]"])
    half = 0.5 * DT * s["f_1[12]"]
    walls = DT * np.cumsum(s["c_wt"])
    inv = lg + lb + lorb + half + walls
    L0 = IZZ * W0
    t = s["Step"] * DT
    dev = np.abs(inv - inv[0]) / L0
    nohalf = np.abs(lg + lb + lorb + walls - inv[0]) / L0
    nowall = np.abs(lg + lb + lorb + half - inv[0]) / L0
    spin = lb[-1] / lb[0]

    # a particle the fix deletes inside the body takes its angular
    #   momentum with it; the exchange itself is judged on the steps
    #   with no deletion, and every jump must coincide with one
    step_change = np.abs(np.diff(inv)) / L0
    deleted = np.diff(s["Np"]) < 0
    ndel = int(np.sum(np.diff(s["Np"])[deleted]) * -1)
    clean = step_change[~deleted]
    jumps = step_change[deleted]
    worst_clean = float(clean.max())
    unexplained = int(np.sum(step_change[~deleted] > 1e-10))

    fig, ax = plt.subplots(1, 2, figsize=(12.0, 4.0))
    ax[0].plot(t, lb / L0, label="body spin")
    ax[0].plot(t, lg / L0, label="gas")
    ax[0].plot(t, walls / L0, label="taken up by the walls")
    ax[0].set_xlabel("time (s)")
    ax[0].set_ylabel("angular momentum / initial body spin")
    ax[0].set_title("Angular momentum exchange: the disc keeps %.0f%% "
                    "of its spin" % (100 * spin))
    ax[0].legend(fontsize=8)
    for y, lab in ((nowall, "without the wall torque"),
                   (nohalf, "without the half step"),
                   (dev, "the invariant")):
        ax[1].semilogy(t, np.maximum(y, 1e-18), lw=0.8, label=lab)
    for k in np.where(deleted)[0]:
        ax[1].axvline(t[k + 1], color="C3", lw=0.6, ls=":")
    ax[1].set_xlabel("time (s)")
    ax[1].set_ylabel("|L(t) - L(0)| / L_spin(0)")
    ax[1].set_title("Gas + body + walls, about the container centre\n"
                    "(dotted: steps where the fix deleted a particle "
                    "inside the disc)")
    ax[1].legend(fontsize=7)
    path = vlib.savefig(plt, fig, "08_angular_momentum_exchange.png")

    return {
        "quantity": "gas + body angular momentum in a closed container",
        "ground_truth": "L_gas + L_body + dt tau_body/2 + sum dt tau_walls "
                        "is exactly conserved (collisionless gas), except "
                        "for what a deleted particle takes away",
        "analytic": 0.0, "measured": worst_clean, "rel_error": worst_clean,
        "deleted_particles": ndel,
        "jumps_at_deletions": [float(x) for x in jumps],
        "steps_with_unexplained_change": unexplained,
        "detail": "disc spins down to %.0f%% of its initial spin; largest "
                  "per-step change of the invariant on steps with no "
                  "deletion %.1e of the initial spin; %d particles deleted "
                  "inside the spinning disc, at the only steps where it "
                  "jumps (%s); overall drift %.1e, %.1e without the wall "
                  "torque, %.1e without the half step"
                  % (100 * spin, worst_clean, ndel,
                     ", ".join("%.1e" % x for x in jumps), dev.max(),
                     nowall.max(), nohalf.max()),
        "plot": path,
    }, (worst_clean if unexplained == 0 else 1.0)


def pusher(exe, plt):
    """Izz*(w(n) - w(n-1)) = dt/2 (tau(n-1) + tau(n)), and the same for
    the COM velocity: the velocity Verlet form the fix documents."""
    s = _CACHE.setdefault("run", _angmom_run(exe))
    w, tau = s["f_1[15]"], s["f_1[12]"]
    dL = IZZ * np.diff(w)
    verlet = 0.5 * DT * (tau[:-1] + tau[1:])
    euler = DT * tau[1:]                  # the scheme before Verlet
    scale = np.sqrt(np.mean(verlet[1:] ** 2))
    rv = (dL - verlet)[1:] / scale
    re = (dL - euler)[1:] / scale
    n = np.arange(2, len(w))

    fig, ax = plt.subplots(1, 2, figsize=(12.0, 4.0))
    ax[0].plot(n, dL[1:], lw=0.5, label="Izz * change in omega")
    ax[0].plot(n, verlet[1:], lw=0.5, ls="--",
               label="dt/2 (tau(n-1) + tau(n))")
    ax[0].set_xlabel("step")
    ax[0].set_ylabel("angular impulse per step (N m s)")
    ax[0].set_title("Per-step angular momentum change of the disc")
    ax[0].legend(fontsize=8)
    ax[1].semilogy(n, np.maximum(np.abs(re), 1e-18), lw=0.5,
                   label="vs dt tau(n): max %.1e" % np.abs(re).max())
    ax[1].semilogy(n, np.maximum(np.abs(rv), 1e-18), lw=0.5,
                   label="vs dt/2 (tau(n-1)+tau(n)): max %.1e"
                         % np.abs(rv).max())
    ax[1].set_xlabel("step")
    ax[1].set_ylabel("residual / rms per-step impulse")
    ax[1].set_title("Only the velocity Verlet form holds, to roundoff")
    ax[1].legend(fontsize=7)
    path = vlib.savefig(plt, fig, "09_pusher_identity.png")

    worst = float(np.abs(rv).max())
    return {
        "quantity": "per-step update of the body angular momentum",
        "ground_truth": "Izz (w(n) - w(n-1)) = dt/2 (tau(n-1) + tau(n)), "
                        "the velocity Verlet form",
        "analytic": 0.0, "measured": worst, "rel_error": worst,
        "detail": "residual relative to the rms per-step impulse: rms "
                  "%.1e, max %.1e; the single-step form fails at %.1e"
                  % (math.sqrt(np.mean(rv ** 2)), worst, np.abs(re).max()),
        "plot": path,
    }, worst
