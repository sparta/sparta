"""Measurements on the torque-free body (in.verify.freerot).

  rotation  polhode period of |omega| against the Jacobi closed form
  angmom    constancy of L, and L reconstructed from the reported pose
  order     observed order of rotate euler and rotate richardson
"""

import math
import numpy as np
import vlib

DECK = "in.verify.freerot"
I_ASYM = [2.0e-23, 3.0e-23, 4.0e-23]
L0 = [1.0e-23, 1.0e-23, 1.0e-23]


def _series(exe, **kw):
    rc, out = vlib.run(exe, DECK, kw)
    if rc:
        raise RuntimeError("deck failed (rc=%d):\n%s" % (rc, out[-2000:]))
    return vlib.stats(out), out


def rotation(exe, plt):
    """Period of |omega| vs the analytic polhode period."""
    dt, nsteps = 1.0e-3, 100000
    s, _ = _series(exe, sym=0, rot="richardson", dtv=dt,
                   nsteps=nsteps, nout=1, tag="rot")
    t = s["Step"] * dt
    w = np.sqrt(s["f_1[13]"] ** 2 + s["f_1[14]"] ** 2 + s["f_1[15]"] ** 2)

    measured, npk = vlib.period_from_peaks(t, w)
    analytic, m = vlib.polhode_period(I_ASYM, L0)
    rel = abs(measured - analytic) / analytic

    fig, ax = plt.subplots(2, 1, figsize=(6.4, 5.0),
                           gridspec_kw={"height_ratios": [2, 1]})
    ax[0].plot(t, w, lw=0.7)
    for k in range(int(t[-1] / analytic) + 1):
        ax[0].axvline(k * analytic, color="C3", lw=0.6, ls="--")
    ax[0].set_xlabel("time (s)")
    ax[0].set_ylabel(r"$|\omega|$  (rad/s)")
    ax[0].set_title("Torque-free polhode: $|\\omega|$ over %g s\n"
                    "measured period %.9f s, analytic %.9f s "
                    "(rel %.1e, %d peaks)"
                    % (t[-1], measured, analytic, rel, npk))
    one = t <= analytic
    ax[1].plot(t[one] / analytic, w[one], lw=0.9)
    ax[1].set_xlabel("time / analytic period")
    ax[1].set_ylabel(r"$|\omega|$")
    ax[1].set_title("one period (dashed lines above are the analytic period)")
    path = vlib.savefig(plt, fig, "01_polhode_period.png")

    return {
        "quantity": "polhode period of |omega|, torque-free asymmetric body",
        "ground_truth": "2K(m)/lambda, Jacobi elliptic solution of Euler's "
                        "equations (Landau Mechanics sec. 37)",
        "analytic": analytic, "measured": measured, "rel_error": rel,
        "detail": "I = 2,3,4e-23; L = 1,1,1e-23; m = %.6f; dt = %g; "
                  "%d periods in the record" % (m, dt, npk - 1),
        "plot": path,
    }, rel


def angmom(exe, plt):
    """L is exactly constant with zero torque; check the value the fix
    writes, and L rebuilt from the reported quaternion and omega."""
    dt, nsteps = 1.0e-3, 100000
    s, _ = _series(exe, sym=0, rot="richardson", dtv=dt,
                   nsteps=nsteps, nout=100, tag="am")

    st = vlib.outfile_state("L.am")
    Lout = np.array([st["lx"], st["ly"], st["lz"]])
    Lexact = np.array(L0)
    # bitwise: the fix must still hold the doubles it was given
    bitwise = all(Lout[i] == np.float64(L0[i]) for i in range(3))
    outfile_rel = float(np.linalg.norm(Lout - Lexact) / np.linalg.norm(Lexact))

    # independent reconstruction L = R Ibody R^T omega
    Ibody = np.diag(I_ASYM)
    rels = []
    for k in range(len(s["Step"])):
        q = np.array([s["f_1[16]"][k], s["f_1[17]"][k],
                      s["f_1[18]"][k], s["f_1[19]"][k]])
        w = np.array([s["f_1[13]"][k], s["f_1[14]"][k], s["f_1[15]"][k]])
        R = vlib.quat_to_rot(q)
        L = R @ Ibody @ R.T @ w
        rels.append(float(np.linalg.norm(L - Lexact) /
                          np.linalg.norm(Lexact)))
    rels = np.array(rels)
    t = s["Step"] * dt

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.semilogy(t, np.maximum(rels, 1e-18), lw=0.8)
    ax.axhline(2.2e-16, color="C3", lw=0.8, ls="--",
               label="double precision eps")
    ax.set_xlabel("time (s)")
    ax.set_ylabel(r"$|L_{\mathrm{rebuilt}} - L_0| / |L_0|$")
    ax.set_title("Angular momentum, torque-free: rebuilt as $R I R^{T}"
                 "\\omega$ from the reported pose\n"
                 "max %.1e, median %.1e; outfile value bitwise exact: %s"
                 % (rels.max(), np.median(rels), bitwise))
    ax.legend(fontsize=8)
    path = vlib.savefig(plt, fig, "02_angular_momentum.png")

    return {
        "quantity": "angular momentum of a torque-free body",
        "ground_truth": "exactly constant at its initial value",
        "analytic": 0.0, "measured": float(rels.max()),
        "rel_error": float(rels.max()),
        "detail": "outfile L bitwise equal to the input: %s (rel %.1e); "
                  "independent reconstruction R I R^T omega over %d samples: "
                  "max %.2e, median %.2e"
                  % (bitwise, outfile_rel, len(rels), rels.max(),
                     np.median(rels)),
        "plot": path,
    }, float(rels.max())


def order(exe, plt):
    """Observed order of the two orientation update schemes."""
    dt0, n0 = 1.0e-3, 1000          # dt0 * n0 = 1 s of simulated time
    nref = 10                       # reference is dt0 / 2**nref
    levels = list(range(0, 10))

    def pose(rot, k):
        s, _ = _series(exe, sym=0, rot=rot, dtv=dt0 / 2 ** k,
                       nsteps=n0 * 2 ** k, nout=n0 * 2 ** k,
                       tag="ord")
        return np.array([s["f_1[16]"][-1], s["f_1[17]"][-1],
                         s["f_1[18]"][-1], s["f_1[19]"][-1]])

    import json as _json
    import os as _os
    cache = _os.path.join(vlib.THISDIR, "cache_order.json")
    if _os.path.exists(cache):
        raw = _json.load(open(cache))
        res = {r: (np.array(v[0]), np.array(v[1])) for r, v in raw.items()}
    else:
        qref = pose("richardson", nref)
        res = {}
        for rot in ("euler", "richardson"):
            hs, errs = [], []
            for k in levels:
                q = pose(rot, k)
                hs.append(dt0 / 2 ** k)
                errs.append(vlib.quat_angle(q, qref))
            res[rot] = (np.array(hs), np.array(errs))
        _json.dump({r: [list(v[0]), list(v[1])] for r, v in res.items()},
                   open(cache, "w"))

    # Observed order between each pair of neighbouring timesteps.  The
    # fit is taken over the contiguous range that is asymptotic at both
    # ends: coarse steps are outside the asymptotic range, and once the
    # error approaches the precision of the reference comparison the
    # ratios stop meaning anything.  FLOOR is that precision.
    FLOOR = 1e-11
    fits, ladders = {}, {}
    for rot, (hs, errs) in res.items():
        ladders[rot] = [float(np.log2(errs[i] / errs[i + 1]))
                        for i in range(len(errs) - 1)]
        keep = np.where(errs > FLOOR)[0]
        if len(keep) > 2:
            sel = keep[1:]                      # drop the coarsest point
            fits[rot] = vlib.fit_order(hs[sel], errs[sel])
        else:
            fits[rot] = float("nan")

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for rot, c, nominal in (("euler", "C0", 1), ("richardson", "C1", 2)):
        hs, errs = res[rot]
        ax.loglog(hs, np.maximum(errs, 1e-16), "o-", color=c, ms=4,
                  label="rotate %s (fit %.3f, nominal %d)"
                        % (rot, fits[rot], nominal))
        ref = errs[1] * (hs / hs[1]) ** nominal
        ax.loglog(hs, ref, color=c, lw=0.7, ls="--", alpha=0.6)
    ax.axhline(1e-10, color="gray", lw=0.7, ls=":",
               label="roundoff floor used to trim the fit")
    ax.set_xlabel("timestep (s)")
    ax.set_ylabel("orientation error at t = 1 s (rad)")
    ax.set_title("Integrator order of the orientation update\n"
                 "error against a richardson reference at dt = %.3g s"
                 % (dt0 / 2 ** nref))
    ax.legend(fontsize=8)
    path = vlib.savefig(plt, fig, "03_integrator_order.png")

    worst = max(abs(fits["euler"] - 1.0), abs(fits["richardson"] - 2.0))
    return {
        "quantity": "order of the orientation update in the timestep",
        "ground_truth": "rotate euler 1, rotate richardson 2",
        "analytic": "1 and 2",
        "measured": "%.3f and %.3f" % (fits["euler"], fits["richardson"]),
        "rel_error": worst,
        "detail": "ten timestep halvings from %g s; reference richardson at "
                  "%.3g s; fit over the points whose error exceeds %g rad, "
                  "coarsest dropped. per-halving orders euler %s, "
                  "richardson %s"
                  % (dt0, dt0 / 2 ** nref, FLOOR,
                     " ".join("%.2f" % v for v in ladders["euler"]),
                     " ".join("%.2f" % v for v in ladders["richardson"])),
        "plot": path,
    }, worst
