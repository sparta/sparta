"""Measurements on the push-off contact (in.verify.contact, in.verify.facet).

  restitution  damped one-sided contact against its closed form
  elastic      elastic flat contact: energy error vs timestep
  facet        elastic contact with a faceted circle: energy error vs dt
"""

import math
import numpy as np
import vlib

M, K, G, CUT, V0 = 1.0e-22, 1.0e-18, 3.0e-21, 0.3, 10.0
T_RUN = 0.3          # s: approach (0.12 s), contact (<0.02 s), recede
NCONTACT = 4         # (corner, element) pairs: 2 leading corners x 2 lines


def e_closed_form(n=NCONTACT, m=M, k=K, g=G):
    """Restitution of a one-sided linear spring-dashpot.

    m x'' = -k x - g x' while k x + g x' > 0.  The contact ends when the
    force reaches zero, at omega_d t = pi - 2 asin(zeta), not when x
    returns to zero, which gives e = exp(-zeta (pi - 2 asin zeta) /
    sqrt(1 - zeta^2)).
    """
    keff, geff = n * k, n * g
    z = geff / (2.0 * math.sqrt(m * keff))
    return math.exp(-z * (math.pi - 2.0 * math.asin(z)) /
                    math.sqrt(1.0 - z * z)), z


def _bounce(exe, dt, pdamp, nout=None):
    n = int(round(T_RUN / dt))
    rc, out = vlib.run(exe, "in.verify.contact",
                       {"dtv": repr(dt), "nsteps": n, "nout": nout or n,
                        "pdamp": repr(pdamp), "pk": repr(K),
                        "pcut": repr(CUT), "v0": repr(V0)})
    if rc:
        raise RuntimeError(out[-2000:])
    return vlib.stats(out)


def restitution(exe, plt):
    e_exact, zeta = e_closed_form()
    dts = [1.0e-4 / 2 ** i for i in range(8)]
    es = []
    for dt in dts:
        s = _bounce(exe, dt, G)
        es.append(abs(s["f_1[4]"][-1]) / V0)
    es = np.array(es)
    err = np.abs(es - e_exact)
    order = vlib.fit_order(dts[2:], err[2:])

    # the force law the code applies, read back from one fine trajectory:
    #   F = a*delta + b*(approach speed) while F > 0
    # the dashpot sees the velocity the body moved with during the step,
    #   the mid-step velocity of velocity Verlet, v(n+1/2) = v(n+1) -
    #   dt F(n+1) / 2M, not the end-of-step velocity the fix reports;
    #   fitting against the reported velocity instead scales both
    #   coefficients by 1 + gamma_eff dt / 2M
    dtf = dts[-1]
    s = _bounce(exe, dtf, G, nout=1)
    x, v, F = s["f_1[1]"], s["f_1[4]"], s["f_1[20]"]
    delta = CUT - (x - 0.5)
    on = np.where(F > 0)[0]
    smid = -(v - 0.5 * dtf * F / M)
    A = np.vstack([delta[on], smid[on]]).T
    (a, b), *_ = np.linalg.lstsq(A, F[on], rcond=None)
    resid = float(np.max(np.abs(A @ np.array([a, b]) - F[on])) / F.max())
    Aend = np.vstack([delta[on], -v[on]]).T
    (aend, bend), *_ = np.linalg.lstsq(Aend, F[on], rcond=None)

    fig, ax = plt.subplots(1, 3, figsize=(12.0, 3.8))
    ax[0].semilogx(dts, es, "o-", ms=4, label="measured")
    ax[0].axhline(e_exact, color="C3", ls="--",
                  label="closed form %.6f" % e_exact)
    ax[0].axhline(e_closed_form(2)[0], color="gray", ls=":",
                  label="if each corner counted once: %.4f"
                        % e_closed_form(2)[0])
    ax[0].set_xlabel("timestep (s)")
    ax[0].set_ylabel("coefficient of restitution")
    ax[0].set_title("Damped contact: restitution")
    ax[0].legend(fontsize=7)
    ax[1].loglog(dts, err, "o-", ms=4)
    ref = err[2] * (np.array(dts) / dts[2]) ** round(order)
    ax[1].loglog(dts, ref, "--", color="gray",
                 label="slope %d" % round(order))
    ax[1].set_xlabel("timestep (s)")
    ax[1].set_ylabel("|e - e_closed_form|")
    ax[1].set_title("convergence, fitted order %.2f" % order)
    ax[1].legend(fontsize=7)
    t = s["Step"] * dtf
    w = (t > 0.115) & (t < 0.145)
    ax[2].plot(delta[w] * 1e3, F[w] * 1e19, lw=0.9)
    ax[2].set_xlabel("compression of each corner (mm)")
    ax[2].set_ylabel("push force on COM (1e-19 N)")
    ax[2].set_title("force law read back: %.6g*delta + %.6g*speed\n"
                    "(4k = %.1e, 4*gamma = %.1e; mid-step speed; "
                    "resid %.0e)" % (a, b, NCONTACT * K, NCONTACT * G, resid))
    path = vlib.savefig(plt, fig, "04_contact_restitution.png")

    rel = abs(es[-1] - e_exact) / e_exact
    table = [{"dt": d, "e": float(e), "error": float(x)}
             for d, e, x in zip(dts, es, err)]
    return {
        "quantity": "coefficient of restitution of the damped push-off "
                    "contact",
        "ground_truth": "closed form for a one-sided linear spring-dashpot "
                        "with N = 4 contacts: e = exp(-zeta(pi - 2 asin "
                        "zeta)/sqrt(1-zeta^2)), zeta = %.6f" % zeta,
        "analytic": e_exact, "measured": float(es[-1]), "rel_error": rel,
        "order": order,
        "force_law": {"k_eff": float(a), "gamma_eff": float(b),
                      "expected_k_eff": NCONTACT * K,
                      "expected_gamma_eff": NCONTACT * G,
                      "max_rel_residual": resid,
                      "fit_with_end_of_step_velocity":
                          {"k_eff": float(aend), "gamma_eff": float(bend),
                           "ratio": float(aend / (NCONTACT * K)),
                           "predicted_ratio":
                               1.0 + NCONTACT * G * dtf / (2.0 * M)}},
        "table": table,
        "detail": "m=%g, k=%g, gamma=%g, cutoff=%g, v0=%g; finest dt %.3g; "
                  "e error %.1e; fitted order %.2f (first order: the dashpot "
                  "force jumps at contact onset and uses the mid-step "
                  "velocity); force law read back as %.10g k and %.10g gamma"
                  % (M, K, G, CUT, V0, dts[-1], rel, order,
                     a / K, b / G),
        "plot": path,
    }, rel


def elastic(exe, plt):
    """pdamp 0: e = 1 exactly; the deviation is integration error."""
    dts = [1.0e-4 / 2 ** i for i in range(8)]
    errs = []
    for dt in dts:
        s = _bounce(exe, dt, 0.0)
        errs.append(abs(abs(s["f_1[4]"][-1]) / V0 - 1.0))
    return dts, np.array(errs)


def facet(exe, plt):
    """Elastic contact with a 200-segment circle: KE error vs dt."""
    t_run = 0.2
    dts = [1.0e-4 / 2 ** i for i in range(6)]
    rels = []
    ke0 = 0.5 * 1.0e-21 * 40.0 ** 2
    for dt in dts:
        n = int(round(t_run / dt))
        rc, out = vlib.run(exe, "in.verify.facet",
                           {"dtv": repr(dt), "nsteps": n, "nout": n})
        if rc:
            raise RuntimeError(out[-2000:])
        s = vlib.stats(out)
        if s["f_1[20]"][-1] != 0.0 or s["f_1[21]"][-1] != 0.0:
            raise RuntimeError("body still in contact at the end, dt=%g" % dt)
        rels.append(abs(s["v_ke"][-1] - ke0) / ke0)
    return dts, np.array(rels)


def energy(exe, plt):
    """Both elastic cases on one plot, with the observed orders."""
    d1, e1 = elastic(exe, plt)
    d2, e2 = facet(exe, plt)
    o1 = vlib.fit_order(d1[2:], e1[2:])
    o2 = vlib.fit_order(d2[1:], e2[1:])

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.loglog(d1, e1, "o-", ms=4,
              label="flat boundary, 2 corners (order %.2f)" % o1)
    ax.loglog(d2, e2, "s-", ms=4,
              label="200-segment circle (order %.2f)" % o2)
    for d, e in ((d1, e1), (d2, e2)):
        ax.loglog(d, e[2] * (np.array(d) / d[2]) ** 2, ls="--",
                  color="gray", lw=0.7)
    ax.set_xlabel("timestep (s)")
    ax.set_ylabel("|KE after - KE before| / KE before")
    ax.set_title("Elastic push-off contact: energy error is pure "
                 "integration error\n(dashed: slope 2)")
    ax.legend(fontsize=8)
    path = vlib.savefig(plt, fig, "05_contact_energy.png")

    worst = max(abs(o1 - 2.0), abs(o2 - 2.0))
    return {
        "quantity": "energy error of elastic push-off contacts vs timestep",
        "ground_truth": "zero in the limit dt -> 0, second order (the "
                        "force is the gradient of a potential, integrated "
                        "by velocity Verlet)",
        "analytic": "order 2",
        "measured": "order %.2f (flat), %.2f (faceted circle)" % (o1, o2),
        "rel_error": worst,
        "table": {"flat": [{"dt": d, "rel_energy_error": float(e)}
                           for d, e in zip(d1, e1)],
                  "facet": [{"dt": d, "rel_energy_error": float(e)}
                            for d, e in zip(d2, e2)]},
        "detail": "finest dt: flat %.2e, faceted %.2e"
                  % (e1[-1], e2[-1]),
        "plot": path,
    }, worst
