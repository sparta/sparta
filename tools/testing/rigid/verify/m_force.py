"""Free-molecular force and torque on a body held fixed in a cold
collimated beam (in.verify.fmforce), against the closed form.

Closed form, for a convex polygon in a beam of density rho = n m and
speed U along +x, with thermal speed negligible against U: a face of
length l and outward normal nhat faces the beam when cos(a) = -nhat_x
> 0, and receives a number flux n U l cos(a).  Each particle gives the
body m (v_in - v_out):

  specular   v_out = v_in - 2 (v_in . nhat) nhat
             F_face = -2 rho U^2 l cos^2(a) nhat
  diffuse    v_out has mean c nhat, c = sqrt(pi k Tw / (2 m)), the
             flux-weighted mean normal speed of a half-Maxwellian at Tw
             F_face = rho U l cos(a) (U xhat - c nhat)

The flux is uniform along a straight face, so each face force acts at
its midpoint, and the torque about the COM is the sum of
(midpoint - COM) x F_face.  Faces turned away from the beam see no
particles, and on a convex body no face shadows another.
"""

import math
import os
import numpy as np
import vlib

KB = 1.380649e-23
MASS_N = 2.325e-26          # air.species
NRHO = 1.0e18

# --------------------------------------------------------------- geometry

def rect(cx, cy, length, thick, ang_deg):
    """Thin rectangle centred at (cx,cy): its long side 'length' along y
    before rotation by ang_deg counter-clockwise.  Vertices CCW."""
    a = math.radians(ang_deg)
    hx, hy = thick / 2.0, length / 2.0
    pts = [(-hx, -hy), (hx, -hy), (hx, hy), (-hx, hy)]
    return [(cx + x * math.cos(a) - y * math.sin(a),
             cy + x * math.sin(a) + y * math.cos(a)) for x, y in pts]


def circle(cx, cy, r, n):
    return [(cx + r * math.cos(2 * math.pi * i / n),
             cy + r * math.sin(2 * math.pi * i / n)) for i in range(n)]


def write_surf(path, verts, title):
    """SPARTA 2d surf file.  Vertices are CCW; each line runs from vertex
    i+1 to vertex i, so its SPARTA normal (z x (p2-p1)) points out of the
    body, as fix rigid requires."""
    n = len(verts)
    with open(os.path.join(vlib.THISDIR, path), "w") as f:
        f.write("%s\n\n%d points\n%d lines\n\nPoints\n\n" % (title, n, n))
        for i, (x, y) in enumerate(verts):
            f.write("%d %.17g %.17g\n" % (i + 1, x, y))
        f.write("\nLines\n\n")
        for i in range(n):
            f.write("%d %d %d\n" % (i + 1, (i + 1) % n + 1, i + 1))


def closed_form(verts, com, U, model, tw=300.0, rho=NRHO * MASS_N):
    """Force (fx, fy) and torque tz on the body, per unit depth."""
    c = math.sqrt(math.pi * KB * tw / (2.0 * MASS_N))
    F = np.zeros(2)
    tz = 0.0
    n = len(verts)
    for i in range(n):
        p, q = np.array(verts[i]), np.array(verts[(i + 1) % n])
        e = q - p
        l = float(np.linalg.norm(e))
        nhat = np.array([e[1], -e[0]]) / l      # outward, CCW polygon
        cosa = -nhat[0]
        if cosa <= 0.0:
            continue
        if model == "specular":
            f = -2.0 * rho * U * U * l * cosa * cosa * nhat
        else:
            f = rho * U * l * cosa * (U * np.array([1.0, 0.0]) - c * nhat)
        mid = 0.5 * (p + q) - np.array(com)
        F += f
        tz += mid[0] * f[1] - mid[1] * f[0]
    return float(F[0]), float(F[1]), float(tz)

# ------------------------------------------------------------------ cases

PLATE = rect(1.05, 1.5, 1.0, 0.1, 0.0)
CASES = [
    # name, verts, com, U, model, label
    ("plate_specular", PLATE, (1.05, 1.5), 100.0, "specular",
     "flat plate normal to the beam, specular, U = 100 m/s"),
    ("plate_diffuse", PLATE, (1.05, 1.5), 1000.0, "diffuse",
     "same plate, diffuse at 300 K, U = 1000 m/s"),
    ("plate_30deg", rect(1.2, 1.5, 1.0, 0.1, 30.0), (1.2, 1.5), 100.0,
     "specular", "plate inclined 30 degrees, specular, U = 100 m/s"),
    ("circle64", circle(1.2, 1.5, 0.5, 64), (1.2, 1.5), 100.0, "specular",
     "64-segment circle r = 0.5, specular, U = 100 m/s"),
    ("plate_offset", PLATE, (1.05, 1.25), 100.0, "specular",
     "plate with COM 0.25 below its centre: torque, specular"),
]

NSTEPS = 20000
NSKIP = 2000         # beam transit + reflected population settling
NBLOCK = 50


def _block_mean_se(x, nblock=NBLOCK):
    m = len(x) // nblock
    b = np.array([x[i * m:(i + 1) * m].mean() for i in range(nblock)])
    return float(b.mean()), float(b.std(ddof=1) / math.sqrt(nblock))


def run_case(exe, name, verts, com, U, model):
    surf = "data.fm.%s" % name
    write_surf(surf, verts, "%s: free-molecular force verification body"
               % name)
    dt = 0.25 / U                        # the beam moves 0.25 m a step
    rc, out = vlib.run(exe, "in.verify.fmforce",
                       {"surf": surf, "cx": repr(com[0]), "cy": repr(com[1]),
                        "U": repr(U), "sc": model, "dtv": repr(dt),
                        "nsteps": NSTEPS, "nout": 1}, timeout=7200)
    if rc:
        raise RuntimeError("%s failed:\n%s" % (name, out[-2000:]))
    s = vlib.stats(out)
    sel = slice(NSKIP + 1, None)
    meas = {}
    for key, col in (("fx", "f_1[7]"), ("fy", "f_1[8]"), ("tz", "f_1[12]")):
        meas[key] = _block_mean_se(s[col][sel])
    drift = float(np.hypot(s["f_1[1]"][-1] - s["f_1[1]"][0],
                           s["f_1[2]"][-1] - s["f_1[2]"][0]))
    return meas, drift, float(np.mean(s["Np"]))


def force(exe, plt):
    rows = []
    worst_sigma, worst_rel = 0.0, 0.0
    for name, verts, com, U, model, label in CASES:
        exact = dict(zip(("fx", "fy", "tz"),
                         closed_form(verts, com, U, model)))
        meas, drift, np_mean = run_case(exe, name, verts, com, U, model)
        scale = max(abs(exact["fx"]), abs(exact["fy"]))
        for key in ("fx", "fy", "tz"):
            m, se = meas[key]
            a = exact[key]
            # components that vanish by symmetry are judged against the
            #   force scale, not themselves
            ref = abs(a) if abs(a) > 1e-6 * scale * (1 if key != "tz" else 0.1) \
                else None
            nsig = (m - a) / se if se > 0 else float("inf")
            rel = abs(m - a) / ref if ref else None
            rows.append({"case": name, "label": label, "component": key,
                         "analytic": a, "measured": m, "std_error": se,
                         "n_sigma": nsig, "rel_error": rel,
                         "rel_se": (se / ref) if ref else None,
                         "body_drift_m": drift, "particles": np_mean})
            if ref:
                worst_sigma = max(worst_sigma, abs(nsig))
                worst_rel = max(worst_rel, rel)

    # plot: (measured - analytic) / std error for every non-zero component
    lab = ["%s\n%s" % (r["case"], r["component"]) for r in rows
           if r["rel_error"] is not None]
    nsig = [r["n_sigma"] for r in rows if r["rel_error"] is not None]
    rel = [100 * r["rel_error"] for r in rows if r["rel_error"] is not None]
    rse = [100 * r["rel_se"] for r in rows if r["rel_error"] is not None]
    fig, ax = plt.subplots(1, 2, figsize=(12.0, 4.2))
    y = np.arange(len(lab))
    ax[0].barh(y, nsig, color=["C0" if abs(v) < 2 else "C3" for v in nsig])
    for v in (-2, -1, 1, 2):
        ax[0].axvline(v, color="gray", lw=0.6, ls="--" if abs(v) == 2 else ":")
    ax[0].set_yticks(y, lab, fontsize=7)
    ax[0].invert_yaxis()
    ax[0].set_xlabel("(measured - closed form) / standard error")
    ax[0].set_title("Deviation in standard errors (|z| < 2 expected)")
    ax[1].errorbar(rel, y, xerr=rse, fmt="o", ms=4, capsize=2)
    ax[1].set_yticks(y, lab, fontsize=7)
    ax[1].invert_yaxis()
    ax[1].set_xlabel("|measured - closed form| / |closed form|  (%)")
    ax[1].set_title("Relative deviation, with 1-sigma bars")
    path = vlib.savefig(plt, fig, "06_free_molecular_force.png")

    return {
        "quantity": "force and torque on a fixed body in free-molecular flow",
        "ground_truth": "closed form for a convex polygon in a cold "
                        "collimated beam (specular and diffuse), see "
                        "m_force.py",
        "analytic": "closed form", "measured": "see table",
        "rel_error": worst_rel, "worst_n_sigma": worst_sigma,
        "table": rows,
        "detail": "%d steps, first %d discarded, %d-block standard errors"
                  % (NSTEPS, NSKIP, NBLOCK),
        "plot": path,
    }, worst_sigma


# ---------------------------------------------------------------- 3d cube

def read_tris(path, shift):
    pts, tris, sec = {}, [], None
    for line in open(os.path.join(vlib.THISDIR, path)):
        w = line.split()
        if not w or w[0].startswith("#"):
            continue
        if w[0] in ("Points", "Triangles"):
            sec = w[0]
            continue
        if sec == "Points" and len(w) >= 4:
            pts[int(w[0])] = np.array([float(v) for v in w[1:4]]) + shift
        elif sec == "Triangles" and len(w) >= 4:
            tris.append([pts[int(v)] for v in w[-3:]])
    return tris


def closed_form_3d(tris, com, U, rho=NRHO * MASS_N):
    """Specular cold beam along +x on a convex triangulated body: each
    upstream triangle of area A and outward normal nhat receives
    -2 rho U^2 A cos^2(a) nhat at its centroid, cos(a) = -nhat_x."""
    F = np.zeros(3)
    T = np.zeros(3)
    for p1, p2, p3 in tris:
        c = np.cross(p2 - p1, p3 - p1)
        area = 0.5 * float(np.linalg.norm(c))
        nhat = c / np.linalg.norm(c)
        cosa = -nhat[0]
        if cosa <= 1e-12:
            continue
        f = -2.0 * rho * U * U * area * cosa * cosa * nhat
        F += f
        T += np.cross((p1 + p2 + p3) / 3.0 - np.array(com), f)
    return F, T


def force3d(exe, plt):
    U, nsteps, nskip = 100.0, 6000, 600
    tris = read_tris("sdata.cube", np.array([1.2, 1.5, 1.5]))
    rows = []
    for name, dy, dz in (("cube_centred", 0.0, 0.0),
                         ("cube_offset", 0.2, -0.3)):
        com = (1.2, 1.5 + dy, 1.5 + dz)
        F, T = closed_form_3d(tris, com, U)
        rc, out = vlib.run(exe, "in.verify.fmforce3d",
                           {"cy": repr(dy), "cz": repr(dz), "U": repr(U),
                            "nsteps": nsteps}, timeout=7200)
        if rc:
            raise RuntimeError(out[-2000:])
        s = vlib.stats(out)
        sel = slice(nskip + 1, None)
        exact = {"fx": F[0], "fy": F[1], "fz": F[2],
                 "tx": T[0], "ty": T[1], "tz": T[2]}
        cols = {"fx": "f_1[7]", "fy": "f_1[8]", "fz": "f_1[9]",
                "tx": "f_1[10]", "ty": "f_1[11]", "tz": "f_1[12]"}
        scale = abs(F[0])
        for key in ("fx", "fy", "fz", "tx", "ty", "tz"):
            m, se = _block_mean_se(s[cols[key]][sel])
            a = exact[key]
            nz = abs(a) > 1e-9 * scale
            rows.append({"case": name, "component": key, "analytic": a,
                         "measured": m, "std_error": se,
                         "n_sigma": (m - a) / se if se else 0.0,
                         "rel_error": abs(m - a) / abs(a) if nz else None,
                         "rel_se": se / abs(a) if nz else None,
                         "zero_by_symmetry_rel_force_scale":
                             None if nz else abs(m) / scale})
    return rows


def axiforce(exe, plt):
    nsteps, nskip = 20000, 2000
    rho, U, R = 1.0 * MASS_N, 1000.0, 0.5
    exact = rho * U * U * math.pi * R * R
    rc, out = vlib.run(exe, "in.verify.axiforce", {"nsteps": nsteps},
                       timeout=7200)
    if rc:
        raise RuntimeError(out[-2000:])
    s = vlib.stats(out)
    m, se = _block_mean_se(s["f_1[7]"][nskip + 1:])
    return [{"case": "axisym_sphere", "component": "fx", "analytic": exact,
             "measured": m, "std_error": se, "n_sigma": (m - exact) / se,
             "rel_error": abs(m - exact) / exact, "rel_se": se / exact}]


def force_extra(exe, plt):
    """Steps 10 and 11: the 3d cube and the axisymmetric sphere, on one
    plot in the format of step 6."""
    rows = force3d(exe, plt) + axiforce(exe, plt)
    nz = [r for r in rows if r.get("rel_error") is not None]
    zero = [r for r in rows if r.get("rel_error") is None]
    lab = ["%s\n%s" % (r["case"], r["component"]) for r in nz]
    nsig = [r["n_sigma"] for r in nz]
    rel = [100 * r["rel_error"] for r in nz]
    rse = [100 * r["rel_se"] for r in nz]
    fig, ax = plt.subplots(1, 2, figsize=(12.0, 3.8))
    y = np.arange(len(lab))
    ax[0].barh(y, nsig, color=["C0" if abs(v) < 2 else "C3" for v in nsig])
    for v in (-2, -1, 1, 2):
        ax[0].axvline(v, color="gray", lw=0.6, ls="--" if abs(v) == 2 else ":")
    ax[0].set_yticks(y, lab, fontsize=7)
    ax[0].invert_yaxis()
    ax[0].set_xlabel("(measured - closed form) / standard error")
    ax[0].set_title("3d cube and axisymmetric sphere (|z| < 2 expected)")
    ax[1].errorbar(rel, y, xerr=rse, fmt="o", ms=4, capsize=2)
    ax[1].set_yticks(y, lab, fontsize=7)
    ax[1].invert_yaxis()
    ax[1].set_xlabel("relative deviation (%), 1-sigma bars")
    ax[1].set_title("Relative deviation")
    path = vlib.savefig(plt, fig, "10_force_3d_axisymmetric.png")
    worst_sigma = max(abs(r["n_sigma"]) for r in nz)
    worst_zero = max(r["zero_by_symmetry_rel_force_scale"] for r in zero) \
        if zero else 0.0
    return {
        "quantity": "free-molecular force and torque in 3d and in an "
                    "axisymmetric domain",
        "ground_truth": "per-triangle closed form (3d, specular cube); "
                        "rho U^2 pi R^2 (axisymmetric specular sphere)",
        "analytic": "closed form", "measured": "see table",
        "rel_error": max(r["rel_error"] for r in nz),
        "worst_n_sigma": worst_sigma,
        "table": rows,
        "detail": "components zero by symmetry are at most %.1e of the "
                  "force scale" % worst_zero,
        "plot": path,
    }, worst_sigma
