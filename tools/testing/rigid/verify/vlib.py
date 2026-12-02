"""Shared helpers for the fix rigid verification harnesses.

Nothing here touches SPARTA: it is the ground-truth side of each
measurement (closed forms, quaternion algebra, elliptic functions) plus
the log parsing and plotting the drivers share.
"""

import math
import os
import re
import subprocess
import sys

import numpy as np

THISDIR = os.path.dirname(os.path.abspath(__file__))
RIGIDDIR = os.path.dirname(THISDIR)

# ---------------------------------------------------------------- running

def run(exe_cmd, deck, variables=None, timeout=3600):
    """Run one deck with -var settings; return (rc, stdout+stderr)."""
    cmd = list(exe_cmd) + ["-in", deck, "-log", "none"]
    for k, v in (variables or {}).items():
        cmd += ["-var", str(k), str(v)]
    try:
        p = subprocess.run(cmd, cwd=THISDIR, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True,
                           timeout=timeout)
    except subprocess.TimeoutExpired as e:
        out = e.stdout or ""
        if isinstance(out, bytes):
            out = out.decode()
        return -1, out + "\nTIMEOUT\n"
    return p.returncode, p.stdout


def stats(out):
    """Parse the stats table from SPARTA output into {column: array}."""
    lines = out.splitlines()
    start = None
    for i, ln in enumerate(lines):
        if ln.startswith("Step "):
            start = i
            break
    if start is None:
        raise RuntimeError("no stats table in output:\n" + out[-3000:])
    cols = lines[start].split()
    rows = []
    for ln in lines[start + 1:]:
        if ln.startswith("Loop time"):
            break
        w = ln.split()
        if len(w) != len(cols):
            continue
        try:
            rows.append([float(x) for x in w])
        except ValueError:
            continue
    a = np.array(rows)
    if a.size == 0:
        raise RuntimeError("empty stats table")
    return {c: a[:, j] for j, c in enumerate(cols)}


def outfile_state(path):
    """Read a fix rigid outfile; return {column: value} for body 1."""
    hdr, row = None, None
    for ln in open(os.path.join(THISDIR, path)):
        if ln.startswith("#"):
            if "ID" in ln and "mtotal" in ln:
                hdr = ln.lstrip("#").split()
        elif ln.split():
            row = [float(x) for x in ln.split()]
            break
    if hdr is None or row is None:
        raise RuntimeError("cannot parse outfile %s" % path)
    return dict(zip(hdr, row))

# ------------------------------------------------------- quaternion algebra

def quat_to_rot(q):
    """SPARTA/standard [w,x,y,z] unit quaternion to a 3x3 rotation matrix.

    Columns are the body axes expressed in the space frame, so
    x_space = R x_body.
    """
    w, x, y, z = q
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)],
        [2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)],
        [2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)],
    ])


def quat_angle(qa, qb):
    """Geodesic angle between two orientations, in radians.

    2*acos(|qa.qb|) loses everything below ~1e-8 rad, where the dot
    product rounds to 1; the atan2 form keeps full relative precision
    down to roundoff in the components.
    """
    qa = np.asarray(qa, float)
    qb = np.asarray(qb, float)
    if np.dot(qa, qb) < 0.0:
        qb = -qb
    # half the 4d angle between the unit quaternions is atan2 of the
    # chord lengths, and the rotation angle is twice the 4d angle
    return 4.0 * math.atan2(float(np.linalg.norm(qa - qb)),
                            float(np.linalg.norm(qa + qb)))

# ------------------------------------------ complete elliptic integral K(m)

def ellipk(m):
    """K(m) with the parameter convention K(m) = F(pi/2 | m), by the AGM."""
    if not (0.0 <= m < 1.0):
        raise ValueError("ellipk: m out of range: %r" % m)
    a, b = 1.0, math.sqrt(1.0 - m)
    for _ in range(60):
        if abs(a - b) < 1e-17 * abs(a):
            break
        a, b = 0.5 * (a + b), math.sqrt(a * b)
    return math.pi / (a + b)


def polhode_period(I, L):
    """Analytic period of |omega| for a torque-free asymmetric body.

    I is the three principal moments, L the body-frame angular momentum
    at t=0.  Returns (period, modulus m).  Landau Mechanics section 37:
    the components are Jacobi sn/cn/dn of argument lambda*t, so the
    squares -- and hence |omega| -- repeat every 2K(m)/lambda.
    """
    I = np.asarray(I, dtype=float)
    order = np.argsort(I)                 # I1 < I2 < I3
    I1, I2, I3 = I[order]
    Lv = np.asarray(L, dtype=float)[order]
    L2 = float(np.dot(Lv, Lv))
    E2 = float(np.sum(Lv ** 2 / np.array([I1, I2, I3])))   # = 2E

    # pick the branch that puts the modulus in [0,1): if the motion is
    # nearer axis 3 than axis 1, relabel 1<->3
    num = (I2 - I1) * (E2 * I3 - L2)
    den = (I3 - I2) * (L2 - E2 * I1)
    if den == 0.0 or num / den > 1.0:
        I1, I3 = I3, I1
        num = (I2 - I1) * (E2 * I3 - L2)
        den = (I3 - I2) * (L2 - E2 * I1)
    m = num / den
    lam = math.sqrt((I3 - I2) * (L2 - E2 * I1) / (I1 * I2 * I3))
    return 2.0 * ellipk(m) / abs(lam), m


def euler_free_rk(I, w0, t_end, n=2000000):
    """Independent check on polhode_period: integrate Euler's equations
    with RK4 and return the time series, so the closed form above can be
    confirmed without trusting the branch selection."""
    I1, I2, I3 = [float(v) for v in I]

    def f(w):
        return np.array([
            (I2 - I3) * w[1] * w[2] / I1,
            (I3 - I1) * w[2] * w[0] / I2,
            (I1 - I2) * w[0] * w[1] / I3,
        ])

    h = t_end / n
    w = np.array(w0, dtype=float)
    ts = np.empty(n + 1)
    mags = np.empty(n + 1)
    ts[0], mags[0] = 0.0, float(np.linalg.norm(w))
    for i in range(n):
        k1 = f(w)
        k2 = f(w + 0.5 * h * k1)
        k3 = f(w + 0.5 * h * k2)
        k4 = f(w + h * k3)
        w = w + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
        ts[i + 1] = (i + 1) * h
        mags[i + 1] = float(np.linalg.norm(w))
    return ts, mags

# ------------------------------------------------------- series analysis

def peak_times(t, y):
    """Times of interior local maxima of y, by a parabolic fit through
    each peak sample and its two neighbours."""
    out = []
    for i in range(1, len(y) - 1):
        if y[i] >= y[i - 1] and y[i] > y[i + 1]:
            a, b, c = y[i - 1], y[i], y[i + 1]
            denom = a - 2.0 * b + c
            shift = 0.0 if denom == 0.0 else 0.5 * (a - c) / denom
            out.append(t[i] + shift * (t[i + 1] - t[i]))
    return np.array(out)


def period_from_peaks(t, y):
    """Mean period from the first and last peak, which uses the whole
    record rather than averaging noisy neighbour spacings."""
    pk = peak_times(t, y)
    if len(pk) < 2:
        raise RuntimeError("fewer than two peaks in the record")
    return (pk[-1] - pk[0]) / (len(pk) - 1), len(pk)


def fit_order(h, err):
    """Least-squares slope of log(err) vs log(h): the observed order."""
    h = np.asarray(h, float)
    e = np.asarray(err, float)
    keep = e > 0
    return float(np.polyfit(np.log(h[keep]), np.log(e[keep]), 1)[0])

# ------------------------------------------------------------------ plots

def setup_mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 130, "savefig.dpi": 130,
        "font.size": 9, "axes.grid": True,
        "grid.alpha": 0.3, "axes.titlesize": 10,
        "figure.autolayout": True,
    })
    return plt


def savefig(plt, fig, name):
    d = os.path.join(THISDIR, "plots")
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, name)
    fig.savefig(p)
    plt.close(fig)
    return p
