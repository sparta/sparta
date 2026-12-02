"""Shared publication style for every figure of the article and the package.

One module, so that all figures share fonts, sizes, line weights and colors.

Layout (J. Chem. Phys., AIP): figures are drawn at their printed size, so
text comes out at 7-8 pt in print.  SINGLE is one column (3.37 in), DOUBLE
is the full page width (6.9 in).  No in-plot titles (the caption carries
the description); multi-panel figures label panels (a), (b), ... inside the
axes.

Fonts: sans serif (Arial/Helvetica class; Liberation Sans is metrically
identical to Arial), with sans math, as in most J. Chem. Phys. figures.

Colors follow the ENTITY, never its rank, and are the same in every figure
(Okabe-Ito hues, checked for color-vision deficiency):

    MICRO   blue        the microcanonical model of this work
    LEGACY  vermilion   the legacy instantaneous-DOF treatment
    OTHER   green       other earlier treatments (electronic energy added, ...)
    ALT     orange      a fourth series (use with markers or labels)
    ALT2    purple      a fifth series
    ALT3    sky         a sixth series (use with markers or labels)
    REF     black       trajectory / experimental / reference data (markers)
    PRED    gray        analytic predictions, quadratures (dashed or thin)

Marks: measured values are markers with two-standard-deviation error bars;
predictions are lines.  A horizontal dotted line marks unity.
"""
import matplotlib

# Okabe-Ito hues
BLUE = "#0072B2"
VERM = "#D55E00"
GREEN = "#009E73"
ORANGE = "#E69F00"
PURPLE = "#CC79A7"
SKY = "#56B4E9"
BLACK = "#000000"
GRAY = "#6b6b6b"

# roles
MICRO, LEGACY, OTHER = BLUE, VERM, GREEN
ALT, ALT2, ALT3 = ORANGE, PURPLE, SKY
REF, PRED = BLACK, GRAY

# printed sizes (inches)
COL = 3.37
PAGE = 6.9
SINGLE = (COL, 2.45)
SINGLE_TALL = (COL, 2.9)
DOUBLE = (PAGE, 2.55)
DOUBLE_TALL = (PAGE, 3.6)

# mark weights
LW = 1.2          # curves
LW_THIN = 0.8     # reference lines, unity
MS = 4.0          # markers
CAP = 1.5         # error-bar caps


def apply():
    import os
    # reproducible PDF files: no creation date, so an unchanged figure
    # gives an identical file
    os.environ.setdefault("SOURCE_DATE_EPOCH", "0")
    matplotlib.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans",
                            "FreeSans", "DejaVu Sans"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Liberation Sans",
        "mathtext.it": "Liberation Sans:italic",
        "mathtext.bf": "Liberation Sans:bold",
        "mathtext.sf": "Liberation Sans",
        "mathtext.cal": "Liberation Sans:italic",
        "mathtext.fallback": "stixsans",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "legend.fontsize": 7,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "axes.linewidth": 0.6,
        "axes.edgecolor": "black",
        "axes.labelpad": 2.5,
        "axes.grid": False,
        "axes.prop_cycle": matplotlib.cycler(
            color=[MICRO, LEGACY, OTHER, ALT, ALT2, ALT3]),
        "lines.linewidth": LW,
        "lines.markersize": MS,
        "lines.markeredgewidth": 0.8,
        "errorbar.capsize": CAP,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.6,
        "ytick.minor.size": 1.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "legend.frameon": False,
        "legend.handlelength": 1.8,
        "legend.borderaxespad": 0.4,
        "legend.labelspacing": 0.3,
        "legend.handletextpad": 0.5,
        "figure.dpi": 150,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.015,
        "pdf.fonttype": 42,        # TrueType, not Type 3, for the publisher
        "ps.fonttype": 42,
    })


def panel(ax, label, loc="out"):
    """Panel label, e.g. "(a)".

    Placed just outside the top-left corner of the axes by default, so it
    never collides with data; loc "nw"/"ne"/"sw"/"se" puts it inside.
    """
    if loc == "out" or loc not in ("nw", "ne", "sw", "se"):
        ax.text(0.0, 1.015, label, transform=ax.transAxes, ha="left",
                va="bottom", fontsize=8)
        return
    x, y, ha, va = {"nw": (0.035, 0.96, "left", "top"),
                    "ne": (0.965, 0.96, "right", "top"),
                    "sw": (0.035, 0.04, "left", "bottom"),
                    "se": (0.965, 0.04, "right", "bottom")}[loc]
    ax.text(x, y, label, transform=ax.transAxes, ha=ha, va=va, fontsize=8)


def unity(ax, y=1.0):
    """Dotted reference line at y (default 1)."""
    ax.axhline(y, color=PRED, lw=LW_THIN, ls=":", zorder=0)


def measured(ax, x, y, yerr=None, color=MICRO, marker="o", label=None,
             filled=False, **kw):
    """Measured values: markers with error bars, no connecting line."""
    return ax.errorbar(x, y, yerr=yerr, color=color, marker=marker,
                       mfc=color if filled else "white", mec=color,
                       ls="none", lw=LW_THIN, ms=MS, capsize=CAP,
                       label=label, zorder=3, **kw)


def curve(ax, x, y, color=PRED, ls="-", label=None, lw=LW, **kw):
    """Predictions and model curves."""
    return ax.plot(x, y, color=color, ls=ls, lw=lw, label=label, **kw)


def ticks(ax, step, axis="x"):
    """major ticks every step (kK axes in whole numbers: no 7.5, 12.5)"""
    from matplotlib.ticker import MultipleLocator
    (ax.xaxis if axis == "x" else ax.yaxis).set_major_locator(
        MultipleLocator(step))


def chem(label):
    """'N2+ + O --> O+ + N2' in mathtext: N$_2^+$ + O -> O$^+$ + N$_2$"""
    import re

    def sp(t):
        m = re.fullmatch(r"([A-Za-z]+?)(\d*)(\+?)", t)
        if not m:
            return t
        n, d, q = m.groups()
        if not d and not q:
            return n
        return "%s$%s%s$" % (n, "_%s" % d if d else "",
                             "^+" if q else "")
    lhs, rhs = label.split(" --> ")
    return " \u2192 ".join(" + ".join(sp(t) for t in side.split(" + "))
                            for side in (lhs, rhs))


def plain_log(ax, axis="y", subs=(1.0, 2.0, 5.0)):
    """Log axis labelled with plain numbers (0.5, 1, 2, ...), not 2x10^0."""
    from matplotlib.ticker import LogLocator, FuncFormatter, NullFormatter

    def fmt(v, _):
        if v <= 0:
            return ""
        s = "%g" % v
        return s if len(s) <= 6 else "$10^{%d}$" % round(__import__("math").log10(v))
    a = ax.yaxis if axis == "y" else ax.xaxis
    a.set_major_locator(LogLocator(base=10.0, subs=subs))
    a.set_major_formatter(FuncFormatter(fmt))
    a.set_minor_formatter(NullFormatter())
