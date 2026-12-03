"""Step 4 run list: closed reacting boxes (Sec. VII C, Fig. 9).

  iso   the Zeldovich pair, thermostatted at 15 kK, started on the N2 + O
        side (NO fraction of the NO + N2 pool 0.1) and on the NO + N side
        (0.9)
  adi   the same two starts without thermostat (adiabatic box)
  diss  N2 dissociation by N2 and its three-body recombination at
        equilibrium, thermostatted at 12 kK, with the vibrational
        relaxation of N2 switched off (in.dissbox): the vibrational
        temperature of N2 must stay at T
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from pkg import Run, DATA, size_params  # noqa: E402

STEP = "step4_box"
# dseeds, DNP, DNSTEP: the dissociation box (sizes that do not give them
# use seeds, 200000 particles and 30000 steps; in 30000 steps each N2 is
# formed, dissociated or redrawn as a third body about 3.5 times)
SIZES = {"quick": dict(seeds=1, NP=40000, NSTEP=80000,
                       dseeds=4, DNP=100000, DNSTEP=30000)}
T0 = 15000.0
STARTS = {"fwd": (0.45, 0.05), "bwd": (0.05, 0.45)}   # (FN2 = FO, FNO = FN)
DISS = dict(T=12000.0, NRHO=1.0e26, DT=2.0e-12)       # dissociation box


def xn2_eq(T, nrho):
    """equilibrium N2 mole fraction of an N2/N gas of number density nrho
    at T without electronic excitation: n_N^2/n_N2 = K_eq(T)"""
    import math
    import tce_ref as R
    D = R.Data()
    r = D.reaction("N2 + N2 --> N + N + N2")
    K = D.keq(r, T) * D.q_elec("N2", T) / D.q_elec("N", T) ** 2
    b = 2.0 * nrho + K
    return (b - math.sqrt(b * b - 4.0 * nrho * nrho)) / (2.0 * nrho)


def runs(size="quick"):
    sz = size_params(STEP, SIZES, size)
    out = []
    for s in range(sz["seeds"]):
        seed = 42345 + 1000 * s
        for mode, thermo in (("iso", 1), ("adi", 0)):
            for side, (fa, fb) in STARTS.items():
                v = dict(DATA=DATA, SEED=seed, T=T0, FN2=fa, FNO=fb,
                         THERMO=thermo, NP=sz["NP"], NSTEP=sz["NSTEP"])
                out.append(Run(STEP, "%s_%s_s%d" % (mode, side, s), "in.box",
                               v, files=("zeldovich.tce",)))
    x = round(float(xn2_eq(DISS["T"], DISS["NRHO"])), 5)
    for s in range(sz.get("dseeds", sz["seeds"])):
        v = dict(DATA=DATA, SEED=52345 + 1000 * s, T=DISS["T"],
                 NRHO=DISS["NRHO"], XN2=x, NP=sz.get("DNP", 200000),
                 NSTEP=sz.get("DNSTEP", 30000), DT=DISS["DT"])
        out.append(Run(STEP, "diss_s%d" % s, "in.dissbox", v,
                       files=("n2diss.tce", "n2_vfrozen.species")))
    return out
