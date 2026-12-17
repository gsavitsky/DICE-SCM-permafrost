"""
Inputs for the meeting response-curve figures that need model code (run from this folder: python3 meeting_curves.py).
Writes to figures/meeting/ only; nothing in data/outputs is touched.

1. DICE-CP (SCM + permafrost) on the DICE 2023 default controls: atmospheric CO2 path, 2020 value and peak.
2. Ocean buffer saturation: uptake capacity of the two SCM surface boxes per ppm of atmospheric CO2, at equilibrium
   with the atmosphere, alkalinity and temperature held at their pre-industrial values; relative to 280 ppm.
   capacity(p) = sum_b M_b * dDIC_b/dp  (M_b = box mass; DIC_b solves pCO2_surface(DIC, ALK0_b, T0_b) = p).
3. Ocean warming: carbon (multiplier and change in GtC) the two surface boxes hold at equilibrium with a fixed atmosphere (2020 CO2), as the surface
   warms by dT; relative to dT = 0.  held(dT) = sum_b M_b * DIC_b(p2020, T0_b + dT).
   Range 0-10 degC: the carbonate-chemistry fits (Weiss 1974; Goyet & Poisson 1989) are for roughly 0-40 degC water,
   and the warm box starts at 22 degC.
"""
import os, sys
import numpy as np, pandas as pd
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "models"))
import model as M, scm  # noqa: E402

OUT = os.path.join(HERE, "meeting")

# 1. DICE-CP CO2 path
r = M.run(dict(carbon='scm', perma=dict(m=1.0, abrupt='smooth', anchor2020=True), a2=M.D.A2_STD, rartp=M.D.RARTP_STD))
yrs = np.arange(2020, 2020 + len(r['CO2ppm']))
pd.DataFrame(dict(year=yrs, CO2ppm=r['CO2ppm'], TATM=r['TATM'])).to_csv(os.path.join(OUT, "dicecp_path.csv"), index=False)
k = int(np.argmax(r['CO2ppm']))
print(f"DICE-CP CO2: 2020 {r['CO2ppm'][0]:.1f} ppm, peak {r['CO2ppm'][k]:.1f} ppm in {yrs[k]}; "
      f"peak T {r['TATM'].max():.3f} degC")

# carbonate chemistry helpers
BOX = {b: (scm._C0[b][1], {'l': scm.Tl0, 'h': scm.Th0}[b], scm.MASS[b]) for b in 'lh'}   # ALK0, T0, mass


def dic_eq(p_ppm, alk, T):
    return brentq(lambda D: scm.pco2_surface(D, alk, T) - p_ppm * 1e-6, 0.75 * alk, 1.04 * alk, xtol=1e-14)


def capacity(p, h=0.5):
    return sum(m * (dic_eq(p + h, a, T) - dic_eq(p - h, a, T)) / (2 * h) for a, T, m in BOX.values())


# 2. buffer saturation
ps = np.arange(280, 1201, 5.0)
c0 = capacity(280.0)
pd.DataFrame(dict(CO2ppm=ps, multiplier=[capacity(p) / c0 for p in ps])).to_csv(
    os.path.join(OUT, "curve_ocean_buffer.csv"), index=False)

# 3. ocean warming at fixed atmospheric CO2 (2020 value)
p20 = float(r['CO2ppm'][0])
held = lambda dT: sum(m * dic_eq(p20, a, T + dT) for a, T, m in BOX.values())
dTs = np.arange(0, 10.01, 0.1)
h0 = held(0.0)
pd.DataFrame(dict(dT=dTs, multiplier=[held(d) / h0 for d in dTs], change_GtC=[(held(d) - h0) * 12e-15 for d in dTs])).to_csv(
    os.path.join(OUT, "curve_ocean_warming.csv"), index=False)
print(f"buffer capacity at 2020 CO2: x{capacity(p20) / c0:.3f}; at peak: x{capacity(float(r['CO2ppm'][k])) / c0:.3f}")
print(f"surface carbon held at +1 degC: x{held(1.0) / h0:.4f} ({(held(1.0) - h0) * 12e-15:.1f} GtC); +10 degC: x{held(10.0) / h0:.4f} ({(held(10.0) - h0) * 12e-15:.1f} GtC); total {h0 * 12e-15:.0f} GtC")
