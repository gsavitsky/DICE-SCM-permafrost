"""
What-if: apply the fertilisation scale S over the whole 1800-2020 spin-up (increment above pre-industrial CO2, as in
the C4MIP mapping) instead of from 2020 only. Same historical emissions and temperatures as scm.state_2020; only S
changes. The model runs used in the fert sweep do NOT do this (their spin-up is unchanged; S applies from 2020).
Writes figures/fert_sweep/spinup_trajectories.csv: year, s, CO2ppm (model, start of year), obs (CMIP6 historical /
SSP2-4.5 CO2, RCMIP). Run from this folder: python3 fert_sweep_spinup.py
With --perma: also add the pre-2020 permafrost release (permafrost.state_2020 spin-up, m = 1, abrupt smooth; in the
model this release is NOT added to the atmosphere) to the atmosphere each year -> spinup_trajectories_perma.csv.
"""
import math, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "models"))
import scm, permafrost as PF  # noqa: E402
from scm import P, _YSS, land, fluxes, T_hist, _hist_emissions  # noqa: E402

SS = [1.0, 0.9, 0.75, 0.63, 0.5, 0.3]
PERMA = '--perma' in sys.argv
PM = dict(m=1.0, abrupt='smooth')


def perma_release():
    """Annual permafrost release to the atmosphere 1800-2019 (GtC/yr), same integration as permafrost.state_2020
    but also integrating the release R."""
    kk, dt = 0.02, 0.05
    dTdt = lambda y: 0.0 if y < 1850 else 1.25 * kk * math.exp(kk * (y - 1850)) / (math.exp(170 * kk) - 1)
    yrs = np.arange(1600, 2021); Ta = np.array([PF.T_hist(y) for y in yrs])
    t200 = {int(y): PF.WF * Ta[(yrs >= y - 200) & (yrs < y)].mean() for y in range(1800, 2021)}
    S = np.array([PF.C0_PREINDUSTRIAL, 0.0, 0.0, 0.0, 0.0])
    f = lambda S, y, T200: PF.flows(PF.T_hist(y), dTdt(y), S[0], S[1], S[2], S[3], T200, PM)[0]
    R = {}
    for k in range(int(220 / dt)):
        y = 1800 + k * dt; T200 = t200[int(y)]
        k1 = f(S, y, T200); k2 = f(S + dt / 2 * k1, y + dt / 2, T200)
        k3 = f(S + dt / 2 * k2, y + dt / 2, T200); k4 = f(S + dt * k3, y + dt, T200)
        S = S + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        R[round(y + dt, 4)] = S[4]
    assert np.allclose(S[:4], PF.state_2020(PM), atol=1e-6)
    return {y: R[float(y + 1)] - (R[float(y)] if y > 1800 else 0.0) for y in range(1800, 2020)}


JP = perma_release() if PERMA else {}


def spin(fs):
    Ph, _, _, _ = land(_YSS[0], 1.0, 1.0, 0.0, 0.0)
    rP = P['kr'] * P['kA'] * math.exp(-P['Ea'] / (P['R'] * 288))
    Cv = Ph / (rP + P['kt'])
    Cs = P['kt'] * Cv / (P['ksr'] * P['kB'] * math.exp(math.log(2.7) * (-(308.56 / (288 - 227.13)))))
    S = np.concatenate([[_YSS[0], Cv, Cs, 0.0], _YSS[1:]]); dt = 0.1

    def f(S, T, eff, eluc):
        Ca, Cv, Cs, Dc = S[:4]
        Ph, Rp, Tu, Rs, dX, asg = fluxes(Ca, Cv, Cs, Dc, S[4:], T, None, scm.KM, fs)
        return np.concatenate([[-Ph + Rp + Rs - asg + eff + eluc, Ph - Rp - Tu - eluc, Tu - Rs, eluc], dX])

    rows = [dict(year=1800, s=fs, CO2ppm=S[0] * scm.PPM)]
    for y in range(1800, 2020):
        eff, el = _hist_emissions(y)
        eff += JP.get(y, 0.0)
        for j in range(10):
            a = (T_hist(y + j * dt), eff, el)
            k1 = f(S, *a); k2 = f(S + dt / 2 * k1, *a); k3 = f(S + dt / 2 * k2, *a); k4 = f(S + dt * k3, *a)
            S = S + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        rows.append(dict(year=y + 1, s=fs, CO2ppm=S[0] * scm.PPM))
    return rows


if __name__ == "__main__":
    with Pool(6) as p:
        R = pd.DataFrame([r for rr in p.map(spin, SS) for r in rr])
    O = pd.read_csv(os.path.join(HERE, "..", "data", "inputs", "rcmip-concentrations.csv"))
    O = O[(O.Variable == 'Atmospheric Concentrations|CO2') & (O.Region == 'World') & (O.Scenario == 'ssp245')].iloc[0]
    R['obs'] = [float(O[str(y)]) if str(y) in O.index else np.nan for y in R.year]
    # check: s = 1 must reproduce the model's own 2020 state
    ref = scm.state_2020(None)['Ca'] * scm.PPM
    print("s = 1, 2020:", round(R[(R.s == 1) & (R.year == 2020)].CO2ppm.iloc[0], 3), " state_2020:", round(ref, 3))
    if PERMA:
        print("pre-2020 permafrost release added: %.2f GtC" % sum(JP.values()))
    os.makedirs(os.path.join(HERE, "fert_sweep"), exist_ok=True)
    R.to_csv(os.path.join(HERE, "fert_sweep", "spinup_trajectories_perma.csv" if PERMA else "spinup_trajectories.csv"), index=False)
    print(R[R.year == 2020].round(1).to_string(index=False))
