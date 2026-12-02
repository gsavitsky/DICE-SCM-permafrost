"""
Pulse-response test following Joos et al. (2013, ACP 13, 2793; the NASEM 2017 benchmark), PD100 experiment.
No economy; no controls (climate + carbon cycle only).

Protocol, as close as the model allows:
  1800-2010  concentration-driven: CO2 prescribed from the RCMIP historical record (2010 set to 389 ppm), non-CO2
             effective radiative forcing from RCMIP (total minus CO2). Land-use emissions from the same historical
             series as the SCM spin-up. Temperature from the DICE 2023 two-box model.
  2010-3016  control: CO2 held at 389 ppm, non-CO2 forcing held at its 2010 value; the compatible emissions are
             diagnosed. Reference: emission-driven with those diagnosed emissions. Pulse: the same plus 100 GtC added
             to the atmosphere at the start of 2015. Responses are pulse minus reference.
SCM: land and ocean carbon from the model. SCM + permafrost: the permafrost module runs throughout (its release before
2010 is part of the diagnosed historical emissions); its extra release caused by the pulse is reported separately.
DFAIR: land = biosphere reservoir, ocean = deep-ocean + mixed-layer reservoirs, plus the geological reservoir.
Carbon in GtC (= PgC). Fractions are of the 100 GtC pulse.
Outputs: data/outputs/pulse_response_joos.csv (time series), pulse_response_joos_summary.csv, pulse_control_check.csv
"""
import math, os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths

DT = 0.1
Y0, YH, YP, YEND = 1800, 2010, 2015, 3016
PULSE = 100.0
HOLD_PPM = 389.0
REPORT = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]


def series(fn, var, scen='ssp245'):
    d = pd.read_csv(os.path.join(_paths.INPUTS, fn))
    r = d[(d.Region == 'World') & (d.Variable == var) & (d.Scenario == scen)]
    s = r[[c for c in d.columns if c.isdigit()]].iloc[0].astype(float); s.index = s.index.astype(int)
    return s.interpolate()


CONC = series('rcmip-concentrations.csv', 'Atmospheric Concentrations|CO2')
FNON = (series('rcmip-radiative-forcing.csv', 'Effective Radiative Forcing')
        - series('rcmip-radiative-forcing.csv', 'Effective Radiative Forcing|Anthropogenic|CO2'))
_YC = np.arange(Y0, YH + 1); _PC = np.array([CONC[y] for y in _YC]); _PC[-1] = HOLD_PPM
_FN = np.array([FNON[y] for y in _YC])


def ppm_at(t):
    return float(np.interp(t, _YC, _PC)) if t < YH else HOLD_PPM


def dppm_at(t):
    if t >= YH: return 0.0
    k = min(int(t) - Y0, len(_PC) - 2); return float(_PC[k + 1] - _PC[k])


def fnon_at(t):
    return float(np.interp(min(t, YH), _YC, _FN))


def run(model, perma, abrupt='smooth', sticky=True, fixed_bg=False):
    """Diagnostic options (permafrost only; defaults = the standard experiment): abrupt='none' switches abrupt thaw off;
    sticky=False lets the 200-yr temperature term fall; fixed_bg=True makes the permafrost see warming held at its 2015
    background level plus the pulse's own warming (the control's post-2015 drift is removed for permafrost only)."""
    import scm, dfair, permafrost as PF, dice2023 as D
    pm = dict(m=1.0, abrupt=abrupt) if perma else None
    # background (control) warming: concentration-driven, so it depends on forcing only
    tg = Y0 + DT * np.arange(int(round((YEND - Y0) / DT)) + 2); Tc = np.zeros(len(tg)); a1 = a2_ = 0.0
    for i, tt in enumerate(tg):
        Tc[i] = a1 + a2_; F = D.fco22x_ * math.log(ppm_at(tt) / scm.PPM / D.Meq_) / math.log(2) + fnon_at(tt)
        a1 += DT * (D.Teq1_ * F - a1) / D.d1_; a2_ += DT * (D.Teq2_ * F - a2_) / D.d2_
    T15 = float(np.interp(YP, tg, Tc))
    drift = lambda tt: (float(np.interp(tt, tg, Tc)) - T15) if (fixed_bg and tt >= YP) else 0.0
    ddrift = lambda tt: (float(np.interp(tt + DT / 2, tg, Tc)) - float(np.interp(tt - DT / 2, tg, Tc))) / DT if (fixed_bg and tt >= YP) else 0.0
    # state: [Tb1, Tb2, carbon..., perma Cp, Th, A, G, R]
    if model == 'scm':
        Ph, _, _, _ = scm.land(scm.CA_PI, 1.0, 1.0, 0.0, 0.0)
        P = scm.P
        Cv = Ph / (P['kr'] * P['kA'] * math.exp(-P['Ea'] / (P['R'] * 288)) + P['kt'])
        Cs = P['kt'] * Cv / (P['ksr'] * P['kB'] * math.exp(math.log(2.7) * (-(308.56 / (288 - 227.13)))))
        carb = np.concatenate([[ppm_at(Y0) / scm.PPM, Cv, Cs, 0.0], scm._YSS[1:]])   # Ca (tracks prescribed CO2), Cv, Cs, Dcum, X(12)
    else:
        ex0 = ppm_at(Y0) / scm.PPM - dfair.Meq                                     # 1800 CO2 above DFAIR's Meq
        carb = np.array([ex0, 0, 0, 0, ex0])                                      # R0..R3, cumulative E
    S = np.concatenate([[0.0, 0.0], carb, [PF.C0_PREINDUSTRIAL, 0, 0, 0, 0] if pm else [0.0] * 5])
    nc = len(carb); ip = 2 + nc
    lag = int(round(200 / DT)); buf = [0.0] * lag; csum = 0.0; t2m = 0.0

    def f(S, t, T200, mode, E):
        Tb1, Tb2 = S[0], S[1]; T = Tb1 + Tb2; c = S[2:ip]
        if model == 'scm':
            Ca = ppm_at(t) / scm.PPM if mode == 'conc' else c[0]
        else:
            Ca = (ppm_at(t) / scm.PPM) if mode == 'conc' else dfair.Meq + c[:4].sum()
        F = D.fco22x_ * math.log(Ca / D.Meq_) / math.log(2) + fnon_at(t)
        dTb1 = (D.Teq1_ * F - Tb1) / D.d1_; dTb2 = (D.Teq2_ * F - Tb2) / D.d2_
        if pm:
            dperm, J = PF.flows(T - drift(t), dTb1 + dTb2 - ddrift(t), S[ip], S[ip + 1], S[ip + 2], S[ip + 3], T200, pm)
        else:
            dperm, J = np.zeros(5), 0.0
        eluc = scm._hist_emissions(int(t))[1] if t < YH else 0.0
        if model == 'scm':
            Ph, Rp, Tu, Rs, dX, asg = scm.fluxes(Ca, c[1], c[2], c[3], c[4:], T)
            natural = -Ph + Rp + Rs - asg + J                                    # PgC/yr into the atmosphere
            if mode == 'conc':
                E = dppm_at(t) / scm.PPM - natural
            dc = np.concatenate([[E + natural if mode != 'conc' else dppm_at(t) / scm.PPM,
                                  Ph - Rp - Tu - eluc, Tu - Rs, eluc], dX])
        else:
            R = c[:4]; a = dfair.alpha_of(c[4] - R.sum(), T)
            decay = R / (np.array(dfair.TAU) * a)
            if mode == 'conc':
                E = (dppm_at(t) / scm.PPM + decay.sum()) / sum(dfair.ESH) - J
            Et = E + J
            dc = np.concatenate([np.array(dfair.ESH) * Et - decay, [Et]])
        return np.concatenate([[dTb1, dTb2], dc, dperm]), E

    def step(S, t, mode, E=None):
        nonlocal csum, t2m
        T200 = max(t2m, csum / lag) if sticky else csum / lag; t2m = T200
        k1, e1 = f(S, t, T200, mode, E); k2, e2 = f(S + DT / 2 * k1, t + DT / 2, T200, mode, E)
        k3, e3 = f(S + DT / 2 * k2, t + DT / 2, T200, mode, E); k4, e4 = f(S + DT * k3, t + DT, T200, mode, E)
        S = S + DT / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return S, (e1 + 2 * e2 + 2 * e3 + e4) / 6

    def push(S):
        nonlocal csum
        new = PF.WF * (S[0] + S[1] - drift(Y0 + (len(buf) - lag + 1) * DT)); csum += new - buf[-lag]; buf.append(new)

    nh = int(round((YH - Y0) / DT))
    for k in range(nh):
        S, _ = step(S, Y0 + k * DT, 'conc'); push(S)
    S0, buf0, cs0, t20 = S.copy(), list(buf), csum, t2m

    def obs(S):
        c = S[2:ip]
        if model == 'scm':
            atm, land, ocean, other = c[0], c[1] + c[2], c[4:8].sum() * 12e-15, 0.0
        else:
            alloc = np.array(dfair.ESH) * c[4]
            up = alloc - c[:4]
            atm, land, ocean, other = dfair.Meq + c[:4].sum(), up[2], up[1] + up[3], up[0]
        return [S[0] + S[1], atm, land, ocean, other, S[ip + 4] if pm else 0.0, S[ip + 2] if pm else 0.0, S[ip + 3] if pm else 0.0]

    n = int(round((YEND - YH) / DT)); steps_per_yr = int(round(1 / DT))
    out = {}
    Es = []
    for mode in ('conc', 'ref', 'pulse'):
        S, buf, csum, t2m = S0.copy(), list(buf0), cs0, t20
        rec = []
        for k in range(n):
            t = YH + k * DT
            if mode == 'pulse' and abs(t - YP) < DT / 2:
                if model == 'scm':
                    S[2] += PULSE
                else:
                    S[2:6] += np.array(dfair.ESH) * PULSE; S[6] += PULSE
            if k % steps_per_yr == 0:
                rec.append([t] + obs(S) + ([Es[k]] if mode != 'conc' and k < len(Es) else [np.nan]))
            if mode == 'conc':
                S, e = step(S, t, 'conc'); Es.append(e)
            else:
                S, _ = step(S, t, 'emis', Es[k])
            push(S)
        out[mode] = np.array(rec)
    return out


def job(a):
    name, model, perma = a
    o = run(model, perma)
    cols = ['year', 'T', 'atm', 'land', 'ocean', 'other', 'perma_release', 'abrupt_thaw', 'gradual_thaw', 'E']
    C, Rf, Pu = (pd.DataFrame(o[m], columns=cols) for m in ('conc', 'ref', 'pulse'))
    d = Pu[cols[1:7]] - Rf[cols[1:7]]
    ts = pd.DataFrame(dict(model=name, year=Rf.year, years_after_pulse=Rf.year - YP, dT=d['T'],
                           airborne=d.atm / PULSE, ocean=d.ocean / PULSE, land=d.land / PULSE,
                           geological_reservoir=d.other / PULSE, permafrost_extra_release=d.perma_release / PULSE))
    ts['closure'] = ts.airborne + ts.ocean + ts.land + ts.geological_reservoir - ts.permafrost_extra_release
    ctrl = dict(model=name, ppm_2010=C.atm.iloc[0] * __import__('scm').PPM, T_2010=C['T'].iloc[0],
                T_2015=C['T'][C.year.round() == 2015].iloc[0], T_3015=C['T'][C.year.round() == 3015].iloc[0],
                ref_ppm_drift_max=float(np.abs(Rf.atm - C.atm).max() * __import__('scm').PPM),
                **{f'diagnosed_E_{y}_GtC_per_yr': Rf.E[Rf.year.round() == y].iloc[0] for y in (2015, 2100, 2500, 3000)},
                min_diagnosed_E=float(np.nanmin(Rf.E)), first_year_E_negative=(float(Rf.year[Rf.E < 0].iloc[0]) if (Rf.E < 0).any() else np.nan))
    return ts[ts.years_after_pulse >= 0], ctrl


if __name__ == "__main__":
    with Pool(3) as p:
        res = p.map(job, [('SCM', 'scm', False), ('SCM + permafrost', 'scm', True), ('DFAIR', 'dfair', False)])
    TS = pd.concat([r[0] for r in res]); CT = pd.DataFrame([r[1] for r in res])
    TS.to_csv(os.path.join(_paths.OUTPUTS, "pulse_response_joos.csv"), index=False)
    CT.to_csv(os.path.join(_paths.OUTPUTS, "pulse_control_check.csv"), index=False)
    SM = TS[TS.years_after_pulse.round().isin(REPORT)].copy()
    SM.to_csv(os.path.join(_paths.OUTPUTS, "pulse_response_joos_summary.csv"), index=False)
    pd.set_option('display.width', 250)
    print(SM.drop(columns='year').round(3).to_string(index=False))
    print(CT.round(3).to_string(index=False))
