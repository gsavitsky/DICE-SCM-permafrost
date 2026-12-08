"""
CO2-fertilisation sensitivity: scale the SCM fertilisation increment above 2020 CO2 by s (cfg['fert_scale'];
f1_eff = f1(p_2020) + s (f1(p) - f1(p_2020)), photosynthesis temperature response unaffected). The fertilisation
built up over the 1800-2020 spin-up is kept, so 2020 photosynthesis is the same for every s.
The x-axis mapping (land beta) uses the C4MIP 1%/yr run with s on the increment above pre-industrial, so the land-beta
reduction is 1 - s; beta_land_anchor2020 gives land beta with the increment anchored at 2020 CO2 instead, for reference.

1. C4MIP 1%/yr experiment (run_c4mip.scm_run, s applied for the whole run from pre-industrial), s = 0, 0.05, ..., 1:
   land/ocean beta and gamma. Land-beta reduction relative to s = 1; s interpolated for reductions of
   0, 10, 25, 37, 50, 70 % and re-run to confirm.            -> data/outputs/fert_sweep_c4mip.csv, fert_sweep_targets.csv
2. DICE-C and DICE-CP (PERMA: m = 1, abrupt smooth, anchored at 2020 = only the permafrost flux above its 2020 value
   enters the atmosphere) at each target s, s applied from 2020 only (the 1800-2020 spin-up
   and the 2020 state are unchanged); DICE 2023 damages, discounting and optimal controls; DICE 2023 (DFAIR)
   references.                                               -> data/outputs/fert_sweep.csv
3. (--shapley) 128-run Shapley decomposition of DICE-CP at the 37 % and 70 % targets
                                                             -> data/outputs/fert_sweep_shapley.csv
Run from experiments/: python3 run_fert_sweep.py [--shapley]
"""
import hashlib, itertools, math, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
import run_c4mip as C4
import run_shapley as SH

TARGETS = [0, 10, 25, 37, 50, 70]                  # % reduction in land beta
PERMA = dict(m=1.0, abrupt='smooth', anchor2020=True)   # permafrost flux added relative to its 2020 value
DPPM = 280 * 1.01 ** C4.YEARS - 280
DT = C4.TCR * math.log2(1.01 ** C4.YEARS)


def c4mip(s):
    import scm
    lb, ob = C4.scm_run(False, fs=s); lc, oc = C4.scm_run(True, fs=s)
    lb20, _ = C4.scm_run(False, fs=s, ca_anchor=scm.state_2020(None)['Ca'])
    return dict(s=s, beta_land=lb / DPPM, beta_ocean=ob / DPPM, gamma_land=(lc - lb) / DT, gamma_ocean=(oc - ob) / DT,
                beta_land_anchor2020=lb20 / DPPM)


def config_job(a):
    name, cfg = a
    import model as M, dice2023 as D
    cfg = dict(cfg, a2=D.A2_STD, rartp=D.RARTP_STD)
    b = M.run(cfg); T = b['TATM']
    S0 = M.init(cfg)
    out = dict(configuration=name, s=cfg.get('fert_scale', np.nan),
               SCC2020=M.scc(cfg, 2020, base=b), SCC2080=M.scc(cfg, 2080, base=b),
               peak_T=T.max(), peak_year=2020 + int(T.argmax()), T2100=T[80], T2200=T[180],
               release_2100=b['release'][80], release_2200=b['release'][180],
               CO2_2020=b['CO2ppm'][0], state2020_sha1=hashlib.sha1(S0.tobytes()).hexdigest()[:12])
    if cfg['carbon'] == 'scm':                      # photosynthesis at the 2020 state (must not depend on s)
        import scm
        L = scm.state_2020(cfg.get('fbx'))
        out['photo_2020'] = scm.fluxes(L['Ca'], L['Cv'], L['Cs'], L['Dcum'], np.array([L[k] for k in scm.XKEYS]),
                                       float(T[0]), cfg.get('fbx'), scm.KM, cfg.get('fert_scale', 1.0), L['Ca'])[0]
    if cfg['carbon'] == 'scm':
        yrs = np.arange(2020, 2200)
        eluc = np.array([D.exo(y + 0.5)[3] * (1 - D.exo(y + 0.5)[9]) * 0.2727 for y in yrs])
        net = np.diff(b['land'])                    # net land uptake incl. land-use loss, GtC/yr
        nat = net + eluc                            # natural land sink (photosynthesis - respiration)
        out.update(land_2020=b['land'][0], land_2100=b['land'][80], land_2200=b['land'][180],
                   net_land_min=net.min(), net_land_min_year=int(yrs[net.argmin()]),
                   net_land_first_source=int(yrs[np.argmax(net < 0)]) if (net < 0).any() else np.nan,
                   natural_sink_min=nat.min(), natural_sink_min_year=int(yrs[nat.argmin()]),
                   natural_first_source=int(yrs[np.argmax(nat < 0)]) if (nat < 0).any() else np.nan)
    return out


def shapley_job(a):
    s, c = a
    import model as M, dice2023 as D
    cfg = dict(carbon='scm', a2=D.A2_STD, rartp=D.RARTP_STD, fbx=dict(zip(SH.PROC[:6], c[:6])), fert_scale=s)
    if c[6]: cfg['perma'] = dict(PERMA)
    b = M.run(cfg)
    out = dict(s=s, **dict(zip(SH.PROC, c)), peak_T=b['TATM'].max(), T2100=b['TATM'][80], T2200=b['TATM'][180])
    for y in SH.PULSES:
        out[f'SCC{y}'] = M.scc(cfg, y, base=b)
    return out


if __name__ == "__main__":
    O = _paths.OUTPUTS
    with Pool(8) as pool:
        # 1. s -> beta, gamma
        G = pd.DataFrame(pool.map(c4mip, list(np.round(np.arange(0, 1.0001, 0.05), 2))))
        G['beta_land_reduction_pct'] = 100 * (1 - G.beta_land / G.beta_land.iloc[-1])
        G.to_csv(os.path.join(O, "fert_sweep_c4mip.csv"), index=False)
        print(G.round(4).to_string(index=False))
        g = G.sort_values('beta_land_reduction_pct')
        s_t = [float(np.interp(r, g.beta_land_reduction_pct, g.s)) for r in TARGETS]
        Tg = pd.DataFrame(pool.map(c4mip, s_t))
        Tg.insert(0, 'target_reduction_pct', TARGETS)
        Tg['beta_land_reduction_pct'] = 100 * (1 - Tg.beta_land / G.beta_land.iloc[-1])
        Tg.to_csv(os.path.join(O, "fert_sweep_targets.csv"), index=False)
        print(Tg.round(4).to_string(index=False))

        # 2. configurations at each target s (from 2020 only)
        jobs = [('DICE 2023', dict(carbon='dfair')),
                ('DICE 2023 + permafrost', dict(carbon='dfair', perma=dict(PERMA)))]
        for r, s in zip(TARGETS, s_t):
            jobs += [(f'DICE-C|{r}', dict(carbon='scm', fert_scale=s)),
                     (f'DICE-CP|{r}', dict(carbon='scm', perma=dict(PERMA), fert_scale=s))]
        R = pd.DataFrame(pool.map(config_job, jobs, chunksize=1))
        sp = R.configuration.str.split('|', expand=True)
        R['configuration'] = sp[0]
        R.insert(1, 'target_reduction_pct', pd.to_numeric(sp[1]) if sp.shape[1] > 1 else np.nan)
        bl = dict(zip(Tg.target_reduction_pct, Tg.beta_land))
        R.insert(3, 'beta_land', R.target_reduction_pct.map(bl))
        R.to_csv(os.path.join(O, "fert_sweep.csv"), index=False)
        print(R.round(3).to_string(index=False))

        # 3. Shapley at the 37 % and 70 % targets
        if '--shapley' in sys.argv:
            ss = {r: s for r, s in zip(TARGETS, s_t) if r in (37, 70)}
            combos = list(itertools.product((0, 1), repeat=7))
            runs = pd.DataFrame(pool.map(shapley_job, [(s, c) for s in ss.values() for c in combos], chunksize=1))
            rows = []
            for r, s in ss.items():
                Rs = runs[runs.s == s]
                for mtr in [f'SCC{y}' for y in SH.PULSES] + ['peak_T', 'T2100', 'T2200']:
                    v = {tuple(int(x) for x in q[SH.PROC]): q[mtr] for _, q in Rs.iterrows()}
                    for p_, ph in zip(SH.PROC, SH.shapley(v, len(SH.PROC))):
                        rows.append(dict(target_reduction_pct=r, s=s, metric=mtr, process=p_, shapley=ph,
                                         all_off=v[(0,) * 7], all_on=v[(1,) * 7]))
            S = pd.DataFrame(rows); S.to_csv(os.path.join(O, "fert_sweep_shapley.csv"), index=False)
            print(S[S.metric == 'SCC2020'].pivot(index='process', columns='target_reduction_pct',
                                                 values='shapley').loc[SH.PROC].round(3).to_string())
