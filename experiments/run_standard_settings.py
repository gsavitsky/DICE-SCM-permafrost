"""
Items: horizon check and gradual-thaw-only permafrost. CONTROLS FIXED at the DICE 2023 default optimum in every run.

Configurations: SCM and DFAIR, each without permafrost, with permafrost (gradual + abrupt thaw; current), and with
gradual thaw only (perma abrupt='none': the abrupt-thaw term is switched off, everything else identical).
For every configuration x standard discounting setting: exact welfare-based SCC (2020 pulse of 1 GtCO2) with the
welfare horizon cut at 2050, 2100, 2150 and 2200 (U_acc at that year; the runs themselves go to 2200).
Physical outcomes (GtC = PgC): cumulative permafrost carbon release by 2100 and 2200, peak warming.
Outputs: data/outputs/standard_settings_scc.csv (long), horizon_check.csv, gradual_only_comparison.csv
"""
import os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
from discounting_sets import STANDARD, disc_cfg

PF_FULL = dict(m=1.0, abrupt='smooth', anchor2020=True); PF_GRAD = dict(m=1.0, abrupt='none', anchor2020=True)
CONFIGS = {'SCM': dict(carbon='scm'), 'SCM + permafrost': dict(carbon='scm', perma=PF_FULL),
           'SCM + permafrost (gradual only)': dict(carbon='scm', perma=PF_GRAD),
           'DFAIR': dict(carbon='dfair'), 'DFAIR + permafrost': dict(carbon='dfair', perma=PF_FULL),
           'DFAIR + permafrost (gradual only)': dict(carbon='dfair', perma=PF_GRAD)}
HORIZONS = (2050, 2100, 2150, 2200)


def job(a):
    import model as M, dice2023 as D
    name, (lab, rho, beta, eta) = a
    cfg = dict(CONFIGS[name], **disc_cfg(rho, beta, eta))
    b = M.run(cfg); p = M.run(cfg, pulse=(2020, 1.0))
    mu = [1000 * D.scale1_ * b['cons'][j][1] * b['cons'][j][0] ** (-eta) for j in (0, 1)]
    row = dict(configuration=name, setting=lab, controls='fixed (DICE 2023 default optimum)',
               peak_T=b['TATM'].max(), peak_year=2020 + int(b['TATM'].argmax()),
               release_2100_GtC=b['release'][80], release_2200_GtC=b['release'][180])
    for h in HORIZONS:
        k = h - 2020
        row[f'SCC_to_{h}'] = -1000 * (p['Uacc'][k] - b['Uacc'][k]) / (0.5 * (mu[0] + mu[1]))
    return row


if __name__ == "__main__":
    with Pool(8) as pool:
        L = pd.DataFrame(pool.map(job, [(n, s) for s in STANDARD for n in CONFIGS], chunksize=1))
    L.to_csv(os.path.join(_paths.OUTPUTS, "standard_settings_scc.csv"), index=False)
    g = lambda n, s, c: L[(L.configuration == n) & (L.setting == s)][c].iloc[0]
    H, G = [], []
    for lab, *_ in STANDARD:
        d = {h: g('SCM + permafrost', lab, f'SCC_to_{h}') - g('SCM', lab, f'SCC_to_{h}') for h in HORIZONS}
        H.append({'setting': lab, 'controls': 'fixed (DICE 2023 default optimum)',
                  'SCC_SCM_to_2150': g('SCM', lab, 'SCC_to_2150'), 'SCC_SCM_to_2200': g('SCM', lab, 'SCC_to_2200'),
                  'SCC_SCM_permafrost_to_2150': g('SCM + permafrost', lab, 'SCC_to_2150'),
                  'SCC_SCM_permafrost_to_2200': g('SCM + permafrost', lab, 'SCC_to_2200'),
                  'dSCC_permafrost_to_2150': d[2150], 'dSCC_permafrost_to_2200': d[2200],
                  **{f'share_of_2200_dSCC_accrued_by_{h}': d[h] / d[2200] for h in HORIZONS}})
        for cyc in ('SCM', 'DFAIR'):
            base = g(cyc, lab, 'SCC_to_2200')
            for v, n in (('gradual + abrupt (current)', f'{cyc} + permafrost'), ('gradual only', f'{cyc} + permafrost (gradual only)')):
                G.append(dict(carbon=cyc, thaw=v, setting=lab, controls='fixed (DICE 2023 default optimum)',
                              release_2100_GtC=g(n, lab, 'release_2100_GtC'), release_2200_GtC=g(n, lab, 'release_2200_GtC'),
                              peak_T=g(n, lab, 'peak_T'), SCC=g(n, lab, 'SCC_to_2200'), SCC_no_permafrost=base,
                              dSCC_permafrost=g(n, lab, 'SCC_to_2200') - base))
    H = pd.DataFrame(H); G = pd.DataFrame(G)
    H.to_csv(os.path.join(_paths.OUTPUTS, "horizon_check.csv"), index=False)
    G.to_csv(os.path.join(_paths.OUTPUTS, "gradual_only_comparison.csv"), index=False)
    pd.set_option('display.width', 250)
    print(H.drop(columns='controls').round(3).to_string(index=False))
    print(G.drop(columns='controls').round(3).to_string(index=False))
