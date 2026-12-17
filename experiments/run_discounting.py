"""
How discounting weights the permafrost contribution to the SCC.

Physics, emissions and the DICE 2023 optimal controls are the same in every run; only the welfare weights change.
DICE 2023 utility discounting: rate of time preference rartp = exp(rho + beta_clim * pi) - 1 (pi = 0.05), elasticity
of marginal utility eta, plus DICE 2023's consumption-uncertainty term (sd_cons = 0.01).

1. Named settings: DICE 2023 default (rho 0.1%, beta_clim 0.5, eta 0.95); rho = 0; beta_clim = 0; both = 0;
   EPA 2023 rho-eta pairs (EPA 2023 SC-GHG report, Table 2.4.2, from Rennert et al. 2022b) with beta_clim = 0:
   rho 0.01% / eta 1.02, rho 0.20% / eta 1.24, rho 0.46% / eta 1.42. EPA calibrated these pairs to give near-term
   certainty-equivalent rates of 1.5 / 2.0 / 2.5% under the stochastic RFF-SP growth scenarios; on DICE's
   deterministic growth path they give different rates, so the near-term consumption discount rate each setting
   actually implies here is reported (r_2020_2030, r_2020_2100).
   Also: constant consumption discount rates 1.5-3%, applied to the stream of marginal consumption losses.
2. Grid: climate-risk premium beta_clim * pi (0-2.5%) x eta (0.5-1.5), rho = 0.1%.
3. Timing: marginal consumption loss per year from a 1 GtCO2 pulse in 2020, with and without permafrost, undiscounted
   and discounted; share of the permafrost increment accrued by 2050 / 2100 (of the total to 2200); how fast the
   undiscounted increment is still changing at 2200.

SCCs are the exact welfare-based SCC (model.scc_from). The flow-based PV (sum of discounted marginal consumption
losses) is reported alongside as a check (col scc_flow_check).
Outputs: data/outputs/discounting_settings.csv, discounting_grid.csv, permafrost_damage_timing.csv
"""
import math, os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths

PI = 0.05
CONFIGS = {'SCM': dict(carbon='scm'), 'SCM + permafrost': dict(carbon='scm', perma=dict(m=1.0, abrupt='smooth', anchor2020=True)),
           'DFAIR': dict(carbon='dfair'), 'DFAIR + permafrost': dict(carbon='dfair', perma=dict(m=1.0, abrupt='smooth', anchor2020=True))}
NAMED = [('DICE 2023 default', 0.001, 0.5, 0.95), ('rho = 0', 0.0, 0.5, 0.95), ('beta_clim = 0', 0.001, 0.0, 0.95),
         ('rho = 0 and beta_clim = 0', 0.0, 0.0, 0.95),
         ('EPA 2023 rho-eta pair (1.5% target)', 0.0001, 0.0, 1.02),
         ('EPA 2023 rho-eta pair (2.0% target)', 0.0020, 0.0, 1.24),
         ('EPA 2023 rho-eta pair (2.5% target)', 0.0046, 0.0, 1.42)]
PREMIA = [0.0, 0.005, 0.010, 0.015, 0.020, 0.025]
ETAS = [0.5, 0.75, 1.0, 1.25, 1.5]
GRID = [(f'grid premium {p:.3f} eta {e}', 0.001, p / PI, e) for p in PREMIA for e in ETAS]
CONST = [0.015, 0.020, 0.025, 0.030]
YRS = np.arange(2020, 2201)


def disc(rho, beta, eta):
    import dice2023 as D
    return dict(rartp=math.exp(rho + beta * PI) - 1, eta=eta, a2=D.A2_STD)


def physics(name):
    """Base and pulse runs under default discounting; returns the annual paths needed for any discounting."""
    import model as M, dice2023 as D
    cfg = dict(CONFIGS[name], **disc(0.001, 0.5, 0.95))
    b = M.run(cfg); p = M.run(cfg, pulse=(2020, 1.0))
    L = np.array([D.exo(float(y))[0] for y in YRS])
    cb = np.array([x[0] for x in b['cons']]); cp = np.array([x[0] for x in p['cons']])
    md = 1000 * (cb - cp) * L / 1000                       # $ per tCO2 per year (trillion $ per GtCO2 x 1000)
    return name, dict(c=cb, md=md, T=b['TATM'], dT=p['TATM'] - b['TATM'])


def scc_job(a):
    import model as M
    label, rho, beta, eta, name = a
    cfg = dict(CONFIGS[name], **disc(rho, beta, eta))
    return label, name, M.scc(cfg, 2020)


def weights(c, rho, beta, eta):
    """Discount factor on a marginal $ of consumption in each year, relative to 2020 (as in model.scc_from)."""
    import dice2023 as D
    t = YRS - 2020
    Vc = np.minimum(D.sd_cons_ ** 2 * t, D.sd_cons_ ** 2 * 235)
    stp = 1 / (1 + math.exp(rho + beta * PI) - 1) ** t / (1 - 0.5 * Vc * eta ** 2) ** t
    m = stp * c ** (-eta)
    return m / (0.5 * (m[0] + m[1]))


def trap(x):
    return float(np.sum(0.5 * (x[1:] + x[:-1])))


def timing_metrics(dflow, dmd):
    """dflow: discounted permafrost increment per year; dmd: undiscounted increment per year."""
    cum = np.concatenate([[0], np.cumsum(0.5 * (dflow[1:] + dflow[:-1]))]); tot = cum[-1]
    g_und = math.log(dmd[-1] / dmd[-11]) / 10 if dmd[-1] > 0 and dmd[-11] > 0 else float('nan')
    g_dis = math.log(dflow[-1] / dflow[-11]) / 10 if dflow[-1] > 0 and dflow[-11] > 0 else float('nan')
    tail = dflow[-1] / -g_dis if (g_dis == g_dis and g_dis < 0) else float('nan')
    return dict(share_by_2050=cum[30] / tot, share_by_2100=cum[80] / tot,
                year_half_accrued=int(YRS[np.searchsorted(cum, 0.5 * tot)]),
                undiscounted_increment_2200=dmd[-1], undiscounted_growth_2190_2200_pct=100 * g_und,
                undiscounted_2200_vs_peak=dmd[-1] / dmd.max(),
                discounted_growth_2190_2200_pct=100 * g_dis,
                tail_beyond_2200_if_trend_continues_pct=100 * tail / tot if tail == tail else float('nan'))


if __name__ == "__main__":
    with Pool(4) as p:
        PH = dict(p.map(physics, list(CONFIGS)))
    jobs = [(lab, r, b, e, n) for (lab, r, b, e) in NAMED + GRID for n in CONFIGS]
    with Pool(8) as p:
        S = {(lab, n): v for lab, n, v in p.map(scc_job, jobs, chunksize=1)}

    rows = []
    for lab, rho, beta, eta in NAMED:
        w = weights(PH['SCM + permafrost']['c'], rho, beta, eta)
        r10 = -math.log(w[10] / w[0]) / 10; r80 = -math.log(w[80] / w[0]) / 80
        row = dict(setting=lab, rho=rho, beta_clim=beta, eta=eta, rartp=math.exp(rho + beta * PI) - 1,
                   r_2020_2030=r10, r_2020_2100=r80)
        for cyc in ('SCM', 'DFAIR'):
            a, b = PH[cyc], PH[cyc + ' + permafrost']
            row[f'SCC_{cyc}'] = S[(lab, cyc)]; row[f'SCC_{cyc}_permafrost'] = S[(lab, cyc + ' + permafrost')]
            row[f'dSCC_permafrost_{cyc}'] = S[(lab, cyc + ' + permafrost')] - S[(lab, cyc)]
            fb = b['md'] * weights(b['c'], rho, beta, eta); fa = a['md'] * weights(a['c'], rho, beta, eta)
            row[f'scc_flow_check_{cyc}_permafrost'] = trap(fb)
            for k, v in timing_metrics(fb - fa, b['md'] - a['md']).items():
                row[f'{k}_{cyc}'] = v
        rows.append(row)
    for r in CONST:
        dfc = 1 / (1 + r) ** (YRS - 2020)
        row = dict(setting=f'constant consumption rate {100 * r:.1f}%', r_2020_2030=r, r_2020_2100=r)
        for cyc in ('SCM', 'DFAIR'):
            a, b = PH[cyc], PH[cyc + ' + permafrost']
            row[f'SCC_{cyc}'] = trap(a['md'] * dfc); row[f'SCC_{cyc}_permafrost'] = trap(b['md'] * dfc)
            row[f'dSCC_permafrost_{cyc}'] = row[f'SCC_{cyc}_permafrost'] - row[f'SCC_{cyc}']
            for k, v in timing_metrics((b['md'] - a['md']) * dfc, b['md'] - a['md']).items():
                row[f'{k}_{cyc}'] = v
        rows.append(row)
    N = pd.DataFrame(rows); N.to_csv(os.path.join(_paths.OUTPUTS, "discounting_settings.csv"), index=False)

    G = []
    for lab, rho, beta, eta in GRID:
        w = weights(PH['SCM + permafrost']['c'], rho, beta, eta)
        g = dict(premium=beta * PI, eta=eta, r_2020_2030=-math.log(w[10] / w[0]) / 10)
        for cyc in ('SCM', 'DFAIR'):
            g[f'SCC_{cyc}'] = S[(lab, cyc)]; g[f'SCC_{cyc}_permafrost'] = S[(lab, cyc + ' + permafrost')]
            g[f'dSCC_permafrost_{cyc}'] = S[(lab, cyc + ' + permafrost')] - S[(lab, cyc)]
        G.append(g)
    pd.DataFrame(G).to_csv(os.path.join(_paths.OUTPUTS, "discounting_grid.csv"), index=False)

    T = pd.DataFrame(dict(year=YRS))
    for n in CONFIGS:
        T[f'md_{n}'] = PH[n]['md']; T[f'TATM_{n}'] = PH[n]['T']
    for lab, rho, beta, eta in NAMED:
        T[f'w_{lab}'] = weights(PH['SCM + permafrost']['c'], rho, beta, eta)
    for r in CONST:
        T[f'w_constant {100 * r:.1f}%'] = 1 / (1 + r) ** (YRS - 2020)
    T.to_csv(os.path.join(_paths.OUTPUTS, "permafrost_damage_timing.csv"), index=False)

    pd.set_option('display.width', 250)
    print(N[['setting', 'rartp', 'r_2020_2030', 'r_2020_2100', 'SCC_SCM', 'SCC_SCM_permafrost', 'dSCC_permafrost_SCM',
             'scc_flow_check_SCM_permafrost', 'dSCC_permafrost_DFAIR', 'share_by_2100_SCM', 'year_half_accrued_SCM',
             'undiscounted_growth_2190_2200_pct_SCM', 'tail_beyond_2200_if_trend_continues_pct_SCM']].round(4).to_string(index=False))
    print(pd.DataFrame(G).pivot(index='premium', columns='eta', values='dSCC_permafrost_SCM').round(2))
