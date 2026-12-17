"""
SCC breakdown by carbon-cycle feedback (Shapley values, SCM + permafrost, 2020 pulse) under the standard discounting
set, plus the undiscounted timing of each feedback's contribution. CONTROLS FIXED at the DICE 2023 default optimum.

The 128 on/off combinations of the seven processes are run once (base and 1 GtCO2 pulse in 2020); discounting does not
change the physics or the consumption path, so each setting's SCC is the discounted sum of the annual marginal
consumption losses, weighted as in the welfare-based SCC (STP(t) c(t)^-eta, normalised to 2020). The check column
compares this with the exact welfare-based SCC of the all-on model for each setting (standard_settings_scc.csv).
"Undiscounted": weight 1 on every year to 2200. Shapley values are linear, so the Shapley value of the
marginal damage in each year gives each feedback's contribution over time.
Outputs: data/outputs/shapley_by_discounting.csv, shapley_timing_undiscounted.csv, shapley_timing_summary.csv
"""
import itertools, math, os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
from discounting_sets import STANDARD, disc_cfg

PROC = ['ocean', 'oceanT', 'fert', 'photoT', 'vegT', 'soilT', 'perma']
YRS = np.arange(2020, 2201)


def job(c):
    import model as M, dice2023 as D
    cfg = dict(carbon='scm', fbx=dict(zip(PROC[:6], c[:6])), **disc_cfg(0.001, 0.5, 0.95))
    if c[6]: cfg['perma'] = dict(m=1.0, abrupt='smooth', anchor2020=True)
    b = M.run(cfg); p = M.run(cfg, pulse=(2020, 1.0))
    L = np.array([D.exo(float(y))[0] for y in YRS])
    cb = np.array([x[0] for x in b['cons']]); cp = np.array([x[0] for x in p['cons']])
    return c, cb, (cb - cp) * L                                   # $ per tCO2 per year


def weights(c, rho, beta, eta):
    import dice2023 as D
    t = YRS - 2020
    Vc = np.minimum(D.sd_cons_ ** 2 * t, D.sd_cons_ ** 2 * 235)
    m = 1 / math.exp(rho + beta * 0.05) ** t / (1 - 0.5 * Vc * eta ** 2) ** t * c ** (-eta)
    return m / (0.5 * (m[0] + m[1]))


def trap(x, axis=-1):
    return 0.5 * (np.take(x, range(1, x.shape[axis]), axis) + np.take(x, range(0, x.shape[axis] - 1), axis)).sum(axis)


def shapley(v, n=7):
    phi = {i: 0.0 for i in range(n)}
    for i in range(n):
        oth = [j for j in range(n) if j != i]
        for k in range(n):
            w = math.factorial(k) * math.factorial(n - k - 1) / math.factorial(n)
            for S in itertools.combinations(oth, k):
                on = set(S)
                phi[i] = phi[i] + w * (v[tuple(1 if (j in on or j == i) else 0 for j in range(n))]
                                       - v[tuple(1 if j in on else 0 for j in range(n))])
    return phi


if __name__ == "__main__":
    with Pool(8) as p:
        R = p.map(job, list(itertools.product((0, 1), repeat=7)), chunksize=1)
    CB = {c: cb for c, cb, _ in R}; MD = {c: md for c, _, md in R}
    exact = pd.read_csv(os.path.join(_paths.OUTPUTS, "standard_settings_scc.csv"))
    exact = exact[exact.configuration == 'SCM + permafrost'].set_index('setting')['SCC_to_2200']
    rows = []
    for lab, rho, beta, eta in STANDARD + [('Undiscounted', None, None, None)]:
        v = {c: float(trap(MD[c] * (1.0 if rho is None else weights(CB[c], rho, beta, eta)))) for c in MD}
        phi = shapley(v); on, off = v[(1,) * 7], v[(0,) * 7]
        for i, pr in enumerate(PROC):
            rows.append(dict(setting=lab, controls='fixed (DICE 2023 default optimum)', process=pr, contribution=phi[i],
                             pct_of_total_SCC=100 * phi[i] / on, SCC_all_feedbacks_off=off, SCC_all_on=on,
                             exact_SCC_all_on=exact.get(lab, np.nan)))
    S = pd.DataFrame(rows); S.to_csv(os.path.join(_paths.OUTPUTS, "shapley_by_discounting.csv"), index=False)
    # undiscounted timing: Shapley value of each year's marginal damage
    MDarr = {c: MD[c] for c in MD}
    T = pd.DataFrame(dict(year=YRS))
    ph_t = shapley(MDarr)
    for i, pr in enumerate(PROC):
        T[pr] = ph_t[i]
    T['all_off'] = MD[(0,) * 7]; T['all_on'] = MD[(1,) * 7]
    T.to_csv(os.path.join(_paths.OUTPUTS, "shapley_timing_undiscounted.csv"), index=False)
    summ = []
    for pr in PROC:
        x = T[pr].values; cum = np.concatenate([[0], np.cumsum(0.5 * (x[1:] + x[:-1]))]); tot = cum[-1]
        summ.append(dict(process=pr, undiscounted_total_to_2200=tot, by_2050=cum[30], by_2100=cum[80], by_2150=cum[130],
                         share_by_2050=cum[30] / tot, share_by_2100=cum[80] / tot, share_by_2150=cum[130] / tot,
                         year_half_accrued=int(YRS[np.searchsorted(cum / tot, 0.5)]) if tot != 0 else np.nan,
                         peak_year_abs=int(YRS[np.argmax(np.abs(x))]), value_2200=x[-1]))
    pd.DataFrame(summ).to_csv(os.path.join(_paths.OUTPUTS, "shapley_timing_summary.csv"), index=False)
    pd.set_option('display.width', 250)
    print(S.pivot(index='process', columns='setting', values='contribution').loc[PROC].round(2).to_string())
    print(S.pivot(index='process', columns='setting', values='pct_of_total_SCC').loc[PROC].round(1).to_string())
    print(S.groupby('setting')[['SCC_all_feedbacks_off', 'SCC_all_on', 'exact_SCC_all_on']].first().round(3))
    print(pd.DataFrame(summ).round(3).to_string(index=False))
