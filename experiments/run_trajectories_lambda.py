"""
Annual warming and atmospheric CO2, 2020-2200, for DICE + SCM and DICE + SCM + permafrost across the CO2-fertilization
sweep (lambda = fert_scale = the s values in fert_sweep_targets.csv: 1, 0.90, 0.75, 0.63, 0.50, 0.30). Lambda scales only
the fertilization increment above 2020 CO2 (the 1800-2020 spin-up and 2020 state are unchanged). Permafrost m = 1,
gradual + abrupt, 2020-anchored. DICE 2023 optimal controls (fixed, not re-optimized). Same settings as run_trajectories.py.
Output: data/outputs/config_trajectories_lambda.csv (configuration, fert_scale, year, TATM, CO2ppm)
"""
import itertools, os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
from run_configurations import CASES

NAMES = {'DICE + SCM': 'DICE-C (SCM)', 'DICE + SCM + permafrost': 'DICE-CP (SCM + permafrost)'}
LAMBDAS = sorted(pd.read_csv(os.path.join(_paths.OUTPUTS, "fert_sweep_targets.csv")).s.round(12).unique(), reverse=True)


def job(a):
    name, s = a
    import model as M, dice2023 as D
    b = M.run(dict(CASES[NAMES[name]], fert_scale=float(s), a2=D.A2_STD, rartp=D.RARTP_STD))
    n = len(b['TATM'])
    return pd.DataFrame(dict(configuration=name, fert_scale=s, year=np.arange(2020, 2020 + n), TATM=b['TATM'], CO2ppm=b['CO2ppm']))


if __name__ == "__main__":
    with Pool(8) as p:
        D = pd.concat(p.map(job, list(itertools.product(NAMES, LAMBDAS))))
    D.to_csv(os.path.join(_paths.OUTPUTS, "config_trajectories_lambda.csv"), index=False)
    print(D.groupby(['configuration', 'fert_scale']).agg(peak_T=('TATM', 'max'), T2100=('TATM', lambda x: x.iloc[80]),
                                                          CO2_2100=('CO2ppm', lambda x: x.iloc[80])).round(3).to_string())
