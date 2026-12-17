"""
Annual warming and atmospheric CO2, 2020-2200, for the four configurations (same settings as run_configurations.py):
DICE 2023 optimal controls (fixed, not re-optimized), lambda (fert_scale) = 1, permafrost m = 1, gradual + abrupt,
2020-anchored. TATM = DICE 2023 two-box warming (DICE 2023 measures it from 1765). Values at the start of each year.
Output: data/outputs/config_trajectories.csv (configuration, year, TATM, CO2ppm)
"""
import os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
from run_configurations import CASES

NAMES = {'DICE + DFAIR': 'DICE 2023', 'DICE + DFAIR + permafrost': 'DICE 2023 + permafrost',
         'DICE + SCM': 'DICE-C (SCM)', 'DICE + SCM + permafrost': 'DICE-CP (SCM + permafrost)'}


def job(name):
    import model as M, dice2023 as D
    b = M.run(dict(CASES[NAMES[name]], a2=D.A2_STD, rartp=D.RARTP_STD))
    n = len(b['TATM'])
    return pd.DataFrame(dict(configuration=name, year=np.arange(2020, 2020 + n), TATM=b['TATM'], CO2ppm=b['CO2ppm']))


if __name__ == "__main__":
    with Pool(4) as p:
        D = pd.concat(p.map(job, list(NAMES)))
    D.to_csv(os.path.join(_paths.OUTPUTS, "config_trajectories.csv"), index=False)
    print(D[D.year.isin([2020, 2100, 2200])].round(3).to_string(index=False))
    print(D.groupby('configuration').TATM.max().round(3).to_string())
