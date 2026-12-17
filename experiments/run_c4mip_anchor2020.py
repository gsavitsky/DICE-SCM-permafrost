"""
C4MIP 1%/yr (to 4xCO2) feedback parameters for the SCM with CO2 fertilization scaled by lambda (fert_scale) ONLY on the
increment above 2020 CO2 (ca_anchor = scm.state_2020(None)['Ca']), i.e. the same anchoring the DICE runs use.
Below the 2020 CO2 level fertilization is at full strength; above it, lambda x the standard increment.
lambda = 1 reproduces the standard SCM row of c4mip_feedbacks.csv. Ocean beta/gamma do not depend on lambda.
Land-beta reduction relative to lambda = 1 is linear in (1 - lambda); lambda = 0 gives the largest reachable reduction.
Output: data/outputs/c4mip_fert_anchor2020.csv
Run from experiments/: python3 run_c4mip_anchor2020.py
"""
import math, os
from multiprocessing import Pool
import pandas as pd
import _paths
import run_c4mip as C4

DPPM = 280 * 1.01 ** C4.YEARS - 280
DT = C4.TCR * math.log2(1.01 ** C4.YEARS)
T = pd.read_csv(os.path.join(_paths.OUTPUTS, "fert_sweep_targets.csv"))
LAMBDAS = sorted(set([0.0] + [round(s, 12) for s in T.s]), reverse=True)   # sweep values used in DICE runs, plus 0


def job(s):
    import scm
    a = scm.state_2020(None)['Ca']
    lb, ob = C4.scm_run(False, fs=s, ca_anchor=a); lc, oc = C4.scm_run(True, fs=s, ca_anchor=a)
    return dict(fert_scale=s, beta_land=lb / DPPM, beta_ocean=ob / DPPM, gamma_land=(lc - lb) / DT, gamma_ocean=(oc - ob) / DT)


if __name__ == "__main__":
    with Pool(min(8, len(LAMBDAS))) as p:
        D = pd.DataFrame(p.map(job, LAMBDAS))
    b1 = D.beta_land[D.fert_scale == 1.0].iloc[0]
    D['beta_land_reduction_pct'] = 100 * (1 - D.beta_land / b1)
    D['beta_total'] = D.beta_land + D.beta_ocean; D['gamma_total'] = D.gamma_land + D.gamma_ocean
    D.to_csv(os.path.join(_paths.OUTPUTS, "c4mip_fert_anchor2020.csv"), index=False)
    print(D.round(4).to_string(index=False))
