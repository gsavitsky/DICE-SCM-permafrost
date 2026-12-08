"""
128-run Shapley decomposition of DICE-CP at the remaining land-beta targets (0 = S 1, 10, 25, 50 %), s applied from
2020, same setup as run_fert_sweep.py --shapley (incl. the 2020-anchored permafrost). Combined with the existing 37 %
and 70 % results (fert_sweep_shapley.csv, copied unchanged) -> data/outputs/fert_sweep_shapley_full.csv. Run from experiments/: python3 run_fert_sweep_shapley_full.py
"""
import itertools, os
from multiprocessing import Pool
import pandas as pd
import _paths
import run_shapley as SH
from run_fert_sweep import shapley_job

if __name__ == "__main__":
    O = _paths.OUTPUTS
    TG = pd.read_csv(os.path.join(O, "fert_sweep_targets.csv"))
    ss = {int(r): float(s) for r, s in zip(TG.target_reduction_pct, TG.s) if r in (0, 10, 25, 50)}
    combos = list(itertools.product((0, 1), repeat=7))
    with Pool(8) as pool:
        runs = pd.DataFrame(pool.map(shapley_job, [(s, c) for s in ss.values() for c in combos], chunksize=1))
    rows = []
    for r, s in ss.items():
        Rs = runs[runs.s == s]
        for mtr in [f'SCC{y}' for y in SH.PULSES] + ['peak_T', 'T2100', 'T2200']:
            v = {tuple(int(x) for x in q[SH.PROC]): q[mtr] for _, q in Rs.iterrows()}
            for p_, ph in zip(SH.PROC, SH.shapley(v, len(SH.PROC))):
                rows.append(dict(target_reduction_pct=r, s=s, metric=mtr, process=p_, shapley=ph,
                                 all_off=v[(0,) * 7], all_on=v[(1,) * 7]))
    S = pd.concat([pd.DataFrame(rows), pd.read_csv(os.path.join(O, "fert_sweep_shapley.csv"))], ignore_index=True)
    S = S.sort_values(['target_reduction_pct', 'metric']).reset_index(drop=True)
    S.to_csv(os.path.join(O, "fert_sweep_shapley_full.csv"), index=False)
    print(S[S.metric == 'SCC2020'].pivot(index='process', columns='target_reduction_pct',
                                         values='shapley').loc[SH.PROC].round(2).to_string())
