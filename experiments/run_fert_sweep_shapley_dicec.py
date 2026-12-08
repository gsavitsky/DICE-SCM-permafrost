"""
64-run Shapley decomposition of DICE-C (permafrost off; 6 feedbacks) at each fertilisation scale S (s applied from
2020, same setup as run_fert_sweep.py). S = 1 uses the 64 permafrost-off runs in data/outputs/shapley_runs.csv;
S < 1 targets (10, 25, 37, 50, 70 %) are run here.
-> data/outputs/fert_sweep_shapley_dicec.csv (Shapley values), fert_sweep_shapley_dicec_runs.csv (raw runs)
Run from experiments/: python3 run_fert_sweep_shapley_dicec.py
"""
import itertools, os
from multiprocessing import Pool
import pandas as pd
import _paths
import run_shapley as SH
from run_fert_sweep import shapley_job

P6 = SH.PROC[:6]

if __name__ == "__main__":
    O = _paths.OUTPUTS
    TG = pd.read_csv(os.path.join(O, "fert_sweep_targets.csv"))
    ss = {int(r): float(s) for r, s in zip(TG.target_reduction_pct, TG.s) if r > 0}
    combos = [c + (0,) for c in itertools.product((0, 1), repeat=6)]
    with Pool(8) as pool:
        runs = pd.DataFrame(pool.map(shapley_job, [(s, c) for s in ss.values() for c in combos], chunksize=1))
    runs.insert(0, 'target_reduction_pct', runs.s.map({s: r for r, s in ss.items()}))
    R1 = pd.read_csv(os.path.join(O, "shapley_runs.csv"))
    R1 = R1[R1.perma == 0].assign(target_reduction_pct=0, s=1.0)
    runs = pd.concat([R1[runs.columns], runs], ignore_index=True)
    runs.to_csv(os.path.join(O, "fert_sweep_shapley_dicec_runs.csv"), index=False)
    rows = []
    for (r, s), Rs in runs.groupby(['target_reduction_pct', 's']):
        for mtr in [f'SCC{y}' for y in SH.PULSES] + ['peak_T', 'T2100', 'T2200']:
            v = {tuple(int(x) for x in q[P6]): q[mtr] for _, q in Rs.iterrows()}
            for p_, ph in zip(P6, SH.shapley(v, 6)):
                rows.append(dict(target_reduction_pct=r, s=s, metric=mtr, process=p_, shapley=ph,
                                 all_off=v[(0,) * 6], all_on=v[(1,) * 6]))
    S = pd.DataFrame(rows)
    S.to_csv(os.path.join(O, "fert_sweep_shapley_dicec.csv"), index=False)
    T = S[S.metric == 'SCC2020'].pivot(index='process', columns='target_reduction_pct', values='shapley').loc[P6]
    T.loc['net'] = S[S.metric == 'SCC2020'].groupby('target_reduction_pct').apply(lambda d: d.all_on.iloc[0] - d.all_off.iloc[0])
    T.loc['all_on'] = S[S.metric == 'SCC2020'].groupby('target_reduction_pct').all_on.first()
    print(T.round(2).to_string())
