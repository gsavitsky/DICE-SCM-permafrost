"""
Paper 3: outcomes of the re-optimised DICE-C / DICE-CP solutions under the standard discounting set and the two damage
arms. CONTROLS RE-OPTIMISED (one optimal MIU/S path per configuration x damage x discounting; solved with the Pyomo
optimiser, see VM_DISCOUNTING_RUNS.md).

Each optimal path is evaluated with this package's forward model (reference physics) under the same discounting and
damage coefficient:
  - optimal MIU path, peak warming, SCC in 2020 (welfare to 2200, same convention as the fixed-control results);
  - welfare: the optimiser objective (to 2420, padded);
  - permafrost delta-SCC on the re-optimised path: (a) SCC with minus without permafrost, both evaluated along the
    re-optimised DICE-CP path; (b) difference between the two optimal SCCs (DICE-CP on its path minus DICE-C on its
    path). Compared with the fixed-control value (DICE 2023 default controls) from standard_settings_scc.csv.
Usage: python3 analyze_reoptimization.py <folder with the optimiser JSON outputs>
Outputs: data/outputs/reoptimization_outcomes.csv, reoptimization_miu_paths.csv
"""
import json, os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
from discounting_sets import disc_cfg

SETS = {'default': ('DICE 2023 default', 0.001, 0.5, 0.95), 'beta0': ('beta_clim = 0', 0.001, 0.0, 0.95),
        'epa20': ('EPA 2023 rho-eta pair (2.0% target)', 0.0020, 0.0, 1.24),
        'epa15': ('EPA 2023 rho-eta pair (1.5% target)', 0.0001, 0.0, 1.02),
        'epa25': ('EPA 2023 rho-eta pair (2.5% target)', 0.0046, 0.0, 1.42)}
DMG = {'std': ('standard (DICE 2023)', 0.003467), 'hs': ('Howard-Sterner', 0.01)}
FOLDER = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser('~/Desktop/Dissertation/Optimizing_DICE-CP/disc_runs')


def ctrl_of(js):
    miu, s = np.array(js['miu']), np.array(js['s']); yrs = 2020 + np.arange(len(miu))
    return lambda y: (float(np.interp(y, yrs, miu)), float(np.interp(y, yrs, s)))


def evaluate(a):
    import model as M
    dn, sn = a
    lab, rho, beta, eta = SETS[sn]
    files = {c: os.path.join(FOLDER, f'{c}_{dn}_{sn}.json') for c in ('dicec', 'dicecp')}
    if not all(os.path.exists(f) for f in files.values()):
        return None
    js = {c: json.load(open(f)) for c, f in files.items()}
    base = dict(disc_cfg(rho, beta, eta), a2=DMG[dn][1])
    C = lambda path: dict(base, carbon='scm', ctrl=ctrl_of(js[path]))
    CP = lambda path: dict(C(path), perma=dict(m=1.0, abrupt='smooth'))
    out = dict(damage=DMG[dn][0], setting=lab, controls='re-optimised')
    for cfgname, cfg in (('DICE-C', C('dicec')), ('DICE-CP', CP('dicecp'))):
        b = M.run(cfg)
        out[f'{cfgname}_peak_T'] = b['TATM'].max(); out[f'{cfgname}_peak_year'] = 2020 + int(b['TATM'].argmax())
        out[f'{cfgname}_SCC2020'] = M.scc(cfg, 2020, base=b)
        out[f'{cfgname}_welfare_objective'] = js['dicec' if cfgname == 'DICE-C' else 'dicecp']['objective']
        out[f'{cfgname}_release_2100_GtC'] = b['release'][80] if cfgname == 'DICE-CP' else 0.0
        jj = js['dicec' if cfgname == 'DICE-C' else 'dicecp']
        for y in (2020, 2030, 2050, 2070, 2100):
            out[f'{cfgname}_MIU_{y}'] = jj['miu'][y - 2020]
        out[f'{cfgname}_year_MIU_reaches_1'] = 2020 + int(np.argmax(np.array(jj['miu']) >= 0.999)) if max(jj['miu']) >= 0.999 else np.nan
    out['dSCC_permafrost_same_path_DICE-CP'] = out['DICE-CP_SCC2020'] - M.scc(C('dicecp'), 2020)
    out['dSCC_permafrost_between_optima'] = out['DICE-CP_SCC2020'] - out['DICE-C_SCC2020']
    return out, {c: js[c]['miu'] for c in js}, (dn, sn)


if __name__ == "__main__":
    jobs = [(d, s) for d in DMG for s in SETS]
    with Pool(8) as p:
        R = [r for r in p.map(evaluate, jobs, chunksize=1) if r]
    O = pd.DataFrame([r[0] for r in R])
    fx = pd.read_csv(os.path.join(_paths.OUTPUTS, 'standard_settings_scc.csv'))
    fxd = {s: fx[(fx.configuration == 'SCM + permafrost') & (fx.setting == s)].SCC_to_2200.iloc[0]
              - fx[(fx.configuration == 'SCM') & (fx.setting == s)].SCC_to_2200.iloc[0] for s in fx.setting.unique()}
    O['dSCC_permafrost_fixed_controls_standard_damage'] = O.setting.map(fxd)
    O.to_csv(os.path.join(_paths.OUTPUTS, 'reoptimization_outcomes.csv'), index=False)
    rows = []
    for (_, miu, (dn, sn)) in R:
        for c, m in miu.items():
            rows += [dict(damage=DMG[dn][0], setting=SETS[sn][0], configuration=c.replace('dicecp', 'DICE-CP').replace('dicec', 'DICE-C'),
                          controls='re-optimised', year=2020 + i, MIU=v) for i, v in enumerate(m)]
    pd.DataFrame(rows).to_csv(os.path.join(_paths.OUTPUTS, 'reoptimization_miu_paths.csv'), index=False)
    pd.set_option('display.width', 250); print(O.round(3).T.to_string())
