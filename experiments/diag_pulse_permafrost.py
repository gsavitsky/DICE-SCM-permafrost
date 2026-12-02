"""
Diagnostic for the pulse test: how much of the pulse-induced permafrost release over 1000 years comes from
(i) abrupt thaw, (ii) the never-decreasing 200-yr temperature term, (iii) the control's background warming drift
(two-box model approaching equilibrium under constant 389 ppm). Experiment-level options only; model physics unchanged.
Output: data/outputs/pulse_permafrost_diagnostic.csv
"""
import os
from multiprocessing import Pool
import numpy as np, pandas as pd
import _paths
import run_pulse_joos as J

CASES = {'standard': {}, 'no abrupt thaw': dict(abrupt='none'), 'non-sticky T200': dict(sticky=False),
         'background held at 2015': dict(fixed_bg=True), 'all three': dict(abrupt='none', sticky=False, fixed_bg=True)}


def job(name):
    o = J.run('scm', True, **CASES[name])
    cols = ['year', 'T', 'atm', 'land', 'ocean', 'other', 'perma_release', 'abrupt', 'gradual', 'E']
    Rf, Pu = (pd.DataFrame(o[m], columns=cols) for m in ('ref', 'pulse'))
    rows = []
    for k in (100, 200, 500, 1000):
        i = int(np.argmin(np.abs(Rf.year - (J.YP + k))))
        rows.append(dict(case=name, years_after_pulse=k, dT_pulse=Pu['T'][i] - Rf['T'][i], background_T=Rf['T'][i],
                         extra_release_GtC=Pu.perma_release[i] - Rf.perma_release[i],
                         extra_gradual_thaw_GtC=Pu.gradual[i] - Rf.gradual[i], extra_abrupt_thaw_GtC=Pu.abrupt[i] - Rf.abrupt[i],
                         airborne=(Pu.atm[i] - Rf.atm[i]) / J.PULSE, ocean=(Pu.ocean[i] - Rf.ocean[i]) / J.PULSE,
                         land=(Pu.land[i] - Rf.land[i]) / J.PULSE))
    return rows


if __name__ == "__main__":
    with Pool(5) as p:
        D = pd.DataFrame(sum(p.map(job, list(CASES)), []))
    D.to_csv(os.path.join(_paths.OUTPUTS, "pulse_permafrost_diagnostic.csv"), index=False)
    pd.set_option('display.width', 250); print(D.round(3).to_string(index=False))
