"""
Permafrost magnitude table across the respiration-strength multiplier m used in the permafrost sweep
(m = 1 is Hector v2.3pf). CONTROLS FIXED at the DICE 2023 default optimum; physical outcomes only (no discounting).
Current thaw configuration (gradual + abrupt). Carbon in GtC (= PgC).

Initial pool: 865 GtC of frozen permafrost carbon in 1800 (Hector v2.3pf, Woodard et al. 2021, Table 1): near-surface
(0-3 m) perennially frozen soil carbon. It does NOT include non-frozen / active-layer soil carbon in the permafrost
region (Woodard et al. allocate those 308 GtC of the 1035 GtC in Hugelius et al. 2014 to non-permafrost soil; the SCM's
own soil pool is global and is not split by region). Nothing is thawed in 1800; the 2020 pools come from the
1800-2020 spin-up and depend on m.
release_*_GtC counts from 2020 (what enters the atmosphere in the runs); release_1800_* adds the spin-up release.
At high m the thawed pool is exhausted, so release is limited by thaw, and more of it happens before 2020: release
from 2020 can fall with m while release since 1800 still rises.
Release per degC: two definitions given, (a) release 2020-2100 / global warming in 2100 above pre-industrial (as in
configurations.csv), (b) release 1800-2100 (including the spin-up) / the same warming.
Output: data/outputs/permafrost_magnitude.csv
"""
import os
from multiprocessing import Pool
import pandas as pd
import _paths
from discounting_sets import disc_cfg

MS = [0.1, 0.17, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 50.0]


def job(a):
    import model as M, permafrost as PF
    carbon, m = a
    pm = dict(m=m, abrupt='smooth', anchor2020=True)
    cfg = dict(carbon=carbon, perma=pm, **disc_cfg(0.001, 0.5, 0.95))
    b = M.run(cfg)
    Cp, Th, A, G = PF.state_2020(pm)
    pre = PF.C0_PREINDUSTRIAL - Cp - Th
    return dict(carbon='SCM' if carbon == 'scm' else 'DFAIR', m=m, controls='fixed (DICE 2023 default optimum)',
                initial_pool_1800_GtC=PF.C0_PREINDUSTRIAL, pool_definition='frozen 0-3 m only; excludes non-frozen/active-layer soil',
                frozen_2020_GtC=Cp, thawed_2020_GtC=Th, released_1800_2020_GtC=pre,
                release_2100_GtC=b['release'][80], release_2200_GtC=b['release'][180],
                release_1800_2100_GtC=pre + b['release'][80], release_1800_2200_GtC=pre + b['release'][180],
                cumulative_thaw_1800_2200_GtC=PF.C0_PREINDUSTRIAL - b['Cperm'][180], thawed_pool_left_2200_GtC=b['thawed'][180],
                T2100=b['TATM'][80],
                peak_T=b['TATM'].max(), GtC_per_degC_2100_from2020=b['release'][80] / b['TATM'][80],
                GtC_per_degC_2100_from1800=(b['release'][80] + pre) / b['TATM'][80])


if __name__ == "__main__":
    with Pool(8) as p:
        D = pd.DataFrame(p.map(job, [(c, m) for c in ('scm', 'dfair') for m in MS], chunksize=1))
    D.to_csv(os.path.join(_paths.OUTPUTS, "permafrost_magnitude.csv"), index=False)
    pd.set_option('display.width', 250)
    print(D.drop(columns=['controls', 'pool_definition', 'initial_pool_1800_GtC']).round(2).to_string(index=False))
