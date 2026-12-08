"""
Photosynthesis as a function of warming and atmospheric CO2 at three fertilisation scales s (1, 0.63, 0.30 = the
standard, 37 % and 70 % land-beta targets). Land-use loss (Dcum) held at its 2020 value, so vegetation that can
photosynthesise is the 2020 amount. S scales the fertilisation increment above 2020 CO2 (as in the model runs),
so all S agree at 2020 CO2. Grid: warming 0-5 degC (0.25 steps), CO2 280-800 ppm (20 ppm steps).
Writes figures/fert_sweep/photo_grid.csv. Run from this folder: python3 fert_sweep_photo_grid.py
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "models"))
import scm  # noqa: E402

L20 = scm.state_2020(None); Dc, CA20 = L20['Dcum'], L20['Ca']
rows = [dict(s=s, T=T, CO2ppm=p, photo=scm.land(p / scm.PPM, 1.0, 1.0, T, Dc, fs=s, ca_anchor=CA20)[0])
        for s in (1.0, 0.63, 0.30) for T in np.arange(0, 5.001, 0.25) for p in np.arange(280, 801, 20)]
P = pd.DataFrame(rows); P.to_csv(os.path.join(HERE, "fert_sweep", "photo_grid.csv"), index=False)
print(P[(P['T'].isin([0, 5])) & (P.CO2ppm.isin([280, 800]))].round(1).to_string(index=False))
