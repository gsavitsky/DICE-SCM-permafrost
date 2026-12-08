"""
Photosynthesis along the DICE-CP trajectories at each fertilisation scale s (s from 2020; DICE 2023 optimal controls).
Writes figures/fert_sweep/photo_trajectories.csv: year, s, target_reduction_pct, TATM, CO2ppm, photo (GtC/yr).
Photosynthesis depends only on atmospheric CO2, warming and cumulative land-use loss (Dcum), so it is
scm.land(MAT, ., ., TATM, Dcum, fs=s, ca_anchor=CO2 in 2020)[0] at each year; Dcum is integrated from the model's land-use emissions,
eland * (1 - MIU) * 0.2727, as in model.rhs. Run from this folder: python3 fert_sweep_photo.py
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "models"))
import model as M, scm, dice2023 as D  # noqa: E402

TG = pd.read_csv(os.path.join(HERE, "..", "data", "outputs", "fert_sweep_targets.csv"))
dt = 0.05
eluc = lambda y: D.exo(y)[3] * (1 - D.exo(y)[9]) * 0.2727
rows = []
for r, s in zip(TG.target_reduction_pct, TG.s):
    cfg = dict(carbon='scm', perma=dict(m=1.0, abrupt='smooth', anchor2020=True), a2=D.A2_STD, rartp=D.RARTP_STD, fert_scale=s)
    b = M.run(cfg)
    L20 = scm.state_2020(None); Dc, CA20 = L20['Dcum'], L20['Ca']
    for k in range(len(b['TATM'])):
        y = 2020 + k
        ph = scm.land(b['MAT'][k], 1.0, 1.0, b['TATM'][k], Dc, fs=s, ca_anchor=CA20)[0]
        rows.append(dict(year=y, s=s, target_reduction_pct=r, TATM=b['TATM'][k], CO2ppm=b['CO2ppm'][k], photo=ph))
        Dc += sum(eluc(y + (j + 0.5) * dt) for j in range(int(1 / dt))) * dt
P = pd.DataFrame(rows)
os.makedirs(os.path.join(HERE, "fert_sweep"), exist_ok=True)
P.to_csv(os.path.join(HERE, "fert_sweep", "photo_trajectories.csv"), index=False)
print(P[P.year.isin([2020, 2100, 2200])].round(2).to_string(index=False))
