#!/usr/bin/env python3
"""Open floral units per m2 of land, by source and day of year (preprint Section 7.3).

Per landscape run (runs/FN/<ID>_s1, FLOWER_POLYGON_PROBE_ON, first year 11):
  crops    : probe rows Kind == crop      -> Flowers (per m2 of the polygon) x polygon area
  habitats : table flower_num of the polygon's curve on the run's weather day x polygon area, except on the days the
             probe lists the polygon (cut/grazed: served value differs from the table) -> probe Flowers x area
The weather day of a run day is found by matching the run's habitat output (PollenNectarResourcesHabitat.txt, pollen
per m2 of each curve) against the table. Check: the same rule applied to pollen must reproduce the run's habitat
pollen total (Total_PollenNectarResources minus probe crop pollen).
Writes OUT/flowers_daily.csv (Landscape, Day, Source, Flowers_m2 = mean over years 11-30 of open flowers per m2 of
land), OUT/flowers_summary.csv, OUT/check.csv and OUT/fig_flower_number.png.
Usage: flower_number.py WORKSPACE OUT ID [ID ...]
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r1_aggregate import CURVE_GROUP, FIELD, WATER, crop_group, read_polyref  # noqa: E402

W, OUT, IDS = sys.argv[1], sys.argv[2], sys.argv[3:]
os.makedirs(OUT, exist_ok=True)
FIRST, NY, ND = 11, 20, 365


def table(path):
    t = pd.read_csv(path, comment='#')
    fn = {}; pol = {}
    for c, g in t.groupby('curve'):
        g = g.sort_values('day')
        fn[c] = g.flower_num.to_numpy(float); pol[c] = g.pollen_qty.to_numpy(float)
    return fn, pol


def habitat_output(path):
    rows = []
    with open(path) as f:
        f.readline()
        for line in f:
            p = [x.strip() for x in line.split(',')]
            y, d = int(p[0]), int(p[1])
            if y < FIRST: continue
            for j in range(2, len(p) - 4, 5):
                rows.append((y, d, int(p[j].rsplit('-', 1)[1]), float(p[j + 4])))
    return pd.DataFrame(rows, columns=['Year', 'Day', 'Curve', 'Pollen'])


def weather_offset(hab, pol):
    """Offset o with table day = (run day + o) % 3650, run day = (Year - FIRST) * 365 + Day."""
    best = None
    for c in hab.Curve.unique():
        if c not in pol or pol[c].max() <= 0: continue
        s = hab[hab.Curve == c].sort_values(['Year', 'Day'])
        t = ((s.Year - FIRST) * ND + s.Day).to_numpy()
        v = s.Pollen.to_numpy()
        if v.max() <= 0: continue
        err = [np.abs(pol[c][(t + o) % 3650] - v).sum() for o in range(3650)]
        o = int(np.argmin(err)); best = (o, err[o] / max(v.sum(), 1e-12), c)
        break
    return best


rows, summ, checks = [], [], []
for lsid in IDS:
    rd = os.path.join(W, 'runs', 'FN', lsid + '_s1')
    pr = read_polyref(os.path.join(W, 'LS', lsid + '_polyref.txt'))
    area = pr.set_index('PolyRefNum')['Area']
    land = pr.loc[~pr.PolyType.isin(WATER), 'Area'].sum()
    fn, pol = table(os.path.join(W, 'LS', 'flower_resource_%s.csv' % lsid))
    hab = habitat_output(os.path.join(rd, 'PollenNectarResourcesHabitat.txt'))
    off, rel, c0 = weather_offset(hab, pol)
    # probe
    pb = pd.read_csv(os.path.join(rd, 'FlowerPolygonProbe.txt.gz'), sep='\t',
                     usecols=['Year', 'DayInYear', 'PolyID', 'Kind', 'Curve', 'Tov', 'Pollen', 'Flowers'])
    pb = pb[pb.Year >= FIRST]
    pb['Area'] = pb.PolyID.map(area).fillna(0.0)
    pb['t'] = (pb.Year - FIRST) * ND + pb.DayInYear
    crop = pb[pb.Kind == 'crop'].copy()
    crop['Source'] = crop.Tov.map({n: crop_group(str(n)) for n in crop.Tov.unique()})
    crop['F'] = crop.Flowers * crop.Area; crop['P'] = crop.Pollen * crop.Area
    cdaily = crop.groupby(['t', 'Source'])[['F', 'P']].sum()
    # habitats from the table
    nonfield = pr[(pr.PolyType != FIELD) & (pr.PollenNectarCurve > 0) & ~pr.PolyType.isin(WATER)]
    carea = nonfield.groupby('PollenNectarCurve')['Area'].sum()
    T = np.arange(NY * ND); wd = (T + off) % 3650
    hF, hP = {}, {}
    for c, a in carea.items():
        if c not in fn: continue
        g = CURVE_GROUP.get(c, 'Other habitat curve %d' % c)
        hF[g] = hF.get(g, 0) + a * fn[c][wd]; hP[g] = hP.get(g, 0) + a * pol[c][wd]
    # habitat corrections where the probe lists a polygon (served differs from the table)
    hb = pb[pb.Kind == 'habitat'].copy()
    hb['Source'] = hb.Curve.map(lambda c: CURVE_GROUP.get(c, 'Other habitat curve %d' % c))
    hb['wd'] = (hb.t + off) % 3650
    hb['tabF'] = [fn[c][w] if c in fn else 0.0 for c, w in zip(hb.Curve, hb.wd)]
    hb['tabP'] = [pol[c][w] if c in pol else 0.0 for c, w in zip(hb.Curve, hb.wd)]
    hb['dF'] = (hb.Flowers - hb.tabF) * hb.Area; hb['dP'] = (hb.Pollen - hb.tabP) * hb.Area
    corr = hb.groupby(['t', 'Source'])[['dF', 'dP']].sum()
    for (t, g), r in corr.iterrows():
        if g in hF: hF[g][t] += r.dF; hP[g][t] += r.dP
    # check: habitat pollen vs run total minus probe crop pollen
    tot = pd.read_csv(os.path.join(rd, 'Total_PollenNectarResources.txt'), skipinitialspace=True)
    tot.columns = ['Year', 'Day', 'Sugar', 'Nectar', 'Pollen']
    tot = tot[tot.Year >= FIRST]; tt = ((tot.Year - FIRST) * ND + tot.Day).to_numpy()
    run_hab = np.zeros(NY * ND); run_hab[tt] = tot.Pollen.to_numpy()
    cp = cdaily.groupby('t').P.sum(); run_hab[cp.index.to_numpy()] -= cp.to_numpy()
    est = sum(hP.values())
    checks.append(dict(Landscape=lsid, offset=off, offset_match_rel_err=rel, offset_curve=c0,
                       habitat_pollen_run=run_hab.sum(), habitat_pollen_est=est.sum(),
                       rel_diff=(est.sum() - run_hab.sum()) / max(run_hab.sum(), 1e-12),
                       daily_max_abs_rel=float(np.nanmax(np.abs(est - run_hab)) / max(run_hab.max(), 1e-12))))
    # daily mean over years, per m2 of land
    series = {g: v for g, v in hF.items()}
    for (t, g), r in cdaily.iterrows():
        series.setdefault(g, np.zeros(NY * ND))[t] += r.F
    for g, v in series.items():
        d = v.reshape(NY, ND).mean(0) / land
        rows += [dict(Landscape=lsid, Day=i, Source=g, Flowers_m2=x) for i, x in enumerate(d)]
        yr = v.reshape(NY, ND) / land
        summ.append(dict(Landscape=lsid, Source=g, Kind='crop' if g in set(crop.Source) else 'habitat',
                         MeanOpen_m2=yr.mean(), PeakOpen_m2=yr.max(1).mean(),
                         AprJunShare=yr[:, 90:181].sum() / max(yr.sum(), 1e-12)))
    print(lsid, 'offset', off, 'check', checks[-1]['rel_diff'])

daily = pd.DataFrame(rows); daily.to_csv(os.path.join(OUT, 'flowers_daily.csv'), index=False, float_format='%.6g')
S = pd.DataFrame(summ)
tot = S.groupby('Landscape').MeanOpen_m2.transform('sum'); S['Share'] = S.MeanOpen_m2 / tot
S.to_csv(os.path.join(OUT, 'flowers_summary.csv'), index=False, float_format='%.5g')
pd.DataFrame(checks).to_csv(os.path.join(OUT, 'check.csv'), index=False, float_format='%.6g')
print(S.groupby(['Landscape', 'Kind']).MeanOpen_m2.sum().unstack().round(2))
print(pd.DataFrame(checks).round(5).to_string())

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
order = S.groupby('Source').MeanOpen_m2.mean().sort_values(ascending=False).index.tolist()
fig, axs = plt.subplots(len(IDS), 1, figsize=(8, 2.2 * len(IDS)), sharex=True)
cmap = plt.get_cmap('tab20')
for ax, lsid in zip(np.atleast_1d(axs), IDS):
    d = daily[daily.Landscape == lsid].pivot(index='Day', columns='Source', values='Flowers_m2').reindex(columns=order).fillna(0)
    ax.stackplot(d.index, d.T.values, labels=order, colors=[cmap(i % 20) for i in range(len(order))], linewidth=0)
    ax.set_ylabel('open flowers m$^{-2}$'); ax.set_title(lsid, fontsize=9, loc='left')
np.atleast_1d(axs)[-1].set_xlabel('day of year')
np.atleast_1d(axs)[0].legend(fontsize=6, ncol=3, loc='upper right')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_flower_number.png'), dpi=200)
