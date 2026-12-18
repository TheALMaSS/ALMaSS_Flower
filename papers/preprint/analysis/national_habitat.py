#!/usr/bin/env python3
"""Habitat-only floral resources for all Danish landscapes (preprint Fig. 5), from the daily habitat tables.

For each landscape: supply per m2 of land = sum over non-field polygons with a habitat curve of
area x table value of that curve, divided by the land area (polygons that are not water). The tables hold
standing supply per m2 per day for ten weather years (day 0..3649); annual values are the mean over the ten
years. Cuts and grazing on habitat polygons are not in the tables, so this is the uncut supply.

Output: national_habitat.csv (one row per landscape) and fig5_national_habitat.png.
"""
import argparse
import glob
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd

from r1_aggregate import CURVE_GROUP, FIELD, WATER, read_polyref

APR1, JUL1 = 90, 181


def one(args):
    table, part3 = args
    lsid = os.path.basename(table)[len('flower_resource_'):-4]
    pr_path = os.path.join(part3, lsid + '_polyref.txt')
    with open(pr_path) as f:
        p = f.readline().split()
    lat, lon = float(p[2]), float(p[4])
    pr = read_polyref(pr_path)
    land = pr[~pr.PolyType.isin(WATER)].Area.sum()
    hab = pr[(pr.PolyType != FIELD) & (pr.PollenNectarCurve > 0)]
    carea = hab.groupby('PollenNectarCurve').Area.sum()
    t = pd.read_csv(table, comment='#', usecols=['curve', 'day', 'nectar_qual', 'pollen_qty'])
    t = t[t.curve.isin(carea.index)]
    t['A'] = t.curve.map(carea)
    t['S'] = t.nectar_qual * t.A
    t['P'] = t.pollen_qty * t.A
    t['doy'] = t.day % 365
    t['Group'] = t.curve.map(lambda c: CURVE_GROUP.get(c, 'Other'))
    nyears = (t.day.max() + 1) / 365.0
    S = t.S.sum() / nyears / land / 1000.0      # g m-2 land yr-1
    P = t.P.sum() / nyears / land / 1000.0
    spring = t[(t.doy >= APR1) & (t.doy < JUL1)]
    row = dict(Landscape=lsid, Lat=lat, Lon=lon, LandArea_km2=land / 1e6,
               HabitatShareOfLand=hab[~hab.PolyType.isin(WATER)].Area.sum() / land,
               FieldShareOfLand=pr[pr.PolyType == FIELD].Area.sum() / land,
               HabitatSugar_g_m2=S, HabitatPollen_g_m2=P,
               AprJunShareSugar=spring.S.sum() / t.S.sum() if t.S.sum() > 0 else np.nan,
               AprJunSharePollen=spring.P.sum() / t.P.sum() if t.P.sum() > 0 else np.nan)
    daily = t.groupby('doy').S.sum() / nyears
    cum = np.cumsum(daily.reindex(range(365), fill_value=0.0).values)
    row['Day50Sugar'] = int(np.searchsorted(cum / cum[-1], 0.5)) + 1 if cum[-1] > 0 else np.nan
    for g, v in t.groupby('Group').S.sum().items():
        row['Sugar_' + g] = v / nyears / land / 1000.0
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tables', required=True)
    ap.add_argument('--part3', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--procs', type=int, default=8)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tables = sorted(t for t in glob.glob(os.path.join(a.tables, 'flower_resource_DK_ID*.csv')) if not t.endswith('_windows.csv'))
    tables = [t for t in tables if not t.endswith('_windows.csv')]
    with Pool(a.procs) as p:
        rows = p.map(one, [(t, a.part3) for t in tables])
    df = pd.DataFrame(rows).sort_values('Landscape')
    df.to_csv(os.path.join(a.out, 'national_habitat.csv'), index=False, float_format='%.5g')
    print(df.describe().T.to_string())

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
    for ax, col, lab, cm in [(axes[0], 'HabitatSugar_g_m2', 'Habitat sugar (g m$^{-2}$ land yr$^{-1}$)', 'YlGn'),
                             (axes[1], 'HabitatPollen_g_m2', 'Habitat pollen (g m$^{-2}$ land yr$^{-1}$)', 'YlOrBr'),
                             (axes[2], 'AprJunShareSugar', 'Share of habitat sugar in April-June', 'PuBu')]:
        v = df[col].quantile([0.02, 0.98])   # small coastal tiles (little land) would otherwise set the scale
        sc = ax.scatter(df.Lon, df.Lat, c=df[col], s=24, marker='s', cmap=cm, linewidths=0, vmin=v.iloc[0], vmax=v.iloc[1])
        ax.set_aspect(1 / np.cos(np.radians(56)))
        ax.set_title(lab, fontsize=10)
        ax.set_xticks([])
        ax.set_yticks([])
        fig.colorbar(sc, ax=ax, shrink=0.7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.out, 'fig5_national_habitat.png'), dpi=150, bbox_inches='tight')


if __name__ == '__main__':
    main()
