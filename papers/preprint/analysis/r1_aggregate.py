#!/usr/bin/env python3
"""Aggregate the runs without animals (flower-testing binary, -D__FLOWERTESTING) to daily landscape supply by source.

For each run directory runs/<SET>/<ID>_s<seed>/ (SET = R1) it reads
  Total_PollenNectarResources.txt  : landscape totals (sugar mg, nectar, pollen mg) per day
  PollenNectarResourcesTOV.txt     : per field polygon, per m2 values (crops)
  PollenNectarResourcesHabitat.txt : per habitat curve, per m2 values of one example polygon
and the landscape polyref (areas, PollenNectarCurve column).

Habitat supply per source = sum over non-field polygons with curve c of area x per-m2 value of curve c.
This ignores differences between polygons of one curve (cuts), so it is scaled per day to the exact
habitat total (Total - fields); the scale factor is written as a check.

Output per run: <out>/<ID>_s<seed>.csv.gz with Year, Day, Source, Sugar_mg, Pollen_mg (landscape totals),
plus <out>/landscape_area.csv (land area per landscape, m2, without water).
"""
import argparse
import glob
import gzip
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd

# polyref PolyType codes that are water (not counted in the land area)
WATER = {80, 90, 96, 100, 207, 219, 220, 221, 223}
FIELD = 20

# habitat curve (polyref PollenNectarCurve) -> source group. Grouped by curve, not by the label in the habitat
# file, because the label only gives the habitat type of one example polygon of that curve.
CURVE_GROUP = {
    1: 'Natural grassland', 2: 'Natural grassland',
    9: 'Wetland and heath', 29: 'Wetland and heath',
    17: 'Verges and margins', 27: 'Verges and margins',
    20: 'Hedges, copses and trees', 32: 'Hedges, copses and trees', 36: 'Hedges, copses and trees',
    5: 'Forest',
    23: 'Gardens and urban', 34: 'Gardens and urban', 35: 'Gardens and urban',
    24: 'Set-aside (habitat)',
    41: 'Orchards, berries and willow', 44: 'Orchards, berries and willow', 74: 'Orchards, berries and willow',
    73: 'Permanent pasture',
    # NOVANA habitats, background/amenity grass, Danish fallow, urban park x green share
    77: 'Wetland and heath', 78: 'Wetland and heath', 81: 'Wetland and heath',
    79: 'Natural grassland', 80: 'Natural grassland', 82: 'Natural grassland', 76: 'Natural grassland',
    75: 'Set-aside (habitat)',
    83: 'Gardens and urban', **{c: 'Gardens and urban' for c in range(84, 94)},
    # forest by leaf type (3 deciduous, 4 coniferous, 5 mixed), farm young forest 94, copse 95,
    # woodland margin 96, scrub 97, individual tree 98 (organic ley 99 is a crop curve: Clover-grass leys)
    3: 'Forest', 4: 'Forest', 94: 'Forest',
    95: 'Hedges, copses and trees', 96: 'Hedges, copses and trees', 97: 'Hedges, copses and trees',
    98: 'Hedges, copses and trees',
}


def crop_group(name):
    n = name.lower()
    if 'rape' in n:
        return 'Winter rape'
    if 'clover seed' in n:
        return 'Clover seed'
    if 'clover grass' in n:
        return 'Clover-grass leys'
    if 'legume' in n:
        return 'Peas and beans'
    if 'flower mix' in n or 'annual flowers' in n:      # sown flower set-aside
        return 'Flower set-aside'
    if 'set aside' in n:
        return 'Set-aside (crop)'
    if 'potato' in n:
        return 'Potatoes'
    if 'maize' in n:
        return 'Maize'
    return 'Other crops'


def read_polyref(path):
    with open(path) as f:
        lines = f.readlines()
    # skip the header lines before the column names
    k = next(i for i, l in enumerate(lines) if l.startswith('PolyType'))
    from io import StringIO
    return pd.read_csv(StringIO(''.join(lines[k:])), sep='\t')


def process(args):
    run_dir, ls_dir, out_dir = args[:3]
    name = os.path.basename(run_dir)
    lsid = args[3] if len(args) > 3 else name.rsplit('_s', 1)[0]   # optional landscape id (scenario run names)
    out = os.path.join(out_dir, name + '.csv.gz')
    if os.path.exists(out):
        return name, 'exists'
    pr = read_polyref(os.path.join(ls_dir, lsid + '_polyref.txt'))

    # totals
    tot = pd.read_csv(os.path.join(run_dir, 'Total_PollenNectarResources.txt'), skipinitialspace=True)
    tot.columns = ['Year', 'Day', 'Sugar', 'Nectar', 'Pollen']
    tot = tot[tot.Year >= 1].set_index(['Year', 'Day'])

    # crops
    tov = pd.read_csv(os.path.join(run_dir, 'PollenNectarResourcesTOV.txt'), skipinitialspace=True,
                      usecols=[0, 1, 2, 3, 4, 7], header=0,
                      names=['Year', 'Day', 'PolyID', 'Crop', 'Sugar', 'Pollen'])
    area = pr.set_index('PolyRefNum')['Area']
    tov['Area'] = tov.PolyID.map(area).fillna(0.0)
    tov['Source'] = tov.Crop.map({c: crop_group(c) for c in tov.Crop.unique()})
    tov['Sugar_mg'] = tov.Sugar * tov.Area
    tov['Pollen_mg'] = tov.Pollen * tov.Area
    crops = tov.groupby(['Year', 'Day', 'Source'])[['Sugar_mg', 'Pollen_mg']].sum().reset_index()

    # habitat: wide file, groups of 5 fields (label, sugar, nectar, quality, quantity) after Year, Day
    rows = []
    with open(os.path.join(run_dir, 'PollenNectarResourcesHabitat.txt')) as f:
        f.readline()
        for line in f:
            p = [x.strip() for x in line.split(',')]
            y, d = int(p[0]), int(p[1])
            for j in range(2, len(p) - 4, 5):
                rows.append((y, d, p[j], float(p[j + 1]), float(p[j + 4])))
    hab = pd.DataFrame(rows, columns=['Year', 'Day', 'Label', 'Sugar', 'Pollen'])
    hab['Curve'] = hab.Label.str.rsplit('-', n=1).str[1].astype(int)
    nonfield = pr[(pr.PolyType != FIELD) & (pr.PollenNectarCurve > 0)]
    curve_area = nonfield.groupby('PollenNectarCurve')['Area'].sum()
    hab['Area'] = hab.Curve.map(curve_area).fillna(0.0)
    hab['Source'] = hab.Curve.map(lambda c: CURVE_GROUP.get(c, 'Other habitat curve %d' % c))
    hab['Sugar_mg'] = hab.Sugar * hab.Area
    hab['Pollen_mg'] = hab.Pollen * hab.Area
    habg = hab.groupby(['Year', 'Day', 'Source'])[['Sugar_mg', 'Pollen_mg']].sum().reset_index()

    # scale habitat to the exact habitat total = total - fields
    cs = crops.groupby(['Year', 'Day'])[['Sugar_mg', 'Pollen_mg']].sum()
    hs = habg.groupby(['Year', 'Day'])[['Sugar_mg', 'Pollen_mg']].sum()
    exact = pd.DataFrame({'Sugar_mg': tot.Sugar, 'Pollen_mg': tot.Pollen}).sub(cs, fill_value=0.0)
    scale = (exact / hs.reindex(exact.index)).replace([np.inf, -np.inf], np.nan)
    habg = habg.join(scale.rename(columns={'Sugar_mg': 'kS', 'Pollen_mg': 'kP'}), on=['Year', 'Day'])
    check = pd.DataFrame({'Year': exact.index.get_level_values(0), 'Day': exact.index.get_level_values(1),
                          'Source': '_habitat_scale', 'Sugar_mg': scale.Sugar_mg.values,
                          'Pollen_mg': scale.Pollen_mg.values})
    habg['Sugar_mg'] = habg.Sugar_mg * habg.kS.fillna(1.0)
    habg['Pollen_mg'] = habg.Pollen_mg * habg.kP.fillna(1.0)
    habg = habg.drop(columns=['kS', 'kP'])

    res = pd.concat([crops, habg, check], ignore_index=True)
    res.to_csv(out, index=False, float_format='%.6g')
    return name, 'ok'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--procs', type=int, default=8)
    ap.add_argument('--set', default='R1', help='run set under runs/ (R1)')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    ls_dir = os.path.join(a.work, 'LS')
    runs = sorted(d for d in glob.glob(os.path.join(a.work, 'runs', a.set, 'DK_ID*_s*'))
                  if not os.path.exists(os.path.join(d, 'exit.txt'))      # runs without exit.txt are kept
                  or open(os.path.join(d, 'exit.txt')).read().strip() == '0')
    # land area per landscape
    areas = []
    for lsid in sorted({os.path.basename(r).rsplit('_s', 1)[0] for r in runs}):
        pr = read_polyref(os.path.join(ls_dir, lsid + '_polyref.txt'))
        land = pr[~pr.PolyType.isin(WATER)]
        areas.append((lsid, pr.Area.sum(), land.Area.sum(), land[land.PolyType == FIELD].Area.sum()))
    pd.DataFrame(areas, columns=['Landscape', 'TotalArea_m2', 'LandArea_m2', 'FieldArea_m2']).to_csv(
        os.path.join(a.out, 'landscape_area.csv'), index=False)
    with Pool(a.procs) as p:
        for name, st in p.imap_unordered(process, [(r, ls_dir, a.out) for r in runs]):
            print(name, st, flush=True)


if __name__ == '__main__':
    main()
