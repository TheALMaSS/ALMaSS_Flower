#!/usr/bin/env python3
"""Component scenarios of the preprint (Section 7.5, Table 11, Fig. 6): aggregate runs/FLW/<scenario>_s<seed> (flower-testing
binary, no animals) and compare daily supply by source with S1. Years >= 11. Output: flw_annual.csv, flw_daily.csv.
Usage: flw_compare.py WORKSPACE LANDSCAPE_AREA_CSV LANDSCAPE OUT
  LANDSCAPE_AREA_CSV  landscape_area.csv of r1_aggregate.py (results r1/)"""
import glob
import os
import sys

import numpy as np
import pandas as pd

from r1_aggregate import process

ws, area_csv, lsid, out = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
area = pd.read_csv(area_csv).set_index('Landscape').loc[lsid, 'LandArea_m2']
frames = []
for d in sorted(glob.glob(os.path.join(ws, 'runs/FLW/*_s*'))):
    if open(os.path.join(d, 'exit.txt')).read().strip() != '0':
        continue
    process((d, os.path.join(ws, 'LS'), out, lsid))
    x = pd.read_csv(os.path.join(out, os.path.basename(d) + '.csv.gz'))
    x = x[(x.Source != '_habitat_scale') & (x.Year >= 11) & (x.Day < 365)]
    sc, seed = os.path.basename(d).rsplit('_s', 1)
    x['Scenario'] = sc
    x['Seed'] = int(seed)
    frames.append(x)
d = pd.concat(frames)
d['Sugar'] = d.Sugar_mg / area
d['Pollen'] = d.Pollen_mg / area
d['Kind'] = np.where(d.Source.isin(['Winter rape', 'Clover-grass leys', 'Clover seed', 'Peas and beans',
                                    'Set-aside (crop)', 'Flower set-aside', 'Potatoes', 'Maize', 'Other crops']),
                     'Crops', 'Habitats')   # flower set-aside is a crop, as in Table 10
ann = d.groupby(['Scenario', 'Seed', 'Year', 'Kind'])[['Sugar', 'Pollen']].sum().div(1000).groupby(
    ['Scenario', 'Kind']).mean()
ann.to_csv(os.path.join(out, 'flw_annual.csv'), float_format='%.5g')
nrep = d.groupby('Scenario').apply(lambda g: g[['Seed', 'Year']].drop_duplicates().shape[0])
day = d.groupby(['Scenario', 'Day'])[['Sugar', 'Pollen']].sum()
day = day.div(day.index.get_level_values(0).map(nrep).values, axis=0).reset_index()
day.to_csv(os.path.join(out, 'flw_daily.csv'), index=False, float_format='%.5g')
print(ann.round(4).to_string())
