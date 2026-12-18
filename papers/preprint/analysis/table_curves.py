#!/usr/bin/env python3
"""Preprint Table 5 (Danish habitat curves) and the curve totals for Section 6.4.

Per habitat curve: the habitat types (polyref PolyType) that use it, with their share of Danish land (653
landscapes, water excluded); source of the composition (composition report); number of species; the three species
that supply the most sugar; season sugar and pollen per m2 (mean annual sum of the DK_ID300 table, i.e. with the
phenology models on that landscape's weather; species without a window give nothing).
Usage: table_curves.py REPORT PRODUCTION TABLE_DK300 PART3_DIR OUT_DIR
  REPORT       composition report of the habitat curves (composition_report.csv of build/habitats/15_composition_report.py)
  PRODUCTION   production per floral unit (data/production/species_production.csv)
  TABLE_DK300  habitat flower table of DK_ID300 (flower_resource_DK_ID300.csv)
"""
import collections
import glob
import os
import sys

import pandas as pd

report, prod_csv, table, part3, out = sys.argv[1:6]
os.makedirs(out, exist_ok=True)
WATER = {80, 90, 96, 100, 207, 219, 220, 221, 222, 223}
TOLE = {5: 'Building', 8: 'Urban, no vegetation', 9: 'Urban vegetation', 11: 'Garden', 12: 'Amenity grass',
        13: 'Roadside verge', 14: 'Parkland', 16: 'Built-up with parkland', 17: 'Urban park', 20: 'Field',
        26: 'Permanent pasture, low yield', 27: 'Permanent pasture, tussocky', 31: 'Unsprayed field margin',
        33: 'Permanent set-aside', 35: 'Permanent pasture', 40: 'Deciduous forest', 41: 'Copse',
        50: 'Coniferous forest', 55: 'Young forest', 56: 'Orchard', 58: 'Mown grass strip', 60: 'Mixed forest',
        70: 'Scrub', 94: 'Heath', 95: 'Marsh', 97: 'Riverside trees', 98: 'Riverside plants', 101: 'Sand dune',
        110: 'Natural grass, dry', 118: 'Railway', 130: 'Hedge', 140: 'Hedge bank', 160: 'Field boundary',
        201: 'Roadside slope', 204: 'Churchyard', 205: 'Natural grass, wet', 206: 'Saltmarsh', 209: 'Wasteland',
        210: 'Grassland, unspecified', 213: 'Single tree', 215: 'Game crop strip', 216: 'Woody energy crop',
        217: 'Woodland margin', 218: 'Permanent pasture, tussocky wet', 504: 'Bush fruit', 505: 'Organic bush fruit',
        506: 'Christmas trees', 508: 'Energy crop', 510: 'Farm forest', 511: 'Organic farm forest',
        516: 'Farm young forest'}

# national area per (curve, polytype), land only
area = collections.Counter()
land = 0.0
for f in sorted(glob.glob(os.path.join(part3, '*_polyref.txt'))):
    lines = open(f).read().split('\n')
    hi = [i for i, l in enumerate(lines) if l.startswith('PolyType')][0]
    h = lines[hi].split('\t')
    iT, iA, iC = h.index('PolyType'), h.index('Area'), h.index('PollenNectarCurve')
    for l in lines[hi + 1:]:
        x = l.split('\t')
        if len(x) <= iC:
            continue
        t, a, c = int(x[iT]), float(x[iA]), int(float(x[iC]))
        if t in WATER:
            continue
        land += a
        if c > 0 and t != 20:
            area[(c, t)] += a
ar = pd.Series(area).rename('Area').reset_index()
ar.columns = ['curve', 'tole', 'Area']
ar['Share'] = ar.Area / land

rep = pd.read_csv(report)
prod = pd.read_csv(prod_csv).set_index('species_id')
rep['sugar_season'] = rep.density * rep.sugar_mg.clip(lower=0)
rep['pollen_season'] = rep.density * rep.pollen_mg.clip(lower=0)
t = pd.read_csv(table, comment='#')
ny = (t.day.max() + 1) / 365
tot = t.groupby('curve')[['nectar_qual', 'pollen_qty']].sum() / ny / 1000.0   # g m-2 yr-1

rows = []
for c, g in rep.groupby('stack'):
    a = ar[ar.curve == c].sort_values('Area', ascending=False)
    habitats = ', '.join(f"{TOLE.get(int(r.tole), str(int(r.tole)))}" for _, r in a.head(3).iterrows())
    top = g.sort_values('sugar_season', ascending=False).head(3).name.str.replace('_', ' ')
    src = g.source.mode().iloc[0]
    rows.append(dict(Curve=c, Habitats=habitats, LandShare_pct=100 * a.Share.sum(), Source=src, Species=len(g),
                     TopSugarSpecies='; '.join(top),
                     Sugar_g_m2=tot.nectar_qual.get(c, float('nan')), Pollen_g_m2=tot.pollen_qty.get(c, float('nan'))))
df = pd.DataFrame(rows).sort_values('LandShare_pct', ascending=False)
df.to_csv(os.path.join(out, 'table_curves_all.csv'), index=False, float_format='%.3f')
print(df.head(25).to_string(index=False))
print('land km2', land / 1e6, 'habitat curves cover', df.LandShare_pct.sum(), '% of land')
