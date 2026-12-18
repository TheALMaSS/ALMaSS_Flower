#!/usr/bin/env python3
"""Supply-level sensitivity of the habitat composition (paper Section 6.4, Supplement S2): annual habitat sugar and
pollen per curve for the main inputs and each variant, weighted by the national area of each habitat curve (all
landscapes of the landscape folder), plus the crop variants (leys, winter rape) relative to the paper landscapes
(annual supply by source of the R1 runs).

Annual curve totals = sum over species of floral units x per-unit sugar (pollen). The generator keeps season totals,
so this equals the table totals except for species without a flowering window.

Habitat variants (each replaces the named curves, the change is given as % of national habitat sugar and pollen and
as % of the total supply on the paper landscapes):
  lime (Tilia) cover x3 (Lawesson upper bound 7.9 % of broadleaf) and 0 in curves 3, 5, 98; ivy flowering factor 0
  and 0.5 (main 0.25) in 3, 5, 32, 95-97; flowering woody canopy 50 % (main 100 %) in 32, 95-98; farm young forest
  field layer x2 and 0 (curve 94); gardens without frost-tender taxa (34); permanent set-aside goldenrod at Polish
  cover (x5) and none (24); riverside at Baude et al. 2016 waterside 6.1 g sugar (29).
Crop variants (share-based on the paper landscapes): clover heads per clover share -50 % and +50 % (leys); winter
rape sugar 0.442 mg per flower instead of 1.05 mg.

Inputs: --stacks, --production (default: the repository's data/), --polyref-dir (default: config key landscape_dir;
  <landscape>_polyref.txt with columns PollenNectarCurve and Area), --supply-by-source (default: config key
  r1_annual_by_source; CSV with columns Source, Sugar_mean, Pollen_mean, as written by the paper's R1 analysis)
Output: --out (default <output_dir>/sensitivity/sensitivity_supply.csv)

Usage: python workflows/sensitivity/supply_sensitivity.py [--stacks F] [--production F] [--polyref-dir D]
       [--supply-by-source F] [--out F]
"""
import argparse
import collections
import glob
import os

import pandas as pd

from almass_flower import config

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('--stacks', default=str(config.DATA / 'habitats' / 'habitat_stacks_DK.csv'))
ap.add_argument('--production', default=str(config.DATA / 'production' / 'species_production.csv'))
ap.add_argument('--polyref-dir', help='landscape folder (default: config key landscape_dir)')
ap.add_argument('--supply-by-source', help='R1 annual supply by source (default: config key r1_annual_by_source)')
ap.add_argument('--out', help='output CSV (default: <output_dir>/sensitivity/sensitivity_supply.csv)')
a = ap.parse_args()
p3 = a.polyref_dir or str(config.require('landscape_dir'))
r1f = a.supply_by_source or str(config.require('r1_annual_by_source'))
out = a.out or str(config.require('output_dir') / 'sensitivity' / 'sensitivity_supply.csv')
os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)

prod = pd.read_csv(a.production).set_index('species_id')
name = prod.name.to_dict()
SUG, POL = prod.sugar_mg.clip(lower=0).to_dict(), prod.pollen_mg.clip(lower=0).to_dict()


def read_stacks(f):
    L = [l.split('\t') for l in open(f).read().splitlines()[1:] if l]
    st, cur = {}, None
    for x in L:
        if len(x) == 2:
            cur = int(x[0]); st[cur] = []
        else:
            st[cur].append((int(x[1]), float(x[2])))
    return st


S = read_stacks(a.stacks)


def tot(comp):
    return sum(f * SUG.get(s, 0) for s, f in comp) / 1000, sum(f * POL.get(s, 0) for s, f in comp) / 1000


def scale_sp(comp, pred, k):
    return [(s, f * (k if pred(str(name.get(s, s))) else 1)) for s, f in comp]


# national habitat area by curve (non-field polygons with a curve > 0)
area = collections.Counter()
for f in glob.glob(os.path.join(p3, '*_polyref.txt')):
    d = pd.read_csv(f, sep='\t', skiprows=2)
    d = d[d.PollenNectarCurve > 0]
    for c, ar in d.groupby('PollenNectarCurve').Area.sum().items():
        area[int(c)] += ar
A = pd.Series(area, dtype=float)
base = {c: tot(S[c]) for c in A.index if c in S}
nat_sug = sum(A[c] * base[c][0] for c in base); nat_pol = sum(A[c] * base[c][1] for c in base)
land = A.sum()


def nat_change(new):
    """{curve: comp} replacing base curves -> % change of national habitat sugar and pollen"""
    ds = sum(A.get(c, 0) * (tot(cmp)[0] - base[c][0]) for c, cmp in new.items() if c in base)
    dp = sum(A.get(c, 0) * (tot(cmp)[1] - base[c][1]) for c, cmp in new.items() if c in base)
    return 100 * ds / nat_sug, 100 * dp / nat_pol


lime = lambda n: n.startswith('Tilia')
ivy = lambda n: n.startswith('Hedera')
woody = lambda n: n.split('_')[0] in {'Crataegus', 'Prunus', 'Malus', 'Salix', 'Sambucus', 'Tilia', 'Rosa', 'Sorbus',
                                      'Acer', 'Rubus', 'Cornus', 'Hedera', 'Ribes', 'Frangula', 'Lonicera', 'Viburnum',
                                      'Corylus', 'Ilex', 'Betula', 'Quercus', 'Fagus', 'Fraxinus', 'Carpinus', 'Alnus',
                                      'Euonymus', 'Berberis', 'Ligustrum', 'Cotoneaster', 'Amelanchier', 'Syringa',
                                      'Symphoricarpos', 'Pyrus', 'Rhamnus', 'Ulmus', 'Populus'}
TENDER = ('Fuchsia', 'Veronica_sp_(subgenus', 'Brachyglottis', 'Ceanothus', 'Escallonia', 'Choisya', 'Cordyline',
          'Pittosporum', 'Phormium')
tender = lambda n: n.startswith(TENDER)
gold = lambda n: n.startswith('Solidago')
rows = []


def add(label, new, note=''):
    s, p = nat_change(new); rows.append(dict(variant=label, habitat_sugar_pct=round(s, 1), habitat_pollen_pct=round(p, 1),
                                              curves=' '.join(str(c) for c in new), note=note))


add('Forest lime cover x3 (Lawesson upper bound 7.9 % of broadleaf)', {c: scale_sp(S[c], lime, 3.0) for c in (3, 5, 98)})
add('Forest lime cover 0', {c: scale_sp(S[c], lime, 0.0) for c in (3, 5, 98)})
add('Ivy flowering factor 0 (main 0.25)', {c: scale_sp(S[c], ivy, 0.0) for c in (3, 5, 32, 95, 96, 97)})
add('Ivy flowering factor 0.5', {c: scale_sp(S[c], ivy, 2.0) for c in (3, 5, 32, 95, 96, 97)})
# woody canopy 50 %: woody species of the hedge/copse/margin/scrub/tree curves halved (herb share unchanged)
add('Flowering woody canopy 50 % (main 100 %)', {c: scale_sp(S[c], woody, 0.5) for c in (32, 95, 96, 97, 98)})
herb94 = lambda n: not woody(n)
add('Farm young forest field layer x2 (1.0 x fallow)', {94: scale_sp(S[94], herb94, 2.0)})
add('Farm young forest field layer 0', {94: scale_sp(S[94], herb94, 0.0)})
add('Gardens without frost-tender taxa (Fuchsia, Hebe, Brachyglottis, Ceanothus, ...)', {34: scale_sp(S[34], tender, 0.0)})
add('Permanent set-aside: goldenrod at Polish cover (x5)', {24: scale_sp(S[24], gold, 5.0)})
add('Permanent set-aside: no goldenrod', {24: scale_sp(S[24], gold, 0.0)})
add('Riverside at Baude 2016 waterside (6.1 g, x1.34)', {29: [(s, f * 6.1 / tot(S[29])[0]) for s, f in S[29]]})
out_d = pd.DataFrame(rows)
# crop variants on the paper landscapes (R1)
r1 = pd.read_csv(r1f).groupby('Source')[['Sugar_mean', 'Pollen_mean']].mean()
ts, tp = r1.Sugar_mean.sum(), r1.Pollen_mean.sum()
hab = r1.drop(index=[i for i in r1.index if i in {'Winter rape', 'Clover-grass leys', 'Clover seed', 'Flower set-aside',
                                                  'Maize', 'Other crops', 'Peas and beans', 'Potatoes', 'Set-aside (crop)'}])
crop_rows = []
for lab, src, f in (('Leys: heads per clover share -50 %', 'Clover-grass leys', 0.5), ('Leys: +50 %', 'Clover-grass leys', 1.5),
                    ('Winter rape sugar 0.44 mg per flower (main 1.05 mg)', 'Winter rape', 0.442 / 1.05)):
    ds = r1.loc[src, 'Sugar_mean'] * (f - 1); dp = r1.loc[src, 'Pollen_mean'] * (f - 1 if 'Leys' in lab else 0)
    crop_rows.append(dict(variant=lab, total_sugar_pct=round(100 * ds / ts, 1), total_pollen_pct=round(100 * dp / tp, 1),
                          note='paper landscapes (R1), share-based'))
# habitat variants also as % of total supply on the paper landscapes
hs = hab.Sugar_mean.sum() / ts; hp = hab.Pollen_mean.sum() / tp
out_d['total_sugar_pct_31ls'] = (out_d.habitat_sugar_pct * hs).round(1)
out_d['total_pollen_pct_31ls'] = (out_d.habitat_pollen_pct * hp).round(1)
res = pd.concat([out_d, pd.DataFrame(crop_rows)], ignore_index=True)
res.to_csv(out, index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 70)
print(f'national habitat area {land / 1e6:.0f} km2; habitat sugar {nat_sug / land:.2f} g m-2 of habitat; '
      f'habitat share of supply on the paper landscapes: sugar {hs:.2f}, pollen {hp:.2f}')
print(res.drop(columns=['curves']).to_string(index=False))
print('wrote', out)
