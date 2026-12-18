#!/usr/bin/env python3
"""Danish timing check of the phenology models (preprint Section 6.3), with the final model set.

1. DK_ID300: per species, the mean modelled start and end (2016-2025, from the generator's windows file) against the
   10th and 90th percentiles of Danish iNaturalist flowering observations (species with >= MIN_N records).
2. National: per landscape, the mean modelled start over all species and years relative to the national mean, and its
   relation to latitude (all 653 windows files).
Output (OUT dir): timing_dk300.csv, timing_national.csv, timing_summary.txt, fig_timing_dk.png
Usage: timing_check_dk.py WINDOWS_DIR INAT_CSV NATIONAL_HABITAT_CSV OUT [MIN_N]
  WINDOWS_DIR  folder of the generator's windows files flower_resource_<ID>_windows.csv (--windows-out)
  INAT_CSV     Danish iNaturalist flowering percentiles per species (species_id, name, n_flowering_obs, p10, p50, p90)
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

wdir, inat_csv, nat_csv, out = sys.argv[1:5]
MIN_N = int(sys.argv[5]) if len(sys.argv) > 5 else 30
os.makedirs(out, exist_ok=True)

w = pd.read_csv(os.path.join(wdir, 'flower_resource_DK_ID300_windows.csv'))
w = w[w.status.isin(['ok', 'cut at year end', 'capped at species end cap'])]
m = w.groupby('species_id').agg(start=('start', 'mean'), end=('end', 'mean'), years=('year', 'nunique'),
                                start_method=('start_method', 'first'), end_method=('end_method', 'first'))
inat = pd.read_csv(inat_csv).set_index('species_id')
d = m.join(inat[['name', 'n_flowering_obs', 'p10', 'p50', 'p90']], how='inner')
d = d[d.n_flowering_obs >= MIN_N].copy()
d['start_minus_p10'] = d.start - d.p10
d['end_minus_p90'] = d.end - d.p90
d.sort_values('name').to_csv(os.path.join(out, 'timing_dk300.csv'), float_format='%.1f')

q = lambda s: f'median {s.median():+.1f} d (IQR {s.quantile(.25):+.1f} to {s.quantile(.75):+.1f})'
lines = [f'DK_ID300, species with >= {MIN_N} iNaturalist flowering records: {len(d)}',
         f'model start - iNat p10: {q(d.start_minus_p10)}',
         f'model end - iNat p90:   {q(d.end_minus_p90)}',
         f'|start - p10| > 21 d: {(d.start_minus_p10.abs() > 21).sum()}; |end - p90| > 21 d: {(d.end_minus_p90.abs() > 21).sum()}']
off = d[(d.start_minus_p10.abs() > 21) | (d.end_minus_p90.abs() > 21)]
lines.append(f"end > 21 d later than p90: {(d.end_minus_p90 > 21).sum()}; earlier: {(d.end_minus_p90 < -21).sum()}; "
             f"start > 21 d earlier than p10: {(d.start_minus_p10 < -21).sum()}; later: {(d.start_minus_p10 > 21).sum()}")
lines.append('off by > 21 d: ' + '; '.join(f"{r['name']} (start {r['start_minus_p10']:+.0f}, end {r['end_minus_p90']:+.0f})"
                                           for _, r in off.iterrows()))
for sp in ['Trifolium_pratense', 'Trifolium_repens', 'Taraxacum_officinale']:
    r = d[d.name == sp]
    if len(r):
        r = r.iloc[0]
        lines.append(f'{sp}: model {r.start:.0f}-{r.end:.0f}, iNat p10-p90 {r.p10:.0f}-{r.p90:.0f}')

# national: mean start per landscape (same species set in every landscape: all species with a window)
rows = []
for f in sorted(glob.glob(os.path.join(wdir, 'flower_resource_DK_ID*_windows.csv'))):
    lid = os.path.basename(f)[len('flower_resource_'):-len('_windows.csv')]
    x = pd.read_csv(f, usecols=['species_id', 'start', 'status'])
    x = x[x.status.isin(['ok', 'cut at year end', 'capped at species end cap'])]
    rows.append(x.groupby('species_id').start.mean().rename(lid))
S = pd.concat(rows, axis=1)
S = S.dropna()                                   # species with a window in every landscape
dev = (S - S.mean(axis=1).values[:, None]).mean(axis=0).rename('StartDeviation_d')
nat = pd.read_csv(nat_csv).set_index('Landscape')
t = pd.concat([dev, nat[['Lat', 'Lon', 'LandArea_km2']]], axis=1, join='inner')
t.to_csv(os.path.join(out, 'timing_national.csv'), float_format='%.3f')
full = t[t.LandArea_km2 >= 50]
bh = t[t.Lon > 14.5]
lines += [f'national ({len(t)} landscapes, {len(S)} species with windows everywhere): mean start relative to the national '
          f'mean {t.StartDeviation_d.min():+.1f} to {t.StartDeviation_d.max():+.1f} d; r with latitude '
          f'{t.StartDeviation_d.corr(t.Lat):.2f} (land >= 50 km2: {full.StartDeviation_d.corr(full.Lat):.2f}); '
          f'Bornholm (lon > 14.5, n={len(bh)}) {bh.StartDeviation_d.mean():+.1f} d']
open(os.path.join(out, 'timing_summary.txt'), 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(13, 4))
for a, (x, y, lab) in zip(ax[:2], [('p10', 'start', 'start'), ('p90', 'end', 'end')]):
    a.scatter(d[x], d[y], s=14)
    lo, hi = min(d[x].min(), d[y].min()) - 5, max(d[x].max(), d[y].max()) + 5
    a.plot([lo, hi], [lo, hi], 'k--', lw=0.8)
    a.set_xlabel(f'iNaturalist {x} (day of year)')
    a.set_ylabel(f'Model {lab} (day of year)')
    a.set_title(f'{lab.capitalize()}, {len(d)} species, DK_ID300', fontsize=9)
ax[2].scatter(t.Lat, t.StartDeviation_d, s=6)
ax[2].set_xlabel('Latitude (°N)')
ax[2].set_ylabel('Mean start relative to national mean (d)')
ax[2].set_title('653 landscapes', fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(out, 'fig_timing_dk.png'), dpi=200)
