#!/usr/bin/env python3
"""Timing sensitivity on one landscape (paper Section 6.4, Supplement S2): habitat supply per m2 of land (curve tables
weighted by the landscape's habitat curve areas) for
  * the main table: beta(2.61, 2.61) flowering shape, data/phenology/window_rules.csv;
  * the right-skewed beta(1.93, 2.99) shape (same rules);
  * a 27-d minimum spring window (every window rule with a minimum duration set to 27 d; main shape).
Metrics per weather year, then the mean over years: annual maximum of daily habitat sugar and pollen in March-May,
the day by which half of the annual habitat sugar is supplied, the April-June share, annual habitat sugar (g per m2
of land, 100 km2 landscape).

The three tables are made with almass_flower.generator (repository defaults otherwise) unless given with --tables.

Inputs: --landscape (default DK_ID300): weather <era5_pre_dir>/<landscape>_era5.pre (or --era5), polygon file
  <landscape_dir>/<landscape>_polyref.txt (or --polyref)
Outputs: --out (default <output_dir>/sensitivity/sensitivity_timing.csv); the tables and the 27-d rules in
  work_dir/sensitivity/

Usage: python workflows/sensitivity/timing_sensitivity.py [--landscape ID] [--era5 F] [--polyref F]
       [--tables MAIN SKEW MIN27] [--out F]
"""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from almass_flower import config

SKEW = (1.93, 2.99)
MIN_SPRING = 27


def min_window_rules(src, dst):
    """window rules with every minimum duration set to MIN_SPRING days"""
    r = pd.read_csv(src)
    r.loc[r.min_days.notna(), 'min_days'] = float(MIN_SPRING)
    r.to_csv(dst, index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--landscape', default='DK_ID300')
    ap.add_argument('--era5')
    ap.add_argument('--polyref')
    ap.add_argument('--tables', nargs=3, metavar=('MAIN', 'SKEW', 'MIN27'))
    ap.add_argument('--out')
    a = ap.parse_args()
    poly = a.polyref or config.require('landscape_dir') / f'{a.landscape}_polyref.txt'
    out = Path(a.out or config.require('output_dir') / 'sensitivity' / 'sensitivity_timing.csv')
    out.parent.mkdir(parents=True, exist_ok=True)
    if a.tables:
        tables = a.tables
    else:
        pre = a.era5 or config.require('era5_pre_dir') / f'{a.landscape}_era5.pre'
        w = config.require('work_dir') / 'sensitivity'
        w.mkdir(parents=True, exist_ok=True)
        rules27 = w / f'window_rules_min{MIN_SPRING}.csv'
        min_window_rules(config.DATA / 'phenology' / 'window_rules.csv', rules27)
        tables = [str(w / f'{a.landscape}_{k}.csv') for k in ('main', 'skew', f'min{MIN_SPRING}')]
        gen = [sys.executable, '-m', 'almass_flower.generator', '--era5', str(pre)]
        subprocess.run(gen + ['--out', tables[0]], check=True)
        subprocess.run(gen + ['--shape', str(SKEW[0]), str(SKEW[1]), '--out', tables[1]], check=True)
        subprocess.run(gen + ['--window-rules', str(rules27), '--out', tables[2]], check=True)
    tabs = dict(zip(['main beta(2.61,2.61)', f'skewed beta({SKEW[0]},{SKEW[1]})',
                     f'woody spring minimum {MIN_SPRING} d'], tables))

    d = pd.read_csv(poly, sep='\t', skiprows=2); d = d[d.PollenNectarCurve > 0]
    area = d.groupby('PollenNectarCurve').Area.sum(); land = 1e8
    rows = []
    for lab, f in tabs.items():
        t = pd.read_csv(f, comment='#'); t = t[t.curve.isin(area.index)]
        t['w'] = t.curve.map(area) / land
        day = t.assign(s=t.nectar_qual * t.w, p=t.pollen_qty * t.w).groupby('day')[['s', 'p']].sum()
        ny = len(day) // 365; m = []
        for y in range(ny):
            x = day.iloc[y * 365:(y + 1) * 365].reset_index(drop=True); doy = np.arange(1, 366)
            sp = (doy >= 60) & (doy < 152); c = x.s.cumsum() / x.s.sum()
            m.append(dict(spring_peak_sugar=x.s[sp].max(), spring_peak_pollen=x.p[sp].max(),
                          day50=int(np.searchsorted(c.values, 0.5)) + 1,
                          aprjun_share=x.s[(doy >= 91) & (doy < 182)].sum() / x.s.sum(),
                          annual_sugar_g=x.s.sum() / 1000))
        r = pd.DataFrame(m).mean(); r['variant'] = lab; rows.append(r)
    R = pd.DataFrame(rows).set_index('variant').round(3)
    R.to_csv(out); print(R.to_string()); print('wrote', out)


if __name__ == '__main__':
    main()
