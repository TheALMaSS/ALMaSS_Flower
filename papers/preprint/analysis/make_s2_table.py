#!/usr/bin/env python3
"""Paper scenario S2: habitat flower table with ONE degree-day rule for every species' flowering.

Same inputs and code as the habitat table generator (almass_flower.generator: compositions, production, pollen
quality, beta flowering curve, stacking); only the flowering windows differ. For each species, the per-species
phenology models (with the Danish window corrections) give a start and end day in each of the ten weather years (as in
the reference table). Those are converted to degree-days above BASE degC accumulated from 1 January, averaged over the
years, and placed back each year with the same single rule: flowering starts on the day the year's degree-days reach
the species' mean start value and ends when they reach its mean end value. Species keep their own mean timing; the
response to weather is the same simple rule for all. The table has the eight columns of a habitat table without
flower numbers (the paper's S2 runs do not use them).

Inputs default to the repository files (data/, phenology/models/), as for the generator.
Usage: make_s2_table.py --era5 DK_ID300_era5.pre --out flower_resource_S2_DK_ID300.csv [--windows-out FILE]
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

try:
    from almass_flower import generator as g
except ImportError:                                   # run from a checkout without installing the package
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    from almass_flower import generator as g

BASE = 5.0

ap = argparse.ArgumentParser()
ap.add_argument('--era5', required=True)
ap.add_argument('--stacks', default=str(g.DEFAULT_STACKS))
ap.add_argument('--production', default=str(g.DEFAULT_PRODUCTION))
ap.add_argument('--models', default=str(g.DEFAULT_MODELS))
ap.add_argument('--window-rules', default=str(g.DEFAULT_WINDOW_RULES))
ap.add_argument('--shape', nargs=2, type=float, default=g.SHAPE)
ap.add_argument('--out', required=True)
ap.add_argument('--windows-out')
ap.add_argument('--base', type=float, default=BASE)
a = ap.parse_args()

phen_models = g.load_phenology()
wx = phen_models.Wx(a.era5)
ny = len(wx.years)
ndays = ny * g.DAYS_PER_YEAR
stacks = g.read_habitat_stacks(a.stacks)
production = g.read_production(a.production)
want = set(stacks.keys())
needed = {sid for c in want for sid, _ in stacks.get(c, [])}
proxies = {sid: r['phenology_model_of'] for sid, r in production.items() if 'phenology_model_of' in r}
windows, diag = g.flowering_windows(a.models, needed & set(production), wx, proxies, g.read_window_rules(a.window_rules))

# cumulative degree-days per weather year (index 0 = day 1)
cum = [np.cumsum(np.clip(wx.year(y).tmean.to_numpy()[:g.DAYS_PER_YEAR] - a.base, 0.0, None)) for y in wx.years]

rows = []
new = {}
for sid, w in windows.items():
    if not w:
        new[sid] = []
        continue
    ds = np.mean([cum[yi][s - 1] for yi, s, e in w])
    de = np.mean([cum[yi][min(e, g.DAYS_PER_YEAR) - 1] for yi, s, e in w])
    out = []
    for yi in range(ny):
        c = cum[yi]
        if c[-1] < ds:
            continue
        s = int(np.searchsorted(c, ds)) + 1
        e = int(np.searchsorted(c, de)) + 1 if c[-1] >= de else g.DAYS_PER_YEAR
        e = max(e, s + 1)
        e = min(e, g.DAYS_PER_YEAR)
        if s < e:
            out.append((yi, s, e))
        rows.append(dict(species_id=sid, year=wx.years[yi], start=s, end=e, dd_start=ds, dd_end=de))
    new[sid] = out
if a.windows_out:
    import pandas as pd
    pd.DataFrame(rows).to_csv(a.windows_out, index=False)

shape = tuple(a.shape)
sdm = {sid: g.species_daily(production[sid], w, ndays, shape) for sid, w in new.items()}
with open(a.out, 'w', newline='') as f:
    w = csv.writer(f)
    f.write(f'# S2 single degree-day rule (base {a.base} C from 1 Jan; species mean start/end degree-days from the '
            f'per-species models) weather={a.era5} datemodulus={ndays} flowering=beta{shape} '
            f'stacks={a.stacks} production={a.production} models={a.models}\n')
    w.writerow(['curve', 'day', 'nectar_qty', 'nectar_qual', 'pollen_qty',
                'pollen_qual_honeybee', 'pollen_qual_osmia', 'pollen_qual_bumblebee'])
    for curve in sorted(want):
        comp = stacks.get(curve)
        if not comp:
            continue
        nec, nqual, pol, polq, _ = g.stack_habitat(comp, sdm, ndays)
        for day in range(ndays):
            w.writerow([curve, day, f'{nec[day]:.8g}', f'{nqual[day]:.8g}', f'{pol[day]:.8g}',
                        f"{polq['honeybee'][day]:.8g}", f"{polq['osmia'][day]:.8g}",
                        f"{polq['bumblebee'][day]:.8g}"])
sys.stderr.write(f'wrote {a.out}\n')
