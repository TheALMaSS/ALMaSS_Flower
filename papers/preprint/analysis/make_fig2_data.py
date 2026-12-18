#!/usr/bin/env python3
"""Data for paper Fig. 2 (from species to field), DK_ID300, weather year 2021.

species_curve.csv: daily sugar per m2 of white and red clover in the clover-grass ley (curve 42), computed as the
    generator does (almass_flower.generator: flowering_windows + species_daily, density from the habitat stacks), and
    the daily sugar and pollen of curves 42 (ley) and 75 (Danish fallow, rotational set-aside) from the landscape table.
fields.csv / events.csv / fields_chosen.csv: one cut set-aside field and one grazed conventional ley from a run
    without animals with flower output (PollenNectarResourcesTOV.txt, FarmEvents.txt; run FLW/S1_s1), in the
    simulation year that uses the 2021 weather.
Stacks, production, window rules and phenology models default to the repository files.
Usage: make_fig2_data.py RUN_DIR TABLE ERA5 OUT_DIR [--stacks F] [--production F] [--models DIR] [--window-rules F]
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

try:
    from almass_flower import generator as g
except ImportError:                                   # run from a checkout without installing the package
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    from almass_flower import generator as g

ap = argparse.ArgumentParser()
ap.add_argument('run')
ap.add_argument('table')
ap.add_argument('era5')
ap.add_argument('out')
ap.add_argument('--stacks', default=str(g.DEFAULT_STACKS))
ap.add_argument('--production', default=str(g.DEFAULT_PRODUCTION))
ap.add_argument('--models', default=str(g.DEFAULT_MODELS))
ap.add_argument('--window-rules', default=str(g.DEFAULT_WINDOW_RULES))
a = ap.parse_args()
run, table, era5, out = a.run, a.table, a.era5, a.out
os.makedirs(out, exist_ok=True)
phen_models = g.load_phenology()

WEATHER_YEAR = 2021
SPECIES = {311: 'Trifolium_repens', 310: 'Trifolium_pratense'}
wx = phen_models.Wx(era5)
yi = list(wx.years).index(WEATHER_YEAR)
ndays = len(wx.years) * g.DAYS_PER_YEAR
day0 = yi * g.DAYS_PER_YEAR
stacks = g.read_habitat_stacks(a.stacks)
prod = g.read_production(a.production)
dens = dict(stacks[42])
windows, _ = g.flowering_windows(a.models, set(SPECIES), wx,
                                 {s: r['phenology_model_of'] for s, r in prod.items() if 'phenology_model_of' in r},
                                 g.read_window_rules(a.window_rules))
sc = pd.DataFrame({'doy': np.arange(1, g.DAYS_PER_YEAR + 1)})
for sid, name in SPECIES.items():
    sd = g.species_daily(prod[sid], windows.get(sid, []), ndays, g.SHAPE)
    sc[f'{name}_sugar_m2'] = dens[sid] * sd['sug'][day0:day0 + g.DAYS_PER_YEAR]
t = pd.read_csv(table, comment='#')
for c in (42, 75):
    x = t[(t.curve == c) & (t.day >= day0) & (t.day < day0 + g.DAYS_PER_YEAR)].sort_values('day')
    sc[f'curve{c}_sugar'] = x.nectar_qual.values
    sc[f'curve{c}_pollen'] = x.pollen_qty.values
sc.to_csv(os.path.join(out, 'species_curve.csv'), index=False)

# fields: the simulation years run through the ten weather years from 2016, so 2021 = years 5, 15, 25 (0-based)
ev = pd.read_csv(os.path.join(run, 'FarmEvents.txt'), sep='\t')
ev.columns = [c.strip() for c in ev.columns]
year = 15
e = ev[ev.Year == year]
cut = e[(e.TOV.str.contains('Set Aside', case=False)) & (e.FarmToDo.str.contains('cut'))]
# conventional ley only: panels a-b show its curve (42); organic leys use curve 99
graze = e[(e.TOV.str.contains('Clover Grass', case=False)) & ~(e.TOV.str.contains('Organic', case=False))
          & (e.FarmToDo == 'cattle_out')]
tov = pd.read_csv(os.path.join(run, 'PollenNectarResourcesTOV.txt'), skipinitialspace=True)
tov.columns = [c.strip() for c in tov.columns]
tov = tov[tov.Year == year]                           # same year numbering as FarmEvents.txt


def pick(cands, kind):
    """The field of this kind with the largest summed sugar in the year among those with the event."""
    ids = cands['Parcel No'].unique()
    s = tov[tov.PolyID.isin(ids)].groupby('PolyID').Sugar.sum()
    if s.empty:
        raise SystemExit(f'no {kind} field with flowers in year {year}')
    return int(s.idxmax())


pc, pg = pick(cut, 'cut set-aside'), pick(graze, 'grazed ley')
f = tov[tov.PolyID.isin([pc, pg])].rename(columns={'DayInYear': 'Day', 'PollenQuantity': 'Pollen'})
f[['PolyID', 'Day', 'Crop', 'Sugar', 'Pollen']].to_csv(os.path.join(out, 'fields.csv'), index=False)
ev[(ev.Year == year) & ev['Parcel No'].isin([pc, pg])].to_csv(os.path.join(out, 'events.csv'), index=False)
pd.DataFrame({'role': ['cut', 'grazed'], 'PolyID': [pc, pg]}).to_csv(os.path.join(out, 'fields_chosen.csv'),
                                                                   index=False)
print('cut set-aside field', pc, 'grazed ley', pg, 'year', year)
