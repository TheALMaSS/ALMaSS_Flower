#!/usr/bin/env python3
"""
Step 03: per-species corrections of the modelled flowering windows (data/phenology/window_rules.csv), read by
almass_flower.generator (--window-rules).

Calibration against Danish iNaturalist flowering dates (step 02; 73 species with >= 30 observations): model start -
iNat p05 has median -4 d, model end - iNat p95 median -3 d, so iNat p05-p95 is taken as an unbiased Danish window.
  * Duration: where |median model end - iNat p95| > 30 d, duration = iNat p95 - p05 (the start stays modelled).
    Lamium album (no reference window) gets its iNat p05-p95 (109-263).
  * Start: model starts more than 30 d off iNat p05 that come from the fallback start model: Bellis perennis starts at
    DOY 88, Borago officinalis at DOY 137 (iNat p05).
  * Citizen-science checks where iNat is too sparse: Rubus fruticosus end + 19 d; Hedera helix duration 70 d.
  * Ribes sanguineum (on the R. nigrum model): start - 16 d, 25 d (citizen records; Masierowska 2020); R. uva-crispa:
    start - 6 d, 14 d.
  * Minimum windows in years whose window starts before DOY 152 (widened around the window centre, season totals
    unchanged): Alnus 17 d (Dabrowska 2012), Sorbus aucuparia 14 d (iNat, citizen records), all other woody species
    of the composition 14 d.

Inputs: work_dir/window_rules: model_vs_inat.csv (step 02), inat_dk_flowering.csv (step 01);
    <output_dir>/habitats/habitat_stacks_DK.csv and <output_dir>/production/species_production.csv (build/habitats)
    or --stacks / --production
Output: <output_dir>/phenology/window_rules.csv (= data/phenology/window_rules.csv)

Usage
    python build/window_rules/03_window_rules.py [--stacks CSV] [--production CSV]
"""
import argparse

import pandas as pd

from almass_flower import config

WOODY = {'Acer', 'Aesculus', 'Alnus', 'Amelanchier', 'Berberis', 'Betula', 'Buddleja', 'Calluna', 'Carpinus',
         'Castanea', 'Cornus', 'Corylus', 'Cotoneaster', 'Crataegus', 'Cytisus', 'Empetrum', 'Erica', 'Euonymus',
         'Fagus', 'Frangula', 'Fraxinus', 'Hedera', 'Ilex', 'Juniperus', 'Ligustrum', 'Lonicera', 'Malus', 'Myrica',
         'Philadelphus', 'Populus', 'Prunus', 'Pyrus', 'Quercus', 'Rhamnus', 'Rhododendron', 'Ribes', 'Robinia',
         'Rosa', 'Rubus', 'Salix', 'Sambucus', 'Sorbus', 'Spiraea', 'Symphoricarpos', 'Syringa', 'Tilia', 'Ulex',
         'Ulmus', 'Vaccinium', 'Viburnum', 'Weigela', 'Ribes', 'Pyracantha', 'Mahonia', 'Skimmia'}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--stacks', help='habitat composition (default: <output_dir>/habitats/habitat_stacks_DK.csv)')
    ap.add_argument('--production', help='production table (default: <output_dir>/production/species_production.csv)')
    a = ap.parse_args()
    W = config.require('work_dir') / 'window_rules'
    O = config.require('output_dir')
    stacks = a.stacks or O / 'habitats' / 'habitat_stacks_DK.csv'
    prod = a.production or O / 'production' / 'species_production.csv'
    out = O / 'phenology' / 'window_rules.csv'
    out.parent.mkdir(parents=True, exist_ok=True)

    R = {}

    def add(sid, note, **kw):
        r = R.setdefault(int(sid), dict(species_id=int(sid), start_fixed=None, start_offset=None, duration=None,
                                         end_shift=None, min_days=None, min_days_spring_only=None, note=''))
        r.update({k: v for k, v in kw.items()}); r['note'] = (r['note'] + '; ' if r['note'] else '') + note

    p = pd.read_csv(W / 'model_vs_inat.csv'); i = pd.read_csv(W / 'inat_dk_flowering.csv').set_index('species_id')
    for r in p.itertuples():
        p05 = i.loc[r.sid, 'p05']
        if abs(r.end - r.p95) > 30:
            add(r.sid, f'iNat duration p95-p05 = {r.p95 - p05:.0f} d ({r.name})', duration=r.p95 - p05)
    add(142, 'Lamium album iNat p05 109, p95 263', duration=263 - 109)
    add(29, 'Bellis start = iNat p05', start_fixed=88)
    add(34, 'Borago start = iNat p05', start_fixed=137)
    add(515, 'Rubus fruticosus end +19 d (citizen best shift)', end_shift=19)
    add(120, 'Hedera duration 70 d (iNat p05-p95)', duration=70)
    add(247, 'R. sanguineum start -16 d, 25 d (citizen; Masierowska 2020)', start_offset=-16, duration=25)
    add(249, 'R. uva-crispa start -6 d, 14 d (citizen)', start_offset=-6, duration=14)
    add(11, 'Alnus minimum 17 d (Dabrowska 2012)', min_days=17, min_days_spring_only=1)
    add(292, 'Sorbus minimum 14 d (iNat, citizen)', min_days=14, min_days_spring_only=1)
    ids = set()
    for l in open(stacks).read().splitlines()[1:]:
        x = l.split('\t')
        if len(x) > 3: ids.add(int(x[1]))
    pr = pd.read_csv(prod).set_index('species_id')
    for sid in sorted(ids):
        g = str(pr.loc[sid, 'name']).split('_')[0]
        if g in WOODY and sid not in R:
            add(sid, f'woody, minimum 14 d in spring ({pr.loc[sid, "name"]})', min_days=14, min_days_spring_only=1)
        elif g in WOODY and R[sid]['min_days'] is None and R[sid]['duration'] is None:
            R[sid].update(min_days=14, min_days_spring_only=1)
    d = pd.DataFrame(R.values())
    d.to_csv(out, index=False)
    print(len(d), 'rules;', d.duration.notna().sum(), 'durations,', d.min_days.notna().sum(), 'minimum windows')
    print('wrote', out)


if __name__ == '__main__':
    main()
