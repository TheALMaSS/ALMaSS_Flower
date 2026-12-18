"""
Step 05: corrections of the production table (step 02).

  1. pollen = 0 for wind-pollinated taxa (families Poaceae, Cyperaceae, Juncaceae, Typhaceae; genera Plantago,
     Betula, Quercus, Fagus, Fraxinus, Pinus, Picea, Abies, Larix, Populus, Ulmus, Carpinus, Urtica, Rumex,
     Artemisia, Chenopodium, Atriplex, Juglans): not bee forage. Salix, Alnus and Corylus keep their pollen
     (early-spring forage). The family comes from the FRC species lookup by genus; a genus missing from the lookup
     is not caught here (two grasses, see step 14).
  2. missing pollen (-1) filled from the UK pollen dataset (Baude et al. 2025, doi:10.5285/0b454d53-dfe7-48fd-9e18-
     b683d004b159): volume per flower x 1.31 mg/ul (median FRC mass / UK volume over 80 non-Asteraceae species);
     only for non-Asteraceae species (FRC Asteraceae units are capitula).
  3. Taraxacum officinale pollen 3.67 mg per capitulum: 2.8 ul per capitulum (Hicks et al. 2016) x 1.31; the UK
     dataset gives 0.0167 ul per floret, i.e. 2.5-3.3 ul for 150-200 florets.
  4. Salix repens (no FRC values) gets the Salix caprea values.

Inputs (config keys): frc_dir, uk_pollen; work_dir/habitats/production_frc.csv (step 02)
Outputs (work_dir/habitats): production_corrected.csv, production_corrections.csv (one row per changed value)

Usage
    python build/habitats/05_production_corrections.py
"""
import numpy as np
import pandas as pd

from almass_flower import config

MG_PER_UL = 1.31
WIND_FAMILIES = {'Poaceae', 'Cyperaceae', 'Juncaceae', 'Typhaceae'}
WIND_GENERA = {'Plantago', 'Betula', 'Quercus', 'Fagus', 'Fraxinus', 'Pinus', 'Picea', 'Abies', 'Larix', 'Populus',
               'Ulmus', 'Carpinus', 'Urtica', 'Rumex', 'Artemisia', 'Chenopodium', 'Atriplex', 'Juglans'}
KEEP_WIND = {'Salix', 'Alnus', 'Corylus'}


def binom(s):
    return ' '.join(str(s).replace('_', ' ').split()[:2])


def main():
    w = config.require('work_dir') / 'habitats'
    log = []
    prod = pd.read_csv(w / 'production_frc.csv')
    prod['key'] = prod.name.map(binom)
    prod['genus'] = prod.key.str.split().str[0]
    look = pd.read_csv(config.require('frc_dir') / 'species_lookup.csv', encoding='unicode_escape')
    fam = look.drop_duplicates('genus').set_index('genus').family
    prod['family'] = prod.genus.map(fam)
    v = prod.copy()
    wind = v.family.isin(WIND_FAMILIES) | v.genus.isin(WIND_GENERA)
    wind &= ~v.genus.isin(KEEP_WIND)
    for _, r in v[wind & (v.pollen_mg > 0)].iterrows():
        log.append(('production', r['name'], 'pollen_mg', r.pollen_mg, 0.0, 'wind-pollinated: not bee forage'))
    v.loc[wind, 'pollen_mg'] = np.where(v.loc[wind, 'pollen_mg'] > 0, 0.0, v.loc[wind, 'pollen_mg'])
    uk = pd.read_csv(config.require('uk_pollen'))
    uk['key'] = uk.taxon_name.str.replace(' agg.', '', regex=False).str.replace(' spp.', '', regex=False).map(binom)
    uk = uk.set_index('key')
    for i, r in v[(v.pollen_mg < 0) & ~wind].iterrows():
        if r.key in uk.index and uk.loc[r.key, 'family'] != 'Asteraceae':
            new = float(uk.loc[r.key, 'totalpollenvolume_perflower']) * 1e-9 * MG_PER_UL
            log.append(('production', r['name'], 'pollen_mg', r.pollen_mg, round(new, 5),
                        'filled: UK pollen volume per flower x 1.31 mg/ul (Baude et al. 2025)'))
            v.at[i, 'pollen_mg'] = new
    i = v.index[v.key == 'Taraxacum officinale'][0]
    log.append(('production', v.at[i, 'name'], 'pollen_mg', v.at[i, 'pollen_mg'], round(2.8 * MG_PER_UL, 3),
                '2.8 ul per capitulum (Hicks et al. 2016) x 1.31; UK dataset 0.0167 ul/floret agrees'))
    v.at[i, 'pollen_mg'] = 2.8 * MG_PER_UL
    cap = v[v.key == 'Salix caprea'].iloc[0]
    i = v.index[v.key == 'Salix repens'][0]
    for c in ('nectar_mg', 'sugar_mg', 'pollen_mg'):
        log.append(('production', v.at[i, 'name'], c, v.at[i, c], cap[c], 'no FRC value: Salix caprea values'))
        v.at[i, c] = cap[c]
    v.drop(columns=['key', 'genus', 'family']).to_csv(w / 'production_corrected.csv', index=False)
    pd.DataFrame(log, columns=['table', 'species', 'field', 'old', 'new', 'reason']).to_csv(
        w / 'production_corrections.csv', index=False)
    print('production changes:', len(log))


if __name__ == '__main__':
    main()
