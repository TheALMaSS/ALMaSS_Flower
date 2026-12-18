"""
Step 11: reference flowering windows of the modelled species on one Danish weather file.

The flowering window (start, end) in every weather year, from the species' phenology models, without the per-species
window rules (data/phenology/window_rules.csv is itself built from these windows), for the species of the composition
built so far (step 07) and three woody species of the Danish hedge and NOVANA data, Prunus padus (223), Sambucus nigra
(272) and Prunus serotina (500): the set from which the phenology carriers of the garden and park taxa in
data/habitats were chosen (step 12 picks carriers among the species with a window). Weather: landscape DK_ID111 (central Jutland), 2016-2025. Used by step 12 (flowering
months of the garden and park taxa and the choice of their phenology carrier) and by build/window_rules (comparison
with iNaturalist).

Inputs: work_dir/habitats/stacks_monocarpic.csv (step 07), production_rewritten.csv (step 06);
    weather <era5_pre_dir>/DK_ID111_era5.pre (or --era5); the phenology models of the repository
Output (work_dir/habitats): reference_windows.csv (one row per species and year: species_id, year, start_method,
    end_method, cap_end_doy, phenology_model_of, start, duration_model, end, status)

Usage
    python build/habitats/11_reference_windows.py [--era5 FILE]
"""
import argparse

from almass_flower import config
from almass_flower import generator as g

LANDSCAPE = 'DK_ID111'
EXTRA = {223, 272, 500}      # Prunus padus, Sambucus nigra, Prunus serotina


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--era5', help=f'weather file (default: <era5_pre_dir>/{LANDSCAPE}_era5.pre)')
    a = ap.parse_args()
    W = config.require('work_dir') / 'habitats'
    pre = a.era5 or config.require('era5_pre_dir') / f'{LANDSCAPE}_era5.pre'
    phen = g.load_phenology()
    wx = phen.Wx(str(pre))
    stacks = g.read_habitat_stacks(W / 'stacks_monocarpic.csv')
    production = g.read_production(W / 'production_rewritten.csv')
    needed = {sid for comp in stacks.values() for sid, _ in comp} | EXTRA
    proxies = {sid: r['phenology_model_of'] for sid, r in production.items() if 'phenology_model_of' in r}
    _, diag = g.flowering_windows(config.MODELS, needed & set(production), wx, proxies, {})
    diag.to_csv(W / 'reference_windows.csv', index=False)
    print(f'{pre}: {len(wx.years)} years {wx.years[0]}-{wx.years[-1]}; species {diag.species_id.nunique()}; '
          + str(diag.status.value_counts().to_dict()))


if __name__ == '__main__':
    main()
