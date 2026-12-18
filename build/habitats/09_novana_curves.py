"""
Step 09: NOVANA habitat curves 77-81 and the mean cover where present of every species.

Plots: NOVANA pin-point plots (16 pins in 0.5 x 0.5 m) from 2014 on with coordinate uncertainty <= 50 m (step 08).
Each plot is grouped by its own recorded habitat type (Naturdata export of the NOVANA sample plots,
Habitatnaturtype_kode; AktID = GBIF eventId):
  salt meadow (81)    1310, 1330, 1340
  heath (77)          2140, 2310, 2320, 4000, 4010, 4030, 5130
  bog/fen (78)        2190, 7100, 7110, 7120, 7140, 7150, 7200, 7210, 7220, 7230
  meadow (80)         6400, 6410, 6430
  dry grassland (79)  2330, 6120, 6200, 6210, 6230, 8220
Dunes (2110-2170, 2250) and other types are not used.
Cover of a species in a plot = hits / 16 (maximum over its records); mean cover over the plots of a type (absent = 0).
Floral units per m2 = mean cover x FRC floral-unit density at 100 % cover (Salix repens, S. cinerea, S. aurita and
S. pentandra are entered as S. caprea; monocarpic biennials x 1/3). Step 13 turns these into curves 77-81 and the
extensive-pasture mix 82.

Cover where present (all plots): per species, the mean cover over the plots where it occurs and the number of those
plots; used for the riverside curve (step 10).

Inputs (config keys): frc_dir, naturdata_plots (Naturdata export of the NOVANA sample plots, CSV or xlsx);
    work_dir/habitats/novana_plants.csv.gz (step 08)
Outputs (work_dir/habitats): novana_curves.csv (curve, species, cover, fnum, sugar_g, pollen_g),
    novana_cover_present.csv (name, plots_present, cover_present), novana_plots.csv (plot -> own habitat type)

Usage
    python build/habitats/09_novana_curves.py
"""
import pandas as pd

from almass_flower import config

OWN = {}
for c in ('1310', '1330', '1340'): OWN[c] = 'salt meadow'
for c in ('4000', '4010', '4030', '2140', '2310', '2320', '5130'): OWN[c] = 'heath'
for c in ('7100', '7110', '7120', '7140', '7150', '7200', '7210', '7220', '7230', '2190'): OWN[c] = 'bog/fen'
for c in ('6400', '6410', '6430'): OWN[c] = 'meadow'
for c in ('6200', '6210', '6230', '6120', '2330', '8220'): OWN[c] = 'dry grassland'
CURVE = {'heath': 77, 'bog/fen': 78, 'dry grassland': 79, 'meadow': 80, 'salt meadow': 81}
MONO = {'Cirsium palustre', 'Daucus carota', 'Pastinaca sativa'}
SALIX = {'Salix repens', 'Salix cinerea', 'Salix aurita', 'Salix pentandra', 'Salix caprea'}


def read_naturdata(path):
    if str(path).lower().endswith('.xlsx'):
        return pd.read_excel(path, dtype={'Habitatnaturtype_kode': str})
    return pd.read_csv(path, dtype={'Habitatnaturtype_kode': str})


def main():
    W = config.require('work_dir') / 'habitats'
    frc = config.require('frc_dir')
    nd = read_naturdata(config.require('naturdata_plots'))
    nd = nd.rename(columns={'AktID': 'eventId'}); nd['eventId'] = nd.eventId.astype(str)
    nd['own'] = nd.Habitatnaturtype_kode.astype(str).map(OWN).fillna('other: ' + nd.Habitatnaturtype_navn.astype(str))
    d0 = pd.read_csv(W / 'novana_plants.csv.gz', dtype={'eventId': str}, low_memory=False)
    d = d0[d0.pins.notna()].copy(); d['year'] = d.date.str[:4].astype(int); d = d[(d.year >= 2014) & (d.unc_m <= 50)]
    d['name'] = d.name.str.split().str[:2].str.join(' '); d['cover'] = d.pins / 16
    plots = pd.DataFrame({'eventId': d.eventId.unique()})
    plots = plots.merge(nd[['eventId', 'own', 'Habitatnaturtype_kode', 'Habitatnaturtype_navn']], on='eventId',
                        how='left')
    print('pin-point plots', len(plots), '| with Naturdata habitat', plots.own.notna().sum())
    plots.to_csv(W / 'novana_plots.csv', index=False)

    # ---- cover where present, all plots
    c = d0[d0.pins.notna() & d0.eventId.isin(plots.eventId)].copy()
    c['name'] = c.name.str.split().str[:2].str.join(' '); c['cover'] = c.pins / 16
    c = c.groupby(['name', 'eventId']).cover.max().reset_index()
    r = c.groupby('name').agg(plots_present=('eventId', 'nunique'), cover_present=('cover', 'mean'))
    r.to_csv(W / 'novana_cover_present.csv', float_format='%.5g')

    # ---- curves: cover -> FRC
    den = pd.read_csv(frc / 'floral_unit_density.csv', sep=';'); den = den[den.Density > 0].groupby('Plant').Density.max()
    prod = pd.read_csv(frc / 'production_per_floral_unit.csv', sep=';').drop_duplicates('Plant').set_index('Plant')

    def curve(sel):
        n = sel.eventId.nunique()
        cov = d[d.eventId.isin(sel.eventId)].groupby(['name', 'eventId']).cover.max().groupby('name').sum() / n
        cov = cov.rename(lambda s: 'Salix caprea' if s in SALIX else s).groupby(level=0).sum()
        rows = []
        for sp, cv in cov.items():
            if sp in den.index and sp in prod.index:
                f = cv * den[sp] * (1 / 3 if sp in MONO else 1)
                rows.append((sp, cv, f, f * max(prod.Sugar_ug[sp], 0) / 1e6, f * max(prod.Pollen_ug[sp], 0) / 1e6))
        r = pd.DataFrame(rows, columns=['species', 'cover', 'fnum', 'sugar_g', 'pollen_g']).sort_values(
            'sugar_g', ascending=False)
        return n, r

    out = []
    for h, cid in CURVE.items():
        n, r = curve(plots[plots.own == h])
        top = '; '.join(f'{a} {100 * b / r.sugar_g.sum():.0f}%' for a, b in zip(r.species[:4], r.sugar_g[:4]))
        print(f'curve {cid} {h:14s} plots {n:6d}  sugar {r.sugar_g.sum():.2f} g  pollen {r.pollen_g.sum():.2f} g | {top}')
        r.insert(0, 'curve', cid); out.append(r)
    pd.concat(out).to_csv(W / 'novana_curves.csv', index=False, float_format='%.5g')


if __name__ == '__main__':
    main()
