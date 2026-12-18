#!/usr/bin/env python3
"""
Step 15: composition report of the habitat curves, one row per curve and species (paper Table 3 and Supplement S2;
species set of the phenology model fit).

Rows: the curves built in step 13 with their species rows of the composition file (step 13); every other curve with
its species rows as they stand after step 07, including rows with density -1 (species listed in the ALMaSS file
without a floral-unit density; the composition file leaves them out). Curves in increasing order.
Columns: stack (curve), source (where the curve comes from), name, species_id, density (floral units per m2; -1 =
none), pollen_mg, nectar_mg, sugar_mg (per floral unit, production table of step 13), and for curves not built in
step 13 the values of the step 01 report for the same curve and species: cover (%), frc_density (FRC floral units per
m2 at 100 % cover), old_id (species id in the ALMaSS file), timberlake_sugar_mg_m2 (permanent pasture).
The densities of the curves not built in step 13 pass once through a CSV text written and read by pandas with its
default float parser, which changes the last digit of some values (e.g. 5.4239999999999995 -> 5.424).

Inputs (work_dir/habitats): stacks_frc_base_report.csv (step 01), stacks_monocarpic.csv (step 07),
    production_habitats.csv (step 13); <output_dir>/habitats/habitat_stacks_DK.csv (step 13)
Output (work_dir/habitats): composition_report.csv

Usage
    python build/habitats/15_composition_report.py
"""
import io

import pandas as pd

from almass_flower import config

# curves built in step 13 and their source description
BUILT = {
    3: 'DK_FOREST_DECIDUOUS; FRC Continental G1, Danish NFI tree shares, ivy x0.25',
    4: 'DK_FOREST_CONIFER; FRC Continental G3, no ivy',
    5: 'DK_FOREST_MIXED; FRC Continental G4, Danish NFI tree shares, ivy x0.25',
    24: 'DK_PERM_SETASIDE; FRC Polish fallow 11-15 yr, goldenrod x0.20 (DK/PL records)',
    29: 'DK_RIVERSIDE_6430; NOVANA 6430 bank strips (DCE SR260) x NOVANA cover',
    32: 'DK_HEDGE; 50 % Danish EFSA hedge shrubs + 50 % verge',
    34: 'DK_GARDEN_TEW; Baldock et al. 2019 counts x Tew et al. 2021 sugar',
    35: 'DK_URBANPARK_TEW; Baldock et al. 2019 counts x Tew et al. 2021 sugar',
    42: 'DK_LEY_CONVENTIONAL; Cong 2020 heads x Fontaine 2022 clover share x Tew 2021',
    77: 'NOVANA heath plots (own habitat type)',
    78: 'NOVANA bog/fen plots (own habitat type)',
    79: 'NOVANA dry grassland plots (own habitat type)',
    80: 'NOVANA wet meadow plots (own habitat type)',
    81: 'NOVANA salt meadow plots (own habitat type)',
    82: 'NOVANA_MIX; NOVANA mix of 77-81 and 73',
    94: 'DK_FARM_YOUNG_FOREST; 4 % woodland-edge shrubs + 0.5 x fallow 75',
    95: 'DK_COPSE; 80 % Danish EFSA woodland-edge shrubs + 20 % verge',
    96: 'DK_WOODLAND_MARGIN; 50 % woodland-edge shrubs + 50 % verge',
    97: 'DK_SCRUB; 70 % woodland-edge shrubs + 30 % verge',
    98: 'DK_INDIVIDUAL_TREE; deciduous tree layer, Danish NFI shares',
    99: 'DK_LEY_ORGANIC; Cong 2020 heads x Fontaine 2022 clover share x Tew 2021',
}
for _k in range(10):
    BUILT[84 + _k] = f'URBAN park x green share {0.05 + 0.1 * _k:.2f}'
# curves built in steps 03-06
SOURCE = {
    23: 'DK_WASTELAND: Danish wasteland mix, 1.5 g sugar m-2 yr-1 + Lamium album at 10 % of sugar',
    75: 'DK_FALLOW: measured Polish-fallow densities of six species, 0.80 g sugar m-2 yr-1',
    76: 'DK_BACKGROUND_GRASS: Hicks et al. 2016 amenity grass, Timberlake et al. 2019 pasture',
    83: 'DK_AMENITY_GRASS: curve 76 species at 0.07 g sugar m-2 yr-1 (Hicks et al. 2016)',
}
MONOCARPIC = ({17, 20, 27}, {'Cirsium_palustre', 'Daucus_carota', 'Pastinaca_sativa'},
              '; monocarpic biennials x 1/3 flowering')     # step 07


def read_rows(path):
    """{curve: [(name, species_id, density), ...]} in file order"""
    lines = [l.rstrip('\n').split('\t') for l in open(path) if l.strip()]
    out, i = {}, 1
    while i < len(lines):
        c, n = int(lines[i][0]), int(lines[i][1])
        out[c] = [(x[0], int(x[1]), float(x[2])) for x in lines[i + 1:i + 1 + n]]
        i += 1 + n
    return out


def main():
    W = config.require('work_dir') / 'habitats'
    final = read_rows(config.require('output_dir') / 'habitats' / 'habitat_stacks_DK.csv')
    before = read_rows(W / 'stacks_monocarpic.csv')
    rep1 = pd.read_csv(W / 'stacks_frc_base_report.csv')
    src1 = rep1.groupby('stack').source.agg(lambda x: x.mode().iloc[0])
    key1 = rep1.set_index(['stack', 'species_id']).sort_index()
    prod = pd.read_csv(W / 'production_habitats.csv', float_precision='round_trip').set_index('species_id')

    def pandas_text(values):
        """values written as text and read back with pandas' default float parser"""
        return pd.read_csv(io.StringIO('d\n' + '\n'.join(repr(v) for v in values))).d.tolist() if values else []

    rows = []
    for c in sorted(final):
        built = c in BUILT
        sp = final[c] if built else before[c]
        if not built:
            sp = [(n, s, d) for (n, s, _), d in zip(sp, pandas_text([d for _, _, d in sp]))]
        for name, sid, dens in sp:
            r = dict(stack=c, source='', name=name, species_id=sid, density=dens,
                     pollen_mg=prod.pollen_mg.get(sid, -1), nectar_mg=prod.nectar_mg.get(sid, -1),
                     sugar_mg=prod.sugar_mg.get(sid, -1), cover=None, frc_density=None, old_id=None,
                     timberlake_sugar_mg_m2=None)
            if not built and (c, sid) in key1.index:
                k = key1.loc[(c, sid)]
                k = k.iloc[0] if isinstance(k, pd.DataFrame) else k
                r.update(cover=k.cover, frc_density=k.frc_density, old_id=k.old_id,
                         timberlake_sugar_mg_m2=k.timberlake_sugar_mg_m2)
            rows.append(r)
    d = pd.DataFrame(rows)
    for c in d['stack'].unique():
        m = d['stack'] == c
        if c in BUILT:
            s = BUILT[c]
        elif c in SOURCE:
            s = SOURCE[c]
        else:
            s = src1.get(c, '')
            if c in MONOCARPIC[0] and d.loc[m, 'name'].isin(MONOCARPIC[1]).any():
                s += MONOCARPIC[2]
        d.loc[m, 'source'] = s
    missing = sorted(c for c in d['stack'].unique() if not d.loc[d['stack'] == c, 'source'].iloc[0])
    if missing:
        raise SystemExit(f'curves without a source: {missing}')
    out = W / 'composition_report.csv'
    d.to_csv(out, index=False)
    print(f"{len(d)} rows, {d['stack'].nunique()} curves -> {out}")


if __name__ == '__main__':
    main()
