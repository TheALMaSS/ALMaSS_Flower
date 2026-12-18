#!/usr/bin/env python3
"""
Step 10: riverside plants (curve 29) from the NOVANA control monitoring of habitat 6430 'Braemmer med hoeje urter
langs vandloeb' (1-5 m unmown bank strips at ~800 Water Framework Directive stream stations, found at 577, 2012-16).

Species list and abundance: DCE Scientific Report 260, Fig. 5.12 (species recorded >= 40 times; 'abundans' = share of
all species records), read from the bars of the figure into a small table (config key sr260_fig512; columns species,
group, abundance; see build/SOURCES.md).
Station frequency f = abundans x S (mean species per station; SR260: most 14-30, range 5-43; S = 21; the curve is
written for S = 21, the totals for S = 14 and 30 are printed as a check).
Cover = f x mean cover where present in the NOVANA pin-point plots (all types; step 09; the median over the listed
species where a species occurs in fewer than 5 plots). The listed species are scaled to a summed cover of 2.21, the
mean summed pin-point cover of NOVANA wet-meadow plots (6410, n = 672).
Floral units per m2 = cover x FRC density at 100 % cover; grasses are left out; proxies Salix cinerea -> S. caprea,
Achillea ptarmica -> A. millefolium, Stachys sylvatica -> S. palustris, Myosotis scorpioides takes the density of
M. arvensis; monocarpic biennials x 1/3. Species without FRC values (Urtica, Valeriana sambucifolia, Galeopsis,
Calystegia, Lysimachia, Solanum dulcamara, Petasites, ...) give nothing.

Inputs (config keys): frc_dir, sr260_fig512; work_dir/habitats: novana_cover_present.csv (step 09),
    production_rewritten.csv (step 06)
Output (work_dir/habitats): riverside_curve.csv

Usage
    python build/habitats/10_riverside_curve.py
"""
import collections
import csv
import statistics

from almass_flower import config

ALIAS = {'Salix cinerea': 'Salix caprea', 'Achillea ptarmica': 'Achillea millefolium',
         'Stachys sylvatica': 'Stachys palustris'}
DEN_PROXY = {'Myosotis scorpioides': 'Myosotis arvensis'}      # species in the production table without an FRC density
TARGET = 2.21    # mean summed pin-point cover of NOVANA wet-meadow plots (6410, n = 672); listed species scaled to it
MONO = {'Cirsium palustre', 'Daucus carota', 'Pastinaca sativa'}
S_MAIN = 21


def main():
    W = config.require('work_dir') / 'habitats'
    fig = list(csv.DictReader(open(config.require('sr260_fig512'))))
    cp = {r['name']: float(r['cover_present']) for r in csv.DictReader(open(W / 'novana_cover_present.csv'))
          if int(r['plots_present']) >= 5}
    den = collections.defaultdict(float)
    for r in csv.DictReader(open(config.require('frc_dir') / 'floral_unit_density.csv'), delimiter=';'):
        try: den[r['Plant'].strip()] = max(den[r['Plant'].strip()], float(r['Density']))
        except ValueError: pass
    prod = {r['name'].replace('_', ' '): r for r in csv.DictReader(open(W / 'production_rewritten.csv'))}
    CPMED = statistics.median(cp[r['species']] for r in fig if r['species'] in cp)
    for S in (S_MAIN, 14, 30):
        rows, nofrc = [], []
        tot_cov = 0
        for r in fig:
            sp = r['species']; f = min(1.0, float(r['abundance']) * S); c = f * cp.get(sp, CPMED); tot_cov += c
            key = ALIAS.get(sp, sp)
            if r['group'] == 'grass': continue
            if key in DEN_PROXY: den[key] = den[DEN_PROXY[key]]
            if key not in prod or den.get(key, 0) <= 0:
                nofrc.append((sp, round(c, 3))); continue
            s, p = float(prod[key]['sugar_mg']), float(prod[key]['pollen_mg'])
            fn = c * den[key] * (1 / 3 if key in MONO else 1)
            rows.append(dict(species=sp, entered_as=key, station_freq=f, cover_present=cp.get(sp, CPMED), cover=c,
                             fnum=fn, sugar_g=fn * max(s, 0) / 1000, pollen_g=fn * max(p, 0) / 1000))
        k = TARGET / tot_cov
        for r in rows:
            for q in ('cover', 'fnum', 'sugar_g', 'pollen_g'): r[q] *= k
        rows.sort(key=lambda r: -r['sugar_g'])
        SG = sum(r['sugar_g'] for r in rows); PG = sum(r['pollen_g'] for r in rows)
        print(f'S={S}: summed cover of listed species {tot_cov:.2f} -> scaled to {TARGET} (x{k:.2f}); herbs with FRC '
              f'values {len(rows)}: sugar {SG:.2f} g, pollen {PG:.2f} g /m2/yr')
        if S == S_MAIN:
            for r in rows[:16]:
                print(f"  {r['species'][:24]:24s} stations {100*r['station_freq']:3.0f}%  cover|present "
                      f"{r['cover_present']:.2f}  cover {100*r['cover']:5.1f}%  sugar {r['sugar_g']:.3f} "
                      f"({100*r['sugar_g']/SG:4.1f}%)  pollen {r['pollen_g']:.3f}")
            print('  herbs without FRC values:', nofrc)
            with open(W / 'riverside_curve.csv', 'w', newline='') as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == '__main__':
    main()
