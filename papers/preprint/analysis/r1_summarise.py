#!/usr/bin/env python3
"""Summarise the aggregated runs without animals (r1_aggregate.py output) for preprint
Sections 7.2-7.4 (set R1).

Units: the daily values are standing supply on that day (mg per m2 of land), summed over days they give the
season supply (mg per m2 per year; reported in g per m2).
Years: simulation years 11-30 (two passes through the ten weather years); the weather year is (Year-1) % 10.

Outputs in --out:
  annual_by_source.csv   landscape x source: mean, min, max over years (g m-2 yr-1) for sugar and pollen
  daily_profile.csv      landscape x source x day: mean over years and seeds (mg m-2 d-1)
  daily_total_range.csv  landscape x day: mean, p10, p90 of the total over years and seeds
  landscape_year.csv     landscape x seed x year metrics: totals, crop share, Apr-Jun share, day of 50% supply,
                         longest gap Mar-Sep
  variance.csv           share of the variance between landscapes vs between years within landscapes
  fig4_<ID>.png          stacked daily sugar and pollen by source for the example landscapes
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

CROPS = ['Winter rape', 'Clover-grass leys', 'Clover seed', 'Peas and beans', 'Set-aside (crop)', 'Flower set-aside', 'Potatoes',
         'Maize', 'Other crops']
ORDER = ['Permanent pasture', 'Natural grassland', 'Wetland and heath', 'Verges and margins',
         'Hedges, copses and trees', 'Forest', 'Gardens and urban', 'Set-aside (habitat)',
         'Orchards, berries and willow'] + CROPS
APR1, JUL1, MAR1, OCT1 = 90, 181, 59, 273   # day in year, 0-based, non-leap
GAP_FRACTION = 0.2   # gap = days with total sugar below this fraction of the landscape's mean Apr-Aug supply


def longest_run(mask):
    best = cur = 0
    for m in mask:
        cur = cur + 1 if m else 0
        best = max(best, cur)
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--agg', required=True, help='r1_aggregate.py output directory')
    ap.add_argument('--out', required=True)
    ap.add_argument('--first-year', type=int, default=11)
    ap.add_argument('--examples', default='DK_ID300,DK_ID479,DK_ID018,DK_ID296,DK_ID648')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    area = pd.read_csv(os.path.join(a.agg, 'landscape_area.csv')).set_index('Landscape')

    frames = []
    for f in sorted(glob.glob(os.path.join(a.agg, 'DK_ID*_s*.csv.gz'))):
        run = os.path.basename(f)[:-7]
        lsid, seed = run.rsplit('_s', 1)
        d = pd.read_csv(f)
        d = d[(d.Source != '_habitat_scale') & (d.Year >= a.first_year)]
        land = area.loc[lsid, 'LandArea_m2']
        d['Sugar'] = d.Sugar_mg / land      # mg m-2 of land, per day
        d['Pollen'] = d.Pollen_mg / land
        d['Landscape'] = lsid
        d['Seed'] = int(seed)
        frames.append(d[['Landscape', 'Seed', 'Year', 'Day', 'Source', 'Sugar', 'Pollen']])
    d = pd.concat(frames, ignore_index=True)
    d = d[d.Day < 365]
    nyears = d.groupby(['Landscape', 'Seed']).Year.nunique()

    # annual by source (g m-2 yr-1)
    ann = d.groupby(['Landscape', 'Seed', 'Year', 'Source'])[['Sugar', 'Pollen']].sum().div(1000).reset_index()
    full = ann.set_index(['Landscape', 'Seed', 'Year', 'Source']).unstack('Source', fill_value=0.0).stack(
        'Source', future_stack=True).reset_index()
    abs_ = full.groupby(['Landscape', 'Source'])[['Sugar', 'Pollen']].agg(['mean', 'min', 'max'])
    abs_.columns = ['_'.join(c) for c in abs_.columns]
    abs_ = abs_.reset_index()
    tot = abs_.groupby('Landscape')[['Sugar_mean', 'Pollen_mean']].transform('sum')
    abs_['Sugar_share'] = abs_.Sugar_mean / tot.Sugar_mean
    abs_['Pollen_share'] = abs_.Pollen_mean / tot.Pollen_mean
    abs_.to_csv(os.path.join(a.out, 'annual_by_source.csv'), index=False, float_format='%.5g')

    # daily profiles
    nrep = d.groupby('Landscape').apply(lambda x: x[['Seed', 'Year']].drop_duplicates().shape[0])
    prof = d.groupby(['Landscape', 'Source', 'Day'])[['Sugar', 'Pollen']].sum().reset_index()
    prof['Sugar'] /= prof.Landscape.map(nrep)
    prof['Pollen'] /= prof.Landscape.map(nrep)
    prof.to_csv(os.path.join(a.out, 'daily_profile.csv'), index=False, float_format='%.5g')

    daytot = d.groupby(['Landscape', 'Seed', 'Year', 'Day'])[['Sugar', 'Pollen']].sum()
    daytot = daytot.unstack('Day', fill_value=0.0).stack('Day', future_stack=True).reset_index()
    rng = daytot.groupby(['Landscape', 'Day'])[['Sugar', 'Pollen']].quantile([0.1, 0.5, 0.9]).unstack()
    rng.columns = [f'{v}_p{int(q * 100)}' for v, q in rng.columns]
    mean = daytot.groupby(['Landscape', 'Day'])[['Sugar', 'Pollen']].mean().add_suffix('_mean')
    pd.concat([mean, rng], axis=1).reset_index().to_csv(os.path.join(a.out, 'daily_total_range.csv'), index=False,
                                                        float_format='%.5g')

    # per landscape-year metrics
    crop_d = d[d.Source.isin(CROPS)].groupby(['Landscape', 'Seed', 'Year'])[['Sugar', 'Pollen']].sum()
    rows = []
    ref = daytot[(daytot.Day >= APR1) & (daytot.Day < 243)].groupby('Landscape').Sugar.mean()
    for (ls, seed, yr), g in daytot.groupby(['Landscape', 'Seed', 'Year']):
        s = g.sort_values('Day').Sugar.values
        p = g.sort_values('Day').Pollen.values
        S, P = s.sum(), p.sum()
        cum = np.cumsum(s) / S if S > 0 else np.zeros_like(s)
        thr = GAP_FRACTION * ref[ls]
        rows.append(dict(Landscape=ls, Seed=seed, Year=yr, WeatherYear=(yr - 1) % 10,
                         Sugar_g=S / 1000, Pollen_g=P / 1000,
                         CropShareSugar=crop_d.loc[(ls, seed, yr), 'Sugar'] / S if S > 0 else np.nan,
                         CropSharePollen=crop_d.loc[(ls, seed, yr), 'Pollen'] / P if P > 0 else np.nan,
                         AprJunShareSugar=s[APR1:JUL1].sum() / S if S > 0 else np.nan,
                         Day50Sugar=int(np.searchsorted(cum, 0.5)) + 1,
                         PeakDaySugar=int(np.argmax(s)) + 1,
                         LongestGapMarSep=longest_run(s[MAR1:OCT1] < thr),
                         LongestGapAprAug=longest_run(s[APR1:243] < thr)))
    ly = pd.DataFrame(rows)
    ly.to_csv(os.path.join(a.out, 'landscape_year.csv'), index=False, float_format='%.5g')

    # variance between landscapes vs between years (and seeds) within landscapes
    vrows = []
    for m in ['Sugar_g', 'Pollen_g', 'CropShareSugar', 'CropSharePollen', 'AprJunShareSugar', 'Day50Sugar',
              'PeakDaySugar', 'LongestGapMarSep', 'LongestGapAprAug']:
        x = ly[['Landscape', m]].dropna()
        tot_var = x[m].var(ddof=0)
        between = x.groupby('Landscape')[m].transform('mean').var(ddof=0)
        vrows.append(dict(Metric=m, Mean=x[m].mean(), SD_between_landscapes=x.groupby('Landscape')[m].mean().std(),
                          SD_within_landscape=np.sqrt((x[m] - x.groupby('Landscape')[m].transform('mean')).pow(2).mean()),
                          ShareBetweenLandscapes=between / tot_var if tot_var > 0 else np.nan))
    pd.DataFrame(vrows).to_csv(os.path.join(a.out, 'variance.csv'), index=False, float_format='%.4g')

    # figures
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cmap = plt.get_cmap('tab20')
    colours = {s: cmap(i % 20) for i, s in enumerate(ORDER)}
    rngd = pd.read_csv(os.path.join(a.out, 'daily_total_range.csv'))
    for ls in a.examples.split(','):
        if ls not in prof.Landscape.values:
            continue
        fig, axes = plt.subplots(2, 1, figsize=(9, 6.5), sharex=True)
        for ax, v, lab in [(axes[0], 'Sugar', 'Sugar (mg m$^{-2}$ d$^{-1}$)'),
                           (axes[1], 'Pollen', 'Pollen (mg m$^{-2}$ d$^{-1}$)')]:
            w = prof[prof.Landscape == ls].pivot(index='Day', columns='Source', values=v).fillna(0.0)
            w = w.reindex(range(365), fill_value=0.0)
            srcs = [s for s in ORDER if s in w.columns and w[s].sum() > 0]
            ax.stackplot(w.index + 1, [w[s] for s in srcs], labels=srcs, colors=[colours[s] for s in srcs],
                         linewidth=0)
            r = rngd[rngd.Landscape == ls]
            ax.plot(r.Day + 1, r[f'{v}_p10'], 'k:', lw=0.7)
            ax.plot(r.Day + 1, r[f'{v}_p90'], 'k:', lw=0.7, label='10th/90th percentile of total')
            ax.set_ylabel(lab)
            ax.set_xlim(60, 300)
        axes[1].set_xlabel('Day of year')
        axes[0].set_title(ls)
        h, l = axes[0].get_legend_handles_labels()
        fig.legend(h, l, loc='center left', bbox_to_anchor=(1.0, 0.5), fontsize=8, frameon=False)
        fig.tight_layout()
        fig.savefig(os.path.join(a.out, f'fig4_{ls}.png'), dpi=150, bbox_inches='tight')
        plt.close(fig)


if __name__ == '__main__':
    main()
