"""
Step 02: modelled flowering windows against the Danish iNaturalist flowering dates.

Per species with at least 30 Danish iNaturalist flowering observations (step 01) and a modelled window: the median
modelled start and end over the years of the reference windows (build/habitats step 11: landscape DK_ID111,
2016-2025, no window rules; years with status 'ok' only) against the iNaturalist p10, p90 and p95. Sorted by
end - p90.

Inputs: work_dir/habitats/reference_windows.csv (build/habitats step 11),
    work_dir/window_rules/inat_dk_flowering.csv (step 01)
Output (work_dir/window_rules): model_vs_inat.csv (name, sid, n, start, end, p10, p90, p95, end_minus_p90,
    start_minus_p10, start_method, end_method)

Usage
    python build/window_rules/02_model_vs_inat.py
"""
import pandas as pd

from almass_flower import config

MIN_OBS = 30


def main():
    W = config.require('work_dir')
    w = pd.read_csv(W / 'habitats' / 'reference_windows.csv')
    i = pd.read_csv(W / 'window_rules' / 'inat_dk_flowering.csv')
    x = w[w.status == 'ok'].dropna(subset=['end'])
    g = x.groupby('species_id').agg(start=('start', 'median'), end=('end', 'median'),
                                    start_method=('start_method', 'first'),
                                    end_method=('end_method', 'first')).reset_index()
    m = g.merge(i, on='species_id')
    m = m[m.n_flowering_obs >= MIN_OBS]
    out = pd.DataFrame(dict(name=m.name, sid=m.species_id, n=m.n_flowering_obs, start=m.start, end=m.end,
                            p10=m.p10, p90=m.p90, p95=m.p95))
    out['end_minus_p90'] = out.end - out.p90
    out['start_minus_p10'] = out.start - out.p10
    out['start_method'] = m.start_method.values
    out['end_method'] = m.end_method.values
    out = out.sort_values('end_minus_p90', kind='stable')
    out.to_csv(W / 'window_rules' / 'model_vs_inat.csv', index=False)
    print(f'{len(out)} species; end - p95: median {(out.end - out.p95).median():.1f} d; '
          f'> 30 d off: {((out.end - out.p95).abs() > 30).sum()}')


if __name__ == '__main__':
    main()
