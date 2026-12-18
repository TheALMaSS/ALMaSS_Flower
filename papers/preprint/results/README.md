# Result summaries of the preprint

These are the analysis results behind the numbers, tables and figures of the preprint. They come from the ALMaSS runs
without animals on landscape version 2026.02 (the R1 and FLW runs of `runs/lists/landscape_only.txt` and the runs of
`runs/lists/flower_number.txt`, years 11–30) and from the phenology pipeline. Each folder is the output of one
analysis step of `../README.md`. The per-run aggregates (`r1/`, and the per-run files of `flw/`) and the raw ALMaSS
outputs are not included; the runs can be repeated with `../runs/`.

`figures/make_figures.py` remakes Figs. 1–6 from this folder alone. In `config.yaml`, set
`results_dir: <repository>/papers/preprint/results` and
`phenology_tables_dir: <repository>/papers/preprint/results/phenology_tables`.

Licence: CC BY 4.0 (see `data/LICENSE.md`).

| Folder / file | Made by | Content | Preprint |
|---|---|---|---|
| `r1_summary/annual_by_source.csv` | `r1_summarise.py` | annual sugar and pollen per m² of land by source (crops, habitat groups), mean/min/max over landscape-years, and shares | Table 10, Sect. 7.2 |
| `r1_summary/daily_profile.csv` | `r1_summarise.py` | mean daily sugar and pollen per m² of land by landscape and source | Fig. 4, Sect. 7.2 |
| `r1_summary/daily_total_range.csv` | `r1_summarise.py` | daily total per landscape: mean and 10th/50th/90th percentiles over years | Fig. 4 |
| `r1_summary/landscape_year.csv` | `r1_summarise.py` | per landscape, replicate and year: annual totals, crop share, April–June share, day of 50 % sugar, peak day, longest gaps | Sects. 7.2, 7.4 |
| `r1_summary/variance.csv` | `r1_summarise.py` | share of variance between landscapes vs between years | Sect. 7.4 |
| `flw/flw_annual.csv`, `flw/flw_daily.csv` | `flw_compare.py` | DK_ID300, scenarios S1–S4: annual sugar and pollen of crops and habitats; daily totals | Table 11, Fig. 6, Sect. 7.5 |
| `flower_number/flowers_summary.csv`, `flowers_daily.csv`, `check.csv` | `flower_number.py` | open floral units per m² of land by landscape and source (mean, peak, April–June share; daily), and the check against the habitat tables | Sect. 7.3 |
| `national/national_habitat.csv` | `national_habitat.py` | habitat-only annual sugar and pollen and their timing for all 653 landscapes | Fig. 5 |
| `curves/table_curves_all.csv` | `table_curves.py` | Danish habitat curves: land share, source, number of species, top sugar species, season totals | Table 5; curve totals for Sect. 6.4 |
| `fig2/` | `make_fig2_data.py` | DK_ID300, 2021: species curves, two fields and their management events | Fig. 2 |
| `timing/timing_dk300.csv`, `timing_national.csv`, `timing_summary.txt` | `timing_check_dk.py` | modelled start and end on DK_ID300 against Danish iNaturalist percentiles; start deviation per landscape | Sect. 6.3, Fig. 3d–f |
| `phenology_tables/` | phenology pipeline (`phenology/scripts/`) | cross-validation scores per species and method (start, end), best models, end fallback parameters, termination check on Danish weather | Fig. 3a–c, Sect. 6.2 |
