# workflows/: running the model at scale

Run from the repository root (the scripts put the root on `PYTHONPATH` or expect it there). Paths come from
`config.yaml` (`era5_pre_dir`, `landscape_dir`, `output_dir`, `work_dir`; `r1_annual_by_source` for the supply
sensitivity; see build/CONFIG_KEYS.md). All other inputs are the repository's `data/` and `phenology/models/`.

## Habitat tables for all Danish landscapes (`workflows/denmark/`)

`run_denmark.sh` runs `python -m almass_flower.generator` once per weather file `<landscape>_era5.pre` in
`era5_pre_dir` and writes `flower_resource_<landscape>.csv` and `flower_resource_<landscape>_windows.csv` to
`<output_dir>/flower_tables/` (about 35 s per landscape; resumable: existing tables are skipped). With `--check` (or
`--check-only` once all tables exist) it then runs `python -m almass_flower.checks --tables <folder>`, which writes
`check_per_landscape.csv`, `check_summary.md` (and the species timing check if configured) into the table folder.

```
workflows/denmark/run_denmark.sh                              # all landscapes, one process
workflows/denmark/run_denmark.sh --task 3 --tasks 33          # every 33rd landscape from the 4th (Slurm array task)
workflows/denmark/run_denmark.sh --check-only                 # only the check
workflows/denmark/run_denmark.sh -- --shape 1.93 2.99         # extra generator arguments after --
```

`denmark.sbatch` is a Slurm template (array of 33 tasks, then a dependent check job): replace `<ACCOUNT>` and
`<PARTITION>`, activate the Python environment in the script, and submit as written in its header.

Check: the check summary lists format, value and coverage problems per landscape; a single table can be compared with
a published table (`flower_resource_<landscape>.csv` of the landscape release) below the first comment line.

## Sensitivity analysis (`workflows/sensitivity/`; paper Section 6.4, Supplement S2)

* `supply_sensitivity.py`: changes of national habitat sugar and pollen (curve totals weighted by the area of each
  curve over all landscapes in `landscape_dir`) for the composition variants (lime x3 / 0, ivy 0 / 0.5, woody canopy
  50 %, farm young forest field layer x2 / 0, gardens without frost-tender taxa, set-aside goldenrod x5 / 0,
  riverside at 6.1 g sugar), also as % of the total supply on the paper landscapes, and the crop variants (leys
  +-50 %, winter rape 0.442 mg sugar per flower) from the R1 annual supply by source (`r1_annual_by_source`).
  Output `<output_dir>/sensitivity/sensitivity_supply.csv`.
* `timing_sensitivity.py`: on one landscape (default DK_ID300) makes the main table, a table with the right-skewed
  beta(1.93, 2.99) flowering shape and a table with all minimum spring windows at 27 d (generator runs into
  `work_dir/sensitivity/`), and compares spring peaks of habitat sugar and pollen, the day of 50 % annual sugar, the
  April-June share and annual sugar. Output `<output_dir>/sensitivity/sensitivity_timing.csv`.

```
python workflows/sensitivity/supply_sensitivity.py
python workflows/sensitivity/timing_sensitivity.py --landscape DK_ID300
```

Check: compare with the values of Supplement S2 / Section 6.4 (see "Reproduction" below).

## Reproduction

* Habitat table: the DK_ID300 table made by `run_denmark.sh` from the 2026.02 weather file has the same data lines
  as the published 2026.02 table (`cmp` below the first comment line).
* Supply sensitivity: on the polygon files of the paper's landscape release and the paper's R1 supply table, all
  values equal the published ones, with `data/` as well as with the production table before build/habitats step 14
  (`--production <work_dir>/habitats/production_habitats.csv`).
* Timing sensitivity: equal to the published values on the paper's DK_ID300 polygon file and weather; the 27-d rules
  equal those used in the paper.
