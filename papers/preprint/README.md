# Preprint: runs, analyses and figures

Scripts that reproduce the results and figures of the preprint *The ALMaSS flower resource model (v1.0): daily
nectar, sugar, pollen and pollen quality for habitats and crops, driven by weather and farm management* (X. Duan, in
preparation). The folder holds scripts and our own small inputs only (ALMaSS configuration template, override files,
run lists); ALMaSS, its inputs, the landscapes, third-party data, run outputs and results stay outside the repository
(see [SOURCES.md](SOURCES.md)). All runs are ALMaSS runs without animals.

## Code and inputs used for the preprint

| Item | Version |
|---|---|
| ALMaSS code | ALMaSS commit `7f219990f` (the runs used `2b8d86e21`, which differs only by documentation and the default of `G_RNG_MODE`, pinned in the template); public repository https://github.com/TheALMaSS/ALMaSS_pub (once synced) |
| ALMaSS inputs | ALMaSS working directory (`DK/`: crop plans, rotations, growth and crop flower curves; probe files) as in the internal commit `6f4ebb6`; public repository https://github.com/TheALMaSS/ALMaSS_working_dir (the public commit will be given here at release) |
| Landscapes | Danish ALMaSS landscapes, landscape version 2026.02 (map and polygon files, weather `<ID>_era5.pre`, habitat flower tables `flower_resource_<ID>.csv` with their windows files): Zenodo, https://doi.org/10.5281/zenodo.24845879 |
| Flower resource model | this repository: `almass_flower.generator`, `data/`, `phenology/models/` |
| Pinned configuration | `G_RNG_MODE 1`, `G_RNG_ROTATE false`, `FLOWER_PARKLAND_ON true`, `FLOWER_CUT_EXEMPT_CURVES "42 99"` (`runs/template.cfg`) |
| Seeds and threads | seed = 1024 × replicate; 16 threads |

## Layout

| Path | Content |
|---|---|
| `env.example.sh` | paths and Slurm account/partition for the shell scripts (copy to `env.sh`) |
| `submit.sh` | submits a Slurm script with the settings of `env.sh` |
| `runs/template.cfg` | ALMaSS configuration of every run (`@ID@`, `@SEED@`, `@YEARS@`, `@GUARD@` filled per run) |
| `runs/ovr/` | override files appended to the template: `SCEN/S2.cfg`–`S4.cfg` (scenarios S2–S4), `FLOWERNUM.cfg` (per-polygon flower output) |
| `runs/lists/` | `landscapes.txt` (the 31 landscapes) and the run lists, one run per line: `run_dir landscape seed years guard override` |
| `runs/setup_workspace.sh` | builds the run workspace (`$WS`): input links, landscape links, copies of template, overrides and lists |
| `runs/build_almass.sbatch` | builds the ALMaSS binary with the daily flower outputs (`-D__FLOWERTESTING`) |
| `runs/run_almass.sbatch` | one ALMaSS run per array task of a run list |
| `analysis/` | analysis scripts (Python) and their Slurm drivers (`*.sbatch`) |
| `figures/make_figures.py` | Figs. 1–6 as vector PDF and PNG |
| `results/` | the result summaries behind the text, tables and figures (CSV; see `results/README.md`) |

### Run lists

| List | Runs | Used for |
|---|---|---|
| `landscape_only.txt` | 97: R1 (31 stratified landscapes; 5 replicates of the five example landscapes, 2 of the others) and FLW (DK_ID300, scenarios S1–S4 × 5) | Sections 7.2, 7.4 and 7.5; Figs. 2 (fields), 4 and 6; Tables 9–11 |
| `flower_number.txt` | 5: the five example landscapes, 1 replicate, per-polygon flower output | Section 7.3 (open flowers) |

All runs last 30 years; results are for years 11–30.

## Reproducing the preprint

Requirements: a Slurm cluster with a C++ compiler, cmake and OpenMP for ALMaSS; Python 3.10+ with numpy, pandas,
scipy, scikit-learn 1.8.0, joblib and matplotlib (torch for the LSTM phenology models) and this repository on
`PYTHONPATH` (set by `env.sh`) or installed (`pip install -e .`). Copy `env.example.sh` to `env.sh` and
`config.example.yaml` (repository root) to `config.yaml`, and set the paths (keys in [CONFIG_KEYS.md](CONFIG_KEYS.md)).
All Slurm scripts are submitted from this folder with `./submit.sh <script> [sbatch options]`.

1. **Workspace and ALMaSS.** Check out ALMaSS and the ALMaSS working directory at the commits above, then
   `./submit.sh runs/build_almass.sbatch` and `bash runs/setup_workspace.sh`.
2. **Inputs that the runs read.** `./submit.sh analysis/s2_table.sbatch` (scenario S2 habitat table).
3. **Runs.** `LIST=lists/landscape_only.txt ./submit.sh runs/run_almass.sbatch --array=1-97 --cpus-per-task=16` and
   `LIST=lists/flower_number.txt ./submit.sh runs/run_almass.sbatch --array=1-5 --cpus-per-task=16`. A run whose
   `exit.txt` is 0 is skipped, so a list can be resubmitted; `$WS/runs/status.txt` records every run.
4. **Analyses** (results in `$RESULTS`, one folder per step):

   | Driver | Scripts | Results | Preprint |
   |---|---|---|---|
   | `tables.sbatch` | `table_curves.py`, `national_habitat.py` | `curves/`, `national/` | Table 5, Fig. 5 |
   | `timing.sbatch` | `timing_check_dk.py` | `timing/` | Section 6.3, Fig. 3d–f |
   | `stage1.sbatch` | `r1_aggregate.py`, `r1_summarise.py`, `flw_compare.py` | `r1/`, `r1_summary/`, `flw/` | Sections 7.2, 7.4, 7.5; Tables 9–11; Figs. 4, 6 |
   | `flower_number.sbatch` | `flower_number.py` | `flower_number/` | Section 7.3 |
   | `fig2.sbatch` | `make_fig2_data.py` | `fig2/` | Fig. 2 |

   `stage1.sbatch` and `fig2.sbatch` need step 3; `timing.sbatch` needs `tables.sbatch`.
5. **Figures** (desktop, after copying `$RESULTS` to `results_dir`): `python figures/make_figures.py` writes Figs. 1–6
   to `<output_dir>/preprint/figures/`. Fig. 3a–c reads the phenology model tables (`phenology_tables_dir`). Without
   repeating the runs, point `results_dir` to `results/` and `phenology_tables_dir` to `results/phenology_tables/`
   of this folder: the figures come out identical to those of the preprint.

The numbers of the text come from the result files of step 4 (included in `results/`), e.g. `r1_summary/annual_by_source.csv`,
`landscape_year.csv` and `variance.csv` (Sections 7.2 and 7.4), `flower_number/flowers_summary.csv` (Section 7.3) and
`flw/` (Section 7.5).

## Notes

- Landscapes: the 31 stratified landscapes were drawn at random within strata of annual habitat sugar and its
  April–June share; their IDs are fixed in `runs/lists/`.
- The habitat tables of the landscapes are made with `almass_flower.generator` (with `--windows-out`, whose windows
  files `timing_check_dk.py` reads).
- The runs were made with a template that also held the parameters of the *Osmia bicornis* model and with an override
  file of two *Osmia* parameters for S1–S4. ALMaSS reads these only when *Osmia* is simulated, so they do not affect
  runs without animals and are left out here.
