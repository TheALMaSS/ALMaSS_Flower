# Configuration keys of papers/preprint

The figure script reads `config.yaml` in the repository root through `almass_flower.config` (copy
`config.example.yaml`; the file named by `ALMASS_FLOWER_CONFIG` is used instead if set). The shell and Slurm scripts
read `env.sh` in this folder (copy `env.example.sh`); the table gives the variable that holds the same folder.
Repository files need no key: `data/` (`config.DATA`), `phenology/models/` (`config.MODELS`) and the phenology code
(`config.PHENOLOGY_CODE`).

| Key (`config.yaml`) | Variable (`env.sh`) | Meaning | Read by |
|---|---|---|---|
| `runs_dir` | `WS` | Run workspace: ALMaSS binary, input links, `LS/`, run lists and the run folders `runs/<set>/<run>/` | `runs/*`, `analysis/*.sbatch` |
| `results_dir` | `RESULTS` | Analysis results, one folder per step (`r1/`, `r1_summary/`, `flw/`, `curves/`, `national/`, `timing/`, `fig2/`, `flower_number/`); copy it from the cluster to the desktop for the figures | `analysis/*.sbatch`, `figures/make_figures.py` |
| `output_dir` | — | Desktop outputs; the figures go to `<output_dir>/preprint/figures` | `figures/make_figures.py` |
| `phenology_tables_dir` | — | Tables of the phenology pipeline: `start_species_table.csv`, `end_species_table.csv`, `start_best_models.csv`, `end_best_models.csv`, `end_fallback_params.csv`, `frc_dk_termination.csv` | `figures/make_figures.py` (Fig. 3a–c) |
| `flower_tables_dir` | `FLOWER_TABLES_DIR` | Habitat flower tables of landscape version 2026.02, `flower_resource_<ID>.csv`, with the generator's windows files `flower_resource_<ID>_windows.csv` | `runs/setup_workspace.sh`, `analysis/tables.sbatch`, `timing.sbatch`, `fig2.sbatch` |
| `landscape_dir` | `LANDSCAPE_DIR` | ALMaSS landscape files of landscape version 2026.02 (`<ID>.lsb.gz`, `.lse`, `.lss`, `.lsa`, `<ID>_polyref.txt`, `<ID>_farmref.txt`) | `runs/setup_workspace.sh`, `analysis/tables.sbatch` |
| `era5_pre_dir` | `ERA5_PRE_DIR` | ALMaSS weather files `<ID>_era5.pre` of landscape version 2026.02 | `runs/setup_workspace.sh`, `analysis/s2_table.sbatch`, `fig2.sbatch` |
| `almass_inputs_dir` | `ALMASS_INPUTS` | Checkout of the ALMaSS working directory: `DK/` and the probe files `*.prb` | `runs/setup_workspace.sh` |
| `almass_source_dir` | `ALMASS_SRC` | Checkout of the ALMaSS code (this folder builds its own binary into the workspace) | `runs/build_almass.sbatch` |
| `habitat_stacks_report` | `HABITAT_STACKS_REPORT` | Composition report of the habitat curves (`composition_report.csv`, written by `build/habitats/15_composition_report.py` to `<work_dir>/habitats/`: stack, source, name, species_id, density, per-flower amounts) | `analysis/table_curves.py` |
| `inat_dk_flowering` | `INAT_DK_FLOWERING` | Danish iNaturalist flowering percentiles per species (`inat_dk_flowering.csv`: species_id, name, n_flowering_obs, p10, p50, p90), written by `build/window_rules/01_inat_flowering.py` to `<work_dir>/window_rules/` | `analysis/timing_check_dk.py` |

`env.sh` also holds `ACCOUNT` and `PARTITION` (Slurm), `PY_ACTIVATE` and `BUILD_ACTIVATE` (commands that make the
Python environment and the compiler available in a job); `PREPRINT_DIR` and `REPO` are derived.
