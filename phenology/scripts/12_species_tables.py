"""
Per-species scorecards and the model choice for every species in scope.

Joins the cross-validated scores of every start and end method with the FRC
reference values and states which model each species uses:

    start  the lowest-RMSE method of 09_start_models.py (start_best_models.csv);
           species with fewer than five start records keep FRC's published
           thermal-time start model, labelled "FRC fallback (unvalidated)"
    end    the lowest-RMSE terminating method of 10_end_models.py
           (end_best_models.csv); species with fewer than five pairs use the
           thermal-floor fallback of 11_end_fallback.py, labelled
           "thermal_floor (fallback, unvalidated)"

13_fit_final_models.py refits the chosen models from these tables; the per-method
columns are the scores reported in the paper (Fig. 3a, b; Supplement S1).

Config keys: work_dir.

Outputs (in <work_dir>/phenology/tables/)
    start_species_table.csv
    end_species_table.csv

Usage
    python 12_species_tables.py
"""

from __future__ import annotations

import logging

import pandas as pd

import phen_paths as P

START_METHODS = ("elastic_net", "lstm_mb64", "climate", "thermal")
END_METHODS = ("thermal_floor", "elastic_net", "lstm_mb64", "climate", "bounded")
START_FALLBACK = "FRC fallback (unvalidated)"
END_FALLBACK = "thermal_floor (fallback, unvalidated)"

log = logging.getLogger("species_tables")


def pivot(c: pd.DataFrame, methods, metrics) -> pd.DataFrame:
    c = c[c.method.isin(methods)]
    out = []
    for m in metrics:
        w = c.pivot(index="species_id", columns="method", values=m)
        w = w.reindex(columns=list(methods))
        w.columns = [f"{m}_{x}" for x in w.columns]
        out.append(w)
    return pd.concat(out, axis=1)


def start_table(tiers: pd.DataFrame) -> pd.DataFrame:
    c = pd.read_csv(P.TABLES / "start_model_comparison.csv")
    best = pd.read_csv(P.TABLES / "start_best_models.csv").set_index("species_id")
    t = tiers[["species", "tier", "n_start", "MAE_start_days", "RELIABILITY_start"]].copy()
    t["n"] = c[c.method == "climate"].set_index("species_id").n
    t = t.join(pivot(c, START_METHODS, ("mae", "rmse", "r2")))
    t["thermal_never_reached"] = c[c.method == "thermal"].set_index("species_id").thermal_never_reached
    t["modelled"] = t.index.isin(best.index)
    t["start_source"] = best.method.reindex(t.index).fillna(START_FALLBACK)
    t["frc_SGDD"] = tiers.SGDD
    t["frc_Tbase_start"] = tiers.Tbase_start
    for m, how in (("mae", "min"), ("rmse", "min"), ("r2", "max")):
        cols = [f"{m}_{x}" for x in START_METHODS]
        v = t[cols]
        has = v.notna().any(axis=1)
        pick = v[has].idxmin(axis=1) if how == "min" else v[has].idxmax(axis=1)
        t[f"best_{m}"] = pick.reindex(t.index).str.replace(f"{m}_", "", n=1)
    return t.reset_index()


def end_table(tiers: pd.DataFrame) -> pd.DataFrame:
    c = pd.read_csv(P.TABLES / "end_model_comparison.csv")
    best = pd.read_csv(P.TABLES / "end_best_models.csv").set_index("species_id")
    fd = pd.read_csv(P.TABLES / "frc_dk_termination.csv").set_index("species_id")
    fb = pd.read_csv(P.TABLES / "end_fallback_params.csv").set_index("species_id")
    t = tiers[["species", "tier", "n_pairs"]].copy()
    t["frc_mae_end"] = tiers.MAE_end_days
    t["frc_reliability_end"] = tiers.RELIABILITY_end
    t["frc_dk_past_dec31"] = fd.frc_dk_past_dec31
    t = t.join(pivot(c, END_METHODS, ("mae", "rmse", "r2", "end_mae_predstart")))
    t["end_source"] = best.method.reindex(t.index)
    t.loc[t.end_source.isna() & t.index.isin(fb.index), "end_source"] = END_FALLBACK
    t["fallback_Tbase"] = fb.Tbase
    t["fallback_Dmax"] = fb.Dmax
    t["fallback_k"] = fb.k
    t["fallback_dk_past_dec31"] = fb.dk_past_dec31
    return t.reset_index()


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    tiers = pd.read_csv(P.TIERS_CSV).set_index("species_id")
    tiers.index.name = "species_id"
    s = start_table(tiers)
    e = end_table(tiers)
    s.to_csv(P.TABLES / "start_species_table.csv", index=False)
    e.to_csv(P.TABLES / "end_species_table.csv", index=False)
    log.info("start sources: %s", s.start_source.value_counts().to_dict())
    log.info("end sources: %s", e.end_source.value_counts(dropna=False).to_dict())
    if e.end_source.isna().any():
        log.warning("species without an end model: %s", e.loc[e.end_source.isna(), "species_id"].tolist())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
