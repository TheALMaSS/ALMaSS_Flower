"""
Flowering END models -- every method on every species with >=5 start-end pairs.

End = start + duration, so every method predicts the flowering DURATION of a
site-year pair. All are per species, all share the same 10 folds (rows and order
of end_pairs.parquet; `folds` from 09_start_models.py).

    thermal_floor  thermal time with a minimum ageing rate (thermal_end.py):
                   rate = r0 + k * max(T - Tbase, 0); always terminates, unlike
                   FRC's pure thermal time, which can stall in a cool autumn.
    elastic_net    elastic net on 7 metrics x 5 seasons cut at the species' mean
                   END day, target duration (06_build_seasonal_features.py --stage end)
    lstm_mb64      LSTM on the 90 days from the start, target duration
                   (08_lstm_cv.py --stage end)
    climate        ridge on start-anchored weather (03_build_features.py), up to
                   20 features chosen inside each fold, as the start `climate`
    bounded        linear regression of duration on the mean temperature of the
                   30 days after the start

Every method responds to weather; models of a constant duration are not candidates.

Termination is checked, not assumed:
  * thermal_floor cannot stall -- Dmax = 1 / r0 is capped at a year -- and any
    prediction that still fails to end is counted.
  * Regression predictions are clamped per fold to [1 d, 1.2 x the longest
    training duration] -- "no longer than this species has ever flowered, plus
    20%" -- and the number of clamped predictions is reported.
  * A method with ANY non-terminating prediction cannot be a species' pick.

Two scores per method:
  duration / end with the OBSERVED start   -- the collaborators' protocol
  end with the PREDICTED start             -- out-of-fold start from the species'
                                              chosen start method + predicted
                                              duration; what ALMaSS would see
The second is approximate: duration features stay anchored on the observed start.

FRC's shipped thermal-time model is also run day by day on the same pairs, for
reference only: its parameters were fitted on these pairs, so its error here is
in-sample and not comparable. Its non-termination count is the point.

Config keys: frc_data_root, work_dir.

Outputs (in <work_dir>/phenology/tables/)
    end_model_comparison.csv
    end_best_models.csv
    end_oof_predictions.parquet
    end_summary.md

Usage
    python 10_end_models.py
    python 10_end_models.py --species 163
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import phen_paths as P
import thermal_end
import thermal_start

warnings.filterwarnings("ignore")

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("start_models", HERE / "09_start_models.py")
sm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sm)
folds, score, fit_climate, fit_elasticnet = sm.folds, sm.score, sm.fit_climate, sm.fit_elasticnet

FEATURE_DIR = P.FEATURES
OUT_TABLES = P.TABLES
TIERS_CSV = P.TIERS_CSV
FRC_INPUT = P.FRC_INPUT
PAIRS = FEATURE_DIR / "end_pairs.parquet"
SEASONAL = FEATURE_DIR / "end_seasonal.parquet"
START_FEATS = [FEATURE_DIR / "tier1_features.parquet", FEATURE_DIR / "tier2_features.parquet"]
LSTM_PREDS = P.LSTM_END / "mb64_preds.parquet"
START_OOF = OUT_TABLES / "start_oof_predictions.parquet"
START_BEST = OUT_TABLES / "start_best_models.csv"      # each species' chosen start method

MIN_N = 5
MAX_FEATURES = 20
HI_MARGIN = 1.2
KEY = ["species_id", "lat", "lon", "year"]
PAIR_COLS = {"species_id", "species", "lat", "lon", "year", "start_doy", "end_doy",
             "duration", "cell", "mfe"}
CANDIDATES = ("thermal_floor", "elastic_net", "lstm_mb64", "climate", "bounded")

log = logging.getLogger("end_models")


def _k(frame: pd.DataFrame) -> pd.DataFrame:
    out = frame.copy()
    out["lat"] = out["lat"].round(5)
    out["lon"] = out["lon"].round(5)
    out["year"] = out["year"].astype(int)
    return out


def clamp(pred: np.ndarray, y: np.ndarray, fl) -> tuple[np.ndarray, int]:
    """Clamp each fold's predictions to [1, 1.2 x its longest training duration]."""
    out = pred.copy()
    n_clamped = 0
    for tr, te in fl:
        hi = HI_MARGIN * float(np.max(y[tr]))
        p = out[te]
        bad = np.isfinite(p) & ((p < 1.0) | (p > hi))
        n_clamped += int(bad.sum())
        out[te] = np.where(np.isfinite(p), np.clip(p, 1.0, hi), p)
    return out, n_clamped


def fit_bounded(g: pd.DataFrame, y: np.ndarray, fl) -> np.ndarray:
    pred = np.full(len(y), np.nan)
    if "tmean_30" not in g:
        return pred
    x = g["tmean_30"].to_numpy(float)
    for tr, te in fl:
        ok = tr & np.isfinite(x)
        if ok.sum() < 3 or np.std(x[ok]) < 1e-9:
            continue
        m = make_pipeline(StandardScaler(), LinearRegression()).fit(x[ok, None], y[ok])
        t = te & np.isfinite(x)
        if t.any():
            pred[t] = m.predict(x[t, None])
    return pred


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--species", type=int, nargs="+")
    ap.add_argument("--min-n", type=int, default=MIN_N)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")

    pairs = pd.read_parquet(PAIRS)
    seas = pd.read_parquet(SEASONAL)
    assert len(seas) == len(pairs), "end_seasonal must be end_pairs + features"
    feats = pd.concat([pd.read_parquet(p) for p in START_FEATS], ignore_index=True)
    feats = _k(feats).drop(columns=["species", "start_doy", "end_doy", "duration",
                                    "cell"]).drop_duplicates(KEY)
    clim = _k(pairs).merge(feats, on=KEY, how="left")
    assert len(clim) == len(pairs)
    tiers = pd.read_csv(TIERS_CSV).set_index("species_id")
    tupper = pd.read_csv(FRC_INPUT).set_index("PlantNo")["Tupper_end"]
    log.info("pairs: %s over %d species; start-anchored features for %.1f%% of rows",
             f"{len(pairs):,}", pairs.species_id.nunique(),
             100 * clim["tmean_30"].notna().mean())

    lstm = {}
    if LSTM_PREDS.exists():
        lstm = dict(tuple(pd.read_parquet(LSTM_PREDS).groupby("species_id")))
    else:
        log.warning("%s missing -- lstm_mb64 skipped", LSTM_PREDS.name)

    # Out-of-fold START predictions from each species' chosen start method.
    start_pred = None
    if START_OOF.exists() and START_BEST.exists():
        src = pd.read_csv(START_BEST).set_index("species_id")["method"]
        so = _k(pd.read_parquet(START_OOF))
        so = so[so.method == so.species_id.map(src)]
        start_pred = (so.groupby(KEY).pred.mean().rename("start_pred"))
    else:
        log.warning("start OOF predictions missing -- predicted-start scores skipped")

    weather = thermal_start.WeatherIndex()
    ids = sorted(set(args.species) & set(pairs.species_id)) if args.species \
        else sorted(pairs.species_id.unique())

    rows, oof = [], []
    groups_c = dict(tuple(clim.groupby("species_id")))
    groups_s = dict(tuple(seas.groupby("species_id")))
    for i, sid in enumerate(ids, 1):
        gc, gs = groups_c[sid], groups_s[sid]
        y = gc["duration"].to_numpy(float)
        if len(y) < args.min_n or np.std(y) < 1e-9:
            continue
        fl = list(folds(len(y)))
        sp = (gc[KEY].merge(start_pred.reset_index(), on=KEY, how="left")
              ["start_pred"].to_numpy(float)
              if start_pred is not None else np.full(len(y), np.nan))
        end_obs = gc["end_doy"].to_numpy(float)
        start_obs = gc["start_doy"].to_numpy(float)
        frc_mae = tiers.at[sid, "MAE_end_days"] if sid in tiers.index else np.nan
        base = {"species_id": int(sid), "species": gc["species"].iloc[0],
                "tier": tiers.at[sid, "tier"] if sid in tiers.index else None,
                "n": len(y), "frc_mae": float(frc_mae) if pd.notna(frc_mae) else np.nan,
                "median_duration": float(np.median(y))}

        preds: dict[str, tuple[np.ndarray, dict]] = {}
        p, info = thermal_end.fit_predict(gc, y, fl, weather)
        preds["thermal_floor"] = (p, info)

        cols = [c for c in seas.columns if c not in PAIR_COLS]
        p, info = fit_elasticnet(gs[cols], y)
        preds["elastic_net"] = (p, info)

        lp = lstm.get(sid)
        if lp is not None:
            p = np.full(len(y), np.nan)
            p[lp["pos"].to_numpy()] = lp["pred"].to_numpy()
            preds["lstm_mb64"] = (p, {})

        ccols = [c for c in feats.columns if c not in KEY]
        k = max(2, min(MAX_FEATURES, len(y) // 5))
        preds["climate"] = (fit_climate(gc[ccols], y, k), {"n_features": k})
        preds["bounded"] = (fit_bounded(gc, y, fl), {})

        for name, (p, info) in preds.items():
            extra = dict(info)
            if name == "thermal_floor":
                nonterm = int(np.isinf(p).sum())
                p = np.where(np.isinf(p), np.nan, p)
                extra["nonterm"] = nonterm
            else:
                p, extra["n_clamped"] = clamp(p, y, fl)
                extra["nonterm"] = 0
            s = score(y, p)
            if not s:
                continue
            e = score(end_obs, sp + p)
            extra.update({"end_mae_predstart": e.get("mae", np.nan),
                          "end_rmse_predstart": e.get("rmse", np.nan),
                          "n_predstart": e.get("n", 0),
                          "past_year_end": int(np.sum(start_obs + p > 366))})
            rows.append({**base, "method": name, **s, **extra})
            oof.append(pd.DataFrame({"species_id": sid, "pos": np.arange(len(y)),
                                     "method": name, "pred": p.astype(np.float32)}))

        # FRC's shipped model, day by day on the same pairs -- reference only.
        if sid in tiers.index and pd.notna(tiers.at[sid, "EGDD_duration"]):
            f = thermal_end.frc_durations(gc, float(tiers.at[sid, "Tbase_end"]),
                                          float(tiers.at[sid, "EGDD_duration"]), weather,
                                          tupper.get(sid, np.nan))
            nonterm = int(np.isinf(f).sum())
            s = score(y, np.where(np.isinf(f), np.nan, f))
            rows.append({**base, "method": "frc_gdd_insample", **s, "nonterm": nonterm})

        if i % 20 == 0 or i == len(ids):
            log.info("  [%d/%d] species scored", i, len(ids))

    r = pd.DataFrame(rows)
    OUT_TABLES.mkdir(parents=True, exist_ok=True)
    r.to_csv(OUT_TABLES / "end_model_comparison.csv", index=False)
    pd.concat(oof, ignore_index=True).to_parquet(OUT_TABLES / "end_oof_predictions.parquet",
                                                 index=False)

    cand = r[r.method.isin(CANDIDATES) & (r.nonterm == 0)]
    best = cand.loc[cand.groupby("species_id").rmse.idxmin()].copy()
    best["beats_frc"] = best.mae < best.frc_mae
    best.to_csv(OUT_TABLES / "end_best_models.csv", index=False)

    agg = (r.groupby("method")
           .agg(species=("species_id", "size"), mae=("mae", "median"),
                rmse=("rmse", "median"), r2=("r2", "median"),
                end_mae_predstart=("end_mae_predstart", "median"),
                nonterm=("nonterm", "sum"))
           .sort_values("mae"))
    cmp = best.dropna(subset=["frc_mae"])
    log.info("\n=== END models: %d species ===\n%s", best.species_id.nunique(),
             agg.round(3).to_string())
    log.info("best method per species: %s", best.method.value_counts().to_dict())
    log.info("best MAE median %.2f d (observed start); %.2f d from predicted start",
             best.mae.median(), best.end_mae_predstart.median())
    log.info("FRC published end MAE median %.2f d; beat on %d/%d",
             cmp.frc_mae.median(), int(cmp.beats_frc.sum()), len(cmp))

    lines = ["# Flowering END models\n",
             f"Species with >={args.min_n} pairs: **{best.species_id.nunique()}**\n",
             "## Method comparison (10-fold out-of-sample, duration)\n",
             agg.round(3).to_string(),
             "\n\n`frc_gdd_insample` is FRC's shipped model on the pairs it was fitted"
             " on: in-sample, for its non-termination count only.\n",
             "## Best method per species (no non-terminating method eligible)\n",
             best.method.value_counts().to_string(),
             f"\n\n- best MAE median **{best.mae.median():.2f} d** (observed start); "
             f"**{best.end_mae_predstart.median():.2f} d** end error from predicted start",
             f"- FRC published end MAE median **{cmp.frc_mae.median():.2f} d**; "
             f"we beat it on **{int(cmp.beats_frc.sum())}/{len(cmp)}**"]
    (OUT_TABLES / "end_summary.md").write_text("\n".join(lines))
    log.info("wrote end_model_comparison.csv, end_best_models.csv, end_summary.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
