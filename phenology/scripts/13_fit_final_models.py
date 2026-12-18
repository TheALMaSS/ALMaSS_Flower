"""
Final (all-data) phenology models for the flower resource generator.

For every species of the Danish habitat compositions that has a phenology model,
the start and end METHOD chosen in the scorecards (start_species_table.csv /
end_species_table.csv from 12_species_tables.py, lowest out-of-sample RMSE) is
refitted on all of that species' data, with exactly the procedure it was
cross-validated with:

  start  thermal       base as chosen by the out-of-fold sweep of 09_start_models.py;
                       threshold = median degree-days reached at the observed start
                       (thermal_start)
         climate       09.fit_climate on all rows (coverage filter, median imputation,
                       top-k |corr| features, Ridge alpha 10)
         elastic_net   09.fit_elasticnet on all rows (seasonal features cut at MFD)
         lstm_mb64     the trainer of 08_lstm_cv.py on all rows (phen_models.train_lstm)
         FRC fallback  FRC's published SGDD / Tbase_start
  end    thermal_floor thermal_end.fit_full
         elastic_net / climate / bounded  as in 10_end_models.py, clamped to
                       [1, 1.2 x longest duration]
         lstm_mb64     the end trainer on all pairs, clamped as above
         thermal_floor fallback  parameters of 11_end_fallback.py

End cap: flowering ends by DOY 365 for every species (never runs into the next
year), except Lamium album (142), capped at DOY 291 -- its latest recorded end
without a single DOY-365 record -- and given a fixed median duration (179 d).

Overrides of the cross-validated choice, for species whose chosen model is clearly
off against Danish iNaturalist flowering records (>= 30 records; see
15_alternative_models_dk.py) while a fitted alternative matches Denmark (offsets
are model minus the Danish reference):
  Ficaria verna (674)        start thermal -31 d -> climate -9 d
  Veronica chamaedrys (327)  start thermal -38 d -> FRC thermal time +6 d (frc_gdd);
                             end elastic net +57 d -> thermal floor +7 d
  Geum rivale (686)          end climate +57 d -> bounded +5 d
  Hypericum perforatum (131) end elastic net +84 d -> thermal floor +3 d
  Origanum vulgare (477)     end climate +41 d -> thermal floor 0 d
  Medicago sativa (170)      end climate -35 d -> thermal floor -13 d

Species set: the species of the habitat composition report written by
build/habitats/15_composition_report.py (--species-from), intersected with the scorecards.

Parts
    --part core                 all non-LSTM models (CPU, minutes)
    --part lstm --stage start|end [--device cuda] [--species ...]   resumable
    --part assemble             merge into <species_id>.joblib + registry

Config keys: frc_data_root, work_dir, output_dir (default location of the composition report).

Outputs (in <work_dir>/phenology/models/)
    <species_id>.joblib      {"start", "end", "cap_end_doy", "start_method", "end_method", ...}
    phenology_registry.csv
To use refitted models, copy them to phenology/models/ (config.MODELS).
"""

from __future__ import annotations

import argparse
import importlib.util
import logging
import warnings
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import ElasticNetCV, LinearRegression, Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import phen_models as pm
import phen_paths as P
import thermal_end
import thermal_start
from almass_flower import config

warnings.filterwarnings("ignore")
HERE = Path(__file__).resolve().parent
FEAT = P.FEATURES
TABLES = P.TABLES
MODELS = P.FITTED
FRC_INPUT = P.FRC_INPUT
COMPOSITION_REPORT = config.path("work_dir") / "habitats" / "composition_report.csv"
FALLBACK = "FRC fallback (unvalidated)"
END_FALLBACK = "thermal_floor (fallback, unvalidated)"
HI_MARGIN = 1.2
YEAR_END = 365
START_METHOD_OVERRIDE = {674: "climate", 327: "frc_gdd"}
END_METHOD_OVERRIDE = {142: "fixed_median_duration", 327: "thermal_floor", 686: "bounded",
                       131: "thermal_floor", 477: "thermal_floor", 170: "thermal_floor"}
CAP_OVERRIDE = {142: 291}

_spec = importlib.util.spec_from_file_location("start_models", HERE / "09_start_models.py")
sm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sm)

log = logging.getLogger("final_models")


# ------------------------------------------------------------------ shared fitting
def fit_ridge_topk(frame: pd.DataFrame, y: np.ndarray, k: int):
    """09.fit_climate on all rows: returns (pipe, cols, med, keep) or None."""
    cols = list(frame.columns)
    X = frame.to_numpy(float)
    usable = np.nonzero(np.isfinite(X).mean(axis=0) >= sm.MIN_COVERAGE)[0]
    if len(usable) < 2:
        return None
    X = X[:, usable]
    med = np.nanmedian(X, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    Xf = np.where(np.isfinite(X), X, med)
    scored = []
    for j in range(Xf.shape[1]):
        if np.std(Xf[:, j]) < 1e-9:
            continue
        r = np.corrcoef(Xf[:, j], y)[0, 1]
        if np.isfinite(r):
            scored.append((abs(r), j))
    if len(scored) < 2:
        return None
    scored.sort(reverse=True)
    keep = np.array([j for _, j in scored[:k]])
    pipe = make_pipeline(StandardScaler(), Ridge(alpha=10.0)).fit(Xf[:, keep], y)
    return pipe, [cols[i] for i in usable], med, keep


def fit_en(frame: pd.DataFrame, y: np.ndarray):
    """09.fit_elasticnet on all rows: returns (pipe, cols, med, keep) or None."""
    cols = list(frame.columns)
    X = frame.to_numpy(float)
    usable = np.nonzero(np.isfinite(X).mean(axis=0) >= sm.MIN_COVERAGE)[0]
    if len(usable) < 2:
        return None
    X = X[:, usable]
    med = np.nanmedian(X, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    Xf = np.where(np.isfinite(X), X, med)
    keep = np.nonzero(np.std(Xf, axis=0) > 1e-9)[0]
    inner = min(5, len(y))
    if len(keep) < 2 or inner < 3:
        return None
    en = ElasticNetCV(l1_ratio=[0.1, 0.5, 0.9, 0.99], n_alphas=50, cv=inner, max_iter=5000, n_jobs=8)
    pipe = make_pipeline(StandardScaler(), en).fit(Xf[:, keep], y)
    return pipe, [cols[i] for i in usable], med, keep


def thermal_start_final(g: pd.DataFrame, y: np.ndarray, W) -> pm.ThermalStart | None:
    fl = list(sm.folds(len(y)))
    _, info = thermal_start.fit_predict(g, y, fl, W)
    if not info:
        return None
    base = float(info["base"])
    reached = []
    for cid, yr, s in zip(g["cell"], g["year"].astype(int), y):
        r = W.series(cid, yr, base)
        if r is not None:
            doy, acc = r
            reached.append(float(acc[min(int(np.searchsorted(doy, s)), len(acc) - 1)]))
    # a site-year with a gap in its weather gives NaN; one NaN must not poison the median
    reached = [v for v in reached if np.isfinite(v)]
    return pm.ThermalStart(base, float(np.median(reached)), "thermal") if reached else None


def species_plan(report: Path = COMPOSITION_REPORT) -> pd.DataFrame:
    rep = pd.read_csv(report)
    ids = set(rep.species_id)
    s = pd.read_csv(TABLES / "start_species_table.csv").set_index("species_id")
    e = pd.read_csv(TABLES / "end_species_table.csv").set_index("species_id")
    p = pd.DataFrame({"species": s.species, "start_method": s.start_source,
                      "end_method": e.end_source}).loc[sorted(ids & set(s.index))]
    p.index.name = "species_id"
    for sid, m in START_METHOD_OVERRIDE.items():
        if sid in p.index:
            p.at[sid, "start_method"] = m
    for sid, m in END_METHOD_OVERRIDE.items():
        if sid in p.index:
            p.at[sid, "end_method"] = m
    return p


# ------------------------------------------------------------------ part: core
def part_core(report: Path) -> int:
    plan = species_plan(report)
    frc = pd.read_csv(FRC_INPUT).set_index("PlantNo")
    fb = pd.read_csv(TABLES / "end_fallback_params.csv").set_index("species_id")
    W = thermal_start.WeatherIndex()
    sf = dict(tuple(pd.read_parquet(FEAT / "start_features.parquet").groupby("species_id")))
    ss = dict(tuple(pd.read_parquet(FEAT / "start_seasonal.parquet").groupby("species_id")))
    pairs = pd.read_parquet(FEAT / "end_pairs.parquet")
    es = dict(tuple(pd.read_parquet(FEAT / "end_seasonal.parquet").groupby("species_id")))
    feats = pd.concat([pd.read_parquet(FEAT / f"tier{t}_features.parquet") for t in (1, 2)])
    KEY = ["species_id", "lat", "lon", "year"]
    rnd = lambda f: f.assign(lat=f.lat.round(5), lon=f.lon.round(5), year=f.year.astype(int))  # noqa: E731
    feats = rnd(feats).drop(columns=["species", "start_doy", "end_doy", "duration", "cell"]).drop_duplicates(KEY)
    clim = dict(tuple(rnd(pairs).merge(feats, on=KEY, how="left").groupby("species_id")))
    pair_cols = {"species_id", "species", "lat", "lon", "year", "start_doy", "end_doy",
                 "duration", "cell", "mfe"}
    out = MODELS / "core"
    out.mkdir(parents=True, exist_ok=True)

    for sid, r in plan.iterrows():
        rec = {"species_id": int(sid), "species": r.species,
               "start_method": r.start_method, "end_method": r.end_method}
        # ---- start
        m = r.start_method
        if m in (FALLBACK, "frc_gdd"):   # FRC's published thermal time (frc_gdd: chosen by override)
            st = pm.ThermalStart(frc.at[sid, "Tbase_start"], frc.at[sid, "SGDD"],
                                 "frc_fallback" if m == FALLBACK else "frc_gdd") \
                if sid in frc.index and pd.notna(frc.at[sid, "SGDD"]) else None
        elif m == "thermal":
            g = sf[sid]
            st = thermal_start_final(g, g.start_doy.to_numpy(float), W)
        elif m == "climate":
            g = sf[sid]
            y = g.start_doy.to_numpy(float)
            f = fit_ridge_topk(g[[c for c in g.columns if c not in sm.META]], y,
                               max(2, min(sm.MAX_FEATURES, len(y) // 5)))
            st = pm.ClimateStart(*f) if f else None
        elif m == "elastic_net":
            g = ss[sid]
            y = g.start_doy.to_numpy(float)
            f = fit_en(g[[c for c in g.columns if c not in sm.SEASONAL_META]], y)
            st = pm.ENStart(*f, cut=int(g.mfd.iloc[0])) if f else None
        elif m == "lstm_mb64":
            st = "LSTM"
        else:
            raise ValueError(m)
        # ---- end
        m = r.end_method
        if m == END_FALLBACK:
            q = fb.loc[sid]
            en = pm.ThermalFloorEnd(q.Tbase, q.r0, q.k, "thermal_floor_fallback")
        else:
            gp = pairs[pairs.species_id == sid]
            y = gp.duration.to_numpy(float)
            lo, hi = 1.0, HI_MARGIN * float(np.max(y))
            if m == "thermal_floor":
                p = thermal_end.fit_full(gp, y, W)
                en = pm.ThermalFloorEnd(p["Tbase"], p["r0"], p["k"]) if p else None
            elif m == "elastic_net":
                g = es[sid]
                f = fit_en(g[[c for c in g.columns if c not in pair_cols]], y)
                en = pm.ENEnd(*f, cut=int(g.mfe.iloc[0]), lo=lo, hi=hi) if f else None
            elif m == "climate":
                g = clim[sid]
                f = fit_ridge_topk(g[[c for c in feats.columns if c not in KEY]], y,
                                   max(2, min(20, len(y) // 5)))
                en = pm.ClimateEnd(*f, lo=lo, hi=hi) if f else None
            elif m == "fixed_median_duration":
                en = pm.FixedEnd(float(np.median(y)))
            elif m == "bounded":
                g = clim[sid]
                x = g.tmean_30.to_numpy(float)
                okx = np.isfinite(x)
                pipe = make_pipeline(StandardScaler(), LinearRegression()).fit(x[okx, None], y[okx])
                en = pm.BoundedEnd(pipe, lo, hi)
            elif m == "lstm_mb64":
                en = "LSTM"
            else:
                raise ValueError(m)
        if st is None or en is None:
            log.warning("species %s: start %s / end %s could not be fitted", sid,
                        "ok" if st is not None else "FAILED", "ok" if en is not None else "FAILED")
        joblib.dump({**rec, "start": st, "end": en}, out / f"{sid}.joblib")
    log.info("core models written for %d species", len(plan))
    return 0


# ------------------------------------------------------------------ part: lstm
def part_lstm(stage: str, device: str, species: list[int] | None, report: Path) -> int:
    plan = species_plan(report)
    col = "start_method" if stage == "start" else "end_method"
    todo = [s for s in plan.index[plan[col] == "lstm_mb64"] if not species or s in species]
    out = MODELS / "lstm"
    out.mkdir(parents=True, exist_ok=True)
    if stage == "start":
        d = pd.read_parquet(FEAT / "start_seasonal.parquet", columns=["species_id", "cell", "year",
                                                                      "mfd", "start_doy"])
        idx = pd.read_parquet(FEAT / "lstm_seq_index.parquet")
        look = {(c, int(y)): int(r) for c, y, r in idx.itertuples(index=False)}
        seq = str(FEAT / "lstm_seq.npy")
    else:
        d = pd.read_parquet(FEAT / "end_pairs.parquet", columns=["species_id", "cell", "year",
                                                                 "start_doy", "duration"])
        idx = pd.read_parquet(FEAT / "lstm_end_seq_index.parquet")
        look = {(c, int(y), int(s)): int(r) for c, y, s, r in idx.itertuples(index=False)}
        seq = str(FEAT / "lstm_end_seq.npy")
    # largest first, so a time-limited job spends its time where it matters
    sizes = d.species_id.value_counts()
    todo.sort(key=lambda s: -sizes.get(s, 0))
    for sid in todo:
        f = out / f"{sid}_{stage}.joblib"
        if f.exists():
            continue
        g = d[d.species_id == sid]
        if stage == "start":
            rows = np.array([look.get((c, int(y)), -1) for c, y in zip(g.cell, g.year)])
            y = g.start_doy.to_numpy(float)
            T, y0, ys = 90 + int(g.mfd.iloc[0]), 1.0, 364.0
        else:
            sd = np.rint(g.start_doy.to_numpy(float)).astype(int)
            rows = np.array([look.get((c, int(y), int(s)), -1) for c, y, s in zip(g.cell, g.year, sd)])
            y = g.duration.to_numpy(float)
            T, y0, ys = 90, 0.0, 90.0
        ok = rows >= 0
        res = pm.train_lstm(seq, rows[ok], y[ok], T, y0, ys, device=device)
        if stage == "end":
            res["clamp"] = (1.0, HI_MARGIN * float(np.max(y)))
        joblib.dump(res, f)
        log.info("LSTM %s species %s: %d rows, T=%d, redraws %d", stage, sid, res["n_train"], T,
                 res["redraws"])
    return 0


# ------------------------------------------------------------------ part: assemble
def part_assemble() -> int:
    rows = []
    for f in sorted((MODELS / "core").glob("*.joblib")):
        m = joblib.load(f)
        sid = m["species_id"]
        for stage in ("start", "end"):
            if isinstance(m[stage], str) and m[stage] == "LSTM":
                lf = MODELS / "lstm" / f"{sid}_{stage}.joblib"
                if not lf.exists():
                    raise FileNotFoundError(f"{lf} missing -- run --part lstm --stage {stage}")
                r = joblib.load(lf)
                args = (r["state"], r["lo"], r["span"], r["const"], r["T"], r["y0"], r["yscale"])
                m[stage] = pm.LSTMStart(*args) if stage == "start" else pm.LSTMEnd(*args, *r["clamp"])
        m["cap_end_doy"] = int(CAP_OVERRIDE.get(sid, YEAR_END))
        joblib.dump(m, MODELS / f"{sid}.joblib")
        st, en = m["start"], m["end"]
        rows.append({"species_id": sid, "species": m["species"],
                     "start_method": m["start_method"], "end_method": m["end_method"],
                     "start_fitted": st is not None, "end_fitted": en is not None,
                     "cap_end_doy": m["cap_end_doy"],
                     "start_base": getattr(st, "base", np.nan),
                     "start_threshold": getattr(st, "threshold", np.nan),
                     "end_tbase": getattr(en, "tbase", np.nan), "end_r0": getattr(en, "r0", np.nan),
                     "end_k": getattr(en, "k", np.nan), "end_clamp_hi": getattr(en, "clamp_hi", np.nan),
                     "file": f"{sid}.joblib"})
    reg = pd.DataFrame(rows)
    reg.to_csv(MODELS / "phenology_registry.csv", index=False)
    log.info("registry: %d species; start fitted %d, end fitted %d", len(reg),
             int(reg.start_fitted.sum()), int(reg.end_fitted.sum()))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--part", choices=("core", "lstm", "assemble"), required=True)
    ap.add_argument("--stage", choices=("start", "end"))
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--species", type=int, nargs="+")
    ap.add_argument("--species-from", type=Path, default=COMPOSITION_REPORT,
                    help="habitat composition report (column species_id) of build/habitats/15_composition_report.py")
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    if a.part == "core":
        return part_core(a.species_from)
    if a.part == "lstm":
        return part_lstm(a.stage, a.device, a.species, a.species_from)
    return part_assemble()


if __name__ == "__main__":
    raise SystemExit(main())
