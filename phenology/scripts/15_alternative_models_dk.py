"""
What the alternative start / end methods would predict on Danish weather, for the
species whose chosen model lands far from the observations in DK.

For each species it refits every start method (thermal, climate, elastic_net, FRC
GDD) and every end method (thermal_floor, elastic_net, climate, bounded, the
thermal_floor fallback, and a fixed median duration) on the same data as
13_fit_final_models.py, then runs them on a random sample of Danish landscape
weather files. End alternatives are driven by the species' CURRENT start model, so
only the end changes. The end cap is not applied here: the question is what each
model itself predicts. This table is the basis of the per-species overrides in
13_fit_final_models.py.

Species: |start or end offset| > 30 d in the timing check of the generated flower
tables (check_species_timing.csv of python -m almass_flower.checks), plus every species
on an elastic_net end model.

Config keys: frc_data_root, work_dir, era5_pre_dir (or --pre-dir).

Output
    <work_dir>/phenology/tables/dk_alternative_models.csv   one row per species x stage x method

Usage
    python 15_alternative_models_dk.py --timing <check_species_timing.csv> [--n-landscapes 30]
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

from almass_flower import config

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("fit_final", HERE / "13_fit_final_models.py")
ffm = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ffm)
pm, sm = ffm.pm, ffm.sm

OUT = ffm.TABLES / "dk_alternative_models.csv"

log = logging.getLogger("alt_dk")


def load_inputs():
    W = ffm.thermal_start.WeatherIndex()
    sf = dict(tuple(pd.read_parquet(ffm.FEAT / "start_features.parquet").groupby("species_id")))
    ss = dict(tuple(pd.read_parquet(ffm.FEAT / "start_seasonal.parquet").groupby("species_id")))
    pairs = pd.read_parquet(ffm.FEAT / "end_pairs.parquet")
    es = dict(tuple(pd.read_parquet(ffm.FEAT / "end_seasonal.parquet").groupby("species_id")))
    feats = pd.concat([pd.read_parquet(ffm.FEAT / f"tier{t}_features.parquet") for t in (1, 2)])
    KEY = ["species_id", "lat", "lon", "year"]
    rnd = lambda f: f.assign(lat=f.lat.round(5), lon=f.lon.round(5), year=f.year.astype(int))  # noqa: E731
    feats = rnd(feats).drop(columns=["species", "start_doy", "end_doy", "duration", "cell"]).drop_duplicates(KEY)
    clim = dict(tuple(rnd(pairs).merge(feats, on=KEY, how="left").groupby("species_id")))
    return dict(W=W, sf=sf, ss=ss, pairs=pairs, es=es, feats=feats, KEY=KEY, clim=clim,
                frc=pd.read_csv(ffm.FRC_INPUT).set_index("PlantNo"),
                fb=pd.read_csv(ffm.TABLES / "end_fallback_params.csv").set_index("species_id"))


def start_alternatives(sid, d) -> dict:
    out = {}
    if sid in d["frc"].index and pd.notna(d["frc"].at[sid, "SGDD"]):
        out["frc_gdd"] = pm.ThermalStart(d["frc"].at[sid, "Tbase_start"], d["frc"].at[sid, "SGDD"], "frc")
    if sid in d["sf"]:
        g = d["sf"][sid]
        y = g.start_doy.to_numpy(float)
        out["thermal"] = ffm.thermal_start_final(g, y, d["W"])
        f = ffm.fit_ridge_topk(g[[c for c in g.columns if c not in sm.META]], y,
                               max(2, min(sm.MAX_FEATURES, len(y) // 5)))
        out["climate"] = pm.ClimateStart(*f) if f else None
    if sid in d["ss"]:
        g = d["ss"][sid]
        f = ffm.fit_en(g[[c for c in g.columns if c not in sm.SEASONAL_META]], g.start_doy.to_numpy(float))
        out["elastic_net"] = pm.ENStart(*f, cut=int(g.mfd.iloc[0])) if f else None
    return {k: v for k, v in out.items() if v is not None}


class FixedEnd:
    def __init__(self, dur):
        self.dur = dur

    def predict(self, wx, y, start):
        return self.dur


def end_alternatives(sid, d) -> dict:
    out = {}
    if sid in d["fb"].index:
        q = d["fb"].loc[sid]
        out["thermal_floor_fallback"] = pm.ThermalFloorEnd(q.Tbase, q.r0, q.k, "fb")
    gp = d["pairs"][d["pairs"].species_id == sid]
    if len(gp) == 0:
        return out
    y = gp.duration.to_numpy(float)
    out["fixed_median_duration"] = FixedEnd(float(np.median(y)))
    if len(gp) < 5:
        return out
    lo, hi = 1.0, ffm.HI_MARGIN * float(np.max(y))
    p = ffm.thermal_end.fit_full(gp, y, d["W"])
    if p:
        out["thermal_floor"] = pm.ThermalFloorEnd(p["Tbase"], p["r0"], p["k"])
    pair_cols = {"species_id", "species", "lat", "lon", "year", "start_doy", "end_doy", "duration", "cell", "mfe"}
    if sid in d["es"]:
        g = d["es"][sid]
        f = ffm.fit_en(g[[c for c in g.columns if c not in pair_cols]], y)
        if f:
            out["elastic_net"] = pm.ENEnd(*f, cut=int(g.mfe.iloc[0]), lo=lo, hi=hi)
    g = d["clim"][sid]
    f = ffm.fit_ridge_topk(g[[c for c in d["feats"].columns if c not in d["KEY"]]], y,
                           max(2, min(20, len(y) // 5)))
    if f:
        out["climate"] = pm.ClimateEnd(*f, lo=lo, hi=hi)
    x = g.tmean_30.to_numpy(float)
    ok = np.isfinite(x)
    if ok.sum() >= 3:
        pipe = ffm.make_pipeline(ffm.StandardScaler(), ffm.LinearRegression()).fit(x[ok, None], y[ok])
        out["bounded"] = pm.BoundedEnd(pipe, lo, hi)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--timing", type=Path, required=True,
                    help="check_species_timing.csv of python -m almass_flower.checks")
    ap.add_argument("--pre-dir", type=Path, default=config.path("era5_pre_dir"),
                    help="folder of ALMaSS weather files <landscape>_era5.pre")
    ap.add_argument("--models", type=Path, default=config.MODELS,
                    help="folder of the current <species_id>.joblib models")
    ap.add_argument("--n-landscapes", type=int, default=30)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    warnings.filterwarnings("ignore")

    tim = pd.read_csv(a.timing).set_index("species_id")
    pick = tim[(tim.start_offset.abs() > 30) | (tim.end_offset.abs() > 30) | (tim.end_method == "elastic_net")]
    pres = sorted(a.pre_dir.glob("*_era5.pre"))
    rng = np.random.default_rng(42)
    pres = [pres[i] for i in sorted(rng.choice(len(pres), a.n_landscapes, replace=False))]
    log.info("%d species, %d landscapes", len(pick), len(pres))
    wxs = [pm.Wx(p) for p in pres]
    d = load_inputs()
    cs = pd.read_csv(ffm.TABLES / "start_model_comparison.csv")
    ce = pd.read_csv(ffm.TABLES / "end_model_comparison.csv")

    rows = []
    for sid, t in pick.iterrows():
        cur = joblib.load(a.models / f"{sid}.joblib")
        base = dict(species_id=sid, name=t["name"], obs_start=t.obs_start, obs_end=t.obs_end,
                    ref=t.ref, cap_end_doy=cur["cap_end_doy"])
        # start
        alts = {"CURRENT " + cur["start_method"]: cur["start"], **start_alternatives(sid, d)}
        cur_starts = {}
        for m, st in alts.items():
            v = []
            for i, wx in enumerate(wxs):
                for y in wx.years:
                    s = st.predict(wx, y)
                    v.append(s)
                    if m.startswith("CURRENT"):
                        cur_starts[(i, y)] = s
            v = np.array(v, float)
            cv = cs[(cs.species_id == sid) & (cs.method == m.replace("CURRENT ", ""))]
            rows.append({**base, "stage": "start", "method": m,
                         "n_train": int(cv.n.iloc[0]) if len(cv) else None,
                         "cv_rmse": float(cv.rmse.iloc[0]) if len(cv) else np.nan,
                         "dk_median": np.nanmedian(v), "dk_offset": np.nanmedian(v) - t.obs_start,
                         "share_not_reached": float(np.mean(~np.isfinite(v)))})
        # end, from the current start
        alts = {"CURRENT " + cur["end_method"]: cur["end"], **end_alternatives(sid, d)}
        for m, en in alts.items():
            e = []
            for (i, y), s in cur_starts.items():
                if not np.isfinite(s):
                    continue
                s = int(np.clip(round(s), 1, 365))
                dur = en.predict(wxs[i], y, s)
                e.append(s + dur if np.isfinite(dur) else np.nan)
            e = np.array(e, float)
            cv = ce[(ce.species_id == sid) & (ce.method == m.replace("CURRENT ", ""))]
            rows.append({**base, "stage": "end", "method": m,
                         "cv_rmse": float(cv.end_rmse_predstart.iloc[0]) if len(cv) else np.nan,
                         "n_train": int(cv.n.iloc[0]) if len(cv) else None,
                         "dk_median": np.nanmedian(e), "dk_offset": np.nanmedian(e) - t.obs_end,
                         "share_after_nov": float(np.nanmean(e > 334)),
                         "share_not_reached": float(np.mean(~np.isfinite(e)))})
        log.info("  %s done", t["name"])
    r = pd.DataFrame(rows)
    r.to_csv(OUT, index=False)
    log.info("wrote %s", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
