"""Thermal-time START model, inverted against the daily weather series.

Weather comes from the consolidated daily table (05_consolidate_weather.py),
loaded once and indexed in memory by `WeatherIndex`; the end models
(thermal_end.py) use the same index.

The accumulation is walked day by day, as in the FRC method:

    threshold = median over the TRAINING fold of the GDD accumulated from Jan 1
                to each observation's own observed start day
    prediction = the first day the test observation's own accumulation reaches
                 that threshold

The base temperature is chosen per species by out-of-sample RMSE over a candidate
sweep, mirroring the FRC selection procedure.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P

BASES = (0, 2, 5, 7, 10)
CONSOLIDATED = P.FEATURES / "weather_daily_consolidated.parquet"


class WeatherIndex:
    """The consolidated daily weather, loaded once and indexed by (cell, year).

    Cumulative GDD is computed lazily per
    (cell, year, base) and memoised, so each site-year is accumulated at most
    once per base for the whole run rather than once per species per fold.
    """

    def __init__(self, path: Path | None = None):
        self.path = Path(path) if path else CONSOLIDATED
        if not self.path.exists():
            raise FileNotFoundError(
                f"{self.path} missing -- run 05_consolidate_weather.py first")
        df = pd.read_parquet(self.path)
        df = df.sort_values(["cell", "year", "doy"])
        self._doy: dict[tuple[str, int], np.ndarray] = {}
        self._tmean: dict[tuple[str, int], np.ndarray] = {}
        for (cid, yr), g in df.groupby(["cell", "year"], observed=True):
            key = (str(cid), int(yr))
            self._doy[key] = g["doy"].to_numpy()
            self._tmean[key] = g["tmean"].to_numpy(dtype=float)
        self._acc: dict[tuple[str, int, float], tuple[np.ndarray, np.ndarray]] = {}

    def series(self, cid: str, year: int, base: float):
        """(doy, cumulative GDD from Jan 1) for one site-year, or None."""
        k = (str(cid), int(year))
        ak = (k[0], k[1], float(base))
        hit = self._acc.get(ak)
        if hit is not None:
            return hit
        t = self._tmean.get(k)
        if t is None:
            return None
        acc = (self._doy[k], np.cumsum(np.clip(t - base, 0.0, None)))
        self._acc[ak] = acc
        return acc

    def daily(self, cid: str, year: int):
        """(doy, daily mean temperature) for one site-year, or None."""
        k = (str(cid), int(year))
        t = self._tmean.get(k)
        return None if t is None else (self._doy[k], t)


def fit_predict(g: pd.DataFrame, y: np.ndarray, folds, weather: WeatherIndex
                ) -> tuple[np.ndarray, dict]:
    """Out-of-sample thermal-time start predictions for one species.

    Predictions are NaN where the threshold is never reached within the year --
    a real failure mode of thermal time, counted rather than hidden.
    """
    n = len(y)
    cells = g["cell"].to_numpy()
    years = g["year"].to_numpy(dtype=int)
    best = (np.inf, None, {})

    for base in BASES:
        b = float(base)
        series = {}
        for i in range(n):
            r = weather.series(cells[i], years[i], b)
            if r is not None:
                series[i] = r
        if not series:
            continue

        reached = np.full(n, np.nan)
        for i, (doy, acc) in series.items():
            j = int(np.searchsorted(doy, y[i]))
            reached[i] = float(acc[min(j, len(acc) - 1)])
        if not np.isfinite(reached).any():
            continue

        pred = np.full(n, np.nan)
        for tr, te in folds:
            vals = reached[tr][np.isfinite(reached[tr])]
            if len(vals) < 3:
                continue
            thr = float(np.median(vals))
            for i in np.nonzero(te)[0]:
                r = series.get(i)
                if r is None:
                    continue
                doy, acc = r
                j = int(np.searchsorted(acc, thr))
                if j < len(acc):
                    pred[i] = float(doy[j])

        ok = np.isfinite(pred) & np.isfinite(y)
        if ok.sum() < 5:
            continue
        rmse = float(np.sqrt(np.mean((y[ok] - pred[ok]) ** 2)))
        if rmse < best[0]:
            best = (rmse, pred.copy(),
                    {"base": base,
                     "threshold": float(np.nanmedian(reached)),
                     "n_predicted": int(np.isfinite(pred).sum()),
                     "n_never_reached": int((~np.isfinite(pred)).sum())})

    if best[1] is None:
        return np.full(n, np.nan), {}
    return best[1], best[2]
