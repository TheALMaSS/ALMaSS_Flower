"""
Deployable flowering phenology models, and the weather they run on.

One place for everything the flower resource generator needs to predict a species'
flowering START and END from an ALMaSS weather file:

  Wx            the ALMaSS .pre weather as daily features, laid out exactly as the
                training features were (same variables, same units), plus the 21
                hourly-derived daily series the LSTMs use. Years are 365 days (ALMaSS
                drops 29 February); the block wraps, so the first year's previous
                autumn is the last year's.
  *Start / *End one class per method, each with `predict(...)`. Feature code is not
                re-implemented: it is imported from the scripts that built the
                training features (03, 04, 06, 07), so a model sees in simulation
                exactly what it saw in training.
  train_lstm    full-data version of the LSTM trainer in 08_lstm_cv.py.

The fitted models (phenology/models/<species_id>.joblib) are pickled against this
module: keep its name (phen_models), its class names and their attributes. Put this
folder on sys.path before loading them.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
K = 273.15
DAYS = 365


def _load(name: str, file: str):
    spec = importlib.util.spec_from_file_location(name, HERE / file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


feat_pairs = _load("feat_pairs", "03_build_features.py")                # start-anchored (end) features
feat_start = _load("feat_start", "04_build_start_features.py")          # calendar-anchored start features
feat_seasonal = _load("feat_seasonal", "06_build_seasonal_features.py")  # seasonal elastic-net features
feat_lstm = _load("feat_lstm", "07_build_lstm_sequences.py")            # LSTM daily series


# ----------------------------------------------------------------------------- weather
class Wx:
    """An ALMaSS .pre file as the daily and hourly-derived features the models use."""

    def __init__(self, pre_path: str | Path):
        h = pd.read_csv(pre_path, sep="\t", skiprows=2)
        h = h[~((h.month == 2) & (h.day == 29))].reset_index(drop=True)
        years = sorted(h.year.unique())
        per_year = h.groupby("year").size()
        if (per_year != DAYS * 24).any():
            raise ValueError(f"expected {DAYS * 24} hourly rows per year, got {per_year.to_dict()}")
        if "soiltemp2" not in h or "soilwater2" not in h:
            raise ValueError("the .pre file needs soil layer 2 (15-column format)")
        self.years = [int(y) for y in years]

        t = h.mean_temp.to_numpy(float)
        td = t - (100.0 - h.humidity.to_numpy(float)) / 5.0          # .pre stores 100 - 5(T - Td)
        es = 6.112 * np.exp(17.62 * t / (243.12 + t))
        ea = 6.112 * np.exp(17.62 * td / (243.12 + td))
        h = h.assign(vpd=np.clip(es - ea, 0, None), td=td)
        g = h.groupby(["year", "month", "day"], sort=True)
        d = pd.DataFrame({
            "tmean": g.mean_temp.mean(), "tmax": g.mean_temp.max(), "tmin": g.mean_temp.min(),
            "vpd_mean": g.vpd.mean(), "vpd_max": g.vpd.max(),
            "precip": g.precip.sum(),
            "rad": g.radiation.sum() * 3600.0 / 1e6,                   # W/m2 hourly -> MJ/m2/day
            "snow": g.snowdepth.mean(),                                # mm, as the training store
            "soilt1": g.soiltemp.mean(), "soilt2": g.soiltemp2.mean(),
            "soilw1": g.soilwater.mean(), "soilw2": g.soilwater2.mean(),
            "wind": g.wind_speed.mean(),
        }).reset_index()
        d["doy"] = d.groupby("year").cumcount() + 1                    # 1..365
        self.daily = self._wrap(d)

        # Hourly-derived LSTM series, via the exact training aggregation (07).
        hh = pd.DataFrame({
            "valid_time": pd.to_datetime(dict(year=h.year, month=h.month, day=h.day, hour=h.hour)),
            "t2m": t + K, "d2m": td + K,
            "ssrd": h.radiation.to_numpy(float) * 3600.0,             # back to hourly J/m2
            "sde": h.snowdepth.to_numpy(float) / 1000.0})             # back to m
        ls = feat_lstm.daily_series(hh).reset_index()
        ls["year"] = pd.to_datetime(ls["date"]).dt.year
        ls = ls.drop(columns="date")
        self.lstm = {}
        for y, grp in ls.groupby("year"):
            arr = grp.drop(columns="year").to_numpy(np.float32)
            if len(arr) != DAYS:
                raise ValueError(f"LSTM daily series for {y}: {len(arr)} days")
            self.lstm[int(y)] = arr
        first, last = self.years[0], self.years[-1]
        self.lstm[first - 1] = self.lstm[last]
        self.lstm[last + 1] = self.lstm[first]

    def _wrap(self, d: pd.DataFrame) -> pd.DataFrame:
        first, last = self.years[0], self.years[-1]
        before = d[d.year == last].assign(year=first - 1)
        after = d[d.year == first].assign(year=last + 1)
        return pd.concat([before, d, after], ignore_index=True)

    def year(self, y: int) -> pd.DataFrame:
        return self.daily[self.daily.year == y]

    def tmean_from(self, y: int, start_doy: int, n: int) -> np.ndarray:
        """Daily mean temperature for n days from start_doy of year y (runs into y + 1)."""
        a = np.concatenate([self.year(y).tmean.to_numpy(), self.year(y + 1).tmean.to_numpy()])
        return a[start_doy - 1: start_doy - 1 + n]


# ------------------------------------------------------------------ feature helpers
def seasonal_features(wx: Wx, y: int, cut: int) -> dict:
    """The seasonal elastic-net features (06_build_seasonal_features) for one year."""
    row = {}
    prev = wx.year(y - 1)
    s = prev[prev.month >= 10]
    f = feat_seasonal.metrics(s.tmax.to_numpy(), s.tmin.to_numpy(), s.tmean.to_numpy(),
                    s.snow.to_numpy(), s.precip.to_numpy())
    row.update({f"{m}_autumn_PY": v for m, v in f.items()})
    cur = wx.year(y)
    for season, (months, start) in feat_seasonal.FY_SEASONS.items():
        if start > cut:
            continue
        s = cur[cur.month.isin(months) & (cur.doy < cut)]
        f = feat_seasonal.metrics(s.tmax.to_numpy(), s.tmin.to_numpy(), s.tmean.to_numpy(),
                        s.snow.to_numpy(), s.precip.to_numpy())
        row.update({f"{m}_{season}": v for m, v in f.items()})
    return row


def _impute_predict(pipe, cols, med, keep, feats: dict) -> float:
    x = np.array([feats.get(c, np.nan) for c in cols], float)
    x = np.where(np.isfinite(x), x, med)
    return float(pipe.predict(x[keep][None, :])[0])


# ------------------------------------------------------------------ start models
class ThermalStart:
    """Start = first day cumulative degree-days from 1 January reach the threshold.
    Used for our `thermal` method and for FRC's fallback (SGDD, Tbase_start)."""
    method = "thermal"

    def __init__(self, base: float, threshold: float, method: str = "thermal"):
        self.base, self.threshold, self.method = float(base), float(threshold), method

    def predict(self, wx: Wx, y: int) -> float:
        acc = np.cumsum(np.clip(wx.year(y).tmean.to_numpy() - self.base, 0.0, None))
        j = int(np.searchsorted(acc, self.threshold))
        return float(j + 1) if j < DAYS else np.nan


class ClimateStart:
    """Ridge on calendar-anchored features (04). A feature whose cut-off falls on or
    after the observed start was blanked in training; in simulation the start is
    unknown, so predict, blank the windows at/after the prediction, repeat until stable."""
    method = "climate"

    def __init__(self, pipe, cols, med, keep):
        self.pipe, self.cols, self.med, self.keep = pipe, list(cols), np.asarray(med), np.asarray(keep)

    def predict(self, wx: Wx, y: int, max_iter: int = 20) -> float:
        base = feat_start.features_for(wx.daily, y)
        if not base:
            return np.nan
        p = _impute_predict(self.pipe, self.cols, self.med, self.keep, base)
        seen = []
        for _ in range(max_iter):
            masked = feat_start.mask_future(pd.DataFrame([{**base, "start_doy": round(p)}])).iloc[0].to_dict()
            q = _impute_predict(self.pipe, self.cols, self.med, self.keep, masked)
            if abs(q - p) < 0.5 or round(q) in seen:
                return q
            seen.append(round(q))
            p = q
        return p


class ENStart:
    """Elastic net on seasonal metrics cut at the species' mean start day."""
    method = "elastic_net"

    def __init__(self, pipe, cols, med, keep, cut):
        self.pipe, self.cols, self.med, self.keep, self.cut = pipe, list(cols), np.asarray(med), \
            np.asarray(keep), int(cut)

    def predict(self, wx: Wx, y: int) -> float:
        return _impute_predict(self.pipe, self.cols, self.med, self.keep,
                               seasonal_features(wx, y, self.cut))


class _LSTMBase:
    def __init__(self, state: dict, lo, span, const, T: int, y0: float, yscale: float):
        self.state = {k: np.asarray(v) for k, v in state.items()}
        self.lo, self.span, self.const = np.asarray(lo), np.asarray(span), np.asarray(const)
        self.T, self.y0, self.yscale = int(T), float(y0), float(yscale)
        self._net = None

    def _model(self):
        if self._net is None:
            import torch
            torch.set_num_threads(4)          # inference only; keep a shared node usable
            net = lstm_net(len(self.lo))
            net.load_state_dict({k: torch.from_numpy(v) for k, v in self.state.items()})
            net.eval()
            self._net = net
        return self._net

    def _run(self, seq: np.ndarray) -> float:
        import torch
        if seq.shape[0] != self.T or not np.isfinite(seq).all():
            return np.nan
        x = (seq - self.lo) / self.span
        x[..., self.const] = 0.0
        x = np.clip(x, 0.0, 1.0).astype(np.float32)
        with torch.no_grad():
            p = float(self._model()(torch.from_numpy(x[None])).numpy().reshape(-1)[0])
        return p * self.yscale + self.y0


class LSTMStart(_LSTMBase):
    """LSTM start: 21 daily series from 2 October of the previous year,
    90 + MFD days (the first 91 are 2 Oct-31 Dec of a 365-day year)."""
    method = "lstm_mb64"

    def predict(self, wx: Wx, y: int) -> float:
        seq = np.concatenate([wx.lstm[y - 1][274:], wx.lstm[y]])[: self.T]
        return self._run(seq)


# -------------------------------------------------------------------- end models
# Each predicts the flowering DURATION in days from a given start day.
class ThermalFloorEnd:
    """Degree-days with a minimum ageing rate: each day adds r0 + k * max(T - Tbase, 0);
    flowering ends when the sum reaches 1 (duration = that day's index + 1)."""
    method = "thermal_floor"

    def __init__(self, tbase: float, r0: float, k: float, method: str = "thermal_floor"):
        self.tbase, self.r0, self.k, self.method = float(tbase), float(r0), float(k), method

    def predict(self, wx: Wx, y: int, start: int) -> float:
        T = wx.tmean_from(y, start, DAYS)
        prog = self.r0 * np.arange(1, len(T) + 1) + self.k * np.cumsum(np.clip(T - self.tbase, 0, None))
        hit = np.nonzero(prog >= 1.0)[0]
        return float(hit[0] + 1) if len(hit) else np.nan


class FixedEnd:
    """A constant duration (the species' median observed duration), whatever the weather."""
    method = "fixed_median_duration"

    def __init__(self, duration: float):
        self.duration = float(duration)

    def predict(self, wx: Wx, y: int, start: int) -> float:
        return self.duration


class _ClampedEnd:
    # Named clamp_* so they cannot collide with the LSTM's per-feature scaling (lo/span).
    def __init__(self, lo: float, hi: float):
        self.clamp_lo, self.clamp_hi = float(lo), float(hi)

    def _clamp(self, v: float) -> float:
        return float(np.clip(v, self.clamp_lo, self.clamp_hi)) if np.isfinite(v) else np.nan


class ENEnd(_ClampedEnd):
    """Elastic net end: seasonal metrics cut at the species' mean END day."""
    method = "elastic_net"

    def __init__(self, pipe, cols, med, keep, cut, lo, hi):
        super().__init__(lo, hi)
        self.pipe, self.cols, self.med, self.keep, self.cut = pipe, list(cols), np.asarray(med), \
            np.asarray(keep), int(cut)

    def predict(self, wx: Wx, y: int, start: int) -> float:
        return self._clamp(_impute_predict(self.pipe, self.cols, self.med, self.keep,
                                           seasonal_features(wx, y, self.cut)))


class ClimateEnd(_ClampedEnd):
    """Ridge on start-anchored weather (03 features_for_pair)."""
    method = "climate"

    def __init__(self, pipe, cols, med, keep, lo, hi):
        super().__init__(lo, hi)
        self.pipe, self.cols, self.med, self.keep = pipe, list(cols), np.asarray(med), np.asarray(keep)

    def predict(self, wx: Wx, y: int, start: int) -> float:
        f = feat_pairs.features_for_pair(wx.daily, y, int(start))
        return self._clamp(_impute_predict(self.pipe, self.cols, self.med, self.keep, f)) if f else np.nan


class BoundedEnd(_ClampedEnd):
    """Linear in the mean temperature of the 30 days after the start (same-year window)."""
    method = "bounded"

    def __init__(self, pipe, lo, hi):
        super().__init__(lo, hi)
        self.pipe = pipe

    def predict(self, wx: Wx, y: int, start: int) -> float:
        f = feat_pairs.features_for_pair(wx.daily, y, int(start))
        t = f.get("tmean_30", np.nan) if f else np.nan
        return self._clamp(float(self.pipe.predict([[t]])[0])) if np.isfinite(t) else np.nan


class LSTMEnd(_LSTMBase, _ClampedEnd):
    """LSTM end: the 90 days from the start day -> duration."""
    method = "lstm_mb64"

    def __init__(self, state, lo_f, span, const, T, y0, yscale, lo, hi):
        _LSTMBase.__init__(self, state, lo_f, span, const, T, y0, yscale)
        _ClampedEnd.__init__(self, lo, hi)

    def predict(self, wx: Wx, y: int, start: int) -> float:
        seq = np.concatenate([wx.lstm[y], wx.lstm[y + 1]])[int(start) - 1: int(start) - 1 + self.T]
        return self._clamp(self._run(seq))


# ------------------------------------------------------------------------ LSTM net
def lstm_net(n_features: int, hidden: int = 64, layers: int = 2):
    import torch
    from torch import nn

    class LSTMModel(nn.Module):
        def __init__(self):
            super().__init__()
            self.lstm = nn.LSTM(n_features, hidden, layers, batch_first=True)
            self.fc = nn.Linear(hidden, 1)
            self.relu = nn.ReLU()

        def forward(self, x):
            out, _ = self.lstm(x)
            return self.relu(self.fc(out[:, -1, :])).squeeze(-1)
    return LSTMModel()


def train_lstm(seq_path: str, rows: np.ndarray, y: np.ndarray, T: int, y0: float, yscale: float,
               device: str = "cpu", batch_size: int = 64, epochs: int = 60, lr: float = 1e-3,
               seed: int = 42, max_redraws: int = 50) -> dict:
    """Full-data LSTM, exactly as 08_lstm_cv.py trains one fold (mini-batch 64,
    60 epochs, Adam 1e-3, L1 loss, min-max scaling, dead-ReLU initialisations redrawn)."""
    import torch
    torch.set_num_threads(1)
    dev = torch.device(device)
    seq = np.load(seq_path, mmap_mode="r")
    uniq, inv = np.unique(rows, return_inverse=True)
    X = np.asarray(seq[uniq, :T], dtype=np.float32)
    ok = np.isfinite(X).all(axis=(1, 2))
    remap = -np.ones(len(uniq), np.int64)
    remap[ok] = np.arange(ok.sum())
    keep = ok[inv]
    X, inv, y = X[ok], remap[inv[keep]], np.asarray(y, float)[keep]
    lo, hi = X.min(axis=(0, 1)), X.max(axis=(0, 1))
    span = np.where(hi > lo, hi - lo, 1.0)
    const = ~(hi > lo)
    Xs = (X - lo) / span
    Xs[..., const] = 0.0
    Xs = torch.from_numpy(np.clip(Xs, 0, 1).astype(np.float32)).to(dev)
    ys = torch.from_numpy(((y - y0) / yscale).astype(np.float32)).to(dev)
    n = len(y)
    probe = Xs[: min(len(Xs), 2048)]
    redraws = 0
    while True:
        torch.manual_seed(seed + 1000 * redraws)
        net = lstm_net(X.shape[2]).to(dev)
        with torch.no_grad():
            if (net(probe) > 0).any() or redraws >= max_redraws:
                break
        redraws += 1
    opt = torch.optim.Adam(net.parameters(), lr=lr)
    rng = np.random.default_rng(seed)
    net.train()
    for _ in range(epochs):
        perm = rng.permutation(n)
        for a in range(0, n, batch_size):
            b = perm[a:a + batch_size]
            opt.zero_grad()
            p = net(Xs[torch.as_tensor(inv[b], device=dev)])
            loss = (p - ys[torch.as_tensor(b, device=dev)]).abs().mean()
            loss.backward()
            opt.step()
    state = {k: v.detach().cpu().numpy() for k, v in net.state_dict().items()}
    return {"state": state, "lo": lo, "span": span, "const": const, "T": T, "y0": y0,
            "yscale": yscale, "n_train": n, "redraws": redraws}
