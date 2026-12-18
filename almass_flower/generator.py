#!/usr/bin/env python3
"""
Daily habitat flower resource table for ALMaSS.

For every habitat curve and every day of the weather file, the table gives the nectar, nectar sugar and pollen per m²,
the pollen quality for three bees, and the number of open floral units per m². ALMaSS reads it at start-up
(MAP_FLOWER_RESOURCE_FILE) and serves each habitat polygon its curve's value of the day.

Per habitat curve and weather day:
  1. Flowering window of every species in every weather year from the species' own phenology models (start and end
     models chosen per species; see phenology/), predicted on the same ALMaSS weather file, then corrected by the
     per-species window rules (data/phenology/window_rules.csv).
  2. The season total of nectar, sugar and pollen per floral unit (data/production/species_production.csv) is spread
     over the window by a beta(2.61, 2.61) curve: each day takes the integral of the density over that day, so the
     season total is unchanged and about 15 / 70 / 15 % fall in the first, middle and last part of the window.
  3. The species are stacked with their floral units per m² in the habitat (data/habitats/habitat_stacks_DK.csv).

Output: one CSV with the columns curve, day, nectar_qty, nectar_qual (sugar), pollen_qty, pollen_qual_honeybee,
pollen_qual_osmia, pollen_qual_bumblebee, flower_num, keyed by the weather-day index (the same wrap ALMaSS uses).
Quantities are mg per m² per day.

Phenology
  * start = the species' start model for the year; end = start + its end model's duration (predicted from that start
    on the same weather).
  * End cap: the model file's cap_end_doy, the year end (DOY 365) except where a species has its own cap. A start the
    model cannot place (thermal time not reached) or a start at or after the cap means no flowering that year.
  * Species without a phenology model produce nothing, unless they use another species' model: the congeners in
    PHENOLOGY_PROXY, or the carrier named in the production file (column phenology_model_of; e.g. garden taxa take a
    modelled species with the same flowering months).
  * Weather is used as ALMaSS uses it: 365-day years, and the block wraps, so the first year's previous autumn (needed
    by the elastic-net and LSTM start models) is the last year's.

Pollen quality
  Each species carries a pollen preference score per bee (0-3; honeybee = Apis mellifera, osmia = Osmia bicornis,
  bumblebee = Bombus terrestris): the sum of three 0/1 criteria (recorded visits, protein:lipid ratio in the bee's
  preferred range, K:Na below the mean of the plants the bee visits). A habitat's daily pollen quality for a bee is the
  pollen-weighted mean score of the species flowering that day (weights = floral units × daily pollen). Species
  without a score (-1) are left out of the mean; if no scored species has pollen that day, the quality is 0. The 0-3
  scale is kept because ALMaSS's honeybee stores pollen quality as an integer.

Open flowers (flower_num)
  Floral units open per m² on the day, summed over the curve's species that give nectar or pollen (floral units as in
  the production file: floret, capitulum or flower). The daily opening share is the same beta curve that spreads
  nectar and pollen; a flower stays open for the species' longevity L days (data/longevity/flower_longevity.csv), so
  open(d) = floral units × the sum of the opening shares of days d-L+1..d (a fractional last day counts with its
  fraction), cut at the window end. Species without a longevity value take 3.0 days, the median of the longevity
  database.

Usage
  python -m almass_flower.generator --era5 DK_ID300_era5.pre --out flower_resource_DK_ID300.csv
All other inputs default to the files in this repository.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from almass_flower import config

DATA = config.DATA
DEFAULT_STACKS = DATA / "habitats" / "habitat_stacks_DK.csv"
DEFAULT_PRODUCTION = DATA / "production" / "species_production.csv"
DEFAULT_LONGEVITY = DATA / "longevity" / "flower_longevity.csv"
DEFAULT_WINDOW_RULES = DATA / "phenology" / "window_rules.csv"
DEFAULT_MODELS = config.MODELS

SHAPE = (2.61, 2.61)            # beta shape of flowering over the window
LONGEVITY_DEFAULT = 3.0         # days; median flower longevity of the database
DAYS_PER_YEAR = 365             # ALMaSS uses 365-day years, no leap
QUAL_SPECIES = ["honeybee", "osmia", "bumblebee"]
# species without a phenology model -> congener whose model gives their flowering window
PHENOLOGY_PROXY = {804: 104,    # Fragaria x ananassa -> Fragaria vesca
                   249: 245,    # Ribes uva-crispa -> Ribes nigrum
                   247: 245,    # Ribes sanguineum -> Ribes nigrum
                   1033: 93,    # Euphorbia peplus -> Euphorbia cyparissias
                   1025: 93,    # Euphorbia amygdaloides -> Euphorbia cyparissias
                   1031: 93,    # Euphorbia helioscopia -> Euphorbia cyparissias
                   826: 311,    # Trifolium campestre -> Trifolium repens
                   1104: 643,   # Sonchus oleraceus -> Sonchus arvensis
                   302: 747}    # Thymus vulgaris -> Thymus pulegioides


def read_production(path):
    """Production CSV -> {species_id: dict(nectar, sugar, pollen, honeybee, osmia, bumblebee[, phenology_model_of])}.
    Quantities in mg per floral unit (-1 = missing, treated as no resource); honeybee / osmia / bumblebee = pollen
    preference score 0-3 (-1 = no score); phenology_model_of > 0 = species whose model gives this species' window."""
    d = pd.read_csv(path)
    out = {int(r.species_id): dict(nectar=r.nectar_mg, sugar=r.sugar_mg, pollen=r.pollen_mg,
                                   honeybee=r.qual_honeybee, osmia=r.qual_osmia,
                                   bumblebee=r.qual_bumblebee)
           for r in d.itertuples()}
    if "phenology_model_of" in d.columns:
        for r in d.itertuples():
            if pd.notna(r.phenology_model_of) and int(r.phenology_model_of) > 0:
                out[int(r.species_id)]["phenology_model_of"] = int(r.phenology_model_of)
    return out


def read_window_rules(path):
    """Per-species corrections of the modelled windows.
    CSV columns: species_id, start_fixed (DOY), start_offset (d), duration (d), end_shift (d), min_days (d),
    min_days_spring_only (1 = only in years whose window starts before DOY 152), note. Empty = not used.
    A rule keyed by the species itself wins over one keyed by the species whose model it uses."""
    if not path:
        return {}
    d = pd.read_csv(path)
    f = lambda v: None if pd.isna(v) else float(v)
    return {int(r.species_id): dict(start_fixed=f(r.start_fixed), start_offset=f(r.start_offset),
                                    duration=f(r.duration), end_shift=f(r.end_shift), min_days=f(r.min_days),
                                    spring_only=bool(f(r.min_days_spring_only) or 0))
            for r in d.itertuples()}


def read_longevity(path):
    """Longevity CSV (species_id, longevity_days, ...) -> {species_id: days}."""
    d = pd.read_csv(path)
    return {int(r.species_id): float(r.longevity_days) for r in d.itertuples() if r.longevity_days > 0}


def open_kernel(days):
    """Weights of today's and earlier days' openings that are still open today: floor(L) full days and a
    fractional last day (L = 2.5 -> [1, 1, 0.5]; L = 0.4 -> [0.4])."""
    full = int(np.floor(days))
    frac = days - full
    k = [1.0] * full + ([frac] if frac > 1e-9 else [])
    return np.array(k if k else [days])


def apply_window_rule(rule, s, e):
    """start, end (DOY, end exclusive) -> corrected start, end; see read_window_rules"""
    if rule["start_fixed"] is not None:
        s = int(rule["start_fixed"])
    if rule["start_offset"] is not None:
        s = int(round(s + rule["start_offset"]))
    if rule["duration"] is not None:
        e = s + int(round(rule["duration"]))
    if rule["end_shift"] is not None:
        e = int(round(e + rule["end_shift"]))
    m = rule["min_days"]
    if m is not None and e - s < m and (not rule["spring_only"] or s < 152):
        c = (s + e) / 2
        s = int(round(c - m / 2)); e = s + int(round(m))
    s = max(s, 1)
    return s, max(e, s + 1)


def read_habitat_stacks(path):
    """Habitat composition file -> {habitat_id: [(species_id, floral_units_per_m2), ...]} (drops id < 0 or units <= 0).
    Format: number of habitats; then per habitat a line "habitat_id n_species" and n_species lines
    "name species_id floral_units ..." (tab-separated)."""
    out = {}
    with open(path) as f:
        lines = [ln for ln in f if ln.strip()]
    idx = 0
    nhab = int(lines[idx].split()[0]); idx += 1
    for _ in range(nhab):
        hid, ncomp = (int(x) for x in lines[idx].split()[:2]); idx += 1
        comp = []
        for _ in range(ncomp):
            p = lines[idx].split(); idx += 1
            sid = int(p[1]); fnum = float(p[2])
            if sid >= 0 and fnum > 0:
                comp.append((sid, fnum))
        out[hid] = comp
    return out


def flowering_windows(models_dir, species_ids, wx, proxies=None, rules=None):
    """{species_id: [(year_index, start_doy, end_doy), ...]} plus one diagnostic row per species-year. Days are 1-based
    within a 365-day year; flowering covers [start, end).
    proxies: {species_id: model species} from the production file (wins over PHENOLOGY_PROXY);
    rules: per-species window corrections (read_window_rules)."""
    import joblib
    proxies, rules = proxies or {}, rules or {}
    windows, diag = {}, []
    for sid in sorted(species_ids):
        msid = proxies.get(sid, sid)
        msid = PHENOLOGY_PROXY.get(msid, msid)        # a carrier may itself use a congener's model
        rule = rules.get(sid, rules.get(msid))
        f = Path(models_dir) / f"{msid}.joblib"
        if not f.exists():
            diag.append(dict(species_id=sid, year=None, status="no phenology model"))
            continue
        m = joblib.load(f)
        st, en, cap = m["start"], m["end"], int(m["cap_end_doy"])
        if st is None or en is None:
            diag.append(dict(species_id=sid, year=None, status="model not fitted"))
            continue
        out = []
        for yi, y in enumerate(wx.years):
            row = dict(species_id=sid, year=y, start_method=m["start_method"],
                       end_method=m["end_method"], cap_end_doy=cap,
                       phenology_model_of=msid)
            s = st.predict(wx, y)
            if not np.isfinite(s):
                diag.append({**row, "status": "start not reached"})
                continue
            s = int(np.clip(round(s), 1, DAYS_PER_YEAR))
            if s >= cap:
                diag.append({**row, "start": s, "status": "start past end cap"})
                continue
            dur = en.predict(wx, y, s)
            if not np.isfinite(dur):
                diag.append({**row, "start": s, "status": "end not reached"})
                continue
            dur = max(int(round(dur)), 1)
            e = s + dur
            if rule is not None:
                s, e = apply_window_rule(rule, s, e)
                row["window_rule"] = "yes"
            capped = e > cap
            e = min(e, cap)
            if s >= e:
                diag.append({**row, "start": s, "status": "start past end cap"})
                continue
            out.append((yi, s, e))
            diag.append({**row, "start": s, "duration_model": dur, "end": e,
                         "status": ("cut at year end" if cap >= DAYS_PER_YEAR else "capped at species end cap")
                                   if capped else "ok"})
        windows[sid] = out
    return windows, pd.DataFrame(diag)


def species_daily(rec, windows, ndays, shape=SHAPE, longevity=None):
    """Daily nectar, sugar and pollen of one species over the whole weather block: beta(a, b) density over each window
    [start, end), each day's share the integral of the density over that day, so the season total is unchanged.
    longevity (days, optional): also returns 'open', the share of the species' season floral units open on each day
    (opening shares of the last L days, cut at the window end)."""
    from scipy.special import betainc
    nec = np.zeros(ndays); sug = np.zeros(ndays); pol = np.zeros(ndays)
    share = np.zeros(ndays) if longevity is not None else None
    tot = [max(rec["nectar"], 0.0), max(rec["sugar"], 0.0), max(rec["pollen"], 0.0)]
    for yi, s, e in windows:
        start = yi * DAYS_PER_YEAR + (s - 1)
        end = yi * DAYS_PER_YEAR + (e - 1)
        length = end - start
        if length <= 0:
            continue
        edges = betainc(shape[0], shape[1], np.linspace(0.0, 1.0, length + 1))
        w = np.diff(edges)
        nec[start:end] = tot[0] * w; sug[start:end] = tot[1] * w; pol[start:end] = tot[2] * w
        if share is not None:
            share[start:end] = w
    out = dict(nec=nec, sug=sug, pol=pol, qual={sp: rec[sp] for sp in QUAL_SPECIES})
    if share is not None:
        # open on day d = openings of days d-L+1..d, within the same window (windows never overlap: one per year)
        k = open_kernel(longevity)
        opn = np.zeros(ndays)
        for yi, s, e in windows:
            start = yi * DAYS_PER_YEAR + (s - 1)
            end = yi * DAYS_PER_YEAR + (e - 1)
            if end > start:
                opn[start:end] = np.convolve(share[start:end], k)[:end - start]
        out["open"] = opn
    return out


def stack_habitat(comp, species_daily_map, ndays):
    """Stack a habitat curve's species into daily nectar, sugar, pollen (floral-unit-weighted sums, mg per m²), the
    three pollen qualities and the open floral units.
    Each pollen quality = pollen-weighted mean of the species' preference scores over the species with a score for
    that bee: sum(units × pollen × score) / sum(units × pollen); 0 where no scored species has pollen that day."""
    nec = np.zeros(ndays); nqual = np.zeros(ndays); pol = np.zeros(ndays); flw = np.zeros(ndays)
    polq_num = {sp: np.zeros(ndays) for sp in QUAL_SPECIES}
    polq_den = {sp: np.zeros(ndays) for sp in QUAL_SPECIES}
    for sid, fnum in comp:
        sd = species_daily_map.get(sid)
        if sd is None:
            continue
        p_qty = sd["pol"]
        nec += fnum * sd["nec"]
        nqual += fnum * sd["sug"]
        pol += fnum * p_qty
        if "open" in sd:                                    # only species that give nectar or pollen carry it
            flw += fnum * sd["open"]
        for sp in QUAL_SPECIES:
            q = sd["qual"][sp]
            if q is None or not np.isfinite(q) or q < 0:
                continue                                   # no score for this bee: not in the mean
            polq_num[sp] += fnum * p_qty * q
            polq_den[sp] += fnum * p_qty
    with np.errstate(invalid="ignore", divide="ignore"):
        polq = {sp: np.where(polq_den[sp] > 0, polq_num[sp] / polq_den[sp], 0.0) for sp in QUAL_SPECIES}
    return nec, nqual, pol, polq, flw


def load_phenology():
    """Import phen_models (weather features and model classes); the fitted models are pickled against it."""
    sys.path.insert(0, str(config.PHENOLOGY_CODE))
    import phen_models
    return phen_models


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--era5", required=True, help="ALMaSS .pre weather file (15-column format)")
    ap.add_argument("--out", required=True, help="output CSV")
    ap.add_argument("--stacks", default=str(DEFAULT_STACKS), help="habitat composition")
    ap.add_argument("--production", default=str(DEFAULT_PRODUCTION), help="nectar, sugar, pollen per floral unit")
    ap.add_argument("--longevity", default=str(DEFAULT_LONGEVITY), help="flower longevity per species")
    ap.add_argument("--window-rules", default=str(DEFAULT_WINDOW_RULES), help="per-species window corrections")
    ap.add_argument("--models", default=str(DEFAULT_MODELS), help="folder of <species_id>.joblib phenology models")
    ap.add_argument("--shape", nargs=2, type=float, default=SHAPE, metavar=("A", "B"),
                    help="beta(A, B) flowering shape over the window (default 2.61 2.61)")
    ap.add_argument("--windows-out", help="optional CSV of every species-year flowering window")
    ap.add_argument("--curves", help="comma-list of curves to emit (default: all in the composition)")
    a = ap.parse_args()

    phen_models = load_phenology()
    wx = phen_models.Wx(a.era5)
    ndays = len(wx.years) * DAYS_PER_YEAR
    stacks = read_habitat_stacks(a.stacks)
    production = read_production(a.production)
    want = set(int(x) for x in a.curves.split(",")) if a.curves else set(stacks.keys())
    needed = {sid for c in want for sid, _ in stacks.get(c, [])}
    sys.stderr.write(f"weather days (datemodulus) = {ndays} ({len(wx.years)} years {wx.years[0]}-"
                     f"{wx.years[-1]}); species in the requested curves: {len(needed)}\n")

    proxies = {sid: r["phenology_model_of"] for sid, r in production.items() if "phenology_model_of" in r}
    windows, diag = flowering_windows(a.models, needed & set(production), wx, proxies,
                                      read_window_rules(a.window_rules))
    if a.windows_out:
        diag.to_csv(a.windows_out, index=False)
    sys.stderr.write("flowering windows: " + str(diag.status.value_counts().to_dict()) + "\n")

    shape = tuple(a.shape)
    lon = read_longevity(a.longevity)

    def life(sid):
        """longevity for species that give nectar or pollen; None (no open flowers) otherwise"""
        r = production[sid]
        if not (r["sugar"] > 0 or r["pollen"] > 0):
            return None
        return lon.get(sid, LONGEVITY_DEFAULT)
    rew = [sid for sid in windows if life(sid) is not None]
    miss = [sid for sid in rew if sid not in lon]
    sys.stderr.write(f"open flowers: {len(rew)} species give nectar or pollen; {len(miss)} without a longevity "
                     f"value take {LONGEVITY_DEFAULT} d\n")
    sdm = {sid: species_daily(production[sid], w, ndays, shape, life(sid)) for sid, w in windows.items()}
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        f.write(f"# weather={Path(a.era5).name} datemodulus={ndays} flowering=beta{shape} "
                f"pollen_quality=preference score 0-3 (pollen-weighted mean, unscored excluded) "
                f"flower_num=floral units open per m2 (species with nectar or pollen)\n")
        w.writerow(["curve", "day", "nectar_qty", "nectar_qual", "pollen_qty",
                    "pollen_qual_honeybee", "pollen_qual_osmia", "pollen_qual_bumblebee", "flower_num"])
        written = 0
        for curve in sorted(want):
            comp = stacks.get(curve)
            if not comp:
                continue                                    # a curve without species writes no rows
            written += 1
            nec, nqual, pol, polq, flw = stack_habitat(comp, sdm, ndays)
            for day in range(ndays):
                w.writerow([curve, day,
                            f"{nec[day]:.8g}", f"{nqual[day]:.8g}", f"{pol[day]:.8g}",
                            f"{polq['honeybee'][day]:.8g}", f"{polq['osmia'][day]:.8g}",
                            f"{polq['bumblebee'][day]:.8g}", f"{flw[day]:.8g}"])
    sys.stderr.write(f"wrote {a.out}: {written} curves x {ndays} days\n")


if __name__ == "__main__":
    main()
