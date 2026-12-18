"""
Check a folder of habitat flower resource tables (one per landscape, written by almass_flower.generator).

Per table
  * format: the 9 columns, the expected curves, 365 x years contiguous days per curve
  * values: no NaN/inf/negatives; sugar <= nectar (ALMaSS computes water = nectar - sugar); no sugar without nectar;
    pollen quality 0-3 and only on days with pollen; open flowers only on days with nectar or pollen
  * landscape (with --polyref-dir or the config key landscape_dir): every PollenNectarCurve the landscape's polygon
    file uses is in the table; share of the landscape's area on curves that never supply anything
  * flowering windows (from the _windows.csv written with --windows-out): statuses, start < end <= cap <= 365, very
    short windows
  * winter resource (1 Dec - 28 Feb) by curve
Across landscapes (only if the config key flowering_observations is set: the FRC flowering observations, CSV with
SPECIES_ID, BBCH, DAY, LAT)
  * each species' predicted start / end (median over all landscape-years) against its observed median (records at
    54-60 N when >= 10, else all records); species > 30 d off are listed

Usage
    python -m almass_flower.checks --tables <folder> [--polyref-dir <folder>] [--workers 16]

Outputs (in the tables folder)
    check_per_landscape.csv, check_species_timing.csv (with observations), check_summary.md
"""
from __future__ import annotations

import argparse
import logging
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from almass_flower import config

STACKS = config.DATA / "habitats" / "habitat_stacks_DK.csv"
COLS = ["curve", "day", "nectar_qty", "nectar_qual", "pollen_qty",
        "pollen_qual_honeybee", "pollen_qual_osmia", "pollen_qual_bumblebee", "flower_num"]
QUAL = COLS[5:8]

log = logging.getLogger("check_flower")


def read_composition(path=STACKS):
    """Curves the generator writes (at least one species with id >= 0 and floral units > 0), and species names."""
    tok = Path(path).read_text().split()
    i, curves, names = 1, set(), {}
    for _ in range(int(tok[0])):
        h, n = int(tok[i]), int(tok[i + 1])
        rows = [tok[i + 2 + 13 * j: i + 2 + 13 * (j + 1)] for j in range(n)]
        if any(int(r[1]) >= 0 and float(r[2]) > 0 for r in rows):
            curves.add(h)
        for r in rows:
            names.setdefault(int(r[1]), r[0])
        i += 2 + 13 * n
    return curves, names


def check_one(args) -> dict:
    csv, polyref_dir, want = args
    name = csv.name.replace("flower_resource_", "").replace(".csv", "")
    r = {"landscape": name}
    t = pd.read_csv(csv, comment="#")
    r["columns_ok"] = list(t.columns) == COLS
    days = t.groupby("curve").size()
    r["n_curves"] = int(t.curve.nunique())
    r["curves_ok"] = set(t.curve) == want
    r["days_per_curve"] = int(days.iloc[0]) if days.nunique() == 1 else -1
    r["days_ok"] = bool(days.nunique() == 1 and days.iloc[0] % 365 == 0 and
                        (t.groupby("curve").day.apply(lambda d: (np.diff(d.to_numpy()) == 1).all())).all())
    v = t[COLS[2:]].to_numpy()
    r["nan_inf"] = int((~np.isfinite(v)).sum())
    r["negative"] = int((v < 0).sum())
    r["sugar_gt_nectar"] = int((t.nectar_qual > t.nectar_qty + 1e-12).sum())
    r["sugar_without_nectar"] = int(((t.nectar_qty == 0) & (t.nectar_qual > 0)).sum())
    q = t[QUAL]
    r["quality_out_of_range"] = int(((q < 0) | (q > 3)).to_numpy().sum())
    r["quality_without_pollen"] = int(((q > 0).any(axis=1) & (t.pollen_qty == 0)).sum())
    r["flowers_without_resource"] = int(((t.flower_num > 0) & (t.nectar_qty == 0) & (t.pollen_qty == 0)).sum())
    doy = t.day % 365 + 1
    wint = t[((doy <= 59) | (doy >= 335)) & ((t.nectar_qty > 0) | (t.pollen_qty > 0))]
    r["winter_curve_days"] = len(wint)
    r["december_curve_days"] = int((doy[wint.index] >= 335).sum())
    ann = t.groupby("curve")[["nectar_qual", "pollen_qty"]].sum()
    zero_curves = set(ann.index[(ann.nectar_qual == 0) & (ann.pollen_qty == 0)])

    pr = Path(polyref_dir) / f"{name}_polyref.txt" if polyref_dir else None
    if pr is not None and pr.exists():
        p = pd.read_csv(pr, sep="\t", skiprows=2, usecols=["Area", "PollenNectarCurve"])
        used = p[p.PollenNectarCurve > 0]
        r["polyref_curves_missing"] = ",".join(str(c) for c in sorted(set(used.PollenNectarCurve) - set(t.curve)))
        r["area_share_missing_or_zero"] = float(used[~used.PollenNectarCurve.isin(set(t.curve) - zero_curves)]
                                                .Area.sum() / p.Area.sum())
    wf = csv.with_name(csv.name.replace(".csv", "_windows.csv"))
    if wf.exists():
        w = pd.read_csv(wf)
        for s, n in w.status.value_counts().items():
            r[f"win_{s}"] = int(n)
        ok = w[w.end.notna()]
        r["windows_bad_order"] = int(((ok.start >= ok.end) | (ok.end > ok.cap_end_doy) | (ok.end > 365)).sum())
        r["windows_le5d"] = int(((ok.end - ok.start) <= 5).sum())
    return r


def species_timing(tables, names) -> pd.DataFrame | None:
    """Predicted against observed flowering per species (needs the config key flowering_observations)."""
    if not config.has("flowering_observations"):
        return None
    wins = pd.concat([pd.read_csv(t.with_name(t.name.replace(".csv", "_windows.csv"))).assign(landscape=t.name)
                      for t in tables if t.with_name(t.name.replace(".csv", "_windows.csv")).exists()],
                     ignore_index=True)
    wins = wins[wins.start.notna()]
    raw = pd.read_csv(config.require("flowering_observations"), usecols=["SPECIES_ID", "BBCH", "DAY", "LAT"])

    def ref(bbch, sid):
        o = raw[(raw.SPECIES_ID == sid) & (raw.BBCH == bbch)]
        n = o[o.LAT.between(54, 60)]
        return (n.DAY.median(), "54-60N", len(n)) if len(n) >= 10 else (o.DAY.median(), "all", len(o))

    rows = []
    for sid, g in wins.groupby("species_id"):
        s_obs, src, n = ref(60, sid)
        e_obs, _, _ = ref(69, sid)
        rows.append({"species_id": sid, "name": names.get(sid), "start_method": g.start_method.iloc[0],
                     "end_method": g.end_method.iloc[0], "pred_start": g.start.median(), "obs_start": s_obs,
                     "pred_end": g.end.median(), "obs_end": e_obs, "ref": src, "n_obs": n,
                     "share_capped": float(g.status.str.contains("capped|cut").mean())})
    sp = pd.DataFrame(rows)
    sp["start_offset"] = sp.pred_start - sp.obs_start
    sp["end_offset"] = sp.pred_end - sp.obs_end
    return sp


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", type=Path, required=True, help="folder of flower_resource_<landscape>.csv")
    ap.add_argument("--polyref-dir", type=Path, default=None,
                    help="folder of <landscape>_polyref.txt (default: config key landscape_dir, if set)")
    ap.add_argument("--workers", type=int, default=16)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    polyref_dir = a.polyref_dir or (config.path("landscape_dir") if config.has("landscape_dir") else None)
    want, names = read_composition()
    tables = sorted(p for p in a.tables.glob("flower_resource_*.csv") if not p.name.endswith("_windows.csv"))
    log.info("%d tables; %d expected curves", len(tables), len(want))
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        res = list(pool.map(check_one, [(t, str(polyref_dir) if polyref_dir else None, want) for t in tables],
                            chunksize=4))
    d = pd.DataFrame(res).fillna(0)
    d.to_csv(a.tables / "check_per_landscape.csv", index=False)

    checks = ["columns_ok", "curves_ok", "days_ok"]
    counts = ["nan_inf", "negative", "sugar_gt_nectar", "sugar_without_nectar", "quality_out_of_range",
              "quality_without_pollen", "flowers_without_resource"] + \
             (["windows_bad_order"] if "windows_bad_order" in d else [])
    lines = ["# Flower resource tables: checks\n", f"Tables: {len(d)} (folder {a.tables})\n",
             "## Format and values (number of tables failing)\n"]
    lines += [f"- {c}: {int((~d[c].astype(bool)).sum())} failing" for c in checks]
    lines += [f"- {c}: {int((d[c] > 0).sum())} tables with any (total {int(d[c].sum())})" for c in counts]
    if "polyref_curves_missing" in d:
        miss = d[d.polyref_curves_missing.astype(str).str.len() > 1]
        lines += [f"- landscapes with polygon-file curves missing from the table: {len(miss)}",
                  f"- share of landscape area on curves that are missing or supply nothing: median "
                  f"{d.area_share_missing_or_zero.median():.4f}, max {d.area_share_missing_or_zero.max():.4f}"]
    if any(c.startswith("win_") for c in d.columns):
        lines += ["\n## Flowering windows (all landscapes)\n",
                  d[[c for c in d.columns if c.startswith("win_")]].sum().astype(int).to_string(),
                  f"\n- windows <= 5 days: {int(d.windows_le5d.sum())}"]
    lines += [f"- winter resource curve-days (Dec-Feb): median {d.winter_curve_days.median():.0f} per table; "
              f"December: {int(d.december_curve_days.sum())} in total"]
    sp = species_timing(tables, names)
    if sp is not None:
        sp.to_csv(a.tables / "check_species_timing.csv", index=False)
        lines += ["\n## Species timing vs observations (median over all landscape-years)\n",
                  sp.groupby("start_method").start_offset.agg(["count", "median", lambda s: (s.abs() > 30).sum()])
                  .rename(columns={"<lambda_0>": "n_off_gt30d"}).round(1).to_string(),
                  "",
                  sp.groupby("end_method").end_offset.agg(["count", "median", lambda s: (s.abs() > 30).sum()])
                  .rename(columns={"<lambda_0>": "n_off_gt30d"}).round(1).to_string(),
                  "\nSpecies > 30 d off at start or end:\n",
                  sp[(sp.start_offset.abs() > 30) | (sp.end_offset.abs() > 30)]
                  [["name", "start_method", "start_offset", "end_method", "end_offset", "ref", "n_obs"]]
                  .round(1).to_string(index=False)]
    (a.tables / "check_summary.md").write_text("\n".join(lines) + "\n")
    log.info("wrote check_per_landscape.csv%s, check_summary.md",
             ", check_species_timing.csv" if sp is not None else "")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
