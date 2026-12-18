"""Tests of the habitat table generator.

Unit tests need only numpy, pandas and scipy. The reference test re-creates the DK_ID300 table of the Danish
landscape version 2026.02 and compares its data lines with a checksum; it needs the phenology dependencies
(scikit-learn, joblib, torch) and the ALMaSS weather file DK_ID300_era5.pre in the folder set by the config key
era5_pre_dir, and is skipped otherwise.

Run:  python -m pytest tests
"""
import hashlib
import subprocess
import sys

import numpy as np
import pytest

from almass_flower import config
from almass_flower import generator as g

REFERENCE_MD5 = "cc77d653420bcb69685f0f925b62b516"   # data lines (all but the first comment line) of DK_ID300


def test_open_kernel():
    assert np.allclose(g.open_kernel(2.5), [1, 1, 0.5])
    assert np.allclose(g.open_kernel(3.0), [1, 1, 1])
    assert np.allclose(g.open_kernel(0.4), [0.4])


def test_window_rule():
    rule = dict(start_fixed=None, start_offset=None, duration=None, end_shift=None, min_days=14.0,
                spring_only=True)
    assert g.apply_window_rule(rule, 100, 104) == (95, 109)       # widened around the centre in spring
    assert g.apply_window_rule(rule, 200, 204) == (200, 204)      # spring only
    rule = dict(start_fixed=120.0, start_offset=None, duration=30.0, end_shift=None, min_days=None,
                spring_only=False)
    assert g.apply_window_rule(rule, 100, 110) == (120, 150)


def test_species_daily_keeps_totals_and_counts_open_flowers():
    rec = dict(nectar=2.0, sugar=1.0, pollen=0.5, honeybee=2, osmia=1, bumblebee=-1)
    windows = [(0, 100, 130), (1, 110, 125)]                       # one window per year
    sd = g.species_daily(rec, windows, 2 * g.DAYS_PER_YEAR, longevity=2.0)
    assert np.isclose(sd["nec"].sum(), 2 * 2.0) and np.isclose(sd["sug"].sum(), 2 * 1.0)
    assert np.isclose(sd["pol"].sum(), 2 * 0.5)
    assert (sd["nec"][:99] == 0).all() and (sd["nec"][129:365] == 0).all()
    # open flowers: each opening counts on L = 2 days, cut at the window end
    assert np.isclose(sd["open"][:365].sum(), 2.0 - sd["sug"][128] / 1.0)


def test_stack_quality_is_pollen_weighted_mean():
    n = 10
    a = dict(nec=np.ones(n), sug=np.ones(n), pol=np.full(n, 1.0), qual=dict(honeybee=3, osmia=-1, bumblebee=1),
             open=np.ones(n))
    b = dict(nec=np.ones(n), sug=np.ones(n), pol=np.full(n, 3.0), qual=dict(honeybee=1, osmia=-1, bumblebee=1),
             open=np.ones(n))
    nec, nqual, pol, polq, flw = g.stack_habitat([(1, 1.0), (2, 1.0)], {1: a, 2: b}, n)
    assert np.allclose(pol, 4.0) and np.allclose(flw, 2.0)
    assert np.allclose(polq["honeybee"], (3 * 1 + 1 * 3) / 4)       # weighted by pollen
    assert np.allclose(polq["osmia"], 0.0)                          # no scored species
    assert np.allclose(polq["bumblebee"], 1.0)


def test_shipped_inputs_read():
    stacks = g.read_habitat_stacks(g.DEFAULT_STACKS)
    prod = g.read_production(g.DEFAULT_PRODUCTION)
    lon = g.read_longevity(g.DEFAULT_LONGEVITY)
    rules = g.read_window_rules(g.DEFAULT_WINDOW_RULES)
    assert len(stacks) == 99 and sum(1 for c in stacks.values() if c) == 95
    needed = {s for comp in stacks.values() for s, _ in comp}
    assert needed <= set(prod)
    assert all(d > 0 for d in lon.values()) and len(rules) > 0


@pytest.mark.skipif(not (config.path("era5_pre_dir") / "DK_ID300_era5.pre").exists(),
                    reason="needs DK_ID300_era5.pre in the folder of the config key era5_pre_dir")
def test_reference_table_dk_id300(tmp_path):
    pytest.importorskip("sklearn")
    out = tmp_path / "flower_resource_DK_ID300.csv"
    subprocess.run([sys.executable, "-m", "almass_flower.generator",
                    "--era5", str(config.path("era5_pre_dir") / "DK_ID300_era5.pre"), "--out", str(out)],
                   check=True)
    data = out.read_bytes().split(b"\n", 1)[1]
    assert hashlib.md5(data).hexdigest() == REFERENCE_MD5
