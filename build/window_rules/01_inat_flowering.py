"""
Step 01: Danish flowering dates from iNaturalist, as an independent check of the phenology models in Denmark.

For every species with a phenology model: the week-of-year histogram of iNaturalist observations in Denmark (place
8051) annotated "Plant Phenology = Flowering" (term 12, value 13), research and needs-id grade, all years. From it,
DOY percentiles of the flowering observations (week midpoints, so +-3 d resolution): p05, p10, p50, p90, p95.

These are population-level flowering periods (sites and years pooled, observer effort uneven), not per-site BBCH 60 /
69 dates. The API is queried live (about one request per second; responses are cached), so a new run includes the
observations added since and gives somewhat different percentiles.

Inputs: the phenology model registry of the repository (phenology/models/phenology_registry.csv);
    work_dir/habitats/stacks_frc_base_report.csv (build/habitats step 01; species names)
Output (work_dir/window_rules): inat_dk_flowering.csv (species_id, name, inat_query, n_flowering_obs, p05, p10, p50,
    p90, p95); the API responses are cached in work_dir/window_rules/inat_cache/

Usage
    python build/window_rules/01_inat_flowering.py
"""

from __future__ import annotations

import json
import logging
import time
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd

from almass_flower import config

API = "https://api.inaturalist.org/v1/observations/histogram"
PLACE_DK, TERM, FLOWERING = 8051, 12, 13

log = logging.getLogger("inat")


def query_name(name: str) -> str:
    """'Salix_cinerea_subsp._cinerea' -> 'Salix cinerea'; hybrids and cultivars keep 'x'."""
    w = name.replace("_", " ").replace("?", " ").split()
    if len(w) >= 3 and w[1] == "x":
        return " ".join(w[:3])
    return " ".join(w[:2])


def histogram(taxon: str, cache) -> dict:
    f = cache / f"{taxon.replace(' ', '_')}.json"
    if f.exists():
        return json.loads(f.read_text())
    q = urllib.parse.urlencode({"place_id": PLACE_DK, "taxon_name": taxon, "term_id": TERM,
                                "term_value_id": FLOWERING, "date_field": "observed",
                                "interval": "week_of_year", "verifiable": "true"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(f"{API}?{q}", timeout=60) as r:
                d = json.load(r)["results"]["week_of_year"]
            break
        except Exception as exc:                      # noqa: BLE001
            log.warning("%s: %s (retry %d)", taxon, exc, attempt + 1)
            time.sleep(10 * (attempt + 1))
    else:
        raise RuntimeError(taxon)
    f.write_text(json.dumps(d))
    time.sleep(1.0)
    return d


def percentiles(h: dict) -> dict:
    wk = np.array(sorted(int(k) for k in h))
    n = np.array([h[str(k)] for k in wk], float)
    out = {"n_flowering_obs": int(n.sum())}
    if n.sum() == 0:
        return out
    doy = (wk - 1) * 7 + 4.0                           # week midpoint
    c = np.cumsum(n) / n.sum()
    for p in (5, 10, 50, 90, 95):
        out[f"p{p:02d}"] = float(doy[np.searchsorted(c, p / 100)])
    return out


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", datefmt="%H:%M:%S")
    W = config.require("work_dir")
    out_dir = W / "window_rules"
    cache = out_dir / "inat_cache"
    cache.mkdir(parents=True, exist_ok=True)
    reg = pd.read_csv(config.MODELS / "phenology_registry.csv")
    names = pd.read_csv(W / "habitats" / "stacks_frc_base_report.csv").drop_duplicates("species_id") \
        .set_index("species_id").name
    rows = []
    for i, sid in enumerate(reg.species_id):
        q = query_name(names.get(sid, reg.set_index("species_id").species.get(sid)))
        rows.append({"species_id": sid, "name": names.get(sid), "inat_query": q, **percentiles(histogram(q, cache))})
        if (i + 1) % 25 == 0:
            log.info("  %d/%d", i + 1, len(reg))
    d = pd.DataFrame(rows)
    d.to_csv(out_dir / "inat_dk_flowering.csv", index=False)
    log.info("wrote %s: %d species, %d with >= 30 flowering observations", out_dir / "inat_dk_flowering.csv", len(d),
             int((d.n_flowering_obs >= 30).sum()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
