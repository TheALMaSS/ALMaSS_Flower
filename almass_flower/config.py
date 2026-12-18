"""Paths to everything that is not in the repository: ALMaSS weather files, third-party source data and output
folders.

The paths are read from ``config.yaml`` in the repository root (copy ``config.example.yaml`` and edit it), or from the
file named by the environment variable ``ALMASS_FLOWER_CONFIG``. The file holds one ``key: value`` pair per line;
``#`` starts a comment, values may use ``~`` and environment variables.

``path(key)`` never fails at import time: an unset key gives a path that names the missing key, so a script that
only imports a module (for example the phenology models, which import the feature builders) works without a
configuration, and a script that reads an unset path fails with a message that names the key.
"""
from __future__ import annotations

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent          # repository root
DATA = ROOT / "data"                                   # data shipped with the repository
MODELS = ROOT / "phenology" / "models"                 # fitted phenology models
PHENOLOGY_CODE = ROOT / "phenology" / "scripts"        # holds phen_models.py (the models are pickled against it)

_cache: dict[str, str] | None = None


def _read() -> dict[str, str]:
    global _cache
    if _cache is None:
        _cache = {}
        f = Path(os.environ.get("ALMASS_FLOWER_CONFIG", ROOT / "config.yaml"))
        if f.exists():
            for line in f.read_text().splitlines():
                line = line.split("#", 1)[0].strip()
                if ":" not in line:
                    continue
                k, v = line.split(":", 1)
                v = v.strip().strip('"').strip("'")
                if v:
                    _cache[k.strip()] = os.path.expandvars(os.path.expanduser(v))
    return _cache


def has(key: str) -> bool:
    """True if ``key`` is set in the configuration."""
    return key in _read()


def path(key: str) -> Path:
    """The path configured for ``key``; if unset, a path that names the missing key (see the module docstring)."""
    v = _read().get(key)
    return Path(v) if v else Path(f"<{key} is not set in config.yaml>")


def require(key: str) -> Path:
    """The path configured for ``key``; raises a clear error if it is not set."""
    if not has(key):
        raise KeyError(f"set '{key}' in config.yaml (see config.example.yaml)")
    return path(key)
