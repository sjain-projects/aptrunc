"""Run manifest: a small JSON record written beside every result so a run is
reproducible and traceable (versions, config hash, seed, timestamp, param set).

This exists because results are meaningless without knowing exactly which code,
parameters, and folding model produced them (CONTEXT Section 3, M0).
"""
from __future__ import annotations

import json
import platform
import sys
from datetime import datetime, timezone
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path
from typing import Optional


def _pkg_version(name: str) -> str:
    try:
        return version(name)
    except PackageNotFoundError:
        return "not installed"


def build_manifest(config_hash: str, seed: int, param_set: Optional[str] = None) -> dict:
    """Collect everything needed to reproduce a run. `param_set` is the active
    ViennaRNA parameter set name (e.g. 'DNA_Mathews2004'); fold.py fills it in."""
    import RNA
    return {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "packages": {
            "ViennaRNA": getattr(RNA, "__version__", _pkg_version("ViennaRNA")),
            "numpy": _pkg_version("numpy"),
            "pandas": _pkg_version("pandas"),
            "scipy": _pkg_version("scipy"),
            "matplotlib": _pkg_version("matplotlib"),
            "pyyaml": _pkg_version("PyYAML"),
        },
        "config_hash": config_hash,
        "seed": seed,
        "rna_param_set": param_set,  # DNA and RNA must never be mixed (CONTEXT 10.2)
    }


def write_manifest(path: str | Path, manifest: dict) -> None:
    """Write a manifest dict as indented JSON, creating parent directories."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(manifest, indent=2))
