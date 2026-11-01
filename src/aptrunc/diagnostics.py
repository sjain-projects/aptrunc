"""Loader for ``configs/diagnostics.yaml`` — label-free diagnostic settings.

These settings are intentionally SEPARATE from ``config.yaml`` (which is part of
the PREREG freeze and must not change). They are used by the disagreement
diagnostic (Task 1), the candidate-parent screening tool (Task 3), and the
robustness pass (Task 5). Nothing here reads outcome labels / Kd values.

Defaults are baked in so the tools still work if the file is absent.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml

DEFAULT_SEED = 20261031
DEFAULT_PAIR_SAMPLE_THRESHOLD = 20000
DEFAULT_PAIR_SAMPLE_SIZE = 2_000_000
DEFAULT_TOP_K = (5, 10, 20)


@dataclass
class DiagnosticsCfg:
    """Settings for the label-free diagnostic/screening tools."""

    seed: int = DEFAULT_SEED
    pair_sample_threshold: int = DEFAULT_PAIR_SAMPLE_THRESHOLD
    pair_sample_size: int = DEFAULT_PAIR_SAMPLE_SIZE
    top_k: tuple = DEFAULT_TOP_K


def load_diagnostics(path: str = "configs/diagnostics.yaml") -> DiagnosticsCfg:
    """Load the diagnostics settings, falling back to defaults for any missing
    key (and for a missing file). Values are checked to be sane positives."""
    p = Path(path)
    raw = {}
    if p.exists():
        raw = yaml.safe_load(p.read_text()) or {}

    seed = int(raw.get("seed", DEFAULT_SEED))
    threshold = int(raw.get("pair_sample_threshold", DEFAULT_PAIR_SAMPLE_THRESHOLD))
    sample_size = int(raw.get("pair_sample_size", DEFAULT_PAIR_SAMPLE_SIZE))
    top_k = tuple(int(k) for k in raw.get("top_k", DEFAULT_TOP_K))

    if threshold < 1:
        raise ValueError("pair_sample_threshold must be >= 1")
    if sample_size < 1:
        raise ValueError("pair_sample_size must be >= 1")
    if not top_k or any(k < 1 for k in top_k):
        raise ValueError("top_k must be positive integers")

    return DiagnosticsCfg(
        seed=seed,
        pair_sample_threshold=threshold,
        pair_sample_size=sample_size,
        top_k=top_k,
    )
