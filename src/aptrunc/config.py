"""Load and validate config.yaml.

The YAML is grouped into sections (folding, candidates, disruption, selection,
evaluation, baselines, decision_rules). We mirror that with one small dataclass
per section so code reads as cfg.candidates.min_length, cfg.evaluation.success_ratio,
etc. Every tunable number in the project flows through here. Values are frozen by
the authors in PREREG.md before the first real-benchmark run (CONTEXT Section 7);
this loader does not enforce the freeze, it only parses and validates.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional


@dataclass
class FoldingCfg:
    kind_default: str = "DNA"  # DNA and RNA are never pooled (CONTEXT 10.2)
    dna_param_set: str = "Mathews2004"
    rna_param_set: str = "Turner2004"
    temperature_C: float = 37.0  # primary = ViennaRNA default (CONTEXT 7.6)
    salt_molar: Optional[float] = None  # null = default; salt correction off primary
    n_workers: int = 1  # >1 parallelizes candidate folding (byte-identical)
    cache_dir: Optional[str] = None  # on-disk fold cache dir; null = disabled


@dataclass
class CandidatesCfg:
    min_length: int = 15  # primary (CONTEXT 7.1); sensitivity below
    step_nt: int = 1  # 1-nt increments (CONTEXT 5.2)
    include_internal_deletions: bool = False  # exploratory only, not implemented


@dataclass
class DisruptionCfg:
    boundary_window_nt: int = 5  # diagnostic only, NOT part of primary score (5.4)


@dataclass
class SelectionCfg:
    normalization: str = "minmax"  # per-parent min-max (CONTEXT 5.5)
    knee_prominence_threshold: Optional[float] = None  # null => no binary call (7.2)
    shortlist_size: int = 5
    tie_break: list = field(default_factory=lambda: ["length_reduction", "start"])


@dataclass
class EvaluationCfg:
    success_ratio: float = 2.0  # primary (CONTEXT 7.4). ratio = Kd_var/Kd_parent
    success_ratio_sensitivity: list = field(default_factory=lambda: [1.5, 3.0])
    min_length_sensitivity: list = field(default_factory=lambda: [20, 25])
    primary_metric: str = "pairwise_concordance"  # CONTEXT 5.6 / queue item F
    secondary_metrics: list = field(
        default_factory=lambda: [
            "top1_success",
            "reciprocal_rank",
            "balanced_accuracy",
            "spearman_Draw_logratio",
        ]
    )
    bootstrap_resamples: int = 10000
    bootstrap_resamples_sim: int = 2000  # inside simulations (PREREG detail #4)
    small_n_warning_below: int = 5
    censored_no_binding_counts_as: str = "failure"  # BP25 'NB'
    censored_no_binding_sensitivity: list = field(default_factory=lambda: ["exclude"])
    include_statuses: list = field(default_factory=lambda: ["verified"])
    primary_parents: list = field(default_factory=lambda: ["CAP", "BP60"])
    rank_metric_excluded_parents: list = field(default_factory=lambda: ["KAN", "ACHE"])
    temperature_sensitivity_C: list = field(default_factory=lambda: [25.0])
    uncertain_label_sd_multiplier: float = 1.0  # ratio +/- k*SD straddles threshold


@dataclass
class BaselinesCfg:
    length_only: bool = True  # on (queue item I)
    primer_first: bool = False
    trim_unpaired_termini: bool = False
    random: bool = False
    shuffle_control: bool = False


@dataclass
class DecisionRulesCfg:
    primary_threshold: float = 2.0  # headline success_ratio for the verdict (item J)


@dataclass
class Config:
    seed: int = 20261031
    folding: FoldingCfg = field(default_factory=FoldingCfg)
    candidates: CandidatesCfg = field(default_factory=CandidatesCfg)
    disruption: DisruptionCfg = field(default_factory=DisruptionCfg)
    selection: SelectionCfg = field(default_factory=SelectionCfg)
    evaluation: EvaluationCfg = field(default_factory=EvaluationCfg)
    baselines: BaselinesCfg = field(default_factory=BaselinesCfg)
    decision_rules: DecisionRulesCfg = field(default_factory=DecisionRulesCfg)


_VALID_METRICS = {
    None,
    "pairwise_concordance",
    "top1_success",
    "reciprocal_rank",
    "balanced_accuracy",
    "spearman_Draw_logratio",
}
_VALID_TIEBREAK = {"length_reduction", "start", "end", "length", "a", "b"}


def load_config(path: str | Path = "config.yaml") -> Config:
    """Read and validate config.yaml. Unknown keys inside a section raise
    TypeError (intentional: it catches typos instead of ignoring them)."""
    import yaml  # local import so `import aptrunc.config` works without yaml present

    raw = yaml.safe_load(Path(path).read_text()) or {}
    cfg = Config(
        seed=raw.get("seed", 20261031),
        folding=FoldingCfg(**raw.get("folding", {})),
        candidates=CandidatesCfg(**raw.get("candidates", {})),
        disruption=DisruptionCfg(**raw.get("disruption", {})),
        selection=SelectionCfg(**raw.get("selection", {})),
        evaluation=EvaluationCfg(**raw.get("evaluation", {})),
        baselines=BaselinesCfg(**raw.get("baselines", {})),
        decision_rules=DecisionRulesCfg(**raw.get("decision_rules", {})),
    )
    _validate(cfg)
    return cfg


def _validate(cfg: Config) -> None:
    if cfg.candidates.min_length < 1:
        raise ValueError("candidates.min_length must be >= 1")
    if cfg.candidates.step_nt < 1:
        raise ValueError("candidates.step_nt must be >= 1")
    if cfg.folding.kind_default not in {"DNA", "RNA"}:
        raise ValueError("folding.kind_default must be 'DNA' or 'RNA'")
    if cfg.selection.normalization not in {"minmax", "zscore"}:
        raise ValueError("selection.normalization must be 'minmax' or 'zscore'")
    if any(t not in _VALID_TIEBREAK for t in cfg.selection.tie_break):
        raise ValueError(f"selection.tie_break entries must be in {_VALID_TIEBREAK}")
    if cfg.evaluation.primary_metric not in _VALID_METRICS:
        raise ValueError(f"evaluation.primary_metric must be one of {_VALID_METRICS}")
    if cfg.evaluation.success_ratio <= 0:
        raise ValueError("evaluation.success_ratio must be > 0")
    if cfg.evaluation.censored_no_binding_counts_as not in {"failure", "exclude"}:
        raise ValueError(
            "evaluation.censored_no_binding_counts_as must be 'failure' or 'exclude'"
        )
    if cfg.disruption.boundary_window_nt < 0:
        raise ValueError("disruption.boundary_window_nt must be >= 0")
    if cfg.evaluation.bootstrap_resamples < 1:
        raise ValueError("evaluation.bootstrap_resamples must be >= 1")


def config_hash(path: str | Path = "config.yaml") -> str:
    """SHA-256 of the raw config file bytes. Recorded in every run manifest so a
    result can be traced to the exact parameters that produced it."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
