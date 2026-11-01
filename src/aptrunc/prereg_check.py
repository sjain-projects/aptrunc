"""Task 1: parse PREREG.md (v2 prose) decisions and compare to config.yaml.

Prints PASS/FAIL per decision plus the config.yaml sha256 (printed only, never
written anywhere). The intentionally blank freeze fields are reported as UNFROZEN,
not as a failure. Used by `make prereg-check` and by a test.
"""
from __future__ import annotations

from pathlib import Path

from .config import load_config, config_hash


def check(prereg_path="PREREG.md", config_path="config.yaml"):
    """Return (ok, items, frozen, config_sha). `ok` ignores the freeze fields.
    items = list of (decision, passed, detail). frozen = bool (all freeze fields filled)."""
    text = Path(prereg_path).read_text()
    low = text.lower()
    cfg = load_config(config_path)
    e = cfg.evaluation
    f = cfg.folding
    b = cfg.baselines
    items = []

    def add(name, ok, detail=""):
        items.append((name, bool(ok), detail))

    # 1. success_ratio + sensitivity
    add("1 success_ratio=2.0",
        "success_ratio = 2.0" in text and e.success_ratio == 2.0,
        f"config={e.success_ratio}")
    add("1 success_ratio sensitivity 1.5,3.0",
        "1.5, 3.0" in text and list(e.success_ratio_sensitivity) == [1.5, 3.0],
        f"config={e.success_ratio_sensitivity}")
    # 2. primary metric = pairwise concordance
    add("2 primary_metric=pairwise_concordance",
        "pairwise concordance" in low and e.primary_metric == "pairwise_concordance",
        f"config={e.primary_metric}")
    # 3. min_length + sensitivity
    add("3 min_length=15",
        "min_length = 15" in text and cfg.candidates.min_length == 15,
        f"config={cfg.candidates.min_length}")
    add("3 min_length sensitivity 20,25",
        "20, 25" in text and list(e.min_length_sensitivity) == [20, 25],
        f"config={e.min_length_sensitivity}")
    # 4. folding
    add("4 DNA params Mathews2004",
        "mathews2004" in low and f.dna_param_set == "Mathews2004",
        f"config={f.dna_param_set}")
    add("4 temperature 37 C",
        "37 c" in low and f.temperature_C == 37.0, f"config={f.temperature_C}")
    add("4 temperature sensitivity 25 C",
        "25 c" in low and 25.0 in list(e.temperature_sensitivity_C),
        f"config={e.temperature_sensitivity_C}")
    add("4 default salt",
        "default salt" in low and f.salt_molar is None, f"config={f.salt_molar}")
    # 5. baselines
    add("5 length_only ON",
        "length_only on" in low and b.length_only is True, f"config={b.length_only}")
    add("5 other ranking baselines OFF",
        "all others off" in low and not (b.primer_first or b.trim_unpaired_termini or b.random),
        f"primer_first={b.primer_first} trim={b.trim_unpaired_termini} random={b.random}")
    add("5 shuffle control ON",
        "shuffle control on" in low and b.shuffle_control is True,
        f"config={b.shuffle_control}")
    # 6. primary parents
    add("6 primary parents CAP+BP60",
        "cap (10 variants) and bp60" in low and list(e.primary_parents) == ["CAP", "BP60"],
        f"config={e.primary_parents}")
    add("6 KAN/ACHE excluded from rank metrics",
        "kanamycin and ache are descriptive only" in low
        and "KAN" in e.rank_metric_excluded_parents and "ACHE" in e.rank_metric_excluded_parents,
        f"config={e.rank_metric_excluded_parents}")
    # 7. censored no-binding = failure, sensitivity excluded
    add("7 no-binding = failure",
        '"no binding" variants' in low and "= failure" in low
        and e.censored_no_binding_counts_as == "failure",
        f"config={e.censored_no_binding_counts_as}")
    add("7 censored sensitivity = excluded",
        "sensitivity: excluded" in low and "exclude" in e.censored_no_binding_sensitivity,
        f"config={e.censored_no_binding_sensitivity}")
    # bootstrap resamples
    add("bootstrap 10000 (real)",
        "10000 resamples" in text and e.bootstrap_resamples == 10000,
        f"config={e.bootstrap_resamples}")

    # freeze fields (blank on purpose in the draft)
    frozen = ("Frozen on (date): ____" not in text
              and "config.yaml sha256: ____" not in text
              and "git commit: ____" not in text)

    ok = all(p for _, p, _ in items)
    return ok, items, frozen, config_hash(config_path)


def print_report(prereg_path="PREREG.md", config_path="config.yaml") -> int:
    ok, items, frozen, sha = check(prereg_path, config_path)
    for name, passed, detail in items:
        print(f"  [{'PASS' if passed else 'FAIL'}] {name}  ({detail})")
    print(f"\nconfig.yaml sha256: {sha}")
    print("freeze status:", "FROZEN" if frozen else "UNFROZEN (freeze fields blank; authors fill)")
    print("PREREG-CHECK:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    import sys
    root = Path(__file__).resolve().parents[2]
    sys.exit(print_report(root / "PREREG.md", root / "config.yaml"))


if __name__ == "__main__":
    main()
