# How to run the final (real-label) evaluation

The real-label evaluation is **gated** and must not run until the analysis plan is
frozen. This protects against tuning on the answers (CONTEXT 7.8).

## Checklist to freeze first (authors)
1. Fill every blank in `PREREG.md`: the date, the `config.yaml` sha256
   (`aptrunc`... or `python -c "from aptrunc.config import config_hash; print(config_hash('config.yaml'))"`),
   the git commit hash, and the freeze statement. Remove all `____` placeholders.
2. Confirm the frozen decisions: `success_ratio` (2.0), `primary_metric`
   (pairwise_concordance), `min_length` (15), folding (DNA Mathews2004, 37 C, no
   salt), enabled baselines, primary parents (CAP, BP60), censoring (no-binding =
   failure).
3. Commit and tag: `git commit -am "freeze prereg"` then `git tag prereg-v1`.
   (The tag is the authors' action; the build agent does not create it.)

## Verify the gate is satisfied
```python
from aptrunc.evaluate import is_prereg_frozen
assert is_prereg_frozen("PREREG.md")   # True only when no '____' remain
```

## Run (only after freezing)
```python
from aptrunc.config import load_config
from aptrunc.evaluate import load_benchmark
from aptrunc.final_report import build_final_eval_report

cfg = load_config("config.yaml")
parents_data, report = load_benchmark("data", cfg.evaluation.include_statuses)
# assemble parents = [{pid,name,seq,variants:[{start,end,ratio,censored_no_binding}]}]
# (ratios computed from the verified Kd values; KAN excluded from rank metrics)
html = build_final_eval_report(parents, cfg, synthetic=False)  # refuses if unfrozen
open("results/final_eval.html", "w").write(html)
```

The report prints the Section-J verdict, per-parent primary metric, the paired
ensemble-minus-MFE aggregate with a bootstrap CI and a small-n warning, a
success-ratio sensitivity table, and the MFE-selection-bias disclosure.

Until PREREG is frozen, `build_final_eval_report(..., synthetic=False)` raises, and
the only permitted use is `synthetic=True` on development/toy data.
