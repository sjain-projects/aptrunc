# Applicability of the folding model (uncalibrated warnings)

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

`aptrunc check` flags sequences where the ViennaRNA secondary-structure model is least likely to apply, so predicted shape change should be read with extra caution. These are **uncalibrated heuristics (warnings), not tuned cutoffs**, and they say nothing about binding.

## Rules and thresholds
| rule | severity | threshold (configs/diagnostics.yaml) |
|---|---|---|
| G-quadruplex motif (4 G-runs, short loops) | UNRELIABLE | ViennaRNA does not model G4 |
| length out of range | CAUTION | < 25 or > 150 nt |
| low complexity | CAUTION | <= 6 distinct 3-mers |
| high mean positional entropy | CAUTION | > 1.5 bits |
| high ensemble-vs-MFE disagreement | CAUTION | > 0.3 |

Verdict precedence: **UNRELIABLE** (any G-quadruplex) > **CAUTION** (any other flag) > **OK**.

## Benchmark parents and examples
| sequence | kind | length | verdict | rules fired |
|---|---|---|---|---|
| CAP | DNA | 80 | **UNRELIABLE** | g_quadruplex |
| BP60 | DNA | 60 | **UNRELIABLE** | g_quadruplex |
| KAN | DNA | 98 | **CAUTION** | high_entropy, high_disagreement |
| thrombin consensus (15-mer) | DNA | 15 | **UNRELIABLE** | g_quadruplex, short_length, low_complexity |
| synthetic control (varied 40-mer) | DNA | 40 | **OK** | (none) |

## What the flags mean here
- **CAP and BP60 trip the G-quadruplex flag.** Both carry G-rich runs (their `g4_status` in `data/parents.csv` is NOT_ASSESSED), and the standard ViennaRNA model does not represent G-quadruplex folding. This is a genuine limitation of the folding model on these two parents: the predicted shape change assumes canonical secondary structure, which may not be the folded state. It should be stated plainly wherever CAP/BP60 predictions are shown.
- **KAN** draws a CAUTION for high positional entropy and high ensemble-vs-MFE disagreement: its fold is less certain, so single-structure readings are weaker.
- **thrombin consensus** is UNRELIABLE on every count (G-quadruplex, short, low complexity) -- a classic G4 aptamer the canonical model is not built for.
- A flag is a reason to check, not a verdict about binding. No affinity value or outcome label is read by this tool.

Regenerate with `aptrunc check --all`.

