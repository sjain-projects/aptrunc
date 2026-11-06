# Applicability of the folding model (uncalibrated warnings)

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

`aptrunc check` flags sequences where the ViennaRNA secondary-structure model is least likely to apply, so predicted shape change should be read with extra caution. These are **uncalibrated heuristics (warnings), not tuned cutoffs**, and they say nothing about binding.

## Rules and thresholds
| rule | severity | threshold |
|---|---|---|
| canonical G4 (four G3+ tracts, loops 1-7 nt) | UNRELIABLE (label only; never auto-excludes) | regex; ViennaRNA cannot model G4 |
| possible G4 (G4Hunter windowed-max >= 1.0) | CAUTION | G4Hunter >= 1.0 (fixed, not fitted) |
| length out of range | CAUTION | < 25 or > 150 nt |
| low complexity | CAUTION | <= 6 distinct 3-mers |
| high mean positional entropy | CAUTION | > 1.5 bits |
| high ensemble-vs-MFE disagreement | CAUTION | > 0.3 |

Verdict precedence: **UNRELIABLE** (any G-quadruplex) > **CAUTION** (any other flag) > **OK**.

## Benchmark parents and examples
| sequence | kind | length | verdict | rules fired |
|---|---|---|---|---|
| CAP | DNA | 80 | **OK** | (none) |
| BP60 | DNA | 60 | **CAUTION** | g4_possible |
| KAN | DNA | 98 | **CAUTION** | high_entropy, high_disagreement |
| thrombin consensus (15-mer) | DNA | 15 | **CAUTION** | g4_possible, short_length, low_complexity |
| synthetic control (varied 40-mer) | DNA | 40 | **OK** | (none) |

## What the flags mean here (Phase 1 G4 correction)
- **CAP is NOT flagged.** The previous heuristic (four G{2,} runs) false-positived on CAP, which has zero GGG tracts and a low G4Hunter score; the corrected check reports `no G4 motif`. This removes an inflated caveat the tool used to print.
- **BP60** draws a soft `possible G4, unconfirmed` because its 5' end is genuinely G-rich (windowed G4Hunter above the fixed threshold); it has only two G3 tracts, not the four a canonical G4 needs, so it is unconfirmed, not canonical.
- **thrombin consensus** (a real two-tetrad G4) is flagged `possible G4` by G4Hunter even though it has no G3 tract; combined with its short length and low complexity this is a soft CAUTION, never an auto-exclude.
- **Kanamycin (KAN):** the sequence heuristic reports `no G4 motif`, and SEPARATELY the source paper's circular-dichroism experiment excluded a G4 (recorded in `data/parents.csv` g4_status). These are two independent lines of evidence and are kept distinct.
- A flag is a reason to check, not a verdict about binding, and nothing is auto-excluded. No affinity value or outcome label is read by this tool.

Regenerate with `aptrunc check --all`.

