# Divergences on the per-position distributions, and Pinsker (label-free)

> Label-free diagnostic. This does not show that any scoring method predicts function.

The disruption score D (docs/MATH.md Section 4) is the mean **total variation distance** (TVD) between the parent-side and candidate-side per-position category distributions. The same distributions give other divergences; this is a mathematical companion, not a new score.

## Definitions
For each retained position the parent distribution P and candidate distribution Q live on {unpaired} U {retained partners} U {DELETED} (score.py; both sum to 1).
- **TVD** = 1/2 * sum |P - Q|  (this is what D averages).
- **Jensen-Shannon divergence** JSD = 1/2 KL(P||M) + 1/2 KL(Q||M), M = (P+Q)/2, in bits; symmetric and bounded in [0, 1]. D_JS = mean JSD is a bounded companion.
- **KL(parent || candidate)** in nats. It is **+infinity exactly when the truncation deletes parent pairing mass** (the candidate puts probability 0 on the DELETED category), which is the typical case. That is why KL is not used as a score and JSD is.

## Pinsker inequality
Pinsker: KL(P||Q) >= 2 * TVD(P,Q)^2, i.e. TVD <= sqrt(KL/2). Because the raw KL is infinite whenever mass is deleted, we verify Pinsker on epsilon-smoothed distributions (eps = 1e-09), where KL is finite. The check passes when the maximum of (TVD - sqrt(KL/2)) over positions is <= 0.

## Benchmark parents (leading truncation)
| parent | kind | leading | m | D (TVD) | D_JS (bits) | KL(parent\|\|cand) finite? | positions w/ deleted mass | Pinsker holds | max violation |
|---|---|---|---|---|---|---|---|---|---|
| CAP | DNA | 10-26 | 17 | 0.0819 | 0.0340 | no (+inf) | 17 | yes | -3.08e-01 |
| BP60 | DNA | 39-60 | 22 | 0.0257 | 0.0050 | no (+inf) | 22 | yes | -2.79e-02 |
| KAN | DNA | 81-98 | 18 | 0.0888 | 0.0298 | no (+inf) | 18 | yes | -2.52e-01 |

## Reading

- D (TVD) and D_JS (bits) are two bounded, label-free summaries of the same predicted structural change; D_JS downweights large single-category swaps relative to TVD. Both are in [0, 1].
- KL(parent||candidate) is +infinity for every leading truncation that deletes paired mass (the `positions w/ deleted mass` column is > 0), confirming KL cannot serve as a score here; the bounded JSD is the usable divergence.
- Pinsker holds at every position with room to spare (the maximum of TVD - sqrt(KL/2) is negative), a sanity check that the TVD-based D is consistent with the information-theoretic lower bound on KL. None of this uses a label or says anything about binding.

Regenerate with `python -m aptrunc.divergence`.

