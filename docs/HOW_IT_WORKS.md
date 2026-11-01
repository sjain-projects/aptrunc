# How it works (for a non-expert)

**The problem.** An aptamer is a short strand of DNA or RNA that folds into a shape
and sticks to a target molecule. The strand that comes out of the lab selection
process (SELEX) is usually longer than it needs to be. Researchers want to cut it
shorter without breaking the shape that does the binding. Today they often eyeball
one predicted shape, synthesize a few guesses, and test them in the lab.

**Our idea.** A single predicted shape is only one possibility. A sequence actually
wiggles between many shapes (an *ensemble*), each with a probability. We score a
truncation by how much it is **predicted to disrupt that whole ensemble**, not just
one shape, and compare that to the single-shape (MFE) way of scoring.

**The pipeline, step by step.**
1. **List the cuts.** For a parent of length N, we list every way to trim `a`
   nucleotides from the 5' end and `b` from the 3' end, down to a minimum length.
   Each retained nucleotide keeps its original position number (no renumbering).
2. **Fold.** ViennaRNA folds the parent and each shortened candidate. For each one
   we get the single best (MFE) shape AND the base-pair probabilities — for every
   pair of positions, the probability they pair across the whole ensemble.
3. **Measure disruption.** For each kept position we build a probability
   distribution over "who do I pair with, or am I unpaired?" for the parent and for
   the candidate. The disruption at that position is the total variation distance
   (TVD) between the two distributions — a number from 0 (identical) to 1 (totally
   different). Probability that the parent used to pair with a now-deleted position
   is put in a "DELETED" bucket, so lost pairing is counted. D is the average over
   positions. The MFE version is the exact same math on the single shape.
4. **Pick a shortlist.** Shorter is good; more disruption is bad. We keep the
   candidates on the Pareto frontier (you cannot get shorter without more
   disruption) and mark the "knee" — the point of best trade-off — using the
   maximum distance from the straight chord across the frontier. If there is no
   clear knee, we fall back to the closest-to-ideal point and say so.

**What you get.** A ranked shortlist, a frontier plot, a disruption heatmap over
all cuts, and per-position disruption — for both the ensemble and the MFE method,
so you can see where they agree and differ.

**What this is not.** It predicts disruption of structure; it does not show a
candidate still binds. See the limitations in the README and `docs/JUDGE_QA.md`.

## How the evaluation works (PREREG v2)

We never tune on the answers: the rules below are frozen in `PREREG.md` before the
real evaluation runs, and the real-label path is gated until then.

- **Direction.** Lower predicted disruption = predicted better retention. A variant
  that keeps binding (success) should score lower than one that loses it (failure).
- **Primary metric = pairwise concordance.** Within a parent, over every
  (success, failure) pair, the fraction where the success scores lower (ties 0.5).
  Chance = 0.5. Ensemble, MFE and the length-only baseline are scored on the SAME
  pairs so the comparison is fair.
- **Decision.** Per parent d_p = ensemble concordance minus MFE concordance. We call
  it "ensemble supported" only if d_p > 0 on BOTH parents AND a bootstrap 95%
  interval for the pooled difference excludes 0 (MFE supported mirrors it); otherwise
  "no detectable difference". The bootstrap resamples variants within each parent.
- **Robust vs fragile.** A non-null call is "robust" only if its direction holds
  across every sensitivity setting (success ratio 1.5/3.0, min length 20/25, 25 C);
  otherwise "fragile".
- **Length guard.** We also compare ensemble to length-only; an "ensemble supported"
  result that does not also beat length-only is reported as "no better than length
  alone".
- **Honesty at n = 2.** The synthetic power study (`docs/POWER_STUDY.md`) shows that
  with only two parents, whose ensemble and MFE scores are nearly identical, the rule
  has very low power: "no detectable difference" is the most likely real outcome, and
  that is a valid answer to the research question.
