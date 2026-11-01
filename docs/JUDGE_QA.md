# Likely judge questions (honest, hedged answers)

1. **What does the tool actually output?** A ranked shortlist of terminal
   truncations with a predicted-disruption score, a Pareto frontier with a marked
   knee, and per-position disruption — for both an ensemble method and an MFE
   baseline. It predicts structural disruption; it does not demonstrate binding.

2. **What is the core new idea?** Scoring a truncation by its whole predicted
   structural ensemble (base-pair probabilities) instead of a single predicted
   shape, as a total variation distance from the parent, and comparing the two
   fairly through identical math.

3. **Why total variation distance?** It is a proper, bounded (0-1) distance between
   probability distributions, so disruption is interpretable and comparable, and
   the MFE baseline is exactly the same formula on a one-hot (single-shape)
   distribution. We tested that identity.

4. **Is the MFE baseline a fair comparison?** Yes by construction: it is the same
   code fed the single MFE structure as a point mass. That is the fairness argument,
   and it is unit-tested.

5. **How is this checked against data?** On published aptamers with measured
   truncations, we check whether lower predicted disruption lines up with retained binding
   (pairwise concordance). That real-label evaluation is gated until we freeze our
   analysis plan (PREREG.md) so we cannot tune on the answers.

6. **What is NOT shown yet?** Whether the ensemble method beats MFE on real
   aptamers. We built the evaluation but have not run it on real labels, and n is
   tiny. The power study is on simulated data only.

7. **How many real aptamers?** Two with rich terminal series (chloramphenicol,
   BP60) plus one single terminal case (kanamycin). That is a case study, not a
   benchmark, and we say so.

8. **With n=2-3, can you claim significance?** No. We report descriptive paired
   differences, bootstrap intervals, and a small-n warning; we do not present
   p-values as evidence below 5 parents. "No detectable difference" is not the same
   as "no difference."

9. **What is Rivas's critique and how do you handle it?** Elena Rivas notes that
   almost any sequence, even random, yields some plausible predicted structure, so
   a prediction is a possibility, not a certainty. We only ever say "predicted
   disruption," we use a RELATIVE measure (parent vs candidate), and we add a
   shuffle control to see how much of the score is generic foldability.

10. **What did the shuffle control show?** For our two parents, knee prominence was
    not unusually high versus dinucleotide-shuffled sequences (CAP ~33rd
    percentile, BP60 ~8th). That is a sobering, honest result, reported as-is.

11. **Why only secondary structure, no 3D?** Secondary structure from
    thermodynamics is fast, well-established, and needs only the sequence. 3D
    prediction and docking are far less reliable for nucleic acids and need
    infrastructure we deliberately kept out of scope.

12. **Why no machine learning?** We have almost no labeled data (a few aptamers), so
    a learned model would overfit immediately. The method is physics-only with
    fixed, pre-registered parameters — nothing is fit to outcomes.

13. **Why is MFE bias a concern?** Every benchmark aptamer's truncations were
    originally designed with MFE-family tools, so the tested set already encodes MFE
    intuition. That biases a retrospective comparison toward MFE; a prospective test
    would be stronger. The evaluator prints this disclosure.

14. **What would a null result mean?** If the ensemble method and MFE score
    truncations about equally well, that is a valid, publishable finding: for this
    task, the cheaper single-shape method may be enough. We treat a null as a real
    outcome, not a failure.

15. **What is the knee and why that rule?** The knee is the best length-vs-disruption
    trade-off on the frontier, found as the maximum distance from the chord across
    the frontier. We report its prominence continuously and make no binary "clear
    knee" call unless a threshold is pre-registered.

16. **What if there is no knee?** We fall back to the candidate closest to the ideal
    point and label it explicitly as a fallback, not a detected knee.

17. **How do you avoid tuning to get the answer you want?** All tunable numbers live
    in config.yaml and are frozen in PREREG.md before the real evaluation runs;
    sensitivity analyses report every setting rather than selecting one.

18. **How do you handle the parent's own position numbering?** Deletions never
    renumber; every kept nucleotide keeps its original parent index. The single
    1-based-to-0-based conversion is isolated and unit-tested for off-by-one errors.

19. **Does it work for DNA and RNA?** Yes; DNA and RNA use different energy
    parameters and are never pooled. The benchmark is DNA; RNA support is tested.

20. **What about binding sites in the primer regions?** A structure-only score has
    no target information, so it cannot know a cut removes a binding-critical base
    in a primer (this happened for one literature aptamer). We flag this limitation.

21. **Is it reproducible?** Yes: one seed, pinned ViennaRNA, and `make verify` runs
    the pipeline twice and checks identical output hashes plus the full test suite.

22. **How big is the search and is it fast enough?** For an 80-nt parent there are
    about 2,200 terminal candidates, scored in ~30 seconds on a laptop.

23. **How confident are the predicted structures?** Varies by position; we plot
    per-position unpaired probability and entropy, and for kanamycin we compare to
    the paper's statement that some regions are below 50% pairing probability.

24. **Could this reduce lab work?** Potentially, by prioritizing which truncations
    to synthesize first — but any "candidates saved" figure here is a retrospective
    simulation within already-tested sets, not a wet-lab claim.

25. **What are the next steps?** Freeze PREREG, run the gated real-label evaluation,
    add more aptamers with verified terminal series, and ideally a prospective test
    where the tool proposes truncations before they are measured.

## Evaluation-rule update (PREREG v2 — supplements the answers above)

- **Exactly how is the decision made?** Per parent, d_p = ensemble concordance minus
  MFE concordance. "Ensemble supported" needs d_p > 0 on BOTH parents AND a pooled
  bootstrap 95% interval (resampling variants within each parent) that excludes 0.
  Anything else is "no detectable difference". A non-null call is "robust" only if
  its direction survives every sensitivity setting, else "fragile".
- **Why resample variants, not pairs?** Pairs share variants, so a pair-level
  bootstrap gives intervals that are too narrow. We resample variants (pair-level is
  reported only as a secondary number).
- **What did the power study find about this rule?** On CAP and BP60 the ensemble and
  MFE disruption scores are almost the same ranking (r = 0.93 and 0.99), so even a
  strong planted ensemble effect rarely clears the bar: the rule is safe (low
  false-positive) but has near-zero power at n = 2. The honest expected real outcome
  is "no detectable difference".
- **Do you guard against "shorter = worse" being the real signal?** Yes. We also
  compare ensemble to a length-only baseline; a win that does not beat length-only is
  reported as "no better than length alone".
