# Glossary (high-school reading level)

- **Aptamer** — a short single strand of DNA or RNA that folds into a shape and
  binds a specific target molecule, a bit like a small antibody made of nucleotides.
- **SELEX** — the lab process that fishes aptamers out of a huge random pool over
  several rounds of selection. The winners usually carry extra "primer" ends.
- **Truncation** — cutting an aptamer shorter (here, trimming the two ends) to make
  it cheaper and easier to use, ideally without breaking its binding shape.
- **MFE (minimum free energy) structure** — the single most stable predicted fold
  of a sequence. One shape, treated as the answer.
- **Partition function** — a calculation over ALL possible folds at once, weighting
  each by how stable it is. It gives probabilities instead of one shape.
- **Base-pair probability** — from the partition function: the probability that two
  specific positions pair with each other across all folds. Stored as a matrix.
- **Ensemble** — the whole weighted collection of possible folds, summarized by the
  base-pair probabilities.
- **TVD (total variation distance)** — a 0-to-1 number for how different two
  probability distributions are (0 = identical, 1 = no overlap). We use it to
  measure how much a cut changes each position's pairing.
- **Disruption score D** — the average TVD over the kept positions; our main score.
- **Pareto frontier** — the set of candidates where you cannot get shorter without
  becoming more disrupted (the best available trade-offs).
- **Knee** — the point on that frontier with the best balance, found as the point
  farthest from the straight line (chord) joining the frontier's ends.
- **Kd (dissociation constant)** — how tightly an aptamer binds; LOWER Kd = tighter
  binding. We compare a variant to its parent as a ratio, Kd_variant / Kd_parent.
- **ITC (isothermal titration calorimetry)** — a lab method that measures binding
  (and Kd) by the tiny heat released when molecules bind.
- **BLI (biolayer interferometry)** — another lab method for measuring binding
  strength, by light interference as molecules stick to a sensor tip.
