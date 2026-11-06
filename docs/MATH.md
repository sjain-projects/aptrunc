# aptrunc core model — formal specification

> Label-free diagnostic. This does not show that any scoring method predicts function.

This document gives the notation, definitions, and the properties the code relies on,
with proofs or rigorous sketches, and cross-references each property to the test that
checks it. It describes the disruption measure `D` (the primary model) and, at the end,
the exploratory second estimator (Task 6). Nothing here uses outcome labels.

Symbols map to code in `src/aptrunc/fold.py`, `src/aptrunc/score.py`,
`src/aptrunc/generate.py`, `src/aptrunc/select.py`.

---

## 1. Sequences, positions, candidates

A parent is a string `x = x_1 … x_n` over the alphabet {A,C,G,T} (DNA) or {A,C,G,U}
(RNA); DNA and RNA are never mixed (`fold._load_params`). Positions are 1-based in the
data and user-facing output and 0-based internally; `generate.to_zero_based` is the
single conversion.

A **secondary structure** `s` on `x` is a set of base pairs `(i, j)`, `i < j`, that is
*nested* (no two pairs cross) and respects the minimum hairpin loop `j - i > TURN`
(ViennaRNA default `TURN = 3`). Let `S(x)` be the set of all such structures.

A **terminal-deletion candidate** removes `a` nt from the 5′ end and `b` from the 3′
end, `a, b ≥ 0`, `(a, b) ≠ (0, 0)`, with retained length `m = n − a − b ≥ L_min`. In
parent coordinates it keeps `start = a+1 … end = n−b`; internally the retained index set
is `R = {a, a+1, …, n−b−1}` (0-based, `generate.retained_indices`). The model also
accepts any sorted `R ⊆ {0,…,n−1}` (an internal deletion is two contiguous runs), which
is why `score` takes `retained_idx` rather than `(a, b)`.

**Count.** With `L_min` fixed and `m₀ = n − L_min`, the number of terminal candidates is
`(m₀+1)(m₀+2)/2 − 1 = Θ(n²)` (`generate.count_terminal_candidates`).

---

## 2. Boltzmann ensemble and partition function

Each structure has a free energy `E(s)` (kcal/mol) from the ViennaRNA nearest-neighbor
model (DNA: `DNA_Mathews2004`; RNA: `RNA_Turner2004`). The Boltzmann weight is
`w(s) = exp(−E(s) / RT)` with `RT = (T + 273.15) · R`, `R = 1.98717 × 10⁻³ kcal·mol⁻¹·K⁻¹`
(ViennaRNA `GASCONST`; at `T = 37 °C`, `RT ≈ 0.6164`). The **partition function** is

    Z = Σ_{s ∈ S(x)} w(s),     ensemble free energy  G = −RT · ln Z.

ViennaRNA computes `Z` (and `G`) with the McCaskill partition-function algorithm,
`O(n³)` time and `O(n²)` memory, after `exp_params_rescale(mfe)` (a scaling that prevents
overflow; Section 3). `G` is `fold.FoldResult.ensemble_energy`. Task 2 verifies `Z`/`G`
against exhaustive enumeration on short sequences.

---

## 3. Base-pair probability matrix and per-position marginals

The **base-pair probability** of `(i, j)` is the Boltzmann marginal

    P[i, j] = (1/Z) · Σ_{s ∋ (i, j)} w(s).

Code stores `P` as an `n × n` symmetric matrix with zero diagonal
(`FoldResult.bpp`, built by symmetrizing ViennaRNA's 1-indexed upper triangle). The
**unpaired probability** of position `i` is

    u[i] = 1 − Σ_{j} P[i, j]   (clipped to ≥ 0 for tiny negative round-off),

stored as `FoldResult.p_unpaired`. Each row defines a proper categorical distribution
over {paired with j (j ≠ i)} ∪ {unpaired}, because `Σ_j P[i,j] + u[i] = 1`.

---

## 4. Per-position categorical distribution and positional TVD

Fix a candidate with retained set `R`, `m = |R|`. The candidate is folded **on its own**
(the substring/ligation of the retained bases, `score.fold_candidate`), giving its own
`P^c` (`m × m`, columns in the order of `R`) and `u^c`.

For a retained parent position `p = R[k]`, define the parent-side distribution `Q^p_k`
over the category set `C = {unpaired} ∪ {r_j : j ∈ R, j ≠ p} ∪ {DELETED}`:

    Q^p_k(unpaired) = u[p]
    Q^p_k(r_j)      = P[p, j]              for j ∈ R, j ≠ p
    Q^p_k(DELETED)  = Σ_{j ∉ R} P[p, j]    (mass to removed partners)

and the candidate-side distribution `Q^c_k` on the same `C`:

    Q^c_k(unpaired) = u^c[k]
    Q^c_k(r_j)      = P^c[k, k(j)]          (k(j) = column of j)
    Q^c_k(DELETED)  = 0                     (a candidate can never pair a removed base)

Both are proper distributions (Section 7, P0). The **positional total-variation
distance** is

    TVD_k = ½ Σ_{c ∈ C} | Q^p_k(c) − Q^c_k(c) |
          = ½ ( |u[p] − u^c[k]|  +  Σ_{j ∈ R} |P[p,j] − P^c[k,k(j)]|  +  Q^p_k(DELETED) ),

which is exactly `score._tvd_core` (the last term needs no `|·|` because the candidate
mass is 0). The **disruption** of the candidate is the mean over retained positions

    D = (1/m) Σ_{k=1}^{m} TVD_k        (`score.score_ensemble`).

---

## 5. MFE as a point mass

The MFE structure `s* = argmin_{s} E(s)` assigns every position a single definite state
(a partner or unpaired): a **point mass**. Encode it as a one-hot matrix `B` with
`B[i, j] = 1` iff `(i, j) ∈ s*` (`score._onehot_bpp`). Feeding `B` (parent) and `B^c`
(candidate) through the *same* `_tvd_core` defines `D_MFE` (`score.score_mfe`). This
shared path is the fairness argument: ensemble and MFE differ only in whether the inputs
are full Boltzmann marginals or their one-hot degenerations.

---

## 6. Selection (not part of D)

`select` normalizes `D` within a parent's candidate set (min–max, or z-score as an
option) and scales length reduction to `[0,1]`, takes the Pareto frontier of (length
reduction ↑, `D` ↓), sorts non-dominated tiers, and locates the knee by maximum chord
distance; if there is no positive knee it falls back to the closest-to-utopia point,
labeled a compromise (not a detected knee). These are ranking/÷display choices layered on
top of `D`; they are analyzed for sensitivity in `docs/ABLATIONS.md` and
`docs/ROBUSTNESS.md`.

---

## 7. Properties the code relies on

**P0 (proper distributions).** For every retained `k`, `Σ_c Q^p_k(c) = 1` and
`Σ_c Q^c_k(c) = 1`.
*Proof.* Parent side: `u[p] + Σ_{j∈R, j≠p} P[p,j] + Σ_{j∉R} P[p,j] = u[p] + Σ_{j≠p} P[p,j]
= u[p] + (1 − u[p]) = 1` (diagonal is 0). Candidate side: `u^c[k] + Σ_{k'} P^c[k,k'] = 1`
and the DELETED mass is 0. ∎
*Checked by* `tests/test_bruteforce_crosscheck.py` (asserts both sides sum to 1 within
1e-6), and by the Task-2 property tests `tests/test_exact_enum.py`.

**P1 (range).** `0 ≤ TVD_k ≤ 1` and hence `0 ≤ D ≤ 1`.
*Proof.* TVD between two probability distributions on a common finite set is in `[0,1]`
(it equals `½·‖Q^p−Q^c‖₁`, and `‖·‖₁ ≤ 2` for two distributions by the triangle
inequality; it is `≥ 0` trivially). `D` is a mean of such values. ∎
*Checked by* `test_score.py::test_D_and_tvd_in_unit_interval` and the hypothesis test
`test_exact_enum.py::test_invariants_property`.

**P2 (identity at the parent).** If the candidate is the parent itself (`R = {0,…,n−1}`,
same fold), `D = 0`.
*Proof.* Then `Q^c_k = Q^p_k` for all `k` (no deleted mass, identical marginals), so every
`TVD_k = 0`. ∎
*Checked by* `test_score.py::test_parent_vs_itself_zero`.

**P3 (TVD is a metric on distributions; D is NOT a metric between candidates).**
TVD is a genuine metric on the space of probability distributions over a fixed set `C`
(non-negativity, symmetry, identity of indiscernibles, triangle inequality — standard).
`D`, however, is **not** a metric on candidates, for several independent reasons:
(i) *Different domains.* `D` is computed on the retained set `R`, which differs from one
candidate to another, so two candidates are not scored on a common space; `D` is not even
a function of two candidates but of (candidate, parent).
(ii) *Asymmetric reference.* `D` always compares a candidate to the **parent**; there is
no `D(C₁, C₂)`. Symmetry and the triangle inequality are therefore not even defined.
(iii) *No identity of indiscernibles across candidates.* Two different candidates can have
`D = 0`-like closeness to the parent without being equal to each other; and a candidate
`≠` parent can in principle have small `D`. `D` measures predicted structural disruption
relative to the parent, not a distance between truncations.
In short, the per-position building block is a metric, but the aggregate `D` is a
directed divergence-like score from parent to candidate, and must be read that way.
*Checked by* the construction itself; `test_score.py` treats `D` only as a parent-relative
score (never assumes symmetry or a triangle inequality).

**P4 (point-mass identity).** `D_MFE` equals the fraction of retained positions whose
single MFE pairing state differs between parent and candidate (a removed partner counts
as changed).
*Proof.* With one-hot inputs, `Q^p_k` and `Q^c_k` are point masses. The TVD between two
point masses is `0` if they sit on the same category and `1` if on different categories
(½·(|1−0| + |0−1|) = 1). A retained position’s parent state is: its partner’s category if
retained, `DELETED` if its MFE partner was removed (candidate mass there is 0 → different
→ TVD 1), or `unpaired`. Hence `TVD_k ∈ {0,1}` and `D_MFE = (#changed)/m`. ∎
*Checked by* `test_score.py::test_point_mass_identity` (vs the independent
`score_mfe_direct`), `test_score.py::test_mfe_values_are_k_over_m` (values are `k/m`), and
`test_score.py::test_internal_deletion_generalized`.

**P5 (lumping deleted partners is exact, not an approximation).** Replacing the
per-removed-partner categories `{r_j : j ∉ R}` by a single `DELETED` category does not
change `TVD_k`.
*Proof.* The candidate has zero mass on every removed partner. For TVD only the parent
mass matters there: `Σ_{j∉R} |P[p,j] − 0| = Σ_{j∉R} P[p,j] = Q^p_k(DELETED) = |Q^p_k(DELETED) − 0|`.
Merging categories on which one distribution is identically zero leaves the `L¹` sum
unchanged, so `TVD_k` is identical with or without lumping. Lumping is therefore an exact
simplification (chosen for `O(1)` handling of removed mass), **not** a modeling
approximation. (Note the contrast: merging categories where *both* sides have mass could
only *decrease* the `L¹` sum; that case never arises here.) ∎
*Checked by* `test_bruteforce_crosscheck.py` (the brute-force version keeps deleted mass
as explicit per-partner entries, lumps to `"del"`, and matches `_tvd_core` to 1e-10), and
by `test_exact_enum.py` on exhaustively enumerated ensembles.

**P6 (complexity).** Enumerating candidates is `Θ(n²)` (Section 1). Folding one sequence
of length `ℓ` is `O(ℓ³)` time, `O(ℓ²)` memory (McCaskill / Zuker). Scoring one candidate
with `_tvd_core` is `O(m²)` (the retained block), dominated by its fold. A full parent run
is therefore `O(n²)` folds of size `≤ n`, i.e. `O(n⁵)` worst case, reduced in practice by
the fold cache (identical retained substrings fold once) and optional multiprocessing.
Measured fits are in `docs/COMPLEXITY.md`.
*Checked by* `test_generate.py` (closed-form candidate count) and the runtime fit script
in Task 3.

---

## 8. Numerical caveats (see docs/COMPLEXITY.md)

ViennaRNA accumulates the partition function in scaled arithmetic (`exp_params_rescale`)
so `Z` does not overflow for long sequences; `bpp` row sums can exceed 1 by `O(1e-6)` from
rounding, which is why `u[i]` is clipped at 0. `D` is computed in float64. These do not
affect `D ∈ [0,1]` (clipping only tightens it).

---

## 9. Exploratory second estimator: core-structure retention probability (Task 6)

> **EXPLORATORY. NOT part of the PREREG method.** Not used by any evaluation/frozen path;
> provided only as an alternative lens; it makes no claim about function.

**Core pairs.** For a terminal candidate with retained set `R`, let the parent's MFE
structure be `s*`. The *core pairs* are the pairs of `s*` with both ends in `R`, mapped
to candidate coordinates: `core(R) = { (k(i), k(j)) : (i, j) ∈ s*, i, j ∈ R }`, where
`k(·)` is the position within `R`. For terminal deletions `R` is contiguous, so each core
pair keeps its length `≥ TURN+1` and its (retained) bases, hence stays a valid pair in the
candidate.

**Definition.** Fold the candidate on its own. Let `Z_u` be its partition function and
`Z_c` the partition function with every core pair ENFORCED as a ViennaRNA hard constraint
(`fc.hc_add_bp(i, j, CONSTRAINT_CONTEXT_ENFORCE | CONSTRAINT_CONTEXT_ALL_LOOPS)`). The
**core-structure retention probability** is

    retention(R) = Z_c / Z_u = exp( −(F_c − F_u) / RT ),   F = −RT·ln Z.

**Properties.** The constrained ensemble is the subset of candidate structures that
contain all core pairs, so `Z_c = Σ_{s ⊇ core} w(s) ≤ Z_u` and therefore
`retention ∈ (0, 1]`; equivalently `retention` is the Boltzmann probability that the
candidate ensemble contains the entire core. `F_c − F_u ≥ 0` is the constraint
free-energy penalty. If `core(R) = ∅` (the candidate retains none of the parent's MFE
pairs) we set `retention = 1` (nothing to retain). Direction is opposite to `D`: higher
retention = predicted less disrupted, so for comparison we use `D_retention = 1 − retention`.
Implemented in `src/aptrunc/retention.py`.

**Verification vs exhaustive enumeration.** On short sequences, `Z_c/Z_u` from ViennaRNA
hard constraints matches `(Σ_{s ⊇ core} w(s))/Z` from the independent enumeration of
Section/Task 2 to **max error 4.1e-5** (`retention.retention_from_enumeration`;
`tests/test_retention.py`).

**Comparison with ensemble and MFE (existing disagreement tool).** Headline disagreement
(fraction of candidate pairs ordered differently; Task 1) between the retention estimator
and each disruption score, over all candidates (ViennaRNA 2.7.2):

| parent | retention vs ensemble | retention vs MFE | ensemble vs MFE (reference) |
|---|---|---|---|
| CAP  | 0.535 | 0.462 | 0.210 |
| BP60 | 0.501 | 0.399 | 0.219 |
| KAN  | 0.737 | 0.494 | 0.452 |

Reading: the retention estimator ranks truncations markedly differently from BOTH the
ensemble-TVD and the MFE disruption scores (it disagrees with them more than they disagree
with each other). It is therefore a genuinely distinct lens, not a near-duplicate of the
primary score. Because it is exploratory and uses no labels, this says nothing about which
(if any) score tracks binding; it only characterizes the estimators. Regenerate the table
with `retention.compare_disagreement`.

---

## 10. Divergences on the same distributions, and Pinsker (Task D1)

> Companion to Section 4; diagnostic only, not a new score. Full derivation and the
> computed benchmark numbers are in `docs/DIVERGENCES.md` (`src/aptrunc/divergence.py`).

The per-position distributions `Q^p_k` (parent) and `Q^c_k` (candidate) of Section 4 admit
divergences other than TVD:

- **Jensen-Shannon divergence** `JSD = ½·KL(P‖M) + ½·KL(Q‖M)`, `M = (P+Q)/2`, in bits. It
  is symmetric, always finite, and bounded in `[0,1]`; `D_JS = mean_k JSD_k` is a bounded
  companion to `D = mean_k TVD_k`.
- **Kullback-Leibler** `KL(Q^p_k ‖ Q^c_k)` (nats) is `+∞` **exactly when the candidate
  deletes parent pairing mass** — the candidate assigns probability 0 to the `DELETED`
  category while the parent assigns it positive mass. That is the generic case for a
  truncation, so KL is not usable as a score; JSD is the bounded replacement.
- **Pinsker.** `KL(P‖Q) ≥ 2·TVD(P,Q)²`, i.e. `TVD ≤ sqrt(KL/2)`. Because the raw KL is
  `+∞` whenever mass is deleted, `divergence.pinsker_check` verifies Pinsker on
  `ε`-smoothed distributions (where KL is finite); it holds at every position with slack
  on CAP, BP60 and KAN.

*Checked by* `tests/test_divergence.py` (TVD equals `score._tvd_core`; rows are proper
distributions; JSD symmetric and in `[0,1]`; KL is `+∞` iff deleted mass > 0; Pinsker holds
on smoothed distributions).
