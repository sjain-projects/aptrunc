# KIRO / CLAUDE BUILD CONTEXT — Aptamer Truncation Tool

> Put this file in the repo root as `CONTEXT.md` AND copy it to `.kiro/steering/aptamer-context.md`
> so Kiro loads it on every task. Read the whole thing before writing code.
> Last updated: Oct 31, 2026 (v2: kanamycin + BP60 tables now verified from primary sources and shipped in data/; see section 13). Authors: Samvar Jain (builds the code), Lalith Polavarapu (lit, data, Dr. Conn coordination).

---

## 0. HOW YOU (THE BUILDING AGENT) SHOULD BEHAVE

1. **Build in milestones (Section 9). Do not skip ahead.** After each milestone: run tests, show output, stop and summarize before the next one.
2. **Never fabricate.** No invented sequences, Kd values, citations, or parameter justifications. If a piece of data is marked `TODO` or `VERIFY`, leave it as a clearly labeled placeholder and tell the user what to paste in. A test that "passes" on made-up data is worse than no test.
3. **Every tunable number lives in `config.yaml`**, never hard-coded. Several are *unresolved scientific decisions* (Section 7). Implement them as config options with the stated proposed default, and flag each as `PROPOSED, NOT FINAL` in code comments.
4. **The user is a high-school student with basic Python and no OOP.** Prefer plain functions, dataclasses at most, type hints, and short docstrings that explain *why*, not just what. No clever metaprogramming. Comment the math lines. Keep files small.
5. **Challenge weak reasoning.** If something in this spec looks wrong or contradictory, say so before coding it. (Past versions of this spec had real bugs that were caught this way — see Section 5.4.)
6. **Use spare effort on verification, not features.** Highest-value uses of budget: (a) an independent brute-force reimplementation of the TVD measure to cross-check the vectorized one, (b) property-based tests, (c) a final adversarial review pass against Section 10 (known traps).

---

## 1. PROJECT IN ONE PARAGRAPH

Aptamers are short DNA/RNA sequences that bind a target. The sequence that comes out of SELEX is usually longer than needed (30–40 nt can be fixed primer regions). Shortening ("truncation") is currently done by eyeballing one predicted structure, synthesizing several variants, and testing them. We are building a **Python tool on top of ViennaRNA** that takes one experimentally confirmed binder, enumerates terminal-deletion candidates (cut `a` nt from the 5′ end and `b` from the 3′ end, 1-nt steps), scores each candidate by how much it **disrupts the predicted structural ensemble** relative to the parent, and returns a ranked shortlist via a **Pareto frontier (length reduction vs. disruption) + maximum chord-distance knee point**. The scientific comparison is **ensemble-based scoring vs. matched MFE-only scoring** (an ablation of the same pipeline).

**Research question (LOCKED — do not reword anywhere):**
> "Can scoring aptamer truncations by their full range of possible folded shapes predict which ones actually retain function better than scoring by a single predicted shape?"

**Hard scope limits (do not violate, do not suggest violating):**
- Secondary structure only. **No** docking, MD, 3D structure prediction, machine learning, or target-specific calibration. Physics/thermodynamics only, via ViennaRNA.
- Frame as an enabling/optimization tool. Never write "revolutionary", "discovery", "novel framework", "solves". 
- Wording constraint in all outputs, docstrings, plots, and README: the tool reports **predicted disruption**. Never say "structure preserved" or "binding confirmed". A predicted structure is a possibility, not a certainty (Rivas, see Section 8).

**Status:** zero code exists. `data/`, `config.yaml`, `PREREG.md` (template), and `scripts/` are PRE-SUPPLIED with this file (section 13): use them, do not regenerate or retype data. Environment may exist. Zero experimental results by us. Everything in Section 6 is *literature data from other groups*.

---

## 2. DEADLINES AND CONSTRAINTS THAT SHAPE THE BUILD

- School science fair: ~Dec 3, 2026. Fair deliverable is **computational results only** (wet lab, if any, comes after).
- **Samvar is away at camp Nov 14–29, 2026** and wants the core pipeline built and tested *before* leaving. Priority order if time runs short: M1–M4 (Section 9) must exist and be tested; M5 (evaluation) next; extras (shuffle control, baselines) last.
- Everything must be reproducible by someone else from a clean clone: pinned versions, config file, fixed seeds, one command to rerun.

---

## 3. REPO LAYOUT TO CREATE

```
aptamer-truncation/
  CONTEXT.md                 # this file
  README.md                  # short: what it is, how to run, limitations
  PREREG.md                  # dated note: rules fixed before real benchmark results are examined
  config.yaml                # ALL tunable parameters
  requirements.txt           # pinned (pip freeze after install)
  data/
    parents.csv              # parent aptamers (see 6.x)
    variants.csv             # published truncations/variants + outcomes
    toy/                     # toy sequences NOT in the benchmark (for tests/debugging)
  src/aptrunc/
    __init__.py
    config.py                # load/validate config.yaml
    generate.py              # candidate enumeration
    fold.py                  # ViennaRNA wrapper (DNA/RNA params, caching)
    score.py                 # TVD disruption + MFE point-mass version
    select.py                # Pareto, non-dominated sorting, knee, prominence, fallback
    evaluate.py              # benchmark evaluation, metrics, stats
    baselines.py             # (late) primer-first, trim-unpaired-termini, length-only, random
    controls.py              # (late) shuffled-sequence control
    plots.py                 # frontier plot, per-position disruption plot
    cli.py                   # `python -m aptrunc.cli run|evaluate ...`
  tests/
    test_generate.py test_fold.py test_score.py test_select.py test_evaluate.py
    test_bruteforce_crosscheck.py
  results/                   # outputs; each run writes a manifest (versions, config hash, seed, date)
```

Use `src/` layout, `pytest`, `numpy`, `pandas`, `scipy`, `matplotlib`, `pyyaml`, `ViennaRNA` (PyPI wheel name is `ViennaRNA`; **verify** it installs and `import RNA` works; record `RNA.__version__`).

---

## 4. CONVENTIONS (IMPORTANT — most bugs will come from violating these)

- All sequences 5′→3′, uppercase. Input DNA may contain T; handle explicitly (see fold.py notes).
- **Parent indexing is 1-based** in data files and in the user-facing output (that is how papers state positions: "6–80" means parent nt 6 through 80 inclusive). Internally use 0-based numpy arrays but convert at the edges, with a tested helper `to_zero_based(start, end)`. Write a test for off-by-one.
- **Deletion never renumbers.** Every retained nucleotide keeps its original parent index. A candidate is defined by `(start, end)` in parent coordinates (terminal case), or more generally by a sorted tuple of retained parent indices (see 5.4 generalization).
- Candidate defined by cuts: `a` = nt removed from the 5′ end, `b` = nt removed from the 3′ end. `start = a+1`, `end = N-b`, `length = N-a-b`. The parent itself is `(a=0,b=0)`; it is the reference, **not** a candidate (exclude it from frontier/ranking).
- DNA and RNA are **never pooled** in any statistic. Current benchmark is DNA-only; RNA support must work (parameter switch + tests) but is not benchmarked.
- Results are deterministic. Any randomness (random baseline, shuffle control, bootstrap) uses `numpy.random.default_rng(seed)` with seed from config.

---

## 5. THE METHOD (FULLY DESIGNED — IMPLEMENT EXACTLY)

### 5.1 Pipeline

```
parent sequence
  → generate terminal deletions (a,b), length >= min_length
  → fold parent + every candidate: MFE structure, partition function, bpp matrix
  → score disruption D(C) vs parent: ensemble (TVD) and MFE (point-mass TVD)
  → normalize D within this parent's candidate set
  → Pareto frontier on (length reduction ↑, normalized D ↓), knee by max chord-distance
  → output ranked shortlist: 3–5 candidates + one flagged leading candidate + component scores
```

RNAfold/ViennaRNA is external infrastructure we did NOT build. Our contribution is candidate generation, the disruption measure, and the selection logic.

### 5.2 Candidate generation (generate.py)
- Enumerate all `(a,b)` with `a>=0, b>=0, (a,b)!=(0,0)`, `N-a-b >= min_length`. 1-nt increments. For N=98, min_length=15 → ~3.5k candidates; compute is trivial.
- Return a pandas DataFrame: `a, b, start, end, length, length_reduction` where `length_reduction = (N-length)/N`.
- Optional (config flag, off by default): single contiguous internal deletions — exploratory only.
- Tests: count matches closed form; no candidate shorter than min_length; no `(0,0)`; boundaries inside parent; example `a=5,b=5` on N=80 gives `start=6,end=75,length=70`.

### 5.3 Folding (fold.py)
Return for a sequence: `mfe_structure` (dot-bracket), `mfe_energy`, `pair_table` (partner index or -1 per position), `bpp` (symmetric n×n numpy array, `bpp[i,j]=bpp[j,i]=P(i pairs j)`, zero diagonal), `p_unpaired = 1 - bpp.sum(axis=1)` (clip tiny negatives to 0), `positional_entropy` (per position: Shannon entropy over {each partner j, unpaired}), `ensemble_energy`.

ViennaRNA Python-binding sketch (**verify every call against the installed version; introspect with `dir(RNA)`; do not trust this blindly**):
```python
import RNA
# DNA parameters — ViennaRNA defaults to RNA (Turner). Parameters are GLOBAL state.
RNA.params_load_DNA_Mathews2004()        # for DNA   (check name exists in installed version)
# RNA.params_load_RNA_Turner2004()       # to switch back for RNA
md = RNA.md()
md.temperature = cfg.temperature         # deg C; default 37.0
# md.salt = cfg.salt                     # mol/L; only exists in ViennaRNA >= 2.6.x — check, else skip + log
fc = RNA.fold_compound(seq, md)
ss, mfe = fc.mfe()
fc.exp_params_rescale(mfe)               # needed before pf for longer sequences
_, gfe = fc.pf()
bpp_raw = fc.bpp()                       # (n+1)x(n+1) list-of-lists, 1-indexed, upper triangle only (i<j)
```
Notes/traps:
- `fc.bpp()` is **upper-triangular and 1-indexed**. Build the symmetric 0-indexed matrix yourself and unit-test symmetry and that row sums ≤ 1 + 1e-6.
- Parameters are **global**: never mix DNA and RNA in the same process/thread. Make `fold.py` take `kind in {"DNA","RNA"}`, set params at call time, and assert/record which set is active. Run DNA and RNA benchmarks in separate processes.
- T vs U: test whether the installed version accepts `T` under DNA parameters. If not, convert T→U for folding only, keep original sequence for reporting.
- **Required test:** a fixed test sequence must give a *different* MFE energy under DNA vs RNA parameters (proves the switch works). Log the parameter set name in every results manifest.
- Cache folds keyed on `(kind, sequence, temperature, salt)`; many candidates are shared across (a,b) only via identical subsequences, but caching also makes re-runs fast. Optionally use `multiprocessing` with one process per kind.
- Folding parameters (temperature/salt) are an **open decision** (7.6). Primary run = ViennaRNA defaults + DNA params; make them config values so sensitivity runs are one flag.

### 5.4 Disruption measure — THE CORE CONTRIBUTION (score.py)

**Definition (ensemble / TVD version).** For each retained parent-indexed position `i`:
- Parent distribution `Qp_i` over categories: *unpaired*, *paired with j* for each other parent position `j`.
  `Qp_i(unpaired) = 1 - Σ_j P_parent(i,j)`.
- Candidate distribution `Qc_i` over the same categories, computed from the candidate folded **on its own** (candidate subsequence only), mapped back to parent indices.
- Category space for comparison: {unpaired} ∪ {each retained position j≠i} ∪ {one lumped "DELETED" category}. Parent probability mass of pairing with any *deleted* position goes into DELETED. Candidate mass in DELETED is always exactly 0.
- `TVD_i = 0.5 * [ |Qp_i(unp) - Qc_i(unp)| + Σ_{j retained} |Qp_i(j) - Qc_i(j)| + Qp_i(DELETED) ]`
- `D(C) = mean over retained i of TVD_i`. Bounded in [0,1] by construction (TVD between two proper distributions).

**Vectorized implementation sketch** (for terminal deletion `start..end`, 0-based slice `s:e`):
```python
Pp = parent_bpp                          # n x n symmetric
up = 1.0 - Pp.sum(axis=1)                # parent unpaired prob, clipped >= 0
Pp_sub = Pp[s:e, s:e]                    # parent pairing among retained positions
deleted = Pp[s:e].sum(axis=1) - Pp_sub.sum(axis=1)   # parent mass pairing to deleted positions
Pc = cand_bpp                            # m x m, same index order as retained positions
uc = 1.0 - Pc.sum(axis=1)
tvd_i = 0.5 * (np.abs(up[s:e] - uc) + np.abs(Pp_sub - Pc).sum(axis=1) + deleted)
D = tvd_i.mean()
```
**Generalization (build it in from the start, it is cheap and valuable):** score functions take `retained_idx` = sorted array of parent indices kept (terminal deletion = contiguous range; a single internal deletion = two ranges) plus optional per-position substituted bases. Because indices never renumber, the same math handles internal deletions (e.g., kanamycin m8, G66 deleted) and point substitutions (e.g., BP34, kanamycin m4) with no extra machinery. The primary pipeline stays terminal-only; the generalization is used for supporting-evidence analyses only.

**MFE-equivalent version (the matched baseline).** MFE assigns each position a single definite state (partner index or unpaired) = a point mass. TVD between two point masses is exactly 0 (same state) or 1 (different state). So:
`D_MFE(C) = fraction of retained positions whose single MFE pairing state differs between parent and candidate`, where a position's parent state is its partner index if the partner is retained, `DELETED` if the partner was removed (always counts as changed), or `unpaired`; candidate state is its (mapped-back) partner index or `unpaired`.
Implementing MFE as the degenerate case of the same function (feed one-hot "distributions" through the identical TVD code) is the preferred test: assert `score_mfe` computed via the special-case code equals `score_ensemble` run on one-hot inputs. **This identity is the fairness argument** — keep it tested.

**Why not the old version (DO NOT REIMPLEMENT):** an earlier L1 matrix-difference measure (a) double-counted pairs because the bpp matrix is symmetric (needed `i<j`), and (b) normalized by parent total pairing mass, which is not an upper bound because newly formed pairing adds to the numerator — disruption > 1 was possible. TVD fixes both.

**Secondary diagnostics (report, NOT part of primary score):** change in mean positional entropy; boundary-localized disruption (mean TVD_i within ±k nt of the cut sites, `k` in config, default 5). Do not combine these into the primary score (would add an arbitrary weight).

**Required tests for score.py:**
1. `D(parent vs itself)` = 0 within 1e-12, ensemble and MFE.
2. `0 <= D <= 1` for every candidate of several toy sequences (property test, hundreds of random candidates).
3. `0 <= TVD_i <= 1` per position; each distribution sums to 1 within 1e-6 (parent side including DELETED; candidate side).
4. MFE-version values are exactly `k/n_retained` for integer k.
5. **Brute-force cross-check:** write a slow, loop-based, obviously-correct TVD in `tests/test_bruteforce_crosscheck.py` that builds the explicit category dictionaries per position and compare to the vectorized result to 1e-10 on ≥ 50 random (sequence, a, b) cases. 
6. Qualitative toy test (verify numerically, don't assume): sequence `AAAAGGGGGAAACCCCCAAAA` (stem-loop with unpaired A tails). Removing only the A tails (a=4,b=4) should give a *small* D; cutting into the stem (e.g., a=7) should give a *much larger* D. Assert `D_tail_trim < D_stem_cut`. If this fails, stop and report — it indicates a bug.
7. Index mapping test: construct a case where candidate position k maps to parent index start+k; assert with an explicit small example.

### 5.5 Selection (select.py)

**Axes:** x = `length_reduction` (maximize), y = `D` normalized (minimize). Normalize `D` **within this parent's own candidate set** (min–max to [0,1]; z-score as config alternative). Also scale `length_reduction` by its max in the candidate set so both axes are [0,1] before chord geometry. Do this for ensemble and MFE separately.

**Pareto frontier:** keep non-dominated candidates (candidate i dominates j if `L_i >= L_j` and `D_i <= D_j` with at least one strict). Handle exact ties/duplicates explicitly and test them.

**Non-dominated sorting (for a total ordering, needed for rank metrics):** tier 1 = frontier; remove; tier 2 = frontier of remainder; repeat. Within a tier, order by Euclidean distance to the utopia point `(L=1, D=0)` in normalized space (ascending). Implement efficiently (n≈3.5k is fine with O(n²)-ish or a sort-based sweep; do not use anything exotic).

**Knee = maximum chord-distance rule** (NOT "maximum curvature" — that is a different quantity; do not call it that):
- Sort frontier by `L` ascending. Chord = straight line from first to last frontier point.
- For each frontier point compute signed perpendicular distance to the chord; positive side = toward utopia (low D, high L).
- Knee = point with max positive distance. `d_max` = that distance.
- **Knee prominence** = `d_max / chord_length`. **Always report it, continuously**, on every output.
- If frontier has < 3 points, or `d_max <= 0` (frontier is straight/concave), report **"no unique knee"**.
- **Fallback:** if no knee, label the closest-to-utopia candidate as `fallback_compromise`, explicitly *not* a detected knee. (Distance-to-utopia is a compromise rule, not a knee-detection method. Never describe it as knee detection.)
- Optional binary call "clear knee yes/no" via `knee_prominence_threshold` in config. **The 10% number is an unvalidated placeholder.** Default = `null` (report prominence only, make no binary call). If a threshold is wanted, derive it from a *null distribution* of prominence computed on randomized/synthetic frontiers (shuffle D values across lengths, or random monotone curves), independent of outcome labels. Implement a function `null_prominence_distribution(n_frontier_like, n_sims, seed)` but do not use it to tune on benchmark outcomes.
- Multiple near-equal knees: report all as alternatives; leading candidate = the one closest to utopia. (Optional; keep simple.)
- **No clustering before the math.** Use the full candidate set for frontier/knee/ranking. Only the human-facing display list may be simplified (e.g., collapse candidates differing by ≤1 nt in output tables).

**Output of a run (per parent, per method):** `results/<parent>/<method>_candidates.csv` (all candidates with a,b,start,end,length,L,D_raw,D_norm,tier), `<method>_frontier.csv`, `shortlist.json` (3–5 candidates + leading candidate + knee prominence + flags + parameters used), `frontier_<method>.png`. Shortlist selection rule: top candidates by (tier, distance-to-utopia) with display de-duplication; leading candidate = knee if exists else fallback (labeled).

**Required tests for select.py:** hand-built point sets with known frontier/knee (e.g., an L-shaped frontier → knee at the corner; a straight-line frontier → "no unique knee"); frontier correctness vs brute-force O(n²) dominance; tier sort partitions all points exactly once; prominence in [0,1]-ish and equals computed value on a known example; fallback is labeled as fallback.

### 5.6 Evaluation (evaluate.py) — see also Section 7 for open decisions

**Unit of analysis = the parent aptamer**, not the truncation row. Truncations from the same parent are not independent; never split rows randomly across train/test.

**Grouped leave-one-aptamer-out (LOO):** because scoring parameters are **fixed, not fitted**, there is nothing to train; LOO is satisfied by construction (each parent is evaluated independently with no information from other parents). Implement the evaluation loop in a way that *structurally* cannot leak (per-parent function that takes only that parent's data + the config) and say so in the README. If anyone later adds a fitted parameter, it must go through nested leave-one-parent-out.

**For each parent with a usable terminal series:**
1. Generate the full candidate set and score it (ensemble and MFE, plus baselines when available).
2. Look up each published variant `(start,end)` in the candidate set (assert it is present; variants not expressible as terminal deletions or below `min_length` are **excluded from rank metrics** and logged).
3. Rank the *tested* variants by method (tier ascending, then distance-to-utopia ascending — tiers computed on the **full candidate set**, then restricted to tested variants).
4. Outcome label per variant from `ratio = Kd_variant / Kd_parent` (same publication, same assay — never compare raw Kd across studies): success if `ratio <= success_ratio` (see 7.4); keep the continuous ratio too.

**Metrics (per parent, per method):**
- Primary candidates (decision pending, 7.3): *rank of first success* (and reciprocal rank = 1/rank); *top-1 success* (is the best-ranked tested variant a success?).
- Secondary: *pairwise concordance* (fraction of (success, failure) pairs where the success is ranked better; ties = 0.5; threshold-free and imbalance-safe — preferred over raw accuracy); *balanced accuracy* using the rule "predicted functional if D_norm ≤ D_norm of that method's leading candidate" (no tuned threshold); precision/recall; Spearman correlation between D_raw and log(ratio) per parent.
- Report **never raw accuracy** (published series skew toward successes).

**Aggregate across parents (paired by parent, ensemble − MFE):** report per-parent metric values, the paired difference per parent, mean difference, an effect size (e.g., mean paired difference / SD, or Cliff's delta over pairs), and a bootstrap-over-parents CI **with an explicit warning when n_parents < 5** that the CI is wide and not meaningful as inference. With n=3–4 parents, even an exact Wilcoxon signed-rank cannot reach p<0.05 (minimum two-sided p for n=4 is 0.125), so **do not present p-values as confirmatory**; present descriptive paired differences + CIs and state plainly that "no detectable difference" ≠ "no difference". Optional exploratory within-parent label-permutation test. The output must distinguish "evidence of no effect" from "insufficient evidence."

**Sensitivity analyses (config-driven, one flag each):** `success_ratio ∈ {1.5, 2, 3}`; `min_length ∈ {15,20,25}`; temperature default vs assay temperature; with/without patent-sourced or non-peer-reviewed data (flag in `variants.csv`); with/without the parents whose truncations were designed with the same tool family (all of them were MFE-family — see 8.2).

**Supporting-evidence analysis (not part of the rank metrics):** for variants that are point substitutions or single internal deletions (kanamycin m4, m8; BP-series mutants), compute ensemble vs MFE disruption using the generalized scorer and report whether larger disruption goes with larger Kd loss. Label this "supporting structure–function evidence", n tiny, purely descriptive.

### 5.7 Baselines and controls (LATE; `baselines.py`, `controls.py`)
All **proposed, not yet confirmed by the authors** — implement behind config flags, off by default until the authors approve:
- `length_only`: shortest first.
- `primer_first`: rank candidates that remove annotated primer regions first (needs per-parent primer boundaries in `parents.csv`; chloramphenicol: 1–20 and 61–80).
- `trim_unpaired_termini`: trim terminal nucleotides that are unpaired in the parent MFE structure.
- `random`: random candidates of matched length (seeded; report the distribution over many draws).
- **Shuffle control** (suggested after the Rivas correspondence): run the full pipeline on dinucleotide- or mononucleotide-shuffled versions of each parent (seeded, many shuffles) and report how the distribution of D, frontier shape, and knee prominence compare to the real parent. Purpose: show how much of the score reflects generic foldability rather than anything functional. For the shuffle control the "outcomes" don't exist, so it only characterizes score distributions — be clear about that.

Not allowed as a baseline: RaptScore (needs multi-round SELEX FASTQ + measured activity that our benchmark papers don't provide). Say so in the README.

---

## 6. DATA (VERIFIED vs UNVERIFIED — OBEY THE LABELS)

Create `data/parents.csv` columns: `parent_id, name, kind(DNA|RNA), length, sequence, kd_value, kd_unit, kd_method, primer_5p_end, primer_3p_start, source_doi, notes, status`.
Create `data/variants.csv` columns: `parent_id, variant_id, start, end, sequence, kd_value, kd_unit, variant_type(terminal|internal_deletion|substitution|other), outcome_ratio, peer_reviewed(bool), source_note, status`.
A `status` column of `verified` | `TODO_paste_from_paper` | `unverified`. **The evaluator must refuse to include `TODO_*` rows and must print how many rows were excluded and why.** Write a loader test asserting each `verified` variant's `sequence` equals `parent[start-1:end]` (this check already passes for chloramphenicol).

### 6.1 Chloramphenicol aptamer — VERIFIED (all 10 variants checked against their stated boundaries)
- Source: Sharma R, Mukherjee M, Bhatt P, Raghavarao KSMS. *Biosensors* 2023;13(6):660, doi:10.3390/bios13060660. **Use the published version, not the preprint** (preprint has an internal LOD inconsistency: 32.87× vs 179.10×). The published-version Kd table should be re-checked against the numbers below by the authors.
- DNA, unmodified (biotinylated for BLI). Parent 80 nt, Kd 0.704 µM (BLI). Bases 1–20 and 61–80 = SELEX primer regions; consensus binding bases ≈ 46–50.
- Parent: `AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCCCACGGTCGGCGAGTCGGTGGTAGCCTATGCGTGCTACCGTGAA`
- Variants (parent positions → Kd µM, ratio vs parent). Variant sequences must be *derived* from the parent by slicing and asserted in the loader test, not hand-typed:

| id | start–end | len | Kd (µM) | ratio | outcome (≤2×) |
|----|-----------|-----|---------|-------|---------------|
| 2  | 6–80  | 75 | 0.877 | 1.25 | success (≈equal) |
| 3  | 1–75  | 75 | 0.645 | 0.92 | success (≈equal) |
| 4  | 6–75  | 70 | 0.661 | 0.94 | success (≈equal) |
| 5  | 21–80 | 60 | 1.712 | 2.43 | failure |
| 6  | 1–60  | 60 | 4.014 | 5.70 | failure |
| 7  | 21–60 | 40 | 0.370 | 0.53 | success (better) |
| 8  | 31–80 | 50 | 0.153 | 0.22 | success (better) |
| 9  | 1–50  | 50 | 0.092 | 0.13 | success (better) |
| 10 | 31–50 | 20 | 3.109 | 4.42 | failure |
| 11 | 41–80 | 40 | 0.426 | 0.61 | success (better) |

  (4 improved, 2 about equal, 4 worse per the paper's own framing; row 2 is 1.25× worse and counts as "≈equal" under our ≤2× rule — the threshold is an open decision, 7.4.) Compute ratios from Kd in code rather than trusting the ratio column.
- Caveat to preserve in outputs: the authors designed these truncations with **Mfold** → MFE-biased test set (8.2). Replicate count/error not reported in their Table 2.
- Cheaper alternative assay used there for downstream sensing: gold-nanoparticle colorimetric, A610/A520.

### 6.2 Kanamycin aptamer s12_13_82 — VERIFIED PARENT; ONE terminal variant recoverable from text
- Source: *Int J Mol Sci* 2025;26(22):11234, doi:10.3390/ijms262211234 (Samokhvalov, Maksimenko, Zherdev, Dzantiev). Parent 98 nt, unmodified DNA. ITC (MicroCal PEAQ-ITC) at **25 °C** in binding buffer BB (20 mM Tris-acetate pH 7.4, 50 mM Na-acetate, 3 mM Mg-acetate). Parent Kd **475 ± 44 nM** (text/Table 3; abstract rounds to 470 ± 40). CD-negative for G-quadruplex (authors call CD "a rough estimation").
- Parent sequence (transcribed from the paper's Table 1 position rows; consistency-checked against five nucleotide identities the text states: A41, C65, G50, G66, G76): `ATACCAGCTTATTCAATTCAGGGCGGTATGAGGCTCGATCAAGGTCGGAGCGAGAATTTTTTCGCGGAGTCGGCTGGATCAGATAGTAAGTGCAATCT`. Structure of the library: primer regions + 11-nt capture probe + N10 + N40 random regions.
- Variants (Kd nM ± SD; ratio vs 475): m1 96 ± 8.7 (0.20); m2 101 ± 8.0 (0.21); m4 199 ± 24.9 (0.42); m5 106 ± 8.7 (0.22); m6 519 ± 48.4 (1.09); m7 109 ± 14.9 (0.23); m8 2200 ± 352 (4.63). **Correction to earlier docs: m8 is 4.6x WORSE than the parent (2200 vs 475 nM); the paper's "22-fold" matches 2200/101 = 21.8, i.e. relative to a ~100 nM background construct (most likely m2; the main text does not say which), so the G66 deletion was evidently made in a modified background.** Do not call m8 a 22x loss versus parent.
- Only **m1 = parent nt 37–80 (44 nt)** is a pure terminal truncation with a sequence derivable from the text. m2, m4–m8 involve added GC pairs, point changes, internal edits, or hairpin shortening; their exact sequences exist only in figure images. They are in `variants.csv` with `variant_type=non_terminal_unmapped`, `status=sequence_in_figure_only`: **excluded from rank metrics, and from the generalized-scorer analysis until their sequences are read from the figures and verified by a human.** Do not infer them.
- Use: m1 is the one terminal case. Per-position uncertainty plot for this parent should be compared with the paper's statement (base-pairing probability < 50% in ~42–47 and ~70–75 from NUPACK and RNAfold; NUPACK 4.2, 4.0, UNAFold, RNAfold disagree). Compare, do not over-interpret. Truncations designed with NUPACK (MFE-family bias, see 8.2).
- Wet-lab note (irrelevant to code): small-molecule assay for Dr. Conn's lab is unresolved.

### 6.3 BP60 bisphenol A aptamer — VERIFIED, 11 terminal variants (the project's second rich series)
- Source: Liu L, Yu H, Zhao Q. *Biosensors* 2022;12(11):913, doi:10.3390/bios12110913. Parent 60 nt, unmodified DNA, ITC (MicroCal PEAQ-ITC). Binding buffer 25 mM Tris-HCl pH 8.0, 100 mM NaCl, 25 mM KCl, 10 mM MgCl2, 2% DMSO. ITC temperature not stated in the main text. Parent Kd 15.8 ± 2.0 µM.
- Parent (paper Table 1): `CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACAGCTGTTATAGACGTCTCCAGC`.
- **Data-quality flag:** the paper's Section 3.1 text prints a different sequence labeled BP60 (it does not match Table 1). Table 1 is used because every truncation in Table 1 is an exact subsequence of it (verified by script). Ask the authors/Dr. Conn to note this discrepancy; do not "fix" it silently.
- All 11 variants are terminal deletions of the Table 1 parent (verified by slicing): BP55 (1–55) 11.6 ± 1.0; BP50 (1–50) 9.5 ± 0.5; BP45 (1–45) 12.5 ± 0.8; BP40 (1–40) 15.4 ± 0.9; BP35 (1–35) 20.2 ± 1.0; **BP34 (2–35) 307 ± 249** (loses the 5' C of BP35; ratio 19.4, SD enormous); BP33 (1–33) 10.5 ± 1.5; BP31 (2–32) 13.4 ± 1.5; BP29 (3–31) 12.4 ± 3.4; BP27 (4–30) 56 ± 9.0 (ratio 3.5); **BP25 (5–29) = NB (no binding in ITC)** → `censored_no_binding=True`, label failure, no ratio. Earlier docs worried BP34 might be a substitution: it is not, it is a 1-nt 5' deletion of BP35.
- Outcome at ratio ≤ 2: 8 successes (BP55, 50, 45, 40, 35, 33, 31, 29), 3 failures (BP34, BP27, BP25). BP35 (ratio 1.28) and BP40 (0.97) are "≈ equal"; the series is fairly monotone-tolerant until ~29 nt, with a sharp cliff, which makes it a good stress test.
- Label-confidence: BP34's SD (± 249 µM) is huge but its ratio (19x) stays far above any threshold, so label is robust; BP35 (1.28 ± ~0.15) is safely below 2. No variant straddles ratio 2 within error except possibly none: still compute the flag in code, do not assume.
- Point-mutation series (BP33-19GT etc.) is in the paper's Supplement Table S1 (not accessed); out of scope for the primary analysis.
- Truncations designed with Mfold (MFE-family bias, 8.2). Replicates/error: SDs given in Table 1.

### 6.4 AChE aptamer R15C19 — BLOCKED (variant sequences are in an inaccessible supplement)
- Source: Le TT, Chumphukam O, Cass AEG. *RSC Advances* 2014;4(88):47227–47233, doi:10.1039/C4RA08243E. Parent 77 nt DNA, Kd 174 ± 27 pM (ELONA). Dr. Conn offered to fetch the supplement via Emory.
- Parent: `AAGCATCCGCTGGTTGACTGTAGCTCTGGCAGACGTAGTGTGAAGGTACCAGCTATTGGGATCTTGGACCCTGCGAA`
- Known qualitative outcomes (from text; the Kd table was an image): 3′ deletions of 18, 26, 27 nt → no loss; 29 nt (3 more) → ~30× loss; 35 nt → ~80× loss. 5′ deletions of 9 and 11 nt → no loss; 13 nt → ~1000× loss; ≥15 nt → complete loss. Minimal construct Δ(11 at 5′)Δ(27 at 3′), 39 nt (parent positions 12–50, **inferred by us, VERIFY against supplement**), Kd 14 ± 1 pM (≈12× better): `GGTTGACTGTAGCTCTGGCAGACGTAGTGTGAAGGTACC`.
- Binding needs 7 nt of the 5′ primer region → a hard test for any structure-only scoring. Keep it `status=TODO` until the supplement arrives; the loader must not use the qualitative statements as rows.

### 6.5 Other literature candidates (NOT in the benchmark yet; do not load)
VEa5 (VEGF165; non-monotonic series; sequences in a figure), s23 RNA, NF-κB R1, ADAR 11Dr7 (unmodified RNA, sequences in figures). Excluded classes: any chemically modified aptamer (2′-F, 2′-OMe, LNA, phosphorothioate, SOMAmer bases, inverted-dT, mixed backbone), fluorogenic G-quadruplex RNAs (Spinach/Broccoli/Mango), anything with an essential G-quadruplex or pseudoknot. If any is added later, it needs its own verified rows.

### 6.6 Application target (phase 2, later)
Dr. Conn leans CspZ aptamer Apta11 (*Borrelia burgdorferi*), doi:10.1038/s42003-025-08034-7, 76 nt DNA, Kd 10.6 nM (BLI), CD-negative for G-quadruplex, sequences in supplementary Table 4. Alternatives: DK3 (DKK-1), GBI-10 (tenascin-C; **two conflicting published sequences — do not use until resolved**). The tool must accept any new parent via CSV with no code change; build `cli run --parent-csv`.

---

## 7. OPEN DECISIONS (implement as config; each default is a PROPOSAL; authors decide, then freeze in PREREG.md)

7.1 **min_length**: placeholder 15 nt (unjustified). Proposed basis: smallest functional truncations in the benchmark are 29 nt (BP60: BP29) and 33 nt (BP33), 40 nt (chloramphenicol 21–60/41–80), 44 nt (kanamycin m1); the failures at 20 (CAP 31–50), 25 (BP25 no binding) and 27 nt (BP27) must remain in the candidate space. Keep default 15; always run sensitivity at 20 and 25; note this in outputs. Ask Dr. Conn once the target is fixed.

7.2 **knee_prominence_threshold**: default `null` (report continuously). See 5.5.

7.3 **Primary metric**: (a) reciprocal rank via non-dominated sorting, or (b) top-1 success with on-frontier rate/top-3 as secondary. Implement both; **do not pick a winner on results.** Pre-register the choice in PREREG.md first. Suggestion to the authors: (a) is richer and now implementable; use (b) as the headline for readability only if n is tiny.

7.4 **Success/failure threshold**: proposed `success_ratio = 2.0` (variant Kd ≤ 2× parent Kd counts as retaining function), sensitivity at 1.5 and 3. Rationale to state: ITC/BLI replicate variability is often within ~2×, so smaller differences are not interpretable (check against each paper's own reported errors — e.g., BP34's huge SD). Keep continuous ratios everywhere; binary labels only where a metric requires them. This is a scientific judgment for Lalith and Dr. Conn, not a default to bury.

7.5 **Statistics**: descriptive paired differences + bootstrap CI + effect size; no confirmatory p-value at n<5 (see 5.6).

7.6 **Folding conditions**: primary run = ViennaRNA defaults (37 °C) with DNA parameters, chosen *before* seeing results to avoid tuning. Sensitivity: the assay temperature and salt correction (if `md.salt` exists in the installed version) for each paper's buffer (e.g., chloramphenicol buffer: 100 mM NaCl, 2 mM MgCl₂, 5 mM KCl, 1 mM CaCl₂, pH 7.6; assay temperature **not yet verified**). Do not tune temperature to maximize the ensemble-vs-MFE gap.

7.7 **Additional baselines + shuffle control**: proposed, unconfirmed (5.7).

7.8 **Pre-registration**: before the first real-benchmark run of `evaluate.py`, create `PREREG.md` containing the dated frozen config (hash), metric choices, threshold, and the sentence "scoring and evaluation rules fixed before final results were examined". Commit and tag it (`git tag prereg-v1`). Development/debugging uses toy sequences only. If rules change afterwards, add a dated amendment — never silently edit.

---

## 8. SCIENTIFIC HONESTY CONSTRAINTS (must be reflected in README, plots, and output text)

8.1 **Rivas critique (primary-source expert feedback).** Dr. Elena Rivas (Harvard): "Most RNA sequences, including random sequences, are going to produce some plausible structure. Thus, a structure generated just based on a prediction method using only the sequence is just a possibility, never a certainty." (Gao, Yang & Rivas 2023, IUBMB Life 75(6):471–492, doi:10.1002/iub.2694.) Consequence: say "predicted disruption" everywhere; our measure is *relative* (parent vs candidate) and validated against experimental outcomes rather than assumed correct. Whether a relative measure escapes her concern is an open question that was sent to her and is unanswered.

8.2 **MFE selection bias.** Every benchmark parent's published truncations were designed with MFE-family tools (Mfold for chloramphenicol; NUPACK for kanamycin). The tested set already encodes MFE intuition, which biases a retrospective comparison *toward the MFE baseline*. The evaluator output must print this disclosure. A prospective test (new truncations proposed by the tool) is the stronger evidence; the retrospective result is suggestive only.

8.3 **Small n.** 3 verified parents (chloramphenicol, BP60, kanamycin), 4 if AChE arrives. **Two parents have rich pure-terminal series: chloramphenicol (10 variants) and BP60 (11 variants incl. one no-binding)**; kanamycin has exactly one terminal case (m1). That is n=2 usable parents for rank metrics (n=3 only if kanamycin's single variant is allowed, which it should not be for rank metrics). The honest headline is "two terminal-series case studies plus one supporting data point," not a benchmark. Never write a conclusion that outruns this. A negative or null result (ensemble ≈ MFE) is a valid, reportable outcome and must be presented as such.

8.4 **Retrospective scope.** Published studies test a subset of possible truncations. Untested candidates cannot be labeled failures and are excluded. Any "number of candidates saved" figure is a retrospective simulation within tested sets only — **do not produce or imply a wet-lab trial-reduction claim.**

8.5 **Ligand-induced folding.** Targets can induce folding (the AChE authors warn that predictions of the unbound structure "could be misleading"). We model the free state. State this limitation.

8.6 **Binding-critical nucleotides can sit in primer regions** (AChE: 7 nt of the 5′ primer needed). A structure-only score with no target information may not protect them.

8.7 **Prior art, described fairly** (use in README "Related work"; hedge novelty): RaptRanker and APTANI2 rank candidates from HT-SELEX pools before a binder is confirmed (different stage). ValFold (Akitomi 2011) is purpose-built for truncation with free-energy-based prediction; its CastOff motif function needs a SELEX sequence set — do **not** claim it "uses a single MFE structure." RaptScore (Kimura-Yamazaki 2026, NAR 54:gkaf1480) is LLM-based, SPR-validated, and reported a 10-nt truncation; it needs target-specific multi-round SELEX data plus measured activity for calibration; we need neither. APTAMD (Díaz-Fernández 2025, JCIM 65:4128) uses MD; it *builds* 3D models computationally (it does not need a pre-solved structure); its limit is MD infrastructure/compute. Cho et al. 2025 (Comput Struct Biotechnol J) guides truncation using the distribution of secondary structures (COVID DNA aptamer, 76→67 nt) — closest prior art to our thesis and **not yet read**. Allowed novelty wording only: "Based on the literature reviewed to date, no identified method uses thermodynamic ensemble structural information to guide truncation of an already-confirmed binder directly from sequence alone, without target-specific experimental calibration." Never "no existing method."

---

## 9. BUILD ORDER (MILESTONES — stop after each, run tests, summarize)

**M0 — Scaffold (≈ short).** Repo layout, `pyproject.toml`/`requirements.txt`, install ViennaRNA, `pytest` runs, `config.yaml` + loader, git init with a first commit. Write the manifest helper (records python version, package versions incl. `RNA.__version__`, config hash, seed, date/time) used by every run.
*Done when:* `pytest` passes a trivial test and `python -c "import RNA; print(RNA.__version__)"` works.

**M1 — generate.py + tests.** As 5.2. Include the 1-based/0-based helper and off-by-one tests.

**M2 — fold.py + tests.** As 5.3. DNA vs RNA parameter switch test (different MFE), T/U handling, bpp symmetry, row sums ≤ 1, positional entropy ≥ 0, cache. Short README note on the global-parameter trap.
*Checkpoint with the user:* print the MFE structure and the per-position unpaired probability for the chloramphenicol parent and for toy sequences; the user eyeballs sanity.

**M3 — score.py + tests (the most important milestone).** As 5.4 including the brute-force cross-check, the point-mass identity test, the stem-loop toy test, and the generalized `retained_idx` interface. Do not proceed until all pass.

**M4 — select.py + plots + CLI `run`.** As 5.5. End-to-end: `python -m aptrunc.cli run --parent chloramphenicol` writes candidates, frontier, shortlist.json, frontier plot (axes labeled, knee marked, prominence printed, fallback visibly labeled "fallback, not a detected knee"), per-position disruption plot for the leading candidate. Run on toy sequences first, then the chloramphenicol parent.
*This is the minimum presentable system for the school fair* (with M5 results).

**M5 — evaluate.py.** As 5.6. Loader for `parents.csv`/`variants.csv` with status filtering; run on chloramphenicol first; produce per-parent table (rank of first success, reciprocal rank, concordance, balanced accuracy, Spearman) for ensemble vs MFE (+ length-only if enabled); print the MFE-bias disclosure and the small-n warning. Sensitivity flags. Kanamycin m1 and the generalized-scorer supporting analysis after the user pastes Table 1 data.

**M6 — Pre-registration + reproducibility pass.** Freeze config, write PREREG.md, tag, rerun end-to-end from a clean venv, confirm identical outputs (hash the CSVs). `requirements.txt` from `pip freeze`. Seeds in config.

**M7 — Extras (only if time allows, and only if the authors confirm):** baselines, shuffle control, entropy–advantage exploratory analysis, SHAPE-style entropy plot for kanamycin vs the paper's uncertainty statement.

**M8 — Adversarial review (use spare budget here).** Re-read Sections 5, 8, 10. Try to break the code: random-sequence fuzzing, edge candidates (shortest, cuts at one end only), duplicate (L,D) ties, constant-D candidate sets (normalization divide-by-zero), tiny frontiers. Report findings instead of silently patching.

---

## 10. KNOWN TRAPS (check each explicitly)

1. `fc.bpp()` is upper-triangular, 1-indexed → symmetrize and re-index; row sums ≤ 1.
2. ViennaRNA parameters are global → DNA/RNA mixing bug risk. Log active parameter set.
3. Forgetting `exp_params_rescale(mfe)` before `pf()` can cause overflow/garbage on longer sequences.
4. Parent index vs candidate-local index confusion in the TVD (map candidate position k → parent index `start + k` in 1-based terms). Unit test it.
5. The DELETED category: parent mass pairing to deleted positions must be counted; candidate side is 0. Missing this makes the measure blind to pairing lost to deletion.
6. Min–max normalization with zero range (all D equal) → handle, don't divide by zero.
7. Comparing across parents using raw D — don't. Normalize within each parent's candidate set; compare *ranks/metrics*, not raw scores, across parents.
8. Ratio direction: `ratio = Kd_variant/Kd_parent`; **lower Kd = tighter binding = better**. ratio < 1 is improvement. Easy to invert; test with the chloramphenicol table (variant 9 ratio ≈ 0.13 = success).
9. Rank-metric ties (equal tier and distance) → deterministic tie-break (e.g., by length reduction then start), documented.
10. Don't evaluate on variants that aren't in the candidate set silently — log and exclude.
11. Never let the evaluator touch `TODO_*` rows; never "complete" missing data with guesses.
12. Don't tune anything (min_length, temperature, threshold, normalization) by looking at ensemble-vs-MFE results. Sensitivity runs report all settings; they don't select one.
13. Don't describe distance-to-utopia as knee detection; don't call chord-distance "curvature."
14. Overclaim guard: scan README/output strings for "preserve(s) structure", "confirmed binding", "discovery", "revolutionary", "outperforms" and fail a test if they appear.

---

## 11. ACCEPTANCE CHECKLIST (the build is "done" when all are true)

- [ ] `pytest` green, including the brute-force TVD cross-check and the point-mass identity test.
- [ ] One command reproduces candidates, frontier, shortlist, and plots for the chloramphenicol parent from a clean venv.
- [ ] DNA parameter switch demonstrably active and logged; manifest records versions/config hash/seed.
- [ ] Every number that could be "tuned" is in `config.yaml` and listed in PREREG.md.
- [ ] Evaluator prints: n parents used, n variants used/excluded + reasons, MFE-selection-bias disclosure, small-n warning.
- [ ] No fabricated data: all `verified` rows trace to a DOI; all gaps are explicit TODOs.
- [ ] README states limitations (8.1–8.6) and hedged novelty wording (8.7).

---

## 12. WHAT TO ASK THE USER FOR (don't guess — ask, then continue with everything else)

1. (DONE in v2) Kanamycin parent + Kd values and BP60 Table 1 are in `data/`. STILL NEEDED: kanamycin variant sequences m2, m4–m8 exist only as figure images (Figures 5 and 7); the user should read them from the figures or ask the corresponding author before they are used.
2. Confirm the BP60 sequence discrepancy (Table 1 vs Sec 3.1 text) with the authors, and the ITC/BLI temperatures where stated as not given.
3. Confirm the success threshold (7.4), the primary metric (7.3), and whether to enable the extra baselines/shuffle control (7.7).
4. AChE supplement status (blocked; Dr. Conn may obtain it).
5. Assay temperature/buffer for each benchmark paper if they want the sensitivity run in 7.6.

---

## APPENDIX A — PROMPT TO PASTE INTO KIRO TO START

> Read `CONTEXT.md` fully. Use Spec mode: generate `requirements.md`, `design.md`, and `tasks.md` from it, following Section 9's milestones M0–M6 (M7 optional, M8 at the end). Do not write code for a milestone until its tasks exist. Work one milestone at a time; after each, run the tests, show me the output, and stop. Obey Section 0 (no fabrication — leave TODO placeholders and ask me for the kanamycin and BP60 tables), Section 4 (conventions), and Section 10 (traps). If anything in the spec looks wrong or ambiguous, tell me before implementing it. Start with M0 and M1.

## APPENDIX B — PROMPT FOR THE ADVERSARIAL REVIEW PASS (M8)

> Act as a hostile reviewer of this repo against `CONTEXT.md` Sections 5, 8, and 10. Don't fix anything yet. Produce a list of (1) correctness bugs or off-by-one risks, (2) places where the code or text overclaims, (3) places where a hard-coded number should be in config, (4) missing tests. Rank by severity, cite file and line, and propose the minimal fix for each.

---

## 13. FILES SUPPLIED WITH THIS CONTEXT (put in the repo before starting; do not regenerate)

| file | what it is |
|------|-----------|
| `data/parents.csv`, `data/variants.csv` | Verified data generated by `scripts/build_data.py` from primary-source tables. 4 parents (BP60, CAP, KAN verified; ACHE blocked), 28 variant rows. Loader tests must assert `sequence == parent[start-1:end]` for every `verified` terminal row. |
| `scripts/build_data.py` | Rebuilds the CSVs and fails loudly on any slice mismatch (transcription check). |
| `scripts/viennarna_smoke.py` | Confirms the ViennaRNA calls on the installed version. Verified on ViennaRNA 2.7.2: `params_load_DNA_Mathews2004` and `params_load_RNA_Turner2004` exist; `RNA.md().salt` exists; `T` is accepted under DNA parameters (no conversion needed, but keep the test); bpp is upper-triangular 1-indexed, symmetrized shape (n,n), max row sum < 1; the same CAP sequence gives MFE -9.8 (DNA) vs -30.1 (RNA params), so the switch works. |
| `config.yaml` | All tunables, with PROPOSED defaults. |
| `PREREG.md` | Template; to be filled and frozen by the authors, then `git tag prereg-v1`. |
| `data/toy/toy_sequences.csv` | Toy stem-loop for the qualitative test (verified fold under DNA params: `....(((((...))))).... `). |

### Verified outcome table (ratio = Kd_variant / Kd_parent; success if <= 2.0)
CAP: successes seq 2,3,4,7,8,9,11; failures seq 5 (2.43), 6 (5.70), 10 (4.42).
BP60: successes BP55, 50, 45, 40, 35, 33, 31, 29; failures BP34 (19.4), BP27 (3.54), BP25 (no binding).
KAN: m1 success (0.20); only terminal case; excluded from rank metrics.
Note CAP seq 5 (ratio 2.43) is near the threshold: it flips to success at success_ratio = 3; this is exactly what the sensitivity analysis is for.

### Data quirks the code must not hide
1. BP60: Sec 3.1 text sequence differs from Table 1 (Table 1 used; see 6.3).
2. Kanamycin m8 is 4.6x worse than the PARENT, not 22x (the paper's 22x matches 2200/101 = 21.8, a ~100 nM background construct; background not stated in text). Variant comparisons must always use the same-paper parent Kd unless a background construct is explicitly modeled.
3. CAP Kd values are best-of-replicates with no errors; BP60 and KAN have SDs. Evaluation must not treat these as equally certain.
4. Assay temperatures: KAN 25 °C stated; CAP and BP60 not stated in the main text (do not invent; the supplement may have them).
5. Chloramphenicol published paper contains both 32.87x and 179.10x LOD-improvement numbers (irrelevant to Kd; do not cite either).
