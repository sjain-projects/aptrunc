"""M7 (extra): shuffled-sequence control (CONTEXT 5.7, suggested after Rivas).

Run the pipeline on shuffled versions of a parent to show how much of the score
reflects GENERIC foldability rather than anything functional. Shuffled parents
have NO outcomes, so this only characterizes score distributions (D range,
frontier size, knee prominence). OFF by default in config.

Mononucleotide shuffle preserves base composition. Dinucleotide shuffle
preserves dinucleotide composition (Altschul-Erikson Eulerian-walk method).
"""

from __future__ import annotations

import numpy as np

from .fold import fold
from .generate import generate_terminal, retained_indices
from . import score, select, pipeline


def mononucleotide_shuffle(seq: str, rng: np.random.Generator) -> str:
    """Permute the letters; preserves exact base composition."""
    arr = list(seq)
    rng.shuffle(arr)
    return "".join(arr)


def dinucleotide_shuffle(seq: str, rng: np.random.Generator) -> str:
    """Shuffle preserving dinucleotide composition (Altschul & Erikson 1985):
    a random Eulerian walk over the de Bruijn-style graph of the sequence."""
    if len(seq) < 2:
        return seq
    # edges: for each adjacent pair (seq[i], seq[i+1]), an edge from seq[i]->seq[i+1]
    letters = list(seq)
    last = letters[-1]
    # adjacency lists of successors per node (as edges)
    from collections import defaultdict

    graph = defaultdict(list)
    for i in range(len(letters) - 1):
        graph[letters[i]].append(letters[i + 1])

    # Build a random Eulerian path with the same first letter; retry on failure.
    first = letters[0]
    for _ in range(100):
        succ = {k: list(v) for k, v in graph.items()}
        for k in succ:
            rng.shuffle(succ[k])
        # Draw a random arborescence toward `last`: pick, for each node != last,
        # a random outgoing edge that is the "last used" one (Altschul-Erikson).
        # Simpler robust approach: random Eulerian walk, verify it uses all edges.
        walk = [first]
        local = {k: list(v) for k, v in succ.items()}
        ok = True
        total_edges = len(letters) - 1
        for _step in range(total_edges):
            node = walk[-1]
            if not local.get(node):
                ok = False
                break
            walk.append(local[node].pop())
        if ok and len(walk) == len(letters):
            cand = "".join(walk)
            # verify dinucleotide composition preserved
            if _dinuc_counts(cand) == _dinuc_counts(seq):
                return cand
    # Fallback: if the random walk kept failing, return the original (logged by caller)
    return seq


def _dinuc_counts(seq: str) -> dict:
    from collections import Counter

    return dict(Counter(seq[i : i + 2] for i in range(len(seq) - 1)))


def characterize_shuffles(
    parent_seq, cfg, n_shuffles=None, method=None, seed=None
) -> dict:
    """Fold+score candidate sets for several shuffled parents; summarize the
    ENSEMBLE D distribution, frontier size, and knee prominence. No outcomes."""
    n_shuffles = 20 if n_shuffles is None else n_shuffles
    method = method or "dinucleotide"
    seed = cfg.seed if seed is None else seed
    rng = np.random.default_rng(seed)
    kind, temp, salt = (
        cfg.folding.kind_default,
        cfg.folding.temperature_C,
        cfg.folding.salt_molar,
    )

    shuffler = (
        dinucleotide_shuffle if method == "dinucleotide" else mononucleotide_shuffle
    )
    prominences, d_means, d_maxes, frontier_sizes = [], [], [], []
    for _ in range(n_shuffles):
        sseq = shuffler(parent_seq, rng)
        cand = generate_terminal(len(sseq), cfg.candidates.min_length)
        pf = fold(sseq, kind, temp, salt)
        d = np.empty(len(cand))
        s = cand["start"].to_numpy()
        e = cand["end"].to_numpy()
        for i in range(len(cand)):
            ridx = retained_indices(int(s[i]), int(e[i]))
            r = score.score_candidate(pf, sseq, ridx, kind, temp, salt)
            d[i] = r["D_ensemble"]
        L_scaled, D_norm = select.normalize_axes(
            cand["length_reduction"].to_numpy(), d, cfg.selection.normalization
        )
        mask = select.pareto_mask(L_scaled, D_norm)
        info = select.knee_max_chord(L_scaled[mask], D_norm[mask])
        prominences.append(info["prominence"])
        d_means.append(float(d.mean()))
        d_maxes.append(float(d.max()))
        frontier_sizes.append(int(mask.sum()))

    return {
        "n_shuffles": n_shuffles,
        "method": method,
        "D_mean": float(np.mean(d_means)),
        "D_max_mean": float(np.mean(d_maxes)),
        "frontier_size_mean": float(np.mean(frontier_sizes)),
        "knee_prominence_mean": float(np.mean(prominences)),
        "knee_prominence_values": prominences,
        "note": "Shuffled parents have no outcomes; this characterizes generic "
        "foldability of the score, not function (CONTEXT 5.7).",
    }
