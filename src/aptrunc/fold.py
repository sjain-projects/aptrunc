"""M2: ViennaRNA folding wrapper (CONTEXT 5.3).

ViennaRNA is external infrastructure we did NOT build; our contribution is what
happens with its output. This module isolates every ViennaRNA call so the rest
of the code never touches the global library state.

TRAP (CONTEXT 10.2): ViennaRNA energy parameters are GLOBAL process state. DNA
and RNA must never be mixed within a process. We set the parameter set on every
fold() call and record which set was active in the returned result.
TRAP (CONTEXT 10.1): fc.bpp() is 1-indexed upper-triangular; we symmetrize and
re-index to a 0-based n x n matrix with zero diagonal.
TRAP (CONTEXT 10.3): call exp_params_rescale(mfe) before pf() to avoid overflow.
"""

from __future__ import annotations

import hashlib
import pickle
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np
import RNA


@dataclass
class FoldResult:
    seq: str  # sequence as reported (original alphabet, uppercased)
    kind: str  # "DNA" or "RNA"
    param_set: str  # e.g. "DNA_Mathews2004"
    mfe_structure: str  # dot-bracket
    mfe_energy: float  # kcal/mol
    ensemble_energy: float  # kcal/mol (partition-function free energy)
    pair_table: np.ndarray  # int n: per position 0-based partner index or -1
    bpp: np.ndarray  # n x n symmetric, zero diagonal, bpp[i,j]=P(i~j)
    p_unpaired: np.ndarray  # n: 1 - bpp.sum(axis=1), clipped >= 0
    positional_entropy: np.ndarray  # n: Shannon entropy (bits) over partners+unpaired

    @property
    def n(self) -> int:
        return len(self.seq)


# kind -> (recorded name, RNA module function that loads that parameter set)
_PARAM_SETTERS = {
    "DNA": ("DNA_Mathews2004", "params_load_DNA_Mathews2004"),
    "RNA": ("RNA_Turner2004", "params_load_RNA_Turner2004"),
}

_CACHE: dict = {}


def _parse_pairs(dotbracket: str) -> np.ndarray:
    """Dot-bracket -> 0-based partner array (-1 = unpaired). Stack parser;
    ViennaRNA MFE structures are nested (no pseudoknots), so a stack suffices.
    Self-contained on purpose: no dependence on RNA.ptable indexing quirks."""
    pt = np.full(len(dotbracket), -1, dtype=int)
    stack = []
    for i, c in enumerate(dotbracket):
        if c == "(":
            stack.append(i)
        elif c == ")":
            if not stack:
                raise ValueError("unbalanced structure: " + dotbracket)
            j = stack.pop()
            pt[i] = j
            pt[j] = i
    if stack:
        raise ValueError("unbalanced structure: " + dotbracket)
    return pt


def _load_params(kind: str) -> str:
    try:
        name, fn = _PARAM_SETTERS[kind]
    except KeyError:
        raise ValueError(f"kind must be 'DNA' or 'RNA', got {kind!r}")
    ret = getattr(RNA, fn)()
    # ViennaRNA params_load_* returns 1 on success. Assert the parameters actually
    # loaded (hard scope limit: physics params are fixed and must be the ones we think).
    if ret not in (1, True, None):
        raise RuntimeError(f"ViennaRNA failed to load {name} parameters (returned {ret!r})")
    return name


def assert_dna_params_loaded() -> bool:
    """Assert the ViennaRNA DNA (Mathews2004) parameter set is present and loads.

    The whole project is DNA-only (all benchmark parents are DNA); this makes the
    "DNA parameters are loaded" hard scope limit an explicit, testable assertion."""
    assert hasattr(RNA, "params_load_DNA_Mathews2004"), (
        "ViennaRNA is missing params_load_DNA_Mathews2004 (DNA parameters unavailable)"
    )
    ret = RNA.params_load_DNA_Mathews2004()
    assert ret in (1, True), f"DNA parameter load did not succeed (returned {ret!r})"
    assert _PARAM_SETTERS["DNA"] == ("DNA_Mathews2004", "params_load_DNA_Mathews2004")
    return True


def _positional_entropy(bpp: np.ndarray, p_unpaired: np.ndarray) -> np.ndarray:
    """Per-position Shannon entropy (bits) of the distribution over
    {each partner j} U {unpaired}. 0 = one definite state; higher = the ensemble
    is uncertain about that position. Diagnostic only (CONTEXT 5.4).

    Vectorized form of -Sum p*log2(p) with the convention 0*log2(0)=0; equals the
    old per-position loop to floating-point round-off (Task 3). The diagonal of
    bpp is 0 and contributes 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = np.where(bpp > 0, bpp * np.log2(bpp), 0.0)
        lu = np.where(p_unpaired > 0, p_unpaired * np.log2(p_unpaired), 0.0)
    return -(lp.sum(axis=1) + lu)


def _disk_key(kind, seq, temperature, salt) -> str:
    """Cache key over (sequence, alphabet/param set, temperature, salt, ViennaRNA
    version). Changing any invalidates the on-disk entry."""
    raw = f"{kind}|{seq}|{round(float(temperature), 4)}|{salt}|{RNA.__version__}"
    return hashlib.sha256(raw.encode()).hexdigest()


def fold(
    seq: str,
    kind: str = "DNA",
    temperature: float = 37.0,
    salt: Optional[float] = None,
    cache_dir: Optional[str] = None,
) -> FoldResult:
    """Fold one sequence; return MFE structure/energy and ensemble quantities.

    In-memory caches on (kind, seq, temperature, salt). If `cache_dir` is given, an
    on-disk pickle cache (keyed also on the ViennaRNA version) is used so warm runs
    and parallel workers skip recomputation; results are byte-identical to the
    uncached path. `kind` selects the global energy parameter set. For RNA, T->U for
    folding only; the reported `seq` keeps T (verified, scripts/viennarna_smoke.py)."""
    seq = seq.upper()
    key = (kind, seq, round(float(temperature), 4), salt)
    if key in _CACHE:
        return _CACHE[key]

    disk_path = None
    if cache_dir:
        disk_path = Path(cache_dir) / f"{_disk_key(kind, seq, temperature, salt)}.pkl"
        if disk_path.exists():
            result = pickle.loads(disk_path.read_bytes())
            _CACHE[key] = result
            return result

    param_set = _load_params(kind)
    fold_seq = seq if kind == "DNA" else seq.replace("T", "U")

    md = RNA.md()
    md.temperature = float(temperature)
    if salt is not None and hasattr(md, "salt"):
        md.salt = float(salt)

    fc = RNA.fold_compound(fold_seq, md)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, gfe = fc.pf()

    raw = np.array(fc.bpp())  # (n+1)x(n+1), 1-indexed, upper triangle
    B = raw[1:, 1:].copy()
    B = B + B.T
    np.fill_diagonal(B, 0.0)

    p_unpaired = np.clip(1.0 - B.sum(axis=1), 0.0, None)
    pair_table = _parse_pairs(ss)
    pos_entropy = _positional_entropy(B, p_unpaired)

    result = FoldResult(
        seq=seq,
        kind=kind,
        param_set=param_set,
        mfe_structure=ss,
        mfe_energy=float(mfe),
        ensemble_energy=float(gfe),
        pair_table=pair_table,
        bpp=B,
        p_unpaired=p_unpaired,
        positional_entropy=pos_entropy,
    )
    if disk_path is not None:
        disk_path.parent.mkdir(parents=True, exist_ok=True)
        disk_path.write_bytes(pickle.dumps(result))
    _CACHE[key] = result
    return result


def clear_cache() -> None:
    """Drop the fold cache (used by tests that want a cold call)."""
    _CACHE.clear()
