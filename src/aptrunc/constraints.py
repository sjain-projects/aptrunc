"""Phase C2: candidate-space constraints for `aptrunc run` (label-free).

Opt-in filters that restrict WHICH terminal truncations are considered, before scoring and
ranking. They never change the score itself; they only shrink the candidate set, so when no
constraint is given the run is byte-identical. Constraints use coordinates only (no label).

  * keep S-E       -- candidate must RETAIN parent positions S..E (1-based inclusive):
                      start <= S and end >= E.
  * max_length L   -- candidate kept length <= L.
  * trim_primers   -- candidate must remove BOTH primer regions: the retained region lies
                      strictly inside (primer_5p_end, primer_3p_start).
"""

from __future__ import annotations


def parse_keep(s: str):
    """Parse a 'S-E' keep spec (1-based inclusive) into (S, E)."""
    try:
        a, b = str(s).split("-")
        S, E = int(a), int(b)
    except (ValueError, AttributeError):
        raise SystemExit(f"--keep expects 'START-END' (1-based), got {s!r}")
    if S < 1 or E < S:
        raise SystemExit(f"--keep needs 1 <= START <= END, got {S}-{E}")
    return S, E


def describe(constraints: dict) -> str:
    parts = []
    if constraints.get("keep"):
        parts.append(f"keep {constraints['keep'][0]}-{constraints['keep'][1]}")
    if constraints.get("max_length"):
        parts.append(f"max_length {constraints['max_length']}")
    if constraints.get("trim_primers"):
        parts.append(f"trim_primers ({constraints.get('primer5')},"
                     f"{constraints.get('primer3')})")
    return "; ".join(parts) if parts else "none"


def is_active(constraints) -> bool:
    """True if any constraint actually restricts the candidate set."""
    if not constraints:
        return False
    return bool(constraints.get("keep") or constraints.get("max_length")
                or constraints.get("trim_primers"))


def apply(cand, constraints: dict):
    """Return the filtered candidate DataFrame (index reset). Raises SystemExit with a
    clear message if the constraints remove every candidate or are mis-specified."""
    if not is_active(constraints):
        return cand
    df = cand
    keep = constraints.get("keep")
    if keep:
        S, E = keep
        df = df[(df["start"] <= S) & (df["end"] >= E)]
    if constraints.get("max_length"):
        df = df[df["length"] <= int(constraints["max_length"])]
    if constraints.get("trim_primers"):
        p5 = constraints.get("primer5")
        p3 = constraints.get("primer3")
        if p5 is None or p3 is None:
            raise SystemExit("--trim-primers needs the parent's primer_5p_end and "
                             "primer_3p_start (use --parent with those columns set)")
        df = df[(df["start"] >= int(p5) + 1) & (df["end"] <= int(p3) - 1)]
    df = df.reset_index(drop=True)
    if len(df) == 0:
        raise SystemExit(f"constraints [{describe(constraints)}] leave no candidate; "
                         "relax them")
    return df
