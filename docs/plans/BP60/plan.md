# Wet-lab test plan — BP60 (Bisphenol A aptamer BP60)

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

Parent: **BP60** (DNA, n=60). Parent applicability: **UNRELIABLE** (g_quadruplex). Candidates are ranked by **predicted shape change** (lower = predicted better); this is a hypothesis to TEST, not a result.

| rank | keep positions | length | length reduction | predicted shape change | applicability | sequence |
|---|---|---|---|---|---|---|
| 1 (leading) | 39-60 | 22 | 0.633 | 0.0136 | CAUTION | `AGCTGTTATAGACGTCTCCAGC` |
| 3 | 44-58 | 15 | 0.750 | 0.1914 | CAUTION | `TTATAGACGTCTCCA` |
| 4 | 37-60 | 24 | 0.600 | 0.0069 | CAUTION | `ACAGCTGTTATAGACGTCTCCAGC` |
| 6 | 1-39 | 39 | 0.350 | 0.0000 | UNRELIABLE | `CCGCCGTTGGTGTGGTGGGCCTAGGGCCGGCGGCGCACA` |
| 11 | 35-60 | 26 | 0.567 | 0.0488 | OK | `GCACAGCTGTTATAGACGTCTCCAGC` |

Synthesize each sequence above plus the **full-length parent** (positive control) and a **scrambled** version of the parent (negative control). Measure binding for all under identical conditions, then compare each truncation to the parent. See `docs/WETLAB_PROTOCOL.md` for the procedure and for what a result does and does not show. The predicted ranking is frozen in `predictions.json`; register it before testing.

