# Wet-lab test plan — CAP (Chloramphenicol aptamer (Mehta 2011))

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

Parent: **CAP** (DNA, n=80). Parent applicability: **UNRELIABLE** (g_quadruplex). Candidates are ranked by **predicted shape change** (lower = predicted better); this is a hypothesis to TEST, not a result.

| rank | keep positions | length | length reduction | predicted shape change | applicability | sequence |
|---|---|---|---|---|---|---|
| 1 (leading) | 10-26 | 17 | 0.787 | 0.1258 | CAUTION | `GAGGTCAGATGACTTCA` |
| 2 | 5-36 | 32 | 0.600 | 0.1155 | OK | `GCACAGAGGTCAGATGACTTCAGTGAGTTGTC` |
| 3 | 58-73 | 16 | 0.800 | 0.2955 | CAUTION | `TAGCCTATGCGTGCTA` |
| 5 | 3-36 | 34 | 0.575 | 0.1096 | OK | `CAGCACAGAGGTCAGATGACTTCAGTGAGTTGTC` |
| 8 | 1-37 | 37 | 0.537 | 0.0728 | OK | `AGCAGCACAGAGGTCAGATGACTTCAGTGAGTTGTCC` |

Synthesize each sequence above plus the **full-length parent** (positive control) and a **scrambled** version of the parent (negative control). Measure binding for all under identical conditions, then compare each truncation to the parent. See `docs/WETLAB_PROTOCOL.md` for the procedure and for what a result does and does not show. The predicted ranking is frozen in `predictions.json`; register it before testing.

