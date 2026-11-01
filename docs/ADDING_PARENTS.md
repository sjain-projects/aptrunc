# Adding new parents (staging workflow)

> Computer predictions of folding. They do not show that a shortened aptamer binds its target.

`data/parents.csv`, `data/variants.csv`, `config.yaml` and `PREREG.md` are **frozen**: they
carry the pre-registration and must not be edited by tooling. New parents therefore go
through a staging worksheet first, and a human promotes them deliberately.

The worksheet is **label-blind**: it carries sequences and coordinates only, never an
affinity value. `ut-check-worksheet` refuses any column whose name looks like an affinity
(`kd`, `affinity`, `ic50`, `ec50`, `dissoc`).

## 1. Generate a worksheet

```
aptrunc ut-worksheet --top 5 --out data/staging/new_parents_worksheet.csv
```

It writes a CSV to `data/staging/` seeded from the top screenable UTexas leads: the parent
sequence, source DOI, and each child's `start`/`end` coordinates are pre-filled; the
`parent_id`, `name`, and `variant_id` columns are left blank for you to complete. The
worksheet is seeded from UTexas rows but you can add rows for any parent.

Columns: `parent_id, name, kind, parent_sequence, source_doi, variant_id, start, end,
notes`. `start`/`end` are 1-based inclusive kept positions into `parent_sequence` (a
terminal truncation keeps `parent_sequence[start-1:end]`).

## 2. Fill it in

Give each proposed parent a unique `parent_id` (not already in `data/parents.csv`), a
`name`, and a `kind` (`DNA` or `RNA`). Repeat the parent row once per proposed terminal
variant, changing `variant_id`, `start`, `end`. See
`data/staging/example_filled_worksheet.csv` for a completed example.

## 3. Check it

```
aptrunc ut-check-worksheet --worksheet data/staging/new_parents_worksheet.csv
```

The check validates: required columns present; no affinity column; `parent_id` non-empty
and not already frozen; `kind` is DNA or RNA; `parent_sequence` uses only that alphabet (no
mixed DNA/RNA); and `1 <= start <= end <= len(sequence)` with kept length `>= min_length`.
It prints a JSON report and exits non-zero if anything fails.

## 4. Promote (manual, deliberate)

The tool does **not** write into the frozen files. Promoting a checked worksheet into
`data/parents.csv` / `data/variants.csv` is a human decision made with the pre-registration
in mind (and, if the freeze is already in place, recorded as a new pre-registration
addendum). This keeps the frozen inputs honest: nothing enters them automatically.
