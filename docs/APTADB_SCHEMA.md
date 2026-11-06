# AptaDB schema (file + column names only)

> AptaDB is **All rights reserved**; its files live only in `data/private/` (gitignored). This doc records schema and aggregate row counts only -- no rows, sequences, or affinity values (HARD LIMIT 2).

## aptamer.csv (1293 rows)
Columns: `Apta_index`, `Sequence`, `Aptamer description`, `Aptamer Chemistry`, `Length`, `GC content`, `Molecular weight`, `Molarity of 1 ¦Ìg/¦Ìl solution`, `Number of tetrads`, `G-Score`, `Function`, `Applications`, `Assay`

## interaction.csv (1350 rows)
Columns: `Index`, `Apta_index`, `TargetID`, `Sequence`, `Target chemistry`, `Binding Conditions/Buffer`, `Reference(pubmed ID)`, `Unnamed: 7`

