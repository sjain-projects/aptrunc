"""Phase 6 tests: pre-registered sensitivity grid + the temperature-dependence finding."""
from aptrunc import retro_eval as R


def test_sensitivity_grid_and_temperature_dependence():
    s = R.sensitivity()
    assert s["n_cells"] == 36                       # 2 temp x 2 salt x 3 label x 3 floor
    # direction mostly preserved: mean diff positive in a large majority of cells
    assert s["cells_mean_diff_positive"] >= 30
    # the headline (ensemble wins ALL 3 parents) holds in several cells...
    assert s["cells_ensemble_wins_all_parents"] >= 10
    # ...and EVERY such cell is at 25 C (the result is fragile to folding temperature)
    all_win = [g for g in s["grid"]
               if g["n_parents"] == 3 and g["ensemble_wins"] == 3]
    assert all_win and all(g["temp_C"] == 25.0 for g in all_win)
    # at 37 C the ensemble never wins all three parents
    assert all(g["ensemble_wins"] < 3 for g in s["grid"] if g["temp_C"] == 37.0)


def test_committed_doc_is_honest():
    import re
    from pathlib import Path
    text = (Path(__file__).resolve().parents[1] / "docs" / "SENSITIVITY.md").read_text()
    assert "depends on folding at 25 C" in text or "fragile" in text
    assert "Rivas" in text and "Mfold" in text
    banned = re.compile(r"\bvalidated\b|\bproves\b|\bproven\b|\bprove\b|revolutionary", re.I)
    assert banned.search(text) is None
