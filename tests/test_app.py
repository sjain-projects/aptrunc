"""Task 6: headless Streamlit app tests (AppTest), plus UI==CLI shortlist parity.
No browser, no real-label evaluation."""

import json
from pathlib import Path

import pytest

from aptrunc.config import load_config
from aptrunc import pipeline
from aptrunc.cli import run_parent

ROOT = Path(__file__).resolve().parents[1]
APP = str(ROOT / "app.py")
TOY = "AAAAGGGGGAAACCCCCAAAA"

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402


def test_app_loads_and_runs_toy():
    at = AppTest.from_file(APP, default_timeout=120).run()
    assert not at.exception
    at.button[0].click().run()  # default page is Run; one button
    assert not at.exception
    assert len(at.dataframe) >= 1  # shortlist / candidate table rendered


def test_app_invalid_input_shows_error():
    at = AppTest.from_file(APP, default_timeout=120).run()
    at.text_area[0].set_value("ACGTX!!! not a sequence")
    at.button[0].click().run()
    assert not at.exception
    assert len(at.error) >= 1


def test_app_evaluation_page_locked_and_banner():
    at = AppTest.from_file(APP, default_timeout=180).run()
    at.radio[0].set_value("Evaluation (dry run)").run()
    assert not at.exception
    # PREREG is not frozen -> the real-label path is locked (shown as st.error)
    assert any("locked" in e.value.lower() for e in at.error)
    # a decision metric is rendered from the SYNTHETIC dry run
    assert len(at.metric) >= 1


def test_app_prereg_status_page():
    at = AppTest.from_file(APP, default_timeout=120).run()
    at.radio[0].set_value("PREREG status").run()
    assert not at.exception
    assert len(at.dataframe) >= 1  # the prereg-check table


def test_ui_and_cli_identical_shortlist(tmp_path):
    cfg = load_config(ROOT / "config.yaml")
    run_parent(TOY, "toy", "T", cfg, str(ROOT / "config.yaml"), tmp_path / "T")
    cli_sl = json.load(open(tmp_path / "T" / "shortlist_ensemble.json"))["shortlist"]
    # the UI Run page builds the shortlist with the SAME pipeline functions
    _, cand = pipeline.score_all_candidates(cfg, TOY)
    a = pipeline.analyze_method(cfg, cand, "D_ensemble")
    ui_sl = pipeline.build_shortlist(cfg, cand, "D_ensemble", a)
    assert [(x["start"], x["end"], x["rank"]) for x in cli_sl] == [
        (x["start"], x["end"], x["rank"]) for x in ui_sl
    ]
