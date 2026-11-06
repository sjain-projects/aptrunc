"""Headless Streamlit app tests (AppTest): the original Run/Evaluation/PREREG
pages plus the new Home/Explore/Disagreement/Screen pages, UI==CLI parity
(shortlist and disagreement numbers), and a guard that the new label-free pages
never request Kd/ratio/status columns. No browser, no real-label evaluation.

NOTE (Task 4 change, not a weakening): the two original Run-page tests now first
navigate to the "Run" page because the new default landing page is "Home". Their
assertions are unchanged.
"""

import json
from pathlib import Path

import pandas as pd
import pytest

from aptrunc.config import load_config
from aptrunc import pipeline, disagree
from aptrunc.cli import run_parent
from aptrunc.diagnostics import load_diagnostics

ROOT = Path(__file__).resolve().parents[1]
APP = str(ROOT / "app.py")
CFG = str(ROOT / "config.yaml")
DIAG = str(ROOT / "configs" / "diagnostics.yaml")
TOY = "AAAAGGGGGAAACCCCCAAAA"
FORBIDDEN = {"kd_value", "kd_sd", "ratio_vs_parent", "censored_no_binding", "status"}

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402


def _app(timeout=180):
    at = AppTest.from_file(APP, default_timeout=timeout).run()
    assert not at.exception
    return at


# --------------------------- original pages ---------------------------
def test_app_run_page_loads_and_runs_toy():
    at = _app()
    at.radio[0].set_value("Run").run()  # Home is the new default landing
    at.button[0].click().run()
    assert not at.exception
    assert len(at.dataframe) >= 1


def test_app_run_page_invalid_input_shows_error():
    at = _app()
    at.radio[0].set_value("Run").run()
    at.text_area[0].set_value("ACGTX!!! not a sequence")
    at.button[0].click().run()
    assert not at.exception
    assert len(at.error) >= 1


def test_app_evaluation_page_locked_and_banner():
    at = _app()
    at.radio[0].set_value("Evaluation (dry run)").run()
    assert not at.exception
    assert any("locked" in e.value.lower() for e in at.error)
    assert len(at.metric) >= 1


def test_app_prereg_status_page():
    at = _app()
    at.radio[0].set_value("PREREG status").run()
    assert not at.exception
    assert len(at.dataframe) >= 1


# ----------------------------- new pages ------------------------------
def test_app_home_demo_runs_toy():
    at = _app()  # Home is the default
    at.button[0].click().run()  # first demo button = toy stem-loop
    assert not at.exception
    assert len(at.dataframe) >= 1  # shortlist
    assert len(at.metric) >= 1  # headline / candidate count


def test_app_explore_page_toy():
    at = _app()
    at.radio[0].set_value("Explore").run()
    assert not at.exception
    assert len(at.dataframe) >= 1  # shortlist auto-computed on the toy


def test_app_explore_page_toy_rna():
    at = _app()
    at.radio[0].set_value("Explore").run()
    at.selectbox[0].set_value("toy RNA").run()  # RNA path through the Explore page
    assert not at.exception
    assert len(at.dataframe) >= 1


def test_app_disagreement_page_toy():
    at = _app()
    at.radio[0].set_value("Disagreement").run()
    assert not at.exception
    assert len(at.metric) >= 1  # headline score
    assert len(at.dataframe) >= 1  # top-k overlap table


def test_app_screen_page_example():
    at = _app(timeout=300)
    at.radio[0].set_value("Screen").run()
    at.button[0].click().run()  # "use the bundled example"
    assert not at.exception
    assert len(at.dataframe) >= 1  # ranked table


def test_app_explore_robustness_panel_cap():
    at = _app(timeout=300)
    at.radio[0].set_value("Explore").run()
    at.selectbox[0].set_value("CAP").run()  # robustness panel reads docs/robustness.json
    assert not at.exception
    assert len(at.dataframe) >= 2  # shortlist + saved robustness table


# --------------------------- UI == CLI parity -------------------------
def test_ui_and_cli_identical_shortlist(tmp_path):
    cfg = load_config(CFG)
    run_parent(TOY, "toy", "T", cfg, CFG, tmp_path / "T")
    cli_sl = json.load(open(tmp_path / "T" / "shortlist_ensemble.json"))["shortlist"]
    _, cand = pipeline.score_all_candidates(cfg, TOY)
    a = pipeline.analyze_method(cfg, cand, "D_ensemble")
    ui_sl = pipeline.build_shortlist(cfg, cand, "D_ensemble", a)
    assert [(x["start"], x["end"], x["rank"]) for x in cli_sl] == [
        (x["start"], x["end"], x["rank"]) for x in ui_sl
    ]


def test_ui_and_cli_identical_disagreement_toy():
    at = _app()
    at.radio[0].set_value("Disagreement").run()
    assert not at.exception
    headline = [m for m in at.metric if "Headline" in (m.label or "")]
    assert headline, "no headline metric rendered"
    ui_val = headline[0].value
    cfg = load_config(CFG)
    cfg.folding.kind_default = "DNA"
    diag = load_diagnostics(DIAG)
    _, _, _, _, metrics = disagree.analyze(cfg, TOY, diag)
    assert ui_val == f"{metrics['headline_disagreement']['score']:.4f}"


# ------------------- no new page reads Kd/ratio/status ----------------
def test_new_pages_never_read_forbidden_columns(monkeypatch):
    real = pd.read_csv
    bad = []

    def spy(path, *args, **kwargs):
        name = str(path)
        if name.endswith("variants.csv") or name.endswith("parents.csv"):
            uc = kwargs.get("usecols")
            if uc is None or (set(uc) & FORBIDDEN):
                bad.append((name, uc))
        return real(path, *args, **kwargs)

    monkeypatch.setattr(pd, "read_csv", spy)
    at = _app(timeout=300)
    at.button[0].click().run()  # Home toy demo
    at.radio[0].set_value("Explore").run()  # toy
    at.radio[0].set_value("Disagreement").run()  # toy
    at.selectbox[0].set_value("BP60").run()  # BP60 -> reads parents.csv + variants.csv
    assert not at.exception
    assert not bad, f"a new page read forbidden columns: {bad}"
