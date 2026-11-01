"""Item 4: HTML report. Self-contained (images embedded, no network), passes the
overclaim scan. Built on the toy sequence (no labels)."""
import re
from pathlib import Path

from aptrunc.cli import main
from aptrunc.config import load_config
from aptrunc import report

ROOT = Path(__file__).resolve().parents[1]
TOY = "AAAAGGGGGAAACCCCCAAAA"

BANNED = re.compile(
    r"preserve[sd]?\s+structure|structure\s+preserved|confirmed\s+binding|"
    r"binding\s+confirmed|revolutionary|\bdiscovery\b|novel\s+framework|"
    r"outperform|no\s+existing\s+method", re.IGNORECASE)


def test_report_builds_self_contained(tmp_path):
    main(["report", "--sequence", TOY, "--kind", "DNA", "--name", "TOYR",
          "--out", str(tmp_path), "--config", str(ROOT / "config.yaml")])
    html = (tmp_path / "TOYR" / "report.html").read_text()
    assert html.startswith("<!doctype html>")
    assert "data:image/png;base64," in html          # images embedded
    assert "http://" not in html and "https://" not in html  # no network deps


def test_report_passes_overclaim_scan():
    cfg = load_config(ROOT / "config.yaml")
    html = report.build_html_report("TOY", "toy", TOY, cfg, str(ROOT / "config.yaml"))
    hits = BANNED.findall(html)
    assert not hits, f"overclaim wording in report: {hits}"
    assert "predicted disruption" in html.lower()
