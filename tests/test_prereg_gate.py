"""Task 1: is_prereg_frozen gate. One test per failure mode, using the injectable
git hooks so we never need to create a real tag. Never loosens the gate."""
import hashlib
from pathlib import Path

from aptrunc.evaluate import is_prereg_frozen, _prereg_freeze_fields

ROOT = Path(__file__).resolve().parents[1]


def _filled_prereg(sha):
    return (f"Frozen on (date): 2026-12-01    config.yaml sha256: {sha}    "
            f"git commit: abc1234\n\nrules...\n")


def _draft_prereg():
    return "Frozen on (date): ____    config.yaml sha256: ____    git commit: ____\n"


def _write(tmp, text, config_bytes=b"seed: 1\n"):
    pr = tmp / "PREREG.md"
    cf = tmp / "config.yaml"
    pr.write_text(text)
    cf.write_bytes(config_bytes)
    return pr, cf


def test_real_draft_is_unfrozen():
    # the actual repo draft has no tag -> unfrozen
    assert is_prereg_frozen(ROOT / "PREREG.md") is False


def test_no_tag_is_unfrozen(tmp_path):
    cfg_bytes = b"seed: 1\n"
    h = hashlib.sha256(cfg_bytes).hexdigest()
    pr, cf = _write(tmp_path, _filled_prereg(h), cfg_bytes)
    assert is_prereg_frozen(pr, config_path=cf, _tag_exists=False,
                            _tag_config_sha=h) is False


def test_tag_but_blank_fields_is_unfrozen(tmp_path):
    pr, cf = _write(tmp_path, _draft_prereg())
    assert is_prereg_frozen(pr, config_path=cf, _tag_exists=True,
                            _tag_config_sha="deadbeef") is False


def test_sha_mismatch_with_tagged_config_is_unfrozen(tmp_path):
    cfg_bytes = b"seed: 1\n"
    h = hashlib.sha256(cfg_bytes).hexdigest()
    pr, cf = _write(tmp_path, _filled_prereg(h), cfg_bytes)
    # PREREG says h, but the tagged config hashed to something else
    assert is_prereg_frozen(pr, config_path=cf, _tag_exists=True,
                            _tag_config_sha="0" * 64) is False


def test_working_tree_config_changed_is_unfrozen(tmp_path):
    cfg_bytes = b"seed: 1\n"
    tagged = hashlib.sha256(cfg_bytes).hexdigest()
    # PREREG + tagged agree on `tagged`, but the working-tree config is different
    pr, cf = _write(tmp_path, _filled_prereg(tagged), b"seed: 999\n")
    assert is_prereg_frozen(pr, config_path=cf, _tag_exists=True,
                            _tag_config_sha=tagged) is False


def test_all_consistent_is_frozen(tmp_path):
    cfg_bytes = b"seed: 20261031\n"
    h = hashlib.sha256(cfg_bytes).hexdigest()
    pr, cf = _write(tmp_path, _filled_prereg(h), cfg_bytes)
    assert is_prereg_frozen(pr, config_path=cf, _tag_exists=True,
                            _tag_config_sha=h) is True


def test_freeze_fields_parser():
    d, s, c, filled = _prereg_freeze_fields(_filled_prereg("a" * 64))
    assert filled and d == "2026-12-01" and len(s) == 64 and c == "abc1234"
    assert _prereg_freeze_fields(_draft_prereg())[3] is False
