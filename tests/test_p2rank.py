from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

import pytest

from biotoolskit_runner import p2rank


def test_p2rank_version_is_pinned_to_stable_release():
    assert p2rank.P2RANK_VERSION == "2.5.1"
    assert p2rank.P2RANK_ASSET_NAME == "p2rank_2.5.1.tar.gz"
    assert p2rank.P2RANK_ASSET_URL.startswith("https://github.com/rdk/p2rank/releases/download/2.5.1/")


def test_p2rank_install_requires_java_before_downloading(tmp_path: Path):
    with (
        patch("biotoolskit_runner.p2rank._java_info", side_effect=p2rank.P2RankNotInstalledError("Java missing")),
        patch("biotoolskit_runner.p2rank._release_asset") as release,
    ):
        with pytest.raises(p2rank.P2RankNotInstalledError, match="Java missing"):
            p2rank.install_p2rank(tmp_path / "p2rank")
    release.assert_not_called()


def test_installed_p2rank_requires_version_marker_and_java(tmp_path: Path):
    (tmp_path / "prank").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    (tmp_path / ".biotoolskit-p2rank-version").write_text("2.5.1\n", encoding="utf-8")
    with (
        patch("biotoolskit_runner.p2rank._java_info", return_value=(21, "java version 21")),
        patch("biotoolskit_runner.p2rank._find_git_bash", return_value=None),
    ):
        if p2rank.os.name == "nt":
            with pytest.raises(p2rank.P2RankNotInstalledError, match="Git Bash"):
                p2rank.check_p2rank(tmp_path)
        else:
            status = p2rank.check_p2rank(tmp_path)
            assert status["version"] == "2.5.1"
            assert status["java_major"] == 21


def test_p2rank_capability_returns_install_guidance_when_missing(monkeypatch):
    with patch("biotoolskit_runner.p2rank._installed_root", side_effect=p2rank.P2RankNotInstalledError("Run install-p2rank")):
        with pytest.raises(p2rank.P2RankNotInstalledError, match="install-p2rank"):
            p2rank.check_p2rank()
