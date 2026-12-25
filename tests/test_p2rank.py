from __future__ import annotations

import csv
import gzip
import subprocess
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from biotoolskit_runner import __version__, p2rank


def test_p2rank_version_is_pinned_to_stable_release():
    assert __version__ == "0.5.1"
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



def _sas_point_line(serial: int, pocket: int, x: float, y: float, z: float, score: float) -> str:
    return (
        f"HETATM{serial:5d} {'C':4s} {'SAS':3s} {'A'}{pocket:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{score:6.2f}          C\n"
    )


def _write_fake_p2rank_outputs(source: Path, output_directory: Path) -> None:
    output_directory.mkdir(parents=True, exist_ok=True)
    (output_directory / f"{source.name}_predictions.csv").write_text(
        "name,rank\npocket1,1\n", encoding="utf-8"
    )
    data_directory = output_directory / "visualizations" / "data"
    data_directory.mkdir(parents=True, exist_ok=True)
    point_file = data_directory / f"{source.name}_points.pdb.gz"
    with gzip.open(point_file, "wt", encoding="ascii") as handle:
        handle.write(_sas_point_line(1, 1, 4.0, 14.0, 24.0, 0.91))
        handle.write(_sas_point_line(2, 1, 16.0, 26.0, 36.0, 0.72))
        handle.write(_sas_point_line(3, 0, 100.0, 100.0, 100.0, 0.99))


def test_p2rank_251_sas_points_pdb_is_converted_to_ranked_csv(tmp_path: Path):
    points_pdb_gz = tmp_path / "protein_points.pdb.gz"
    points_csv = tmp_path / "points.csv"
    with gzip.open(points_pdb_gz, "wt", encoding="ascii") as handle:
        handle.write(_sas_point_line(1, 2, 1.0, 2.0, 3.0, 0.87))
        handle.write(_sas_point_line(2, 0, 10.0, 20.0, 30.0, 0.99))

    count = p2rank._convert_sas_points_pdb_gz(points_pdb_gz, points_csv)

    assert count == 1
    with points_csv.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert rows == [{"x": "1.000", "y": "2.000", "z": "3.000", "score": "0.8700", "pocket": "2"}]


def test_p2rank_sas_points_conversion_rejects_files_without_ranked_points(tmp_path: Path):
    points_pdb_gz = tmp_path / "protein_points.pdb.gz"
    points_csv = tmp_path / "points.csv"
    with gzip.open(points_pdb_gz, "wt", encoding="ascii") as handle:
        handle.write(_sas_point_line(1, 0, 1.0, 2.0, 3.0, 0.87))

    with pytest.raises(p2rank.P2RankExecutionError, match="no points assigned"):
        p2rank._convert_sas_points_pdb_gz(points_pdb_gz, points_csv)
    assert not points_csv.exists()


def test_p2rank_251_command_uses_visualization_points_on_posix(tmp_path: Path):
    root = tmp_path / "p2rank"
    root.mkdir()
    source = tmp_path / "protein.pdb"
    source.write_text("ATOM test\n", encoding="ascii")
    output = tmp_path / "output"
    captured = {}

    def fake_run(command, **kwargs):
        captured["command"] = command
        _write_fake_p2rank_outputs(source, output)
        return subprocess.CompletedProcess(command, 0, "P2Rank finished", "")

    with (
        patch.object(p2rank, "os", SimpleNamespace(name="posix")),
        patch("biotoolskit_runner.p2rank._installed_root", return_value=root),
        patch("biotoolskit_runner.p2rank._java_info", return_value=(21, "java version 21")),
        patch("biotoolskit_runner.p2rank.subprocess.run", side_effect=fake_run),
    ):
        prediction, points, _ = p2rank.run_p2rank_prediction(source, output, max_pockets=8)

    command = captured["command"]
    assert "-export_points" not in command
    assert "-export_points_format" not in command
    assert "-pred_max_pockets" not in command
    assert command[command.index("-visualizations") + 1] == "1"
    assert prediction.is_file()
    assert points.is_file()
    with points.open("r", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 2
    assert {row["pocket"] for row in rows} == {"1"}


def test_p2rank_251_command_uses_visualization_points_on_windows(tmp_path: Path):
    root = tmp_path / "p2rank"
    root.mkdir()
    source = tmp_path / "protein.pdb"
    source.write_text("ATOM test\n", encoding="ascii")
    output = tmp_path / "output"

    def fake_run(command, **kwargs):
        _write_fake_p2rank_outputs(source, output)
        return subprocess.CompletedProcess(command, 0, "P2Rank finished", "")

    with (
        patch.object(p2rank, "os", SimpleNamespace(name="nt")),
        patch("biotoolskit_runner.p2rank._installed_root", return_value=root),
        patch("biotoolskit_runner.p2rank._java_info", return_value=(21, "java version 21")),
        patch("biotoolskit_runner.p2rank._find_git_bash", return_value="C:/Git/bin/bash.exe"),
        patch("biotoolskit_runner.p2rank._find_cygpath", return_value="C:/Git/bin/cygpath.exe"),
        patch("biotoolskit_runner.p2rank._to_git_bash_path", side_effect=["/c/p2rank", "/c/protein.pdb", "/c/output"]),
        patch("biotoolskit_runner.p2rank.subprocess.run", side_effect=fake_run) as run,
    ):
        prediction, points, _ = p2rank.run_p2rank_prediction(source, output, max_pockets=8)

    command = run.call_args.args[0]
    script = command[2]
    assert "export_points" not in script
    assert "pred_max_pockets" not in script
    assert "-visualizations 1" in script
    assert prediction.is_file()
    assert points.is_file()
