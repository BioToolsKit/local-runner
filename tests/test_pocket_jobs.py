from __future__ import annotations

import csv
import gzip
import time
from pathlib import Path
from unittest.mock import patch

import pytest

from biotoolskit_runner import p2rank
from biotoolskit_runner.pocket_jobs import (
    PocketArtifactNotFoundError,
    PocketBusyError,
    PocketConflictError,
    PocketJobManager,
    _filter_ranked_csv,
    _parse_pockets,
)


PDB_TEXT = (
    "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\n"
    "END\n"
)

PREDICTIONS = (
    "name,rank,score,probability,sas_points,surf_atoms,center_x,center_y,center_z,residue_ids,surf_atom_ids\n"
    "pocket1,1,8.4,0.82,100,25,10,20,30,A_10 A_11,1 2\n"
    "pocket2,2,5.2,0.41,50,15,-5,2,4,A_20,3 4\n"
)

POINTS = (
    "x,y,z,score,pocket\n"
    "4,14,24,0.9,1\n"
    "16,26,36,0.7,1\n"
    "-9,-3,-1,0.8,2\n"
    "-1,7,9,0.6,2\n"
)


def wait_for(manager: PocketJobManager, job_id: str, timeout: float = 3.0):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        job = manager.get(job_id)
        if job["status"] in {"completed", "failed"}:
            return job
        time.sleep(0.01)
    raise AssertionError("P2Rank task did not reach a terminal state.")


def fake_p2rank(input_file, output_directory, **kwargs):
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)
    predictions = output / f"{Path(input_file).name}_predictions.csv"
    points = output / f"{Path(input_file).name}_points.csv"
    log = output / "run.log"
    predictions.write_text(PREDICTIONS, encoding="utf-8")
    points.write_text(POINTS, encoding="utf-8")
    log.write_text("mock P2Rank output", encoding="utf-8")
    return predictions, points, str(log)


def ligand_pdbqt(longest_dimension: float = 6.0) -> bytes:
    second_x = longest_dimension
    return (
        "ATOM      1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00     0.000 C\n"
        f"ATOM      2  C2  LIG A   1      {second_x:6.3f}   0.000   0.000  1.00  0.00     0.000 C\n"
        "ENDROOT\n"
    ).encode("ascii")


def test_p2rank_predicts_ranked_pockets_and_ligand_aware_vina_boxes(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")
    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=fake_p2rank) as mocked,
    ):
        submitted = manager.submit(
            PDB_TEXT.encode(),
            input_format="pdb",
            profile="default",
            max_pockets=8,
            ligand_pdbqt=ligand_pdbqt(6.0),
        )
        completed = wait_for(manager, submitted["pocket_prediction_id"])

    assert completed["status"] == "completed"
    assert completed["profile"] == "default"
    assert len(completed["pockets"]) == 2
    top = completed["pockets"][0]
    assert top["rank"] == 1
    assert top["score"] == 8.4
    assert top["probability"] == 0.82
    assert top["residues"] == ["A_10", "A_11"]
    # SAS point bounds are 12 Å on each axis; ligand longest dimension is
    # 6 Å, so the minimum margin is max(4, 6/2) = 4 Å.
    assert top["box"]["center_x"] == 10.0
    assert top["box"]["center_y"] == 20.0
    assert top["box"]["center_z"] == 30.0
    assert top["box"]["size_x"] == 20.0
    assert top["box"]["size_y"] == 20.0
    assert top["box"]["size_z"] == 20.0
    assert top["box"]["margin_angstrom"] == 4.0
    assert top["box"]["margin_source"] == "half_ligand_longest_dimension"
    assert top["box"]["valid_for_vina"] is True
    assert "pockets.csv" in completed["files"]
    assert "points.csv" in completed["files"]
    assert "run.log" in completed["files"]
    mocked.assert_called_once()
    assert mocked.call_args.kwargs["profile"] == "default"
    assert mocked.call_args.kwargs["max_pockets"] == 8


def test_p2rank_uses_explicit_margin_when_no_ligand_is_supplied(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")
    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=fake_p2rank),
    ):
        submitted = manager.submit(PDB_TEXT.encode(), input_format="pdb", margin=7.0)
        completed = wait_for(manager, submitted["pocket_prediction_id"])
    assert completed["status"] == "completed"
    assert completed["margin_angstrom"] == 7.0
    assert completed["margin_source"] == "user_default"
    assert completed["pockets"][0]["box"]["size_x"] == 26.0


def test_p2rank_marks_boxes_larger_than_vina_limit_as_unusable(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")

    def large_points(input_file, output_directory, **kwargs):
        output = Path(output_directory)
        output.mkdir(parents=True, exist_ok=True)
        predictions = output / f"{Path(input_file).name}_predictions.csv"
        points = output / f"{Path(input_file).name}_points.csv"
        log = output / "run.log"
        predictions.write_text(PREDICTIONS.splitlines()[0] + "\n" + PREDICTIONS.splitlines()[1] + "\n", encoding="utf-8")
        points.write_text(
            "x,y,z,score,pocket\n0,0,0,0.8,1\n45,45,45,0.7,1\n",
            encoding="utf-8",
        )
        log.write_text("mock", encoding="utf-8")
        return predictions, points, str(log)

    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=large_points),
    ):
        submitted = manager.submit(PDB_TEXT.encode(), input_format="pdb", margin=6.0, max_pockets=1)
        completed = wait_for(manager, submitted["pocket_prediction_id"])

    assert completed["status"] == "completed"
    assert completed["pockets"][0]["box"]["valid_for_vina"] is False
    assert "50 Å" in completed["pockets"][0]["box"]["reason"]


def test_p2rank_rejects_invalid_input_and_chain_settings(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")
    with pytest.raises(ValueError, match="PDB"):
        manager.submit(b"HEADER test\n", input_format="pdb")
    with pytest.raises(ValueError, match="PDB or mmCIF"):
        manager.submit(PDB_TEXT.encode(), input_format="bcif")
    with pytest.raises(ValueError, match="chain IDs"):
        manager.submit(PDB_TEXT.encode(), input_format="pdb", chains="../bad")
    with pytest.raises(ValueError, match="between 2 and 15"):
        manager.submit(PDB_TEXT.encode(), input_format="pdb", margin=1.0)


def test_completed_p2rank_job_can_be_downloaded_and_deleted(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")
    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=fake_p2rank),
    ):
        submitted = manager.submit(PDB_TEXT.encode(), input_format="pdb")
        completed = wait_for(manager, submitted["pocket_prediction_id"])

    path, filename = manager.artifact(completed["pocket_prediction_id"], "pockets.csv")
    assert filename == "pockets.csv"
    assert path.is_file()
    with pytest.raises(PocketArtifactNotFoundError):
        manager.artifact(completed["pocket_prediction_id"], "../secret.txt")
    assert manager.cleanup(completed["pocket_prediction_id"])["deleted"] is True


def test_active_p2rank_job_cannot_be_deleted_or_submitted_twice(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")
    import threading
    entered = threading.Event()
    release = threading.Event()

    def waiting_p2rank(input_file, output_directory, **kwargs):
        entered.set()
        release.wait(2)
        return fake_p2rank(input_file, output_directory, **kwargs)

    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=waiting_p2rank),
    ):
        first = manager.submit(PDB_TEXT.encode(), input_format="pdb")
        assert entered.wait(1)
        with pytest.raises(PocketBusyError):
            manager.submit(PDB_TEXT.encode(), input_format="pdb")
        with pytest.raises(PocketConflictError):
            manager.cleanup(first["pocket_prediction_id"])
        release.set()
        assert wait_for(manager, first["pocket_prediction_id"])["status"] == "completed"



def test_p2rank_251_visualization_points_feed_existing_vina_box_calculation(tmp_path: Path):
    manager = PocketJobManager(root=tmp_path / "jobs")

    def p2rank_251_output(input_file, output_directory, **kwargs):
        output = Path(output_directory)
        data_dir = output / "visualizations" / "data"
        data_dir.mkdir(parents=True, exist_ok=True)
        predictions = output / f"{Path(input_file).name}_predictions.csv"
        predictions.write_text(PREDICTIONS, encoding="utf-8")
        points_gz = data_dir / f"{Path(input_file).name}_points.pdb.gz"
        with gzip.open(points_gz, "wt", encoding="ascii") as handle:
            handle.write(
                f"HETATM{1:5d} {'C':4s} {'SAS':3s} {'A'}{1:4d}    "
                f"{4.0:8.3f}{14.0:8.3f}{24.0:8.3f}{1.0:6.2f}{0.91:6.2f}          C\n"
            )
            handle.write(
                f"HETATM{2:5d} {'C':4s} {'SAS':3s} {'A'}{1:4d}    "
                f"{16.0:8.3f}{26.0:8.3f}{36.0:8.3f}{1.0:6.2f}{0.72:6.2f}          C\n"
            )
            handle.write(
                f"HETATM{3:5d} {'C':4s} {'SAS':3s} {'A'}{2:4d}    "
                f"{-9.0:8.3f}{-3.0:8.3f}{-1.0:8.3f}{1.0:6.2f}{0.81:6.2f}          C\n"
            )
        points_csv = output / f"{Path(input_file).name}_points.csv"
        p2rank._convert_sas_points_pdb_gz(points_gz, points_csv)
        log = output / "run.log"
        log.write_text("P2Rank 2.5.1 mock output", encoding="utf-8")
        return predictions, points_csv, str(log)

    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=p2rank_251_output),
    ):
        submitted = manager.submit(PDB_TEXT.encode(), input_format="pdb", margin=6.0, max_pockets=1)
        completed = wait_for(manager, submitted["pocket_prediction_id"])

    assert completed["status"] == "completed", completed.get("error")
    assert len(completed["pockets"]) == 1
    pocket = completed["pockets"][0]
    predictions_csv = manager.artifact(completed["pocket_prediction_id"], "pockets.csv")[0]
    points_csv = manager.artifact(completed["pocket_prediction_id"], "points.csv")[0]
    with predictions_csv.open("r", encoding="utf-8", newline="") as handle:
        assert [row["rank"] for row in csv.DictReader(handle)] == ["1"]
    with points_csv.open("r", encoding="utf-8", newline="") as handle:
        assert {row["pocket"] for row in csv.DictReader(handle)} == {"1"}
    assert pocket["rank"] == 1
    assert pocket["box"]["center_x"] == 10.0
    assert pocket["box"]["center_y"] == 20.0
    assert pocket["box"]["center_z"] == 30.0
    assert pocket["box"]["size_x"] == 24.0
    assert pocket["box"]["size_y"] == 24.0
    assert pocket["box"]["size_z"] == 24.0


PADDED_P2RANK_POCKETS = (
    "name     ,  rank,   score, probability, sas_points, surf_atoms,   center_x,   center_y,   center_z, residue_ids, surf_atom_ids\n"
    "pocket1  ,     1,    1.24,       0.012,         22,         15,    -7.6535,     0.7330,    -2.4700, A_28 A_32 A_35 A_36 A_46 A_49, 382 384 388 465 518 519 520 534 535 536 677 679 680 733 734\n"
)

REAL_P2RANK_POINTS = (
    "x,y,z,score,pocket\n"
    "-6.678,2.289,-3.797,0.0300,1\n"
    "-6.815,3.004,-5.447,0.0040,1\n"
    "-7.718,0.161,-4.621,0.0740,1\n"
    "-7.455,2.314,-1.194,0.0830,1\n"
    "-7.318,-0.441,-2.844,0.2060,1\n"
    "-7.318,1.599,-2.844,0.1590,1\n"
    "-6.298,3.249,-2.214,0.0610,1\n"
    "-6.642,3.765,-2.263,0.0690,1\n"
    "-7.505,4.796,-2.992,0.0350,1\n"
    "-8.767,2.156,-0.652,0.0460,1\n"
    "-8.052,3.806,-0.515,0.0150,1\n"
    "-9.333,3.687,0.313,0.0010,1\n"
    "-10.777,0.954,-0.396,0.0060,1\n"
    "-10.084,2.554,-0.263,0.0180,1\n"
    "-10.060,-1.766,-2.794,0.0200,1\n"
    "-9.345,-0.116,-2.657,0.0560,1\n"
    "-8.325,1.041,-1.722,0.1640,1\n"
    "-9.975,0.904,-1.007,0.0250,1\n"
    "-10.614,0.683,-0.922,0.0060,1\n"
    "-9.679,-1.678,-3.969,0.0240,1\n"
    "-8.285,-2.102,-5.593,0.0320,1\n"
    "-8.285,-1.609,-3.858,0.1090,1\n"
)


def test_parses_actual_p2rank_251_csv_with_whitespace_padded_columns(tmp_path: Path):
    predictions_file = tmp_path / "pockets.csv"
    points_file = tmp_path / "points.csv"
    predictions_file.write_text(PADDED_P2RANK_POCKETS, encoding="utf-8")
    points_file.write_text(REAL_P2RANK_POINTS, encoding="utf-8")

    pockets = _parse_pockets(
        predictions_file,
        points_file,
        requested_margin=6.0,
        ligand_dimension=None,
    )

    assert len(pockets) == 1
    pocket = pockets[0]
    assert pocket["rank"] == 1
    assert pocket["name"] == "pocket1"
    assert pocket["score"] == 1.24
    assert pocket["probability"] == 0.012
    assert pocket["sas_points"] == 22
    assert pocket["surface_atoms"] == 15
    assert pocket["residues"] == ["A_28", "A_32", "A_35", "A_36", "A_46", "A_49"]
    assert pocket["centroid"] == {"x": -7.6535, "y": 0.733, "z": -2.47}
    assert pocket["box"]["center_x"] == -8.537
    assert pocket["box"]["center_y"] == 1.347
    assert pocket["box"]["center_z"] == -2.64
    assert pocket["box"]["size_x"] == 16.479
    assert pocket["box"]["size_y"] == 18.898
    assert pocket["box"]["size_z"] == 17.906
    assert pocket["box"]["valid_for_vina"] is True

    # The second processing stage must accept and normalize the same padded header.
    _filter_ranked_csv(predictions_file, "rank", {1})
    with predictions_file.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == [
            "name", "rank", "score", "probability", "sas_points", "surf_atoms",
            "center_x", "center_y", "center_z", "residue_ids", "surf_atom_ids",
        ]
        rows = list(reader)
    assert len(rows) == 1
    assert rows[0]["name"] == "pocket1"
    assert rows[0]["rank"] == "1"
    assert rows[0]["residue_ids"] == "A_28 A_32 A_35 A_36 A_46 A_49"
