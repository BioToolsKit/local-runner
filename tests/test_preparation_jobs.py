from __future__ import annotations

import time
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from biotoolskit_runner.preparation_jobs import (
    PreparationArtifactNotFoundError,
    PreparationBusyError,
    PreparationConflictError,
    PreparationJobManager,
    PreparationNotFoundError,
)


PDB_TEXT = (
    "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\n"
    "END\n"
)


def wait_for(manager: PreparationJobManager, preparation_id: str, timeout: float = 2.0):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        job = manager.get(preparation_id)
        if job["status"] in {"completed", "failed"}:
            return job
        time.sleep(0.01)
    raise AssertionError("Preparation task did not reach a terminal state.")


def fake_guided_receptor(data, filename, input_format, output_directory, options, meeko_parser):
    directory = Path(output_directory)
    source = directory / "input_receptor.pdb"
    output = directory / "prepared_receptor.pdbqt"
    output.write_text("ATOM receptor\nEND\n", encoding="utf-8")
    report = output.with_suffix(".prepare.json")
    log = output.with_suffix(".prepare.log")
    metadata = output.with_name(output.stem + ".meeko.json")
    cleaned = directory / "cleaned_receptor.pdb"
    cleaning_report = directory / "receptor_cleaning_report.json"
    repair_report = directory / "receptor_repair.json"
    report.write_text('{"status":"completed"}', encoding="utf-8")
    log.write_text("mock preparation log", encoding="utf-8")
    metadata.write_text('{"test":true}', encoding="utf-8")
    cleaned.write_text("ATOM cleaned\nEND\n", encoding="utf-8")
    cleaning_report.write_text('{"status":"cleaned"}', encoding="utf-8")
    repair_report.write_text('{"status":"repaired"}', encoding="utf-8")
    return SimpleNamespace(
        structure_type="receptor",
        input_file=str(cleaned),
        output_file=str(output),
        log_file=str(log),
        report_file=str(report),
        metadata_file=str(metadata),
        meeko_version="0.9.0",
        preparation_mode="mock parser",
    )


def test_receptor_preparation_job_creates_artifacts_and_cleans_up(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")
    with patch("biotoolskit_runner.preparation_jobs.prepare_guided_receptor", side_effect=fake_guided_receptor) as mocked:
        job = manager.submit_receptor(PDB_TEXT.encode("utf-8"))
        assert job["status"] in {"queued", "running", "completed"}
        completed = wait_for(manager, job["preparation_id"])

    assert completed["status"] == "completed"
    assert completed["structure_type"] == "receptor"
    assert completed["input_format"] == "PDB"
    assert "prepared_receptor.pdbqt" in completed["files"]
    assert "prepared_receptor.prepare.json" in completed["files"]
    assert "prepared_receptor.prepare.log" in completed["files"]
    assert "prepared_receptor.meeko.json" in completed["files"]
    mocked.assert_called_once()
    source_arg = manager._jobs[completed["preparation_id"]].directory / "input_receptor.pdb"
    assert source_arg.read_bytes() == PDB_TEXT.encode("utf-8")
    assert "cleaned_receptor.pdb" in completed["files"]
    assert "receptor_cleaning_report.json" in completed["files"]
    assert "receptor_repair.json" in completed["files"]
    assert mocked.call_args.kwargs["filename"] == "receptor.pdb"
    assert mocked.call_args.kwargs["input_format"] == "pdb"

    path, filename = manager.artifact(completed["preparation_id"], "prepared_receptor.pdbqt")
    assert filename == "prepared_receptor.pdbqt"
    assert path.is_file()
    with pytest.raises(PreparationArtifactNotFoundError):
        manager.artifact(completed["preparation_id"], "../secrets.txt")

    result = manager.cleanup(completed["preparation_id"])
    assert result["deleted"] is True
    with pytest.raises(PreparationNotFoundError):
        manager.get(completed["preparation_id"])


def test_preparation_manager_rejects_invalid_receptor_bytes(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")
    with pytest.raises(ValueError, match="ATOM/HETATM"):
        manager.submit_receptor(b"HEADER test only\n")


def test_preparation_manager_limits_input_size(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")
    with pytest.raises(ValueError, match="8 MiB"):
        manager.submit_receptor(b"A" * (8 * 1024 * 1024 + 1))


def test_only_one_preparation_job_runs_at_a_time(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")
    entered = __import__("threading").Event()
    release = __import__("threading").Event()

    def waiting_preparer(data, filename, input_format, output_directory, options, meeko_parser):
        entered.set()
        release.wait(2)
        return fake_guided_receptor(data, filename, input_format, output_directory, options, meeko_parser)

    with patch("biotoolskit_runner.preparation_jobs.prepare_guided_receptor", side_effect=waiting_preparer):
        first = manager.submit_receptor(PDB_TEXT.encode("utf-8"))
        assert entered.wait(1)
        assert manager.is_busy()
        with pytest.raises(PreparationBusyError):
            manager.submit_receptor(PDB_TEXT.encode("utf-8"))
        release.set()
        completed = wait_for(manager, first["preparation_id"])
    assert completed["status"] == "completed"
    assert not manager.is_busy()


def test_active_preparation_cannot_be_cleaned_up(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")
    entered = __import__("threading").Event()
    release = __import__("threading").Event()

    def waiting_preparer(data, filename, input_format, output_directory, options, meeko_parser):
        entered.set()
        release.wait(2)
        return fake_guided_receptor(data, filename, input_format, output_directory, options, meeko_parser)

    with patch("biotoolskit_runner.preparation_jobs.prepare_guided_receptor", side_effect=waiting_preparer):
        job = manager.submit_receptor(PDB_TEXT.encode("utf-8"))
        assert entered.wait(1)
        with pytest.raises(PreparationConflictError):
            manager.cleanup(job["preparation_id"])
        release.set()
        wait_for(manager, job["preparation_id"])


def test_ligand_sdf_preparation_job_records_normalized_structure(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")
    sdf = b"ethanol test sdf\n  RDKit\n\n  0  0  0  0  0  0            999 V2000\nM  END\n$$$$\n"

    def fake_prepare(input_file, output_file, **kwargs):
        output = Path(output_file)
        output.write_text("ATOM ligand\nEND\n", encoding="utf-8")
        normalized = output.with_name(output.stem + ".normalized.sdf")
        report = output.with_suffix(".prepare.json")
        log = output.with_suffix(".prepare.log")
        normalized.write_text("normalized SDF", encoding="utf-8")
        report.write_text('{"status":"completed"}', encoding="utf-8")
        log.write_text("mock ligand log", encoding="utf-8")
        return SimpleNamespace(
            structure_type="ligand",
            input_file=str(input_file),
            output_file=str(output),
            log_file=str(log),
            report_file=str(report),
            metadata_file=None,
            meeko_version="0.9.0",
            preparation_mode=None,
        )

    with patch("biotoolskit_runner.preparation_jobs.prepare_ligand_from_file", side_effect=fake_prepare) as mocked:
        job = manager.submit_ligand_sdf(sdf, seed=77, optimize=False)
        completed = wait_for(manager, job["preparation_id"])

    assert completed["status"] == "completed"
    assert completed["input_format"] == "SDF"
    assert "prepared_ligand.pdbqt" in completed["files"]
    assert "prepared_ligand.normalized.sdf" in completed["files"]
    assert mocked.call_args.kwargs["seed"] == 77
    assert mocked.call_args.kwargs["optimize"] is False


def test_ligand_smiles_preparation_job_validates_and_runs(tmp_path: Path):
    manager = PreparationJobManager(root=tmp_path / "jobs")

    def fake_prepare(smiles, output_file, **kwargs):
        output = Path(output_file)
        output.write_text("ATOM ligand\nEND\n", encoding="utf-8")
        report = output.with_suffix(".prepare.json")
        log = output.with_suffix(".prepare.log")
        normalized = output.with_name(output.stem + ".normalized.sdf")
        report.write_text('{"status":"completed"}', encoding="utf-8")
        log.write_text("mock ligand log", encoding="utf-8")
        normalized.write_text("normalized SDF", encoding="utf-8")
        return SimpleNamespace(
            structure_type="ligand",
            input_file=str(normalized),
            output_file=str(output),
            log_file=str(log),
            report_file=str(report),
            metadata_file=None,
            meeko_version="0.9.0",
            preparation_mode=None,
        )

    with patch("biotoolskit_runner.preparation_jobs.prepare_ligand_from_smiles", side_effect=fake_prepare) as mocked:
        job = manager.submit_ligand_smiles("CCO", name="ethanol", seed=9)
        completed = wait_for(manager, job["preparation_id"])

    assert completed["status"] == "completed"
    assert completed["input_format"] == "SMILES"
    assert mocked.call_args.args[0] == "CCO"
    assert mocked.call_args.kwargs["name"] == "ethanol"

    with pytest.raises(ValueError, match="SMILES string cannot be empty"):
        manager.submit_ligand_smiles("")
    with pytest.raises(ValueError, match="Conformer seed"):
        manager.submit_ligand_smiles("CCO", seed=0)
