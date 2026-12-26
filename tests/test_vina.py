from __future__ import annotations

import json
import subprocess
import threading
import time
from pathlib import Path
from unittest.mock import patch

import pytest

from biotoolskit_runner.errors import (
    DockingCancelledError,
    DockingExecutionError,
    InputValidationError,
)
from biotoolskit_runner.vina import (
    DockingSettings,
    _validate_docking_box_against_receptor,
    _validate_settings,
    parse_affinities,
    run_vina,
)


def write_pdbqt(
    path: Path, atom_name: str = "C",
    x: float = 1.0, y: float = 2.0, z: float = 3.0,
) -> Path:
    path.write_text(
        f"ATOM      1 {atom_name:<4} LIG A   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 C\nEND\n",
        encoding="utf-8",
    )
    return path



def pdbqt_atom_line(
    serial: int, atom_name: str, residue_name: str, chain: str,
    residue_number: int, x: float, y: float, z: float, atom_type: str,
    record: str = "HETATM",
) -> str:
    return (
        f"{record:<6}{serial:5d} {atom_name:<4} {residue_name:>3} "
        f"{chain}{residue_number:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{1.00:6.2f}{0.00:6.2f}{0.000:10.3f} {atom_type}\n"
    )


def vina_pose_text() -> str:
    return (
        "MODEL        1\n"
        "REMARK VINA RESULT: -8.20 0.000 0.000\n"
        + pdbqt_atom_line(1, "C1", "LIG", "A", 1, 1.0, 2.0, 3.0, "C")
        + "ENDMDL\n"
        + "MODEL        2\n"
        "REMARK VINA RESULT: -9.10 0.500 1.200\n"
        + pdbqt_atom_line(1, "C1", "LIG", "A", 1, 4.0, 5.0, 6.0, "C")
        + "ENDMDL\n"
    )


def base_settings(**overrides) -> DockingSettings:
    values = dict(
        center_x=0.0, center_y=0.0, center_z=0.0,
        size_x=20.0, size_y=20.0, size_z=20.0,
        cpu=2, exhaustiveness=8, num_modes=9,
    )
    values.update(overrides)
    return DockingSettings(**values)


def test_parse_affinity_table():
    stdout = """
    mode |   affinity | dist from best mode
       1       -8.2       0.000      0.000
       2       -7.9       1.120      2.400
    """
    rows = parse_affinities(stdout)
    assert len(rows) == 2
    assert rows[0].mode == 1
    assert rows[0].affinity_kcal_mol == -8.2
    assert rows[1].rmsd_ub == 2.4


def test_rejects_non_pdbqt_file(tmp_path: Path):
    receptor = tmp_path / "receptor.pdbqt"
    ligand = tmp_path / "ligand.pdbqt"
    receptor.write_text("HEADER    not an atom record\n", encoding="utf-8")
    write_pdbqt(ligand)
    with pytest.raises(InputValidationError, match="ATOM/HETATM"):
        run_vina(receptor, ligand, base_settings(), vina_binary="vina", workdir=tmp_path / "job")


def test_rejects_zero_box_dimension(tmp_path: Path):
    receptor = write_pdbqt(tmp_path / "receptor.pdbqt")
    ligand = write_pdbqt(tmp_path / "ligand.pdbqt")
    with pytest.raises(InputValidationError, match="greater than zero"):
        run_vina(receptor, ligand, base_settings(size_x=0.0), vina_binary="vina", workdir=tmp_path / "job")


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"size_x": 0.5}, "dimension must be between 1 and 50"),
        ({"size_y": 50.01}, "dimension must be between 1 and 50"),
    ],
)
def test_rejects_docking_box_dimensions_outside_supported_bounds(overrides: dict, message: str):
    with pytest.raises(InputValidationError, match=message):
        _validate_settings(base_settings(**overrides))


def test_settings_allow_translated_coordinate_origins():
    _validate_settings(
        base_settings(center_x=-2500.0, center_y=3500.0, center_z=1200.0)
    )


def test_docking_box_must_overlap_receptor_coordinate_extent(tmp_path: Path):
    receptor = write_pdbqt(
        tmp_path / "translated-receptor.pdbqt", x=1501.0, y=1502.0, z=1503.0
    )
    _validate_docking_box_against_receptor(
        receptor,
        base_settings(
            center_x=1501.0, center_y=1502.0, center_z=1503.0,
            size_x=10.0, size_y=10.0, size_z=10.0,
        ),
    )
    with pytest.raises(InputValidationError, match="does not overlap the receptor"):
        _validate_docking_box_against_receptor(
            receptor,
            base_settings(
                center_x=1600.0, center_y=1502.0, center_z=1503.0,
                size_x=10.0, size_y=10.0, size_z=10.0,
            ),
        )


def test_docking_box_validator_rejects_malformed_receptor_coordinates(tmp_path: Path):
    receptor = tmp_path / "malformed-receptor.pdbqt"
    receptor.write_text("ATOM      1  C   LIG A   1       bad     2.000   3.000\n", encoding="utf-8")
    with pytest.raises(InputValidationError, match="invalid coordinates"):
        _validate_docking_box_against_receptor(receptor, base_settings())


def test_successful_vina_run_creates_outputs_and_report(tmp_path: Path):
    receptor = write_pdbqt(tmp_path / "receptor.pdbqt", "N")
    ligand = write_pdbqt(tmp_path / "ligand.pdbqt", "C")
    binary = tmp_path / "vina-mock"
    binary.write_text("mock executable placeholder", encoding="utf-8")
    job_dir = tmp_path / "job-success"

    def fake_run(command, **kwargs):
        if command[-1] == "--version":
            return subprocess.CompletedProcess(command, 0, "AutoDock Vina 1.2.7\n", "")
        assert "--log" not in command
        out_path = Path(command[command.index("--out") + 1])
        out_path.write_text(vina_pose_text(), encoding="utf-8")
        return subprocess.CompletedProcess(
            command, 0,
            "mode | affinity | dist from best mode\n1 -8.2 0.000 0.000\n2 -9.1 0.500 1.200\n",
            "",
        )

    with patch("biotoolskit_runner.vina.subprocess.run", side_effect=fake_run) as mocked_run:
        result = run_vina(receptor, ligand, base_settings(), vina_binary=binary, workdir=job_dir)
    assert result.status == "completed"
    assert result.vina_version == "AutoDock Vina 1.2.7"
    assert len(result.affinities) == 2
    assert Path(result.output_file).is_file()
    poses_pdb = job_dir / "docked_poses.pdb"
    complex_pdb = job_dir / "best_affinity_complex.pdb"
    assert poses_pdb.is_file()
    assert complex_pdb.is_file()
    poses_text = poses_pdb.read_text(encoding="ascii")
    assert poses_text.count("MODEL") == 2
    complex_text = complex_pdb.read_text(encoding="ascii")
    assert "mode 2; affinity -9.10 kcal/mol" in complex_text
    assert "LIG" in complex_text
    assert "  4.000   5.000   6.000" in complex_text
    assert "  1.000   2.000   3.000" in complex_text  # prepared receptor coordinates are retained
    assert complex_text.count("HETATM") == 1
    assert Path(result.vina_log).is_file()
    assert "AutoDock Vina output" in Path(result.vina_log).read_text(encoding="utf-8")
    assert "1 -8.2" in Path(result.vina_log).read_text(encoding="utf-8")
    assert Path(result.runner_log).is_file()
    report = json.loads(Path(result.report_file).read_text(encoding="utf-8"))
    assert report["status"] == "completed"
    assert report["inputs"]["receptor"]["sha256"]
    assert report["settings"]["exhaustiveness"] == 8
    assert mocked_run.call_count == 2
    assert all(call.kwargs.get("shell") is False for call in mocked_run.call_args_list)


def test_nonzero_vina_exit_writes_failure_report(tmp_path: Path):
    receptor = write_pdbqt(tmp_path / "receptor.pdbqt", "N")
    ligand = write_pdbqt(tmp_path / "ligand.pdbqt", "C")
    binary = tmp_path / "vina-mock"
    binary.write_text("mock executable placeholder", encoding="utf-8")
    job_dir = tmp_path / "job-failed"

    def fake_run(command, **kwargs):
        if command[-1] == "--version":
            return subprocess.CompletedProcess(command, 0, "AutoDock Vina 1.2.7", "")
        return subprocess.CompletedProcess(command, 2, "", "ERROR: invalid input\n")

    with patch("biotoolskit_runner.vina.subprocess.run", side_effect=fake_run):
        with pytest.raises(DockingExecutionError, match="exited with code 2"):
            run_vina(receptor, ligand, base_settings(), vina_binary=binary, workdir=job_dir)
    report = json.loads((job_dir / "run.json").read_text(encoding="utf-8"))
    assert report["status"] == "failed"
    assert report["return_code"] == 2
    assert "invalid input" in report["stderr"]
    assert (job_dir / "runner.log").is_file()
    assert "invalid input" in (job_dir / "vina.log").read_text(encoding="utf-8")


def test_workdir_must_not_already_exist(tmp_path: Path):
    receptor = write_pdbqt(tmp_path / "receptor.pdbqt", "N")
    ligand = write_pdbqt(tmp_path / "ligand.pdbqt", "C")
    existing = tmp_path / "already-here"
    existing.mkdir()
    binary = tmp_path / "vina-mock"
    binary.write_text("mock executable placeholder", encoding="utf-8")
    with pytest.raises(FileExistsError):
        run_vina(receptor, ligand, base_settings(), vina_binary=binary, workdir=existing)

def test_cancellable_vina_terminates_process_and_writes_cancelled_report(tmp_path: Path):
    receptor = write_pdbqt(tmp_path / "receptor.pdbqt", "N")
    ligand = write_pdbqt(tmp_path / "ligand.pdbqt", "C")
    binary = tmp_path / "vina-mock"
    binary.write_text("mock executable placeholder", encoding="utf-8")
    job_dir = tmp_path / "job-cancelled"
    cancel_event = threading.Event()

    class FakeProcess:
        def __init__(self):
            self.returncode = None
            self.terminated = False
            self.terminate_called = False

        def poll(self):
            return self.returncode

        def communicate(self, timeout=None):
            if self.terminated:
                return "partial Vina output", "terminated"
            time.sleep(min(timeout or 0.01, 0.01))
            raise subprocess.TimeoutExpired("vina-mock", timeout)

        def terminate(self):
            self.terminate_called = True
            self.terminated = True
            self.returncode = -15

        def kill(self):
            self.terminated = True
            self.returncode = -9

    process = FakeProcess()

    def request_cancel():
        time.sleep(0.05)
        cancel_event.set()

    canceller = threading.Thread(target=request_cancel, daemon=True)
    canceller.start()
    with patch("biotoolskit_runner.vina.get_vina_version", return_value="AutoDock Vina 1.2.7"), patch(
        "biotoolskit_runner.vina.subprocess.Popen", return_value=process
    ) as mocked_popen:
        with pytest.raises(DockingCancelledError, match="cancelled"):
            run_vina(
                receptor,
                ligand,
                base_settings(),
                vina_binary=binary,
                workdir=job_dir,
                timeout_seconds=10,
                cancel_event=cancel_event,
                job_id="a" * 32,
            )

    canceller.join(timeout=1)
    mocked_popen.assert_called_once()
    assert process.terminate_called is True
    report = json.loads((job_dir / "run.json").read_text(encoding="utf-8"))
    assert report["job_id"] == "a" * 32
    assert report["status"] == "cancelled"
    assert "cancelled by BioToolsKit" in (job_dir / "vina.log").read_text(encoding="utf-8")
    assert "Docking cancelled by user" in (job_dir / "runner.log").read_text(encoding="utf-8")

