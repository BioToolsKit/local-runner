"""Safe subprocess wrapper for the AutoDock Vina command-line executable.

This first milestone deliberately accepts prepared PDBQT files only. Receptor
and ligand preparation from PDB/SDF/SMILES is a separate milestone.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import time
import uuid
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from threading import Event
from typing import Sequence

from .errors import (
    ConfigurationError,
    DockingCancelledError,
    DockingExecutionError,
    DockingTimeoutError,
    InputValidationError,
)

MIN_DOCKING_BOX_SIZE_ANGSTROM = 1.0
MAX_DOCKING_BOX_SIZE_ANGSTROM = 50.0


_SCORE_ROW = re.compile(
    r"^\s*(?P<mode>\d+)\s+(?P<affinity>-?\d+(?:\.\d+)?)"
    r"(?:\s+(?P<rmsd_lb>-?\d+(?:\.\d+)?))?"
    r"(?:\s+(?P<rmsd_ub>-?\d+(?:\.\d+)?))?\s*$"
)


@dataclass(frozen=True)
class DockingSettings:
    """User-controlled Vina search settings."""
    center_x: float
    center_y: float
    center_z: float
    size_x: float
    size_y: float
    size_z: float
    cpu: int = max(1, (os.cpu_count() or 2) - 1)
    exhaustiveness: int = 8
    num_modes: int = 9
    energy_range: float = 3.0
    min_rmsd: float = 1.0
    seed: int | None = None


@dataclass(frozen=True)
class AffinityResult:
    mode: int
    affinity_kcal_mol: float
    rmsd_lb: float | None = None
    rmsd_ub: float | None = None


@dataclass(frozen=True)
class DockingResult:
    job_id: str
    status: str
    vina_binary: str
    vina_version: str | None
    receptor: str
    ligand: str
    output_file: str
    vina_log: str
    runner_log: str
    report_file: str
    return_code: int
    elapsed_seconds: float
    affinities: tuple[AffinityResult, ...]
    stdout: str
    stderr: str


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _validate_pdbqt(path_value: str | Path, label: str) -> Path:
    path = Path(path_value).expanduser().resolve()
    if not path.exists():
        raise InputValidationError(f"{label} file was not found: {path}")
    if not path.is_file():
        raise InputValidationError(f"{label} path is not a file: {path}")
    if path.stat().st_size == 0:
        raise InputValidationError(f"{label} file is empty: {path}")
    try:
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            has_atom = any(line.startswith(("ATOM  ", "HETATM")) for line in handle)
    except OSError as exc:
        raise InputValidationError(f"Could not read {label} file: {exc}") from exc
    if not has_atom:
        raise InputValidationError(
            f"{label} file does not contain ATOM/HETATM records. "
            "This milestone requires a prepared PDBQT file."
        )
    return path


def _validate_settings(settings: DockingSettings) -> None:
    coordinates = (settings.center_x, settings.center_y, settings.center_z)
    dimensions = (settings.size_x, settings.size_y, settings.size_z)
    if not all(math.isfinite(value) for value in (*coordinates, *dimensions)):
        raise InputValidationError("Docking box coordinates and dimensions must be finite numbers.")
    if not all(value > 0 for value in dimensions):
        raise InputValidationError("Docking box dimensions must all be greater than zero.")
    if not all(MIN_DOCKING_BOX_SIZE_ANGSTROM <= value <= MAX_DOCKING_BOX_SIZE_ANGSTROM for value in dimensions):
        raise InputValidationError(
            "Each docking box dimension must be between 1 and 50 Angstroms."
        )
    if settings.cpu < 1:
        raise InputValidationError("CPU count must be at least 1.")
    if settings.exhaustiveness < 1:
        raise InputValidationError("Exhaustiveness must be at least 1.")
    if settings.num_modes < 1:
        raise InputValidationError("Number of output modes must be at least 1.")
    if not math.isfinite(settings.energy_range) or settings.energy_range < 0:
        raise InputValidationError("Energy range must be a finite, non-negative number.")
    if not math.isfinite(settings.min_rmsd) or settings.min_rmsd < 0:
        raise InputValidationError("Minimum RMSD must be a finite, non-negative number.")


def _validate_docking_box_against_receptor(
    receptor_pdbqt: str | bytes | Path,
    settings: DockingSettings,
) -> None:
    """Require the axis-aligned Vina box to overlap the receptor coordinate extent."""
    try:
        if isinstance(receptor_pdbqt, Path):
            receptor_text = receptor_pdbqt.read_text(encoding="utf-8", errors="strict")
        elif isinstance(receptor_pdbqt, bytes):
            receptor_text = receptor_pdbqt.decode("utf-8", errors="strict")
        else:
            receptor_text = receptor_pdbqt
    except (OSError, UnicodeDecodeError) as exc:
        raise InputValidationError(f"Could not read receptor PDBQT coordinates: {exc}") from exc

    atoms: list[tuple[float, float, float]] = []
    for line_number, line in enumerate(receptor_text.splitlines(), start=1):
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        if len(line) < 54:
            raise InputValidationError(
                f"Receptor PDBQT atom record on line {line_number} has incomplete coordinate fields."
            )
        try:
            coordinates = tuple(
                float(line[start:end])
                for start, end in ((30, 38), (38, 46), (46, 54))
            )
        except ValueError as exc:
            raise InputValidationError(
                f"Receptor PDBQT atom record on line {line_number} has invalid coordinates."
            ) from exc
        if not all(math.isfinite(value) for value in coordinates):
            raise InputValidationError(
                f"Receptor PDBQT atom record on line {line_number} has non-finite coordinates."
            )
        atoms.append(coordinates)

    if not atoms:
        raise InputValidationError("Receptor PDBQT contains no usable atom coordinates.")

    receptor_min = tuple(min(atom[axis] for atom in atoms) for axis in range(3))
    receptor_max = tuple(max(atom[axis] for atom in atoms) for axis in range(3))
    centers = (settings.center_x, settings.center_y, settings.center_z)
    dimensions = (settings.size_x, settings.size_y, settings.size_z)

    for axis, center, dimension, minimum, maximum in zip(
        "XYZ", centers, dimensions, receptor_min, receptor_max
    ):
        box_min = center - dimension / 2.0
        box_max = center + dimension / 2.0
        if box_max < minimum or box_min > maximum:
            raise InputValidationError(
                "The docking box does not overlap the receptor's coordinate extent. "
                "Move the box to cover the receptor or use a P2Rank suggestion."
            )


def resolve_vina_binary(binary: str | Path | None = None) -> str:
    """Resolve Vina from an explicit path, environment, PATH, or managed Windows install."""
    candidate = str(binary).strip() if binary is not None else ""
    if not candidate:
        candidate = os.environ.get("BIOTOOLSKIT_VINA_BIN", "").strip()
    if candidate:
        candidate_path = Path(candidate).expanduser()
        if candidate_path.parent != Path(".") or candidate_path.is_absolute():
            resolved = candidate_path.resolve()
            if not resolved.exists() or not resolved.is_file():
                raise ConfigurationError(
                    f"AutoDock Vina executable was not found at: {resolved}. "
                    "Install Vina or pass --vina-bin with its full path."
                )
            return str(resolved)
        found = shutil.which(candidate)
        if not found:
            raise ConfigurationError(
                f"AutoDock Vina command '{candidate}' was not found on PATH."
            )
        return str(Path(found).resolve())

    # Prefer an existing PATH installation, then BioToolsKit's persistent
    # per-user installation. This keeps the executable outside the Python venv.
    found = shutil.which("vina")
    if found:
        return str(Path(found).resolve())
    if platform.system() == "Windows":
        from .vina_installer import default_vina_path

        managed_binary = default_vina_path()
        if managed_binary.is_file():
            return str(managed_binary.resolve())
    raise ConfigurationError(
        "AutoDock Vina was not found on PATH or in BioToolsKit's default tools "
        "directory. Run 'biotoolskit-runner install-vina' or set "
        "BIOTOOLSKIT_VINA_BIN to its full path."
    )


def get_vina_version(binary: str | Path, timeout_seconds: int = 15) -> str:
    """Return the version string reported by the installed Vina binary."""
    try:
        completed = subprocess.run(
            [str(binary), "--version"], capture_output=True, text=True,
            timeout=timeout_seconds, check=False, shell=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ConfigurationError(f"Could not start AutoDock Vina: {exc}") from exc
    output = "\n".join(
        part.strip() for part in (completed.stdout, completed.stderr) if part.strip()
    )
    if completed.returncode != 0:
        raise ConfigurationError(
            "The selected executable did not respond successfully to 'vina --version'. "
            f"Exit code: {completed.returncode}. Output: {output[:1000]}"
        )
    return output or "Version information not reported"


def parse_affinities(text: str) -> tuple[AffinityResult, ...]:
    """Extract Vina's mode/affinity/RMSD table from its console output."""
    results: list[AffinityResult] = []
    for line in text.splitlines():
        match = _SCORE_ROW.match(line)
        if match:
            results.append(AffinityResult(
                mode=int(match.group("mode")),
                affinity_kcal_mol=float(match.group("affinity")),
                rmsd_lb=float(match.group("rmsd_lb")) if match.group("rmsd_lb") else None,
                rmsd_ub=float(match.group("rmsd_ub")) if match.group("rmsd_ub") else None,
            ))
    return tuple(results)




def _read_pdbqt_models(path: Path) -> dict[int, list[str]]:
    """Read atom records grouped by Vina MODEL number."""
    models: dict[int, list[str]] = {}
    current_model: int | None = None
    saw_model = False
    try:
        lines = path.read_text(encoding="utf-8", errors="strict").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise DockingExecutionError(f"Could not read Vina pose output as PDBQT: {exc}") from exc

    for line in lines:
        if line.startswith("MODEL"):
            match = re.search(r"\bMODEL\s+(\d+)", line)
            if not match:
                raise DockingExecutionError("Vina pose output contains an invalid MODEL record.")
            model_number = int(match.group(1))
            if model_number in models and models[model_number]:
                raise DockingExecutionError(f"Vina pose output repeats MODEL {model_number}.")
            models.setdefault(model_number, [])
            current_model = model_number
            saw_model = True
        elif line.startswith("ENDMDL"):
            current_model = None
        elif line.startswith(("ATOM  ", "HETATM")):
            if current_model is None:
                if saw_model:
                    continue
                current_model = 1
            models.setdefault(current_model, []).append(line)

    models = {number: atoms for number, atoms in models.items() if atoms}
    if not models:
        raise DockingExecutionError("Vina pose output contains no ATOM/HETATM coordinate records.")
    return dict(sorted(models.items()))


def _pdbqt_element(atom_type: str, atom_name: str) -> str:
    """Translate AutoDock atom types to PDB chemical element symbols."""
    token = atom_type.strip().upper()
    mapping = {
        "A": "C", "C": "C",
        "N": "N", "NA": "N", "NS": "N",
        "O": "O", "OA": "O", "OS": "O",
        "S": "S", "SA": "S",
        "P": "P", "F": "F",
        "CL": "CL", "BR": "BR", "I": "I",
        "H": "H", "HD": "H", "HS": "H",
        "MG": "MG", "ZN": "ZN", "CA": "CA", "MN": "MN", "FE": "FE",
    }
    if token in mapping:
        return mapping[token]
    letters = re.sub(r"[^A-Za-z]", "", atom_name).upper()
    if letters.startswith(("CL", "BR", "MG", "ZN", "FE")):
        return letters[:2]
    return letters[:1] or "C"


def _pdbqt_atom_to_pdb(
    line: str,
    serial: int,
    *,
    record_override: str | None = None,
    chain_override: str | None = None,
    residue_name_override: str | None = None,
    residue_number_override: str | None = None,
) -> str:
    """Convert one fixed-column PDBQT atom into a clean PDB ATOM/HETATM line."""
    if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 54:
        raise DockingExecutionError("Encountered an invalid atom record in PDBQT output.")
    if not 1 <= serial <= 99999:
        raise DockingExecutionError("PDB export exceeds the five-digit atom serial limit.")

    try:
        x, y, z = (float(line[start:end]) for start, end in ((30, 38), (38, 46), (46, 54)))
    except ValueError as exc:
        raise DockingExecutionError("PDBQT output contains invalid atom coordinates.") from exc
    if not all(math.isfinite(value) for value in (x, y, z)):
        raise DockingExecutionError("PDBQT output contains non-finite atom coordinates.")

    def numeric_field(start: int, end: int, fallback: float) -> float:
        try:
            value = float(line[start:end])
            return value if math.isfinite(value) else fallback
        except (ValueError, IndexError):
            return fallback

    occupancy = numeric_field(54, 60, 1.0)
    b_factor = numeric_field(60, 66, 0.0)
    tail = line[66:].split()
    atom_type = tail[-1] if tail else ""
    element = _pdbqt_element(atom_type, line[12:16])

    record = (record_override or line[:6].strip()).upper()
    atom_name = (line[12:16] or " X  ")[:4].ljust(4)
    altloc = line[16:17] if len(line) > 16 else " "
    residue_name = residue_name_override or (line[17:20].strip() or "UNK")
    chain = chain_override if chain_override is not None else (
        line[21:22] if len(line) > 21 else " "
    )
    residue_number = residue_number_override or (
        line[22:26].strip() if len(line) > 25 else "1"
    )
    insertion_code = line[26:27] if len(line) > 26 else " "
    try:
        residue_number_field = f"{int(residue_number):4d}"
    except (TypeError, ValueError):
        residue_number_field = str(residue_number)[-4:].rjust(4)

    return (
        f"{record:<6.6s}{serial:5d} {atom_name}{altloc[:1]}"
        f"{residue_name:>3.3s} {str(chain or ' ')[:1]}"
        f"{residue_number_field}{insertion_code[:1]}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{b_factor:6.2f}"
        f"          {element:>2.2s}\n"
    )


def _write_docked_poses_pdb(models: dict[int, list[str]], destination: Path) -> None:
    """Write every Vina pose to a multi-model PDB file."""
    output = ["REMARK   Generated by BioToolsKit Dock from AutoDock Vina PDBQT poses.\n"]
    for model_number, atom_lines in models.items():
        output.append(f"MODEL     {model_number:4d}\n")
        for serial, atom_line in enumerate(atom_lines, start=1):
            output.append(_pdbqt_atom_to_pdb(atom_line, serial))
        output.append("ENDMDL\n")
    output.append("END\n")
    destination.write_text("".join(output), encoding="ascii", newline="\n")


def _write_best_affinity_complex_pdb(
    receptor_pdbqt: Path,
    best_pose_atoms: Sequence[str],
    destination: Path,
    *,
    best_mode: int,
    best_affinity: float | None,
) -> None:
    """Combine the prepared receptor with one best-affinity ligand pose."""
    try:
        receptor_lines = receptor_pdbqt.read_text(encoding="utf-8", errors="strict").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise DockingExecutionError(f"Could not read prepared receptor PDBQT: {exc}") from exc

    receptor_atoms = [
        line for line in receptor_lines if line.startswith(("ATOM  ", "HETATM"))
    ]
    if not receptor_atoms:
        raise DockingExecutionError("Prepared receptor PDBQT has no atom records for complex export.")

    affinity_text = f"{best_affinity:.2f} kcal/mol" if best_affinity is not None else "not reported"
    output = [
        "REMARK   Best-affinity receptor-ligand complex generated by BioToolsKit Dock.\n",
        f"REMARK   AutoDock Vina mode {best_mode}; affinity {affinity_text}.\n",
    ]
    serial = 1
    for atom_line in receptor_atoms:
        output.append(_pdbqt_atom_to_pdb(atom_line, serial))
        serial += 1
    output.append(f"TER   {serial:5d}\n")
    serial += 1
    for atom_line in best_pose_atoms:
        output.append(_pdbqt_atom_to_pdb(
            atom_line,
            serial,
            record_override="HETATM",
            chain_override="Z",
            residue_name_override="LIG",
            residue_number_override="1",
        ))
        serial += 1
    output.append("END\n")
    destination.write_text("".join(output), encoding="ascii", newline="\n")


def _export_docking_pdb_files(
    receptor_pdbqt: Path,
    poses_pdbqt: Path,
    poses_pdb: Path,
    best_complex_pdb: Path,
    affinities: Sequence[AffinityResult],
) -> None:
    """Create all-pose PDB and the complex for the lowest-energy Vina mode."""
    models = _read_pdbqt_models(poses_pdbqt)
    _write_docked_poses_pdb(models, poses_pdb)

    if affinities:
        best = min(affinities, key=lambda item: (item.affinity_kcal_mol, item.mode))
        best_mode = best.mode
        best_affinity: float | None = best.affinity_kcal_mol
    else:
        best_mode = next(iter(models))
        best_affinity = None

    best_atoms = models.get(best_mode)
    if not best_atoms:
        raise DockingExecutionError(
            f"The best-affinity Vina mode ({best_mode}) is missing from the docked pose file."
        )
    _write_best_affinity_complex_pdb(
        receptor_pdbqt, best_atoms, best_complex_pdb,
        best_mode=best_mode, best_affinity=best_affinity,
    )


def _create_workdir(workdir: str | Path | None) -> Path:
    if workdir is None:
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        root = Path.cwd() / "biotoolskit_runs"
        root.mkdir(parents=True, exist_ok=True)
        path = root / f"vina_{stamp}_{uuid.uuid4().hex[:8]}"
    else:
        path = Path(workdir).expanduser().resolve()
    path.mkdir(parents=True, exist_ok=False)
    return path.resolve()


def _stop_process(process: subprocess.Popen[str]) -> tuple[str, str]:
    """Terminate a Vina process and collect its pipes without leaving it running."""
    if process.poll() is None:
        try:
            process.terminate()
        except OSError:
            pass
    try:
        stdout, stderr = process.communicate(timeout=5)
    except subprocess.TimeoutExpired:
        try:
            process.kill()
        except OSError:
            pass
        stdout, stderr = process.communicate()
    return stdout or "", stderr or ""


def _run_cancellable_vina(
    command: list[str],
    *,
    workdir: Path,
    timeout_seconds: int,
    cancel_event: Event,
    vina_log: Path,
    runner_log: Path,
) -> subprocess.CompletedProcess[str]:
    """Run Vina while polling a cancellation event and a hard time limit."""
    if cancel_event.is_set():
        raise DockingCancelledError("Docking was cancelled before AutoDock Vina started.")

    try:
        process = subprocess.Popen(
            command,
            cwd=str(workdir),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            shell=False,
        )
    except OSError as exc:
        raise ConfigurationError(f"Could not start AutoDock Vina: {exc}") from exc

    started = time.monotonic()
    while True:
        if cancel_event.is_set() and process.poll() is None:
            stdout, stderr = _stop_process(process)
            vina_log.write_text(
                "AutoDock Vina output (cancelled by BioToolsKit)\n"
                f"\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
                encoding="utf-8",
            )
            runner_log.write_text(
                f"Docking cancelled by user after {time.monotonic() - started:.2f} seconds.\n"
                f"COMMAND: {command!r}\n\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
                encoding="utf-8",
            )
            raise DockingCancelledError(
                "Docking was cancelled. Partial logs are available in the job directory."
            )

        remaining = timeout_seconds - (time.monotonic() - started)
        if remaining <= 0 and process.poll() is None:
            stdout, stderr = _stop_process(process)
            vina_log.write_text(
                "AutoDock Vina output (timed out by BioToolsKit)\n"
                f"\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
                encoding="utf-8",
            )
            runner_log.write_text(
                f"Vina timed out after {timeout_seconds} seconds.\n"
                f"COMMAND: {command!r}\n\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
                encoding="utf-8",
            )
            raise DockingTimeoutError(
                f"Docking exceeded the {timeout_seconds}-second time limit. Logs are available in {workdir}."
            )

        try:
            stdout, stderr = process.communicate(timeout=min(0.25, max(0.01, remaining)))
            return subprocess.CompletedProcess(
                command, process.returncode, stdout or "", stderr or ""
            )
        except subprocess.TimeoutExpired:
            continue


def run_vina(
    receptor_file: str | Path,
    ligand_file: str | Path,
    settings: DockingSettings,
    *,
    vina_binary: str | Path | None = None,
    workdir: str | Path | None = None,
    timeout_seconds: int = 86_400,
    cancel_event: Event | None = None,
    job_id: str | None = None,
) -> DockingResult:
    """Execute one Vina docking job and save logs plus a JSON report."""
    if timeout_seconds < 1:
        raise InputValidationError("Timeout must be at least one second.")
    _validate_settings(settings)
    receptor = _validate_pdbqt(receptor_file, "Receptor")
    ligand = _validate_pdbqt(ligand_file, "Ligand")
    _validate_docking_box_against_receptor(receptor, settings)
    if receptor == ligand:
        raise InputValidationError("Receptor and ligand must be different files.")

    binary = resolve_vina_binary(vina_binary)
    work = _create_workdir(workdir)
    output_file = work / "docked_poses.pdbqt"
    vina_log = work / "vina.log"
    runner_log = work / "runner.log"
    report_file = work / "run.json"
    job_id = job_id or uuid.uuid4().hex
    command = [
        binary,
        "--receptor", str(receptor), "--ligand", str(ligand),
        "--center_x", str(settings.center_x), "--center_y", str(settings.center_y),
        "--center_z", str(settings.center_z), "--size_x", str(settings.size_x),
        "--size_y", str(settings.size_y), "--size_z", str(settings.size_z),
        "--cpu", str(settings.cpu), "--exhaustiveness", str(settings.exhaustiveness),
        "--num_modes", str(settings.num_modes), "--energy_range", str(settings.energy_range),
        "--min_rmsd", str(settings.min_rmsd), "--out", str(output_file),
    ]
    if settings.seed is not None:
        command.extend(["--seed", str(settings.seed)])

    started = time.monotonic()
    started_at = datetime.now(timezone.utc).isoformat()
    stdout = ""
    stderr = ""
    return_code = -1
    status = "failed"
    version: str | None = None
    try:
        try:
            version = get_vina_version(binary)
            if cancel_event is None:
                completed = subprocess.run(
                    command, cwd=str(work), capture_output=True, text=True,
                    timeout=timeout_seconds, check=False, shell=False,
                )
            else:
                completed = _run_cancellable_vina(
                    command,
                    workdir=work,
                    timeout_seconds=timeout_seconds,
                    cancel_event=cancel_event,
                    vina_log=vina_log,
                    runner_log=runner_log,
                )
        except subprocess.TimeoutExpired as exc:
            stdout = exc.stdout.decode(errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
            stderr = exc.stderr.decode(errors="replace") if isinstance(exc.stderr, bytes) else (exc.stderr or "")
            vina_log.write_text(
                "AutoDock Vina output (captured by BioToolsKit)\n"
                f"\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
                encoding="utf-8",
            )
            runner_log.write_text(
                f"Vina timed out after {timeout_seconds} seconds.\n\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
                encoding="utf-8",
            )
            raise DockingTimeoutError(
                f"Docking exceeded the {timeout_seconds}-second time limit. Logs are available in {work}."
            ) from exc
        except OSError as exc:
            raise ConfigurationError(f"Could not start AutoDock Vina: {exc}") from exc

        stdout = completed.stdout or ""
        stderr = completed.stderr or ""
        return_code = completed.returncode
        # AutoDock Vina 1.2.7 does not implement a --log option. Capture its
        # standard streams and let BioToolsKit write a stable vina.log file.
        vina_log.write_text(
            "AutoDock Vina output (captured by BioToolsKit)\n"
            f"\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
            encoding="utf-8",
        )
        runner_log.write_text(
            f"COMMAND: {command!r}\n\nSTDOUT:\n{stdout}\n\nSTDERR:\n{stderr}\n",
            encoding="utf-8",
        )
        if return_code != 0:
            raise DockingExecutionError(
                f"AutoDock Vina exited with code {return_code}. Review {runner_log} and {vina_log} for details."
            )
        if not output_file.exists() or output_file.stat().st_size == 0:
            raise DockingExecutionError(
                "AutoDock Vina returned success but did not create a non-empty docked pose file. "
                f"Review {runner_log} and {vina_log}."
            )
        affinities = parse_affinities(stdout)
        _export_docking_pdb_files(
            receptor,
            output_file,
            work / "docked_poses.pdb",
            work / "best_affinity_complex.pdb",
            affinities,
        )
        status = "completed"
    except DockingCancelledError:
        status = "cancelled"
        elapsed = round(time.monotonic() - started, 3)
        _write_report(
            report_file, job_id, status, binary, version, receptor, ligand,
            output_file, vina_log, runner_log, return_code, elapsed,
            parse_affinities(stdout), stdout, stderr, settings, started_at,
        )
        raise
    except Exception:
        elapsed = round(time.monotonic() - started, 3)
        _write_report(
            report_file, job_id, status, binary, version, receptor, ligand,
            output_file, vina_log, runner_log, return_code, elapsed,
            parse_affinities(stdout), stdout, stderr, settings, started_at,
        )
        raise

    elapsed = round(time.monotonic() - started, 3)
    affinities = parse_affinities(stdout)
    _write_report(
        report_file, job_id, status, binary, version, receptor, ligand,
        output_file, vina_log, runner_log, return_code, elapsed,
        affinities, stdout, stderr, settings, started_at,
    )
    return DockingResult(
        job_id=job_id, status=status, vina_binary=binary, vina_version=version,
        receptor=str(receptor), ligand=str(ligand), output_file=str(output_file),
        vina_log=str(vina_log), runner_log=str(runner_log), report_file=str(report_file),
        return_code=return_code, elapsed_seconds=elapsed, affinities=affinities,
        stdout=stdout, stderr=stderr,
    )


def _write_report(
    report_path: Path, job_id: str, status: str, binary: str, version: str | None,
    receptor: Path, ligand: Path, output_file: Path, vina_log: Path,
    runner_log: Path, return_code: int, elapsed: float,
    affinities: Sequence[AffinityResult], stdout: str, stderr: str,
    settings: DockingSettings, started_at: str,
) -> None:
    report = {
        "schema_version": 1, "job_id": job_id, "status": status,
        "started_at": started_at, "finished_at": datetime.now(timezone.utc).isoformat(),
        "elapsed_seconds": elapsed,
        "software": {"name": "AutoDock Vina", "binary": binary, "version": version},
        "inputs": {
            "receptor": {"path": str(receptor), "sha256": _sha256(receptor)},
            "ligand": {"path": str(ligand), "sha256": _sha256(ligand)},
        },
        "settings": asdict(settings), "return_code": return_code,
        "outputs": {
            "poses_pdbqt": str(output_file) if output_file.exists() else None,
            "poses_pdb": str(output_file.with_suffix(".pdb")) if output_file.with_suffix(".pdb").exists() else None,
            "best_affinity_complex_pdb": str(output_file.with_name("best_affinity_complex.pdb"))
                if output_file.with_name("best_affinity_complex.pdb").exists() else None,
            "vina_log": str(vina_log) if vina_log.exists() else None,
            "runner_log": str(runner_log) if runner_log.exists() else None,
        },
        "affinities": [asdict(item) for item in affinities],
        "stdout": stdout, "stderr": stderr,
    }
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
