"""Asynchronous, bounded local structure-preparation jobs for the Dock API."""

from __future__ import annotations

import os
import shutil
import threading
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable

from .jobs import default_jobs_directory
from .preparation import (
    PreparationResult,
    prepare_ligand_from_file,
    prepare_ligand_from_sdf,
    prepare_ligand_from_smiles,
)
from .guided_preparation import prepare_guided_receptor

MAX_PREPARATION_INPUT_BYTES = 8 * 1024 * 1024
MAX_SMILES_CHARACTERS = 8192
MAX_RECEPTOR_PREPARATION_SECONDS = 900
MAX_LIGAND_PREPARATION_SECONDS = 600
_JOB_ID_LENGTH = 32


class PreparationBusyError(Exception):
    """Another structure-preparation task is already queued or running."""


class PreparationNotFoundError(Exception):
    """The requested preparation task is not in this Dock session."""


class PreparationConflictError(Exception):
    """The requested action is invalid for the preparation task state."""


class PreparationArtifactNotFoundError(Exception):
    """The requested preparation output is unavailable."""


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _validate_file_bytes(data: bytes, label: str, suffix: str) -> None:
    if not isinstance(data, bytes) or not data:
        raise ValueError(f"{label} file is empty.")
    if len(data) > MAX_PREPARATION_INPUT_BYTES:
        raise ValueError(
            f"{label} file exceeds the {MAX_PREPARATION_INPUT_BYTES // (1024 * 1024)} MiB limit."
        )
    if b"\\x00" in data:
        raise ValueError(f"{label} file contains a null byte and is not valid text.")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} file must be UTF-8/ASCII text.") from exc
    if suffix == ".pdb" and not any(
        line.startswith(("ATOM  ", "HETATM")) for line in text.splitlines()
    ):
        raise ValueError("PDB contains no ATOM/HETATM records.")
    if suffix == ".mol2" and text.count("@<TRIPOS>MOLECULE") != 1:
        raise ValueError("MOL2 input must contain exactly one @<TRIPOS>MOLECULE record.")


@dataclass
class _PreparationJob:
    job_id: str
    directory: Path
    structure_type: str
    input_format: str
    runner: Callable[[], PreparationResult]
    status: str = "queued"
    created_at: str = field(default_factory=_now)
    started_at: str | None = None
    finished_at: str | None = None
    elapsed_seconds: float | None = None
    error: str | None = None
    result: dict[str, Any] | None = None
    files: list[str] = field(default_factory=list)
    thread: threading.Thread | None = None


class PreparationJobManager:
    """Run one local receptor or ligand preparation task at a time."""

    def __init__(self, root: str | Path | None = None) -> None:
        base = Path(root).expanduser().resolve() if root is not None else default_jobs_directory()
        self.root = base / "preparations"
        self.root.mkdir(parents=True, exist_ok=True)
        self._lock = threading.RLock()
        self._jobs: dict[str, _PreparationJob] = {}

    def is_busy(self) -> bool:
        with self._lock:
            return any(job.status in {"queued", "running"} for job in self._jobs.values())

    def submit_receptor(
        self,
        data: bytes,
        *,
        input_format: str = "pdb",
        filename: str = "receptor.pdb",
        options: dict[str, Any] | None = None,
        parser: str = "auto",
    ) -> dict[str, Any]:
        normalized_format = input_format.lower().lstrip(".")
        if normalized_format not in {"pdb", "cif", "mmcif"}:
            raise ValueError("Receptor preparation supports PDB and mmCIF files.")
        suffix = ".pdb" if normalized_format == "pdb" else ".cif"
        _validate_file_bytes(data, "Receptor structure", suffix)
        if parser not in {"auto", "rdkit", "prody"}:
            raise ValueError("Receptor parser must be one of: auto, rdkit, prody.")
        if not isinstance(filename, str) or not filename.strip() or len(filename) > 255:
            raise ValueError("Receptor filename must contain 1 to 255 characters.")
        selected_options = dict(options or {})

        def run(directory: Path) -> PreparationResult:
            source = directory / ("input_receptor.pdb" if normalized_format == "pdb" else "input_receptor.cif")
            source.write_bytes(data)
            return prepare_guided_receptor(
                data,
                filename=Path(filename).name,
                input_format=normalized_format,
                output_directory=directory,
                options=selected_options,
                meeko_parser=parser,
            )

        return self._submit("receptor", normalized_format.upper(), run)

    def submit_ligand_file(
        self,
        data: bytes,
        *,
        input_format: str = "sdf",
        filename: str | None = None,
        seed: int = 2026,
        optimize: bool = True,
        charge_model: str = "gasteiger",
    ) -> dict[str, Any]:
        normalized = input_format.lower().lstrip(".")
        suffixes = {"sdf": ".sdf", "mol2": ".mol2", "pdb": ".pdb"}
        if normalized not in suffixes:
            raise ValueError("Ligand file preparation supports SDF, MOL2 and PDB.")
        suffix = suffixes[normalized]
        safe_filename = Path(filename or ("ligand" + suffix)).name
        if Path(safe_filename).suffix.lower() != suffix:
            raise ValueError(f"Ligand filename must end with {suffix}.")
        _validate_file_bytes(data, "Ligand " + normalized.upper(), suffix)
        if charge_model not in {"gasteiger", "nagl", "espaloma", "zero"}:
            raise ValueError("charge_model must be gasteiger, nagl, espaloma, or zero.")
        _validate_seed(seed)
        if not isinstance(optimize, bool):
            raise ValueError("Ligand optimization flag must be true or false.")

        def run(directory: Path) -> PreparationResult:
            source = directory / ("input_ligand" + suffix)
            output = directory / "prepared_ligand.pdbqt"
            source.write_bytes(data)
            return prepare_ligand_from_file(
                source, output, input_format=normalized,
                seed=seed, optimize=optimize, charge_model=charge_model,
                timeout_seconds=MAX_LIGAND_PREPARATION_SECONDS,
            )

        return self._submit("ligand", normalized.upper(), run)

    def submit_ligand_sdf(
        self,
        data: bytes,
        *,
        seed: int = 2026,
        optimize: bool = True,
        charge_model: str = "gasteiger",
    ) -> dict[str, Any]:
        """Backward-compatible SDF submission helper."""
        return self.submit_ligand_file(
            data, input_format="sdf", filename="ligand.sdf",
            seed=seed, optimize=optimize, charge_model=charge_model,
        )

    def submit_ligand_smiles(    def submit_ligand_smiles(
        self,
        smiles: str,
        *,
        name: str = "ligand",
        seed: int = 2026,
        optimize: bool = True,
        charge_model: str = "gasteiger",
    ) -> dict[str, Any]:
        if charge_model not in {"gasteiger", "nagl", "espaloma", "zero"}:
            raise ValueError("charge_model must be gasteiger, nagl, espaloma, or zero.")
        if not isinstance(smiles, str) or not smiles.strip():
            raise ValueError("SMILES string cannot be empty.")
        if len(smiles) > MAX_SMILES_CHARACTERS:
            raise ValueError(f"SMILES string exceeds {MAX_SMILES_CHARACTERS} characters.")
        if not isinstance(name, str) or not name.strip() or len(name) > 100:
            raise ValueError("Ligand name must contain 1 to 100 characters.")
        _validate_seed(seed)
        if not isinstance(optimize, bool):
            raise ValueError("Ligand optimization flag must be true or false.")

        def run(directory: Path) -> PreparationResult:
            return prepare_ligand_from_smiles(
                smiles,
                directory / "prepared_ligand.pdbqt",
                name=name.strip(),
                seed=seed,
                optimize=optimize,
                charge_model=charge_model,
                timeout_seconds=MAX_LIGAND_PREPARATION_SECONDS,
            )

        return self._submit("ligand", "SMILES", run)

    def _submit(
        self,
        structure_type: str,
        input_format: str,
        operation: Callable[[Path], PreparationResult],
    ) -> dict[str, Any]:
        with self._lock:
            if self.is_busy():
                raise PreparationBusyError(
                    "Another structure-preparation task is already queued or running."
                )
            job_id = uuid.uuid4().hex
            directory = self.root / job_id
            directory.mkdir(mode=0o700, parents=False, exist_ok=False)
            job = _PreparationJob(
                job_id=job_id,
                directory=directory,
                structure_type=structure_type,
                input_format=input_format,
                runner=lambda: operation(directory),
            )
            self._jobs[job_id] = job
            worker = threading.Thread(
                target=self._run_job,
                args=(job,),
                name=f"BioToolsKitPreparation-{job_id[:8]}",
                daemon=True,
            )
            job.thread = worker
            worker.start()
            return self._snapshot(job)

    def _run_job(self, job: _PreparationJob) -> None:
        started = datetime.now(timezone.utc)
        with self._lock:
            job.status = "running"
            job.started_at = _now()
        try:
            result = job.runner()
            output = Path(result.output_file)
            report = Path(result.report_file)
            log = Path(result.log_file)
            artifacts = [output, report, log]
            if result.metadata_file:
                artifacts.append(Path(result.metadata_file))
            normalized = output.with_name(output.stem + ".normalized.sdf")
            if normalized.is_file():
                artifacts.append(normalized)
            # Preserve the reviewed receptor's PDB and all stage/audit reports.
            if job.structure_type == "receptor":
                artifacts.extend([
                    job.directory / "cleaned_receptor.pdb",
                    job.directory / "receptor_cleaning_report.json",
                    job.directory / "receptor_repair.json",
                ])
            allowed_names = (
                {
                    "prepared_receptor.pdbqt", "prepared_receptor.prepare.json",
                    "prepared_receptor.prepare.log", "prepared_receptor.meeko.json",
                    "cleaned_receptor.pdb", "receptor_cleaning_report.json",
                    "receptor_repair.json",
                }
                if job.structure_type == "receptor"
                else {
                    "prepared_ligand.pdbqt", "prepared_ligand.prepare.json",
                    "prepared_ligand.prepare.log", "prepared_ligand.normalized.sdf",
                }
            )
            available = [
                item.name for item in artifacts
                if item.name in allowed_names and item.is_file()
                and item.parent.resolve() == job.directory.resolve()
            ]
            if output.name not in available or report.name not in available or log.name not in available:
                raise RuntimeError("Preparation completed but one or more required output files are missing.")
            with self._lock:
                job.status = "completed"
                job.result = {
                    "structure_type": result.structure_type,
                    "input_format": job.input_format,
                    "output_file": output.name,
                    "report_file": report.name,
                    "log_file": log.name,
                    "metadata_file": Path(result.metadata_file).name if result.metadata_file else None,
                    "meeko_version": result.meeko_version,
                    "preparation_mode": result.preparation_mode,
                }
                job.files = sorted(set(available))
        except Exception as exc:
            with self._lock:
                job.status = "failed"
                job.error = str(exc)[:2000]
                job.files = sorted(
                    item.name for item in job.directory.iterdir()
                    if item.is_file() and item.name.endswith((".log", ".json"))
                )
        finally:
            with self._lock:
                job.finished_at = _now()
                job.elapsed_seconds = round(
                    (datetime.now(timezone.utc) - started).total_seconds(), 3
                )

    def get(self, job_id: str) -> dict[str, Any]:
        with self._lock:
            return self._snapshot(self._get_job(job_id))

    def artifact(self, job_id: str, filename: str) -> tuple[Path, str]:
        with self._lock:
            job = self._get_job(job_id)
            if job.status not in {"completed", "failed"}:
                raise PreparationConflictError(
                    "Preparation files are available after the task reaches a terminal state."
                )
            if filename not in job.files:
                raise PreparationArtifactNotFoundError("That preparation file is not available.")
            path = job.directory / filename
            if not path.is_file() or path.parent.resolve() != job.directory.resolve():
                raise PreparationArtifactNotFoundError("That preparation file is not available.")
            return path, filename

    def cleanup(self, job_id: str) -> dict[str, Any]:
        with self._lock:
            job = self._get_job(job_id)
            if job.status in {"queued", "running"}:
                raise PreparationConflictError("An active preparation task cannot be deleted.")
            shutil.rmtree(job.directory)
            del self._jobs[job_id]
            return {"preparation_id": job_id, "deleted": True}

    def _get_job(self, job_id: str) -> _PreparationJob:
        if (
            not isinstance(job_id, str)
            or len(job_id) != _JOB_ID_LENGTH
            or any(char not in "0123456789abcdef" for char in job_id)
        ):
            raise PreparationNotFoundError("Preparation task was not found.")
        job = self._jobs.get(job_id)
        if job is None:
            raise PreparationNotFoundError("Preparation task was not found in this Dock session.")
        return job

    def _snapshot(self, job: _PreparationJob) -> dict[str, Any]:
        return {
            "preparation_id": job.job_id,
            "structure_type": job.structure_type,
            "input_format": job.input_format,
            "status": job.status,
            "created_at": job.created_at,
            "started_at": job.started_at,
            "finished_at": job.finished_at,
            "elapsed_seconds": job.elapsed_seconds,
            "error": job.error,
            "result": dict(job.result) if job.result else None,
            "files": list(job.files),
        }


def _validate_seed(seed: int) -> None:
    if isinstance(seed, bool) or not isinstance(seed, int) or not 1 <= seed <= 2_147_483_647:
        raise ValueError("Conformer seed must be an integer from 1 to 2147483647.")
