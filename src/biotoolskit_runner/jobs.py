"""Bounded, isolated local docking jobs for the localhost API.

The API accepts PDBQT bytes rather than filesystem paths or commands. Each job
gets a generated directory beneath the BioToolsKit data directory and executes
at most one Vina process at a time.
"""
from __future__ import annotations

import os
import re
import shutil
import threading
import uuid
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .errors import DockingCancelledError
from .vina import DockingSettings, _validate_settings, run_vina

MAX_RECEPTOR_BYTES = 8 * 1024 * 1024
MAX_LIGAND_BYTES = 8 * 1024 * 1024
MAX_TOTAL_INPUT_BYTES = 12 * 1024 * 1024
MAX_JOB_TIMEOUT_SECONDS = 3600
_ALLOWED_ARTIFACTS = {
    "docked_poses.pdb",
    "docked_poses.pdbqt",
    "best_affinity_complex.pdb",
    "vina.log",
    "runner.log",
}
_JOB_ID_RE = re.compile(r"^[0-9a-f]{32}$")


class JobManagerError(Exception):
    """Base exception for safe job-manager errors."""


class JobBusyError(JobManagerError):
    """A docking job is already queued or running."""


class JobNotFoundError(JobManagerError):
    """The requested job does not exist in this runner process."""


class JobConflictError(JobManagerError):
    """The requested operation is invalid for the job's current state."""


class JobArtifactNotFoundError(JobManagerError):
    """The requested artifact is not available."""


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


@dataclass
class _Job:
    job_id: str
    directory: Path
    receptor_file: Path
    ligand_file: Path
    settings: DockingSettings
    timeout_seconds: int
    cancel_event: threading.Event = field(default_factory=threading.Event)
    status: str = "queued"
    created_at: str = field(default_factory=lambda: _now())
    started_at: str | None = None
    finished_at: str | None = None
    elapsed_seconds: float | None = None
    error: str | None = None
    vina_version: str | None = None
    affinities: list[dict[str, Any]] = field(default_factory=list)
    thread: threading.Thread | None = None


def default_jobs_directory() -> Path:
    """Return a dedicated per-user data directory; never accept it from HTTP."""
    if os.name == "nt":
        base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / "AppData" / "Local"))
    else:
        base = Path(os.environ.get("XDG_DATA_HOME") or (Path.home() / ".local" / "share"))
    return (base / "BioToolsKit" / "jobs").expanduser().resolve()


def _validate_pdbqt_bytes(data: bytes, label: str, max_bytes: int) -> None:
    if not isinstance(data, bytes) or not data:
        raise ValueError(f"{label} file is empty.")
    if len(data) > max_bytes:
        raise ValueError(f"{label} file exceeds the {max_bytes // (1024 * 1024)} MiB limit.")
    if b"\x00" in data:
        raise ValueError(f"{label} file contains a null byte and is not valid text PDBQT.")
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label} file must be UTF-8/ASCII PDBQT text.") from exc
    if not any(line.startswith(("ATOM  ", "HETATM")) for line in text.splitlines()):
        raise ValueError(f"{label} file does not contain ATOM/HETATM records.")


class DockingJobManager:
    """Manage one active docking job and local artifacts for this runner process."""

    def __init__(self, root: str | Path | None = None) -> None:
        self.root = Path(root).expanduser().resolve() if root is not None else default_jobs_directory()
        self.root.mkdir(parents=True, exist_ok=True)
        self._lock = threading.RLock()
        self._jobs: dict[str, _Job] = {}

    def is_busy(self) -> bool:
        """Return whether a docking task is queued or running."""
        with self._lock:
            return any(job.status in {"queued", "running"} for job in self._jobs.values())

    def submit(
        self,
        receptor_bytes: bytes,
        ligand_bytes: bytes,
        settings: DockingSettings,
        *,
        timeout_seconds: int = MAX_JOB_TIMEOUT_SECONDS,
    ) -> dict[str, Any]:
        _validate_settings(settings)
        _validate_pdbqt_bytes(receptor_bytes, "Receptor", MAX_RECEPTOR_BYTES)
        _validate_pdbqt_bytes(ligand_bytes, "Ligand", MAX_LIGAND_BYTES)
        if len(receptor_bytes) + len(ligand_bytes) > MAX_TOTAL_INPUT_BYTES:
            raise ValueError("Combined receptor and ligand files exceed the 12 MiB total limit.")
        if not isinstance(timeout_seconds, int) or isinstance(timeout_seconds, bool):
            raise ValueError("Job timeout must be an integer.")
        if not 1 <= timeout_seconds <= MAX_JOB_TIMEOUT_SECONDS:
            raise ValueError(f"Job timeout must be from 1 to {MAX_JOB_TIMEOUT_SECONDS} seconds.")

        with self._lock:
            if any(job.status in {"queued", "running"} for job in self._jobs.values()):
                raise JobBusyError("Another docking job is already queued or running.")
            job_id = uuid.uuid4().hex
            directory = self.root / job_id
            directory.mkdir(mode=0o700, parents=False, exist_ok=False)
            receptor_file = directory / "receptor.pdbqt"
            ligand_file = directory / "ligand.pdbqt"
            try:
                receptor_file.write_bytes(receptor_bytes)
                ligand_file.write_bytes(ligand_bytes)
            except OSError:
                shutil.rmtree(directory, ignore_errors=True)
                raise

            job = _Job(
                job_id=job_id,
                directory=directory,
                receptor_file=receptor_file,
                ligand_file=ligand_file,
                settings=settings,
                timeout_seconds=timeout_seconds,
            )
            self._jobs[job_id] = job
            worker = threading.Thread(
                target=self._run_job,
                args=(job,),
                name=f"BioToolsKitJob-{job_id[:8]}",
                daemon=True,
            )
            job.thread = worker
            worker.start()
            return self._snapshot(job)

    def _run_job(self, job: _Job) -> None:
        with self._lock:
            if job.cancel_event.is_set():
                job.status = "cancelled"
                job.finished_at = _now()
                return
            job.status = "running"
            job.started_at = _now()

        started = datetime.now(timezone.utc)
        try:
            result = run_vina(
                job.receptor_file,
                job.ligand_file,
                job.settings,
                workdir=job.directory / "run",
                timeout_seconds=job.timeout_seconds,
                cancel_event=job.cancel_event,
                job_id=job.job_id,
            )
        except DockingCancelledError:
            with self._lock:
                job.status = "cancelled"
                job.finished_at = _now()
                job.elapsed_seconds = round((datetime.now(timezone.utc) - started).total_seconds(), 3)
        except Exception as exc:
            with self._lock:
                job.status = "failed"
                job.error = str(exc)[:2000]
                job.finished_at = _now()
                job.elapsed_seconds = round((datetime.now(timezone.utc) - started).total_seconds(), 3)
        else:
            with self._lock:
                job.status = "completed"
                job.vina_version = result.vina_version
                job.affinities = [asdict(item) for item in result.affinities]
                job.elapsed_seconds = result.elapsed_seconds
                job.finished_at = _now()

    def cancel(self, job_id: str) -> dict[str, Any]:
        with self._lock:
            job = self._get_job(job_id)
            if job.status not in {"queued", "running"}:
                raise JobConflictError(f"Cannot cancel a job in state '{job.status}'.")
            job.cancel_event.set()
            return self._snapshot(job)

    def get(self, job_id: str) -> dict[str, Any]:
        with self._lock:
            return self._snapshot(self._get_job(job_id))

    def cleanup(self, job_id: str) -> dict[str, Any]:
        with self._lock:
            job = self._get_job(job_id)
            if job.status in {"queued", "running"}:
                raise JobConflictError("An active job cannot be deleted.")
            shutil.rmtree(job.directory)
            del self._jobs[job_id]
            return {"job_id": job_id, "deleted": True}

    def artifact(self, job_id: str, filename: str) -> tuple[Path, str]:
        if filename not in _ALLOWED_ARTIFACTS:
            raise JobArtifactNotFoundError("That artifact is not available.")
        with self._lock:
            job = self._get_job(job_id)
            if job.status not in {"completed", "failed", "cancelled"}:
                raise JobConflictError("Job artifacts are available after the job reaches a terminal state.")
            run_directory = job.directory / "run"
            path = run_directory / filename
            if not path.is_file():
                raise JobArtifactNotFoundError("That artifact was not produced by this job.")
            return path, filename

    def _get_job(self, job_id: str) -> _Job:
        if not _JOB_ID_RE.fullmatch(job_id):
            raise JobNotFoundError("Job was not found.")
        job = self._jobs.get(job_id)
        if job is None:
            raise JobNotFoundError("Job was not found in this runner session.")
        return job

    def _snapshot(self, job: _Job) -> dict[str, Any]:
        run_directory = job.directory / "run"
        files = [
            name for name in sorted(_ALLOWED_ARTIFACTS)
            if (run_directory / name).is_file()
        ]
        return {
            "job_id": job.job_id,
            "status": job.status,
            "created_at": job.created_at,
            "started_at": job.started_at,
            "finished_at": job.finished_at,
            "elapsed_seconds": job.elapsed_seconds,
            "error": job.error,
            "vina_version": job.vina_version,
            "affinities": list(job.affinities),
            "files": files,
        }
