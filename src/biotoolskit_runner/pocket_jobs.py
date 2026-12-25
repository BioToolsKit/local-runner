"""Bounded local P2Rank pocket-prediction jobs and Vina box calculations."""

from __future__ import annotations

import csv
import math
import re
import shutil
import threading
import uuid
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from .jobs import default_jobs_directory
from .p2rank import (
    P2RankExecutionError,
    P2RankNotInstalledError,
    check_p2rank,
    run_p2rank_prediction,
)

MAX_POCKET_INPUT_BYTES = 12 * 1024 * 1024
MAX_LIGAND_REFERENCE_BYTES = 8 * 1024 * 1024
MAX_POCKET_JOB_SECONDS = 1800
MAX_POCKET_ARTIFACT_BYTES = 100 * 1024 * 1024
_ALLOWED_POCKET_FILES = {"pockets.csv", "points.csv", "residues.csv", "run.log"}
_JOB_ID_RE = re.compile(r"^[0-9a-f]{32}$")
_CHAIN_RE = re.compile(r"^[A-Za-z0-9_,* -]{1,100}$")


class PocketBusyError(Exception):
    """Another local compute task is already queued or running."""


class PocketNotFoundError(Exception):
    """The requested pocket-prediction task is not in this Dock session."""


class PocketConflictError(Exception):
    """The requested operation is invalid for the pocket task state."""


class PocketArtifactNotFoundError(Exception):
    """The requested pocket-prediction output is unavailable."""


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _validate_structure(data: bytes, input_format: str) -> None:
    if not isinstance(data, bytes) or not data:
        raise ValueError("Protein structure file is empty.")
    if len(data) > MAX_POCKET_INPUT_BYTES:
        raise ValueError("Protein structure exceeds the 12 MiB limit.")
    if input_format == "pdb":
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("PDB input must be UTF-8/ASCII text.") from exc
        if not any(line.startswith(("ATOM  ", "HETATM")) for line in text.splitlines()):
            raise ValueError("PDB file contains no ATOM/HETATM records.")
    elif input_format == "cif":
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise ValueError("mmCIF input must be UTF-8 text.") from exc
        if "data_" not in text[:500] or "_atom_site." not in text:
            raise ValueError("mmCIF file does not contain a valid atom_site loop.")
    else:
        raise ValueError("Pocket prediction accepts PDB or mmCIF files in this release.")


def _ligand_longest_dimension(data: bytes) -> float:
    if not isinstance(data, bytes) or not data or len(data) > MAX_LIGAND_REFERENCE_BYTES:
        raise ValueError("Prepared ligand PDBQT must be a non-empty file no larger than 8 MiB.")
    coords: list[tuple[float, float, float]] = []
    for raw in data.decode("utf-8", errors="replace").splitlines():
        if not raw.startswith(("ATOM  ", "HETATM")):
            continue
        try:
            coords.append((float(raw[30:38]), float(raw[38:46]), float(raw[46:54])))
        except (TypeError, ValueError):
            continue
    if not coords:
        raise ValueError("Prepared ligand PDBQT has no readable atom coordinates.")
    spans = [
        max(point[index] for point in coords) - min(point[index] for point in coords)
        for index in range(3)
    ]
    longest = max(spans)
    if not math.isfinite(longest) or longest <= 0:
        raise ValueError("Could not calculate a valid ligand size from the PDBQT coordinates.")
    return longest


def _number(row: dict[str, str], key: str, *, optional: bool = False) -> float | None:
    value = row.get(key)
    if optional and (value is None or not value.strip()):
        return None
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"P2Rank prediction row has an invalid {key} value.") from exc
    if not math.isfinite(number):
        if optional:
            return None
        raise ValueError(f"P2Rank prediction row has a non-finite {key} value.")
    return number


def _normalized_dict_reader(handle: Any) -> csv.DictReader:
    """Read CSVs whose fixed-width columns may contain padded names and values."""
    reader = csv.DictReader(handle)
    if reader.fieldnames is not None:
        fieldnames = [name.strip() if name is not None else "" for name in reader.fieldnames]
        if len(fieldnames) != len(set(fieldnames)):
            raise ValueError("P2Rank CSV contains duplicate column names after whitespace normalization.")
        reader.fieldnames = fieldnames
    return reader


def _trim_csv_row(row: dict[str | None, str | None]) -> dict[str, str | None]:
    """Remove fixed-width padding from CSV cell values."""
    return {
        key.strip(): value.strip() if isinstance(value, str) else value
        for key, value in row.items()
        if key is not None
    }


def _filter_ranked_csv(path: Path, rank_column: str, allowed_ranks: set[int]) -> None:
    """Keep only the selected pocket ranks in a generated P2Rank CSV artifact."""
    temporary = path.with_name(path.name + ".tmp")
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as source:
            reader = _normalized_dict_reader(source)
            if not reader.fieldnames or rank_column not in reader.fieldnames:
                raise ValueError(f"P2Rank CSV is missing the {rank_column!r} rank column.")
            with temporary.open("w", encoding="utf-8", newline="") as target:
                writer = csv.DictWriter(target, fieldnames=reader.fieldnames)
                writer.writeheader()
                for raw_row in reader:
                    row = _trim_csv_row(raw_row)
                    try:
                        rank = int(row[rank_column] or "")
                    except (TypeError, ValueError):
                        continue
                    if rank in allowed_ranks:
                        writer.writerow(row)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _parse_pockets(
    predictions_file: Path,
    points_file: Path,
    *,
    requested_margin: float,
    ligand_dimension: float | None,
) -> list[dict[str, Any]]:
    point_bounds: dict[int, dict[str, list[float]]] = {}
    with points_file.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = _normalized_dict_reader(handle)
        required = {"x", "y", "z", "pocket"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError("P2Rank SAS-points CSV is missing x/y/z/pocket columns.")
        for raw_row in reader:
            row = _trim_csv_row(raw_row)
            try:
                rank = int(row["pocket"])
                x, y, z = float(row["x"]), float(row["y"]), float(row["z"])
            except (TypeError, ValueError, KeyError):
                continue
            if rank <= 0 or not all(math.isfinite(v) for v in (x, y, z)):
                continue
            bucket = point_bounds.setdefault(rank, {"x": [], "y": [], "z": []})
            bucket["x"].append(x)
            bucket["y"].append(y)
            bucket["z"].append(z)

    pockets: list[dict[str, Any]] = []
    with predictions_file.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = _normalized_dict_reader(handle)
        required = {
            "rank", "name", "score", "probability", "center_x", "center_y", "center_z",
            "sas_points", "surf_atoms", "residue_ids",
        }
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError("P2Rank predictions CSV is missing required pocket columns.")
        for raw_row in reader:
            row = _trim_csv_row(raw_row)
            try:
                rank = int(row["rank"])
            except (TypeError, ValueError):
                continue
            if rank <= 0:
                continue
            centroid = {
                "x": _number(row, "center_x"),
                "y": _number(row, "center_y"),
                "z": _number(row, "center_z"),
            }
            score = _number(row, "score", optional=True)
            probability = _number(row, "probability", optional=True)
            points = point_bounds.get(rank)
            box: dict[str, Any] | None = None
            if points and points["x"]:
                mins = {axis: min(points[axis]) for axis in "xyz"}
                maxs = {axis: max(points[axis]) for axis in "xyz"}
                # A known ligand supplies a minimum margin of half its longest
                # dimension; without one, use a clear user-configurable default.
                margin = max(4.0, ligand_dimension / 2.0) if ligand_dimension else requested_margin
                center = {axis: round((mins[axis] + maxs[axis]) / 2.0, 3) for axis in "xyz"}
                sizes = {
                    axis: round((maxs[axis] - mins[axis]) + (2.0 * margin), 3)
                    for axis in "xyz"
                }
                fits = all(value <= 50.0 for value in sizes.values())
                box = {
                    "center_x": center["x"],
                    "center_y": center["y"],
                    "center_z": center["z"],
                    "size_x": sizes["x"],
                    "size_y": sizes["y"],
                    "size_z": sizes["z"],
                    "margin_angstrom": round(margin, 3),
                    "margin_source": "half_ligand_longest_dimension" if ligand_dimension else "user_default",
                    "ligand_longest_dimension": round(ligand_dimension, 3) if ligand_dimension else None,
                    "valid_for_vina": fits,
                    "reason": None if fits else (
                        "One or more box dimensions exceed the current 50 Å Dock limit. "
                        "Use a smaller region or the planned overlapping-region workflow."
                    ),
                }
            pockets.append({
                "rank": rank,
                "name": str(row.get("name") or f"pocket{rank}"),
                "score": round(score, 4) if score is not None else None,
                "probability": round(probability, 4) if probability is not None else None,
                "sas_points": int(float(row["sas_points"])) if row.get("sas_points") else None,
                "surface_atoms": int(float(row["surf_atoms"])) if row.get("surf_atoms") else None,
                "centroid": centroid,
                "residues": str(row.get("residue_ids") or "").split(),
                "box": box,
            })
    return pockets


@dataclass
class _PocketJob:
    job_id: str
    directory: Path
    structure_format: str
    runner: Any
    status: str = "queued"
    created_at: str = field(default_factory=_now)
    started_at: str | None = None
    finished_at: str | None = None
    elapsed_seconds: float | None = None
    error: str | None = None
    profile: str = "default"
    max_pockets: int = 12
    requested_margin: float = 6.0
    ligand_dimension: float | None = None
    pockets: list[dict[str, Any]] = field(default_factory=list)
    files: list[str] = field(default_factory=list)
    thread: threading.Thread | None = None


class PocketJobManager:
    """Run one local P2Rank task at a time and retain ranked pocket summaries."""

    def __init__(self, root: str | Path | None = None) -> None:
        base = Path(root).expanduser().resolve() if root is not None else default_jobs_directory()
        self.root = base / "pockets"
        self.root.mkdir(parents=True, exist_ok=True)
        self._lock = threading.RLock()
        self._jobs: dict[str, _PocketJob] = {}

    def is_busy(self) -> bool:
        with self._lock:
            return any(job.status in {"queued", "running"} for job in self._jobs.values())

    def submit(
        self,
        data: bytes,
        *,
        input_format: str,
        profile: str = "default",
        chains: str | None = None,
        max_pockets: int = 12,
        margin: float = 6.0,
        ligand_pdbqt: bytes | None = None,
    ) -> dict[str, Any]:
        _validate_structure(data, input_format)
        if profile not in {"default", "alphafold"}:
            raise ValueError("P2Rank profile must be default or alphafold.")
        if isinstance(max_pockets, bool) or not isinstance(max_pockets, int) or not 1 <= max_pockets <= 25:
            raise ValueError("max_pockets must be an integer from 1 to 25.")
        if isinstance(margin, bool) or not isinstance(margin, (int, float)) or not 2.0 <= float(margin) <= 15.0:
            raise ValueError("margin must be between 2 and 15 Angstroms.")
        if chains is not None:
            if not isinstance(chains, str) or not _CHAIN_RE.fullmatch(chains.strip()):
                raise ValueError("chains must be a comma-separated list of chain IDs or '*'.")
            chains = chains.strip()
        ligand_dimension = _ligand_longest_dimension(ligand_pdbqt) if ligand_pdbqt is not None else None
        check_p2rank()

        def run(directory: Path) -> tuple[Path, Path, str]:
            source = directory / f"input_protein.{input_format}"
            source.write_bytes(data)
            output = directory / "p2rank-output"
            return run_p2rank_prediction(
                source, output, profile=profile, chains=chains,
                max_pockets=max_pockets, timeout_seconds=MAX_POCKET_JOB_SECONDS,
            )

        with self._lock:
            if self.is_busy():
                raise PocketBusyError("Another pocket-prediction task is already queued or running.")
            job_id = uuid.uuid4().hex
            directory = self.root / job_id
            directory.mkdir(mode=0o700, parents=False, exist_ok=False)
            job = _PocketJob(
                job_id=job_id,
                directory=directory,
                structure_format=input_format,
                runner=lambda: run(directory),
                profile=profile,
                max_pockets=max_pockets,
                requested_margin=float(margin),
                ligand_dimension=ligand_dimension,
            )
            self._jobs[job_id] = job
            worker = threading.Thread(
                target=self._run_job,
                args=(job,),
                name=f"BioToolsKitPockets-{job_id[:8]}",
                daemon=True,
            )
            job.thread = worker
            worker.start()
            return self._snapshot(job)

    def _run_job(self, job: _PocketJob) -> None:
        started = datetime.now(timezone.utc)
        with self._lock:
            job.status = "running"
            job.started_at = _now()
        try:
            predictions, points, log_text = job.runner()
            job_dir = job.directory
            predictions_target = job_dir / "pockets.csv"
            points_target = job_dir / "points.csv"
            log_target = job_dir / "run.log"
            shutil.copy2(predictions, predictions_target)
            shutil.copy2(points, points_target)
            log_target.write_text(Path(log_text).read_text(encoding="utf-8", errors="replace"), encoding="utf-8")
            artifacts = [
                ("residues.csv", next(iter((job_dir / "p2rank-output").rglob("*_residues.csv")), None)),
            ]
            for filename, source in artifacts:
                if source is not None and source.is_file() and source.stat().st_size <= MAX_POCKET_ARTIFACT_BYTES:
                    shutil.copy2(source, job_dir / filename)
            for artifact in (predictions_target, points_target, log_target):
                if artifact.stat().st_size > MAX_POCKET_ARTIFACT_BYTES:
                    raise RuntimeError(f"P2Rank output {artifact.name} exceeds the 100 MiB artifact limit.")
            job.pockets = _parse_pockets(
                predictions_target,
                points_target,
                requested_margin=job.requested_margin,
                ligand_dimension=job.ligand_dimension,
            )[:job.max_pockets]
            selected_ranks = {int(pocket["rank"]) for pocket in job.pockets}
            _filter_ranked_csv(predictions_target, "rank", selected_ranks)
            _filter_ranked_csv(points_target, "pocket", selected_ranks)
            job.files = sorted(
                path.name for path in job_dir.iterdir()
                if path.is_file() and path.name in _ALLOWED_POCKET_FILES
            )
            with self._lock:
                job.status = "completed"
        except (P2RankExecutionError, P2RankNotInstalledError) as exc:
            diagnostic = job.directory / "p2rank-output" / "run.log"
            if diagnostic.is_file() and diagnostic.stat().st_size <= MAX_POCKET_ARTIFACT_BYTES:
                shutil.copy2(diagnostic, job.directory / "run.log")
                job.files = ["run.log"]
            with self._lock:
                job.status = "failed"
                job.error = str(exc)[:2000]
        except Exception as exc:
            with self._lock:
                job.status = "failed"
                job.error = str(exc)[:2000]
                job.files = sorted(
                    path.name for path in job.directory.iterdir()
                    if path.is_file() and path.name in _ALLOWED_POCKET_FILES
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
                raise PocketConflictError("Pocket-prediction files are available after the task finishes.")
            if filename not in _ALLOWED_POCKET_FILES or filename not in job.files:
                raise PocketArtifactNotFoundError("That pocket-prediction artifact is not available.")
            path = job.directory / filename
            if not path.is_file() or path.parent.resolve() != job.directory.resolve():
                raise PocketArtifactNotFoundError("That pocket-prediction artifact is not available.")
            return path, filename

    def cleanup(self, job_id: str) -> dict[str, Any]:
        with self._lock:
            job = self._get_job(job_id)
            if job.status in {"queued", "running"}:
                raise PocketConflictError("An active pocket-prediction task cannot be deleted.")
            shutil.rmtree(job.directory)
            del self._jobs[job_id]
            return {"pocket_prediction_id": job_id, "deleted": True}

    def _get_job(self, job_id: str) -> _PocketJob:
        if not isinstance(job_id, str) or not _JOB_ID_RE.fullmatch(job_id):
            raise PocketNotFoundError("Pocket-prediction task was not found.")
        job = self._jobs.get(job_id)
        if job is None:
            raise PocketNotFoundError("Pocket-prediction task was not found in this Dock session.")
        return job

    def _snapshot(self, job: _PocketJob) -> dict[str, Any]:
        return {
            "pocket_prediction_id": job.job_id,
            "input_format": job.structure_format,
            "profile": job.profile,
            "status": job.status,
            "created_at": job.created_at,
            "started_at": job.started_at,
            "finished_at": job.finished_at,
            "elapsed_seconds": job.elapsed_seconds,
            "error": job.error,
            "pockets": list(job.pockets),
            "files": list(job.files),
            "margin_angstrom": (
                max(4.0, job.ligand_dimension / 2.0) if job.ligand_dimension else job.requested_margin
            ),
            "margin_source": "half_ligand_longest_dimension" if job.ligand_dimension else "user_default",
        }
