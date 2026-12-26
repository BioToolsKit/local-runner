"""Secure localhost API for pairing and isolated local molecular-docking jobs."""
from __future__ import annotations

import base64
import binascii
import hmac
import json
import math
import os
import re
import secrets
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

from . import __version__
from .errors import InputValidationError
from .jobs import (
    MAX_JOB_TIMEOUT_SECONDS,
    DockingJobManager,
    JobArtifactNotFoundError,
    JobBusyError,
    JobConflictError,
    JobNotFoundError,
)
from .preparation_jobs import (
    MAX_PREPARATION_INPUT_BYTES,
    PreparationArtifactNotFoundError,
    PreparationBusyError,
    PreparationConflictError,
    PreparationJobManager,
    PreparationNotFoundError,
)
from .p2rank import P2RankNotInstalledError, check_p2rank
from .structure_inspection import inspect_structure_request, MAX_INSPECTION_BYTES
from .guided_preparation import structure_tools_status
from .pocket_jobs import (
    MAX_POCKET_INPUT_BYTES,
    MAX_LIGAND_REFERENCE_BYTES,
    PocketArtifactNotFoundError,
    PocketBusyError,
    PocketConflictError,
    PocketJobManager,
    PocketNotFoundError,
)
from .vina import (
    MAX_DOCKING_BOX_SIZE_ANGSTROM,
    MIN_DOCKING_BOX_SIZE_ANGSTROM,
    DockingSettings,
    _validate_docking_box_against_receptor,
    _validate_settings,
)

DEFAULT_ALLOWED_ORIGIN = "https://biotoolskit.github.io"
MAX_JSON_BYTES = 16 * 1024
MAX_JOB_JSON_BYTES = 24 * 1024 * 1024
MAX_PREPARATION_JSON_BYTES = 12 * 1024 * 1024
MAX_POCKET_JSON_BYTES = 30 * 1024 * 1024
MAX_STRUCTURE_INSPECTION_JSON_BYTES = 18 * 1024 * 1024
PAIRING_TTL_SECONDS = 600
MAX_PAIRING_ATTEMPTS = 5


def validate_allowed_origin(origin: str) -> str:
    """Validate and return one exact browser origin (never a wildcard)."""
    if not isinstance(origin, str) or not origin or origin.strip() != origin:
        raise ValueError("Allowed origin must be one exact origin URL.")
    if "*" in origin or any(char in origin for char in "\r\n\t "):
        raise ValueError("Wildcards and whitespace are not allowed in the origin.")
    try:
        parsed = urlsplit(origin)
        hostname = parsed.hostname
        # Accessing .port also validates malformed/out-of-range ports.
        _ = parsed.port
    except ValueError as exc:
        raise ValueError(f"Invalid allowed origin: {exc}") from exc

    if not hostname or parsed.username or parsed.password:
        raise ValueError("Allowed origin must contain a hostname and no credentials.")
    if parsed.path or parsed.query or parsed.fragment:
        raise ValueError("Allowed origin must not contain a path, query, or fragment.")
    if parsed.scheme == "https":
        return origin
    if parsed.scheme == "http" and hostname.lower() in {"localhost", "127.0.0.1", "::1"}:
        return origin
    raise ValueError(
        "Use an HTTPS website origin. HTTP is permitted only for localhost development."
    )


def _number(value: object, name: str) -> float:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a number.")
    try:
        number = float(value)
    except (OverflowError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite number.") from exc
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite.")
    return number


def _integer(value: object, name: str, minimum: int, maximum: int) -> int:
    if isinstance(value, bool) or not isinstance(value, int):
        raise ValueError(f"{name} must be an integer.")
    if not minimum <= value <= maximum:
        raise ValueError(f"{name} must be between {minimum} and {maximum}.")
    return value


def _decode_file_field(value: object, name: str, max_bytes: int) -> bytes:
    if not isinstance(value, str) or not value:
        raise ValueError(f"{name} must be a non-empty base64 string.")
    if len(value) > ((max_bytes + 2) // 3) * 4:
        raise ValueError(f"{name} exceeds the permitted encoded size.")
    try:
        encoded = value.encode("ascii")
        data = base64.b64decode(encoded, validate=True)
    except (UnicodeEncodeError, binascii.Error, ValueError) as exc:
        raise ValueError(f"{name} must contain valid base64 data.") from exc
    if not data or len(data) > max_bytes:
        raise ValueError(f"{name} must decode to between 1 byte and {max_bytes} bytes.")
    return data


def _parse_job_request(
    payload: dict[str, object],
) -> tuple[bytes, bytes, DockingSettings]:
    required_top = {"receptor_base64", "ligand_base64", "settings"}
    if set(payload) != required_top:
        raise ValueError("Request must contain only receptor_base64, ligand_base64, and settings.")

    receptor_bytes = _decode_file_field(
        payload["receptor_base64"], "receptor_base64", 8 * 1024 * 1024
    )
    ligand_bytes = _decode_file_field(
        payload["ligand_base64"], "ligand_base64", 8 * 1024 * 1024
    )
    if len(receptor_bytes) + len(ligand_bytes) > 12 * 1024 * 1024:
        raise ValueError("Combined receptor and ligand files exceed the 12 MiB total limit.")

    raw = payload["settings"]
    if not isinstance(raw, dict):
        raise ValueError("settings must be a JSON object.")
    required = {"center_x", "center_y", "center_z", "size_x", "size_y", "size_z"}
    optional = {"cpu", "exhaustiveness", "num_modes", "energy_range", "min_rmsd", "seed"}
    if not required.issubset(raw) or not set(raw).issubset(required | optional):
        raise ValueError(
            "settings must include center_x/y/z and size_x/y/z; optional values are cpu, "
            "exhaustiveness, num_modes, energy_range, min_rmsd, and seed."
        )

    center = [_number(raw[f"center_{axis}"], f"center_{axis}") for axis in "xyz"]
    sizes = [_number(raw[f"size_{axis}"], f"size_{axis}") for axis in "xyz"]
    if any(
        value < MIN_DOCKING_BOX_SIZE_ANGSTROM or
        value > MAX_DOCKING_BOX_SIZE_ANGSTROM
        for value in sizes
    ):
        raise ValueError("Each docking box dimension must be between 1 and 50 Å.")

    cpu_limit = max(1, min(8, os.cpu_count() or 1))
    cpu = _integer(raw.get("cpu", min(4, cpu_limit)), "cpu", 1, cpu_limit)
    exhaustiveness = _integer(raw.get("exhaustiveness", 8), "exhaustiveness", 1, 32)
    num_modes = _integer(raw.get("num_modes", 9), "num_modes", 1, 20)
    energy_range = _number(raw.get("energy_range", 3.0), "energy_range")
    min_rmsd = _number(raw.get("min_rmsd", 1.0), "min_rmsd")
    if not 0 <= energy_range <= 10:
        raise ValueError("energy_range must be between 0 and 10.")
    if not 0 <= min_rmsd <= 5:
        raise ValueError("min_rmsd must be between 0 and 5.")
    seed_value = raw.get("seed")
    seed = None if seed_value is None else _integer(
        seed_value, "seed", 1, 2_147_483_647
    )

    settings = DockingSettings(
        center_x=center[0], center_y=center[1], center_z=center[2],
        size_x=sizes[0], size_y=sizes[1], size_z=sizes[2],
        cpu=cpu, exhaustiveness=exhaustiveness, num_modes=num_modes,
        energy_range=energy_range, min_rmsd=min_rmsd, seed=seed,
    )
    try:
        _validate_settings(settings)
        _validate_docking_box_against_receptor(receptor_bytes, settings)
    except InputValidationError as exc:
        raise ValueError(str(exc)) from exc
    return receptor_bytes, ligand_bytes, settings




def _parse_preparation_request(payload: dict[str, object]) -> dict[str, object]:
    """Validate guided receptor preparation and explicit ligand parameterization."""
    structure_type = payload.get("structure_type")
    input_format = payload.get("input_format")
    if structure_type not in {"receptor", "ligand"}:
        raise ValueError("structure_type must be 'receptor' or 'ligand'.")

    if structure_type == "receptor":
        allowed = {
            "structure_type", "input_format", "file_base64", "parser", "filename",
            "model_number", "chain_ids", "altloc_policy", "keep_waters", "keep_ions",
            "keep_other_heterogens", "remove_residues", "add_missing_heavy_atoms",
            "repair_missing_residues", "replace_nonstandard_residues", "add_hydrogens",
            "pH", "template_overrides",
        }
        required = {"structure_type", "input_format", "file_base64"}
        if set(payload) - allowed or not required.issubset(payload):
            raise ValueError("Guided receptor preparation request contains unsupported or missing fields.")
        if input_format not in {"pdb", "cif", "mmcif"}:
            raise ValueError("Guided receptor preparation supports PDB and mmCIF.")
        parser = payload.get("parser", "auto")
        if parser not in {"auto", "rdkit", "prody"}:
            raise ValueError("parser must be auto, rdkit, or prody.")
        filename = payload.get("filename", "receptor.pdb" if input_format == "pdb" else "receptor.cif")
        if not isinstance(filename, str) or not filename.strip() or len(filename) > 255:
            raise ValueError("filename must contain 1 to 255 characters.")
        model_number = payload.get("model_number")
        if model_number is not None:
            model_number = _integer(model_number, "model_number", 1, 10000)
        chain_ids = payload.get("chain_ids")
        if chain_ids is not None:
            if (
                not isinstance(chain_ids, list) or not chain_ids
                or len(chain_ids) > 62
                or not all(isinstance(chain, str) and len(chain) <= 4 for chain in chain_ids)
                or len(set(chain_ids)) != len(chain_ids)
            ):
                raise ValueError("chain_ids must be a non-empty list of unique chain identifiers.")
        altloc_policy = payload.get("altloc_policy")
        if altloc_policy is not None and (
            not isinstance(altloc_policy, str)
            or (altloc_policy != "highest_occupancy" and len(altloc_policy) != 1)
        ):
            raise ValueError("altloc_policy must be highest_occupancy or one alternate-location identifier.")
        defaults = {
            "keep_waters": True,
            "keep_ions": True,
            "keep_other_heterogens": True,
            "add_missing_heavy_atoms": True,
            "repair_missing_residues": False,
            "replace_nonstandard_residues": False,
            "add_hydrogens": True,
        }
        options: dict[str, object] = {
            "model_number": model_number,
            "chain_ids": chain_ids,
            "altloc_policy": altloc_policy,
        }
        for name, default in defaults.items():
            value = payload.get(name, default)
            if not isinstance(value, bool):
                raise ValueError(f"{name} must be true or false.")
            if name == "add_hydrogens" and value is not True:
                raise ValueError("Guided receptor preparation always adds hydrogens at the selected pH.")
            options[name] = True if name == "add_hydrogens" else value
        remove_residues = payload.get("remove_residues", [])
        if (
            not isinstance(remove_residues, list) or len(remove_residues) > 1000
            or not all(isinstance(item, str) and 0 < len(item) <= 128 for item in remove_residues)
        ):
            raise ValueError("remove_residues must be a list of residue identifiers.")
        options["remove_residues"] = remove_residues
        ph = _number(payload.get("pH", 7.4), "pH")
        if not 0 <= ph <= 14:
            raise ValueError("pH must be between 0 and 14.")
        options["pH"] = ph
        template_overrides = payload.get("template_overrides", "")
        if not isinstance(template_overrides, str) or len(template_overrides) > 4096:
            raise ValueError("template_overrides must be a string no longer than 4096 characters.")
        options["template_overrides"] = template_overrides
        return {
            "structure_type": "receptor",
            "input_format": input_format,
            "filename": filename,
            "data": _decode_file_field(
                payload["file_base64"], "file_base64", MAX_PREPARATION_INPUT_BYTES
            ),
            "parser": parser,
            "options": options,
        }

    if input_format in {"sdf", "mol2", "pdb"}:
        allowed = {
            "structure_type", "input_format", "file_base64", "filename",
            "seed", "optimize", "charge_model",
        }
        required = {"structure_type", "input_format", "file_base64"}
        if set(payload) - allowed or not required.issubset(payload):
            raise ValueError("File-based ligand preparation accepts structure_type, input_format, file_base64, filename, and optional seed/optimize/charge_model.")
        suffix = "." + input_format
        filename = payload.get("filename", "ligand" + suffix)
        if (
            not isinstance(filename, str) or not filename.strip() or len(filename) > 255
            or Path(filename).suffix.lower() != suffix
        ):
            raise ValueError(f"filename must be a valid {suffix} ligand filename.")
        seed = _integer(payload.get("seed", 2026), "seed", 1, 2_147_483_647)
        optimize = payload.get("optimize", True)
        charge_model = payload.get("charge_model", "gasteiger")
        if not isinstance(optimize, bool):
            raise ValueError("optimize must be true or false.")
        if charge_model not in {"gasteiger", "nagl", "espaloma", "zero"}:
            raise ValueError("charge_model must be gasteiger, nagl, espaloma, or zero.")
        return {
            "structure_type": "ligand",
            "input_format": input_format,
            "filename": Path(filename).name,
            "data": _decode_file_field(
                payload["file_base64"], "file_base64", MAX_PREPARATION_INPUT_BYTES
            ),
            "seed": seed,
            "optimize": optimize,
            "charge_model": charge_model,
        }

    if input_format == "smiles":
        allowed = {"structure_type", "input_format", "smiles", "name", "seed", "optimize", "charge_model"}
        required = {"structure_type", "input_format", "smiles"}
        if set(payload) - allowed or not required.issubset(payload):
            raise ValueError("SMILES preparation accepts structure_type, input_format, smiles, and optional name/seed/optimize/charge_model.")
        smiles = payload["smiles"]
        name = payload.get("name", "ligand")
        seed = _integer(payload.get("seed", 2026), "seed", 1, 2_147_483_647)
        optimize = payload.get("optimize", True)
        charge_model = payload.get("charge_model", "gasteiger")
        if not isinstance(smiles, str) or not smiles.strip() or len(smiles) > 8192:
            raise ValueError("smiles must be a non-empty string of at most 8192 characters.")
        if not isinstance(name, str) or not name.strip() or len(name) > 100:
            raise ValueError("name must contain 1 to 100 characters.")
        if not isinstance(optimize, bool):
            raise ValueError("optimize must be true or false.")
        if charge_model not in {"gasteiger", "nagl", "espaloma", "zero"}:
            raise ValueError("charge_model must be gasteiger, nagl, espaloma, or zero.")
        return {
            "structure_type": "ligand",
            "input_format": "smiles",
            "smiles": smiles,
            "name": name,
            "seed": seed,
            "optimize": optimize,
            "charge_model": charge_model,
        }

    raise ValueError("Ligand input_format must be 'sdf', 'mol2', 'pdb' or 'smiles'.")


def _parse_pocket_request(payload: dict[str, object]) -> dict[str, object]:
    """Validate P2Rank requests; never accept filesystem paths or command strings."""
    allowed = {
        "input_format", "file_base64", "profile", "chains", "max_pockets",
        "margin", "ligand_pdbqt_base64",
    }
    required = {"input_format", "file_base64"}
    if not required.issubset(payload) or set(payload) - allowed:
        raise ValueError(
            "Pocket prediction accepts input_format, file_base64, and optional "
            "profile, chains, max_pockets, margin, and ligand_pdbqt_base64."
        )
    input_format = payload["input_format"]
    if input_format not in {"pdb", "cif"}:
        raise ValueError("Pocket prediction accepts PDB or mmCIF files only.")
    profile = payload.get("profile", "default")
    if profile not in {"default", "alphafold"}:
        raise ValueError("profile must be 'default' or 'alphafold'.")
    chains = payload.get("chains")
    if chains is not None and not isinstance(chains, str):
        raise ValueError("chains must be a comma-separated string or '*'.")
    max_pockets = _integer(payload.get("max_pockets", 12), "max_pockets", 1, 25)
    margin = _number(payload.get("margin", 6.0), "margin")
    if not 2.0 <= margin <= 15.0:
        raise ValueError("margin must be between 2 and 15 Angstroms.")
    ligand_bytes = None
    if payload.get("ligand_pdbqt_base64") is not None:
        ligand_bytes = _decode_file_field(
            payload["ligand_pdbqt_base64"],
            "ligand_pdbqt_base64",
            MAX_LIGAND_REFERENCE_BYTES,
        )
    return {
        "input_format": input_format,
        "data": _decode_file_field(
            payload["file_base64"], "file_base64", MAX_POCKET_INPUT_BYTES
        ),
        "profile": profile,
        "chains": chains,
        "max_pockets": max_pockets,
        "margin": margin,
        "ligand_pdbqt": ligand_bytes,
    }


def _p2rank_capability() -> dict[str, object]:
    try:
        result = check_p2rank()
        return {
            "installed": True,
            "version": result["version"],
            "java_major": result["java_major"],
            "directory": result["directory"],
        }
    except P2RankNotInstalledError as exc:
        return {"installed": False, "reason": str(exc), "version": None}

class LocalRunnerHTTPServer(ThreadingHTTPServer):
    """Threaded HTTP server bound exclusively to IPv4 loopback."""

    daemon_threads = True
    allow_reuse_address = False

    def __init__(
        self,
        *,
        allowed_origin: str = DEFAULT_ALLOWED_ORIGIN,
        port: int = 0,
        pairing_code: str | None = None,
        job_manager: DockingJobManager | None = None,
        preparation_manager: PreparationJobManager | None = None,
        pocket_manager: PocketJobManager | None = None,
    ) -> None:
        if not isinstance(port, int) or isinstance(port, bool) or not 0 <= port <= 65535:
            raise ValueError("Port must be an integer from 0 to 65535.")
        self.allowed_origin = validate_allowed_origin(allowed_origin)
        self._pairing_code = pairing_code or secrets.token_urlsafe(24)
        if len(self._pairing_code) < 24:
            raise ValueError("Pairing code must contain at least 24 characters.")
        self._pairing_expires_at = time.monotonic() + PAIRING_TTL_SECONDS
        self._pairing_attempts = 0
        self._auth_token: str | None = None
        self._state_lock = threading.Lock()
        self.job_manager = job_manager or DockingJobManager()
        self.preparation_manager = preparation_manager or PreparationJobManager(root=self.job_manager.root)
        self.pocket_manager = pocket_manager or PocketJobManager(root=self.job_manager.root)
        self._operation_lock = threading.Lock()
        super().__init__(("127.0.0.1", port), _RequestHandler)

    @property
    def pairing_code_for_display(self) -> str | None:
        """Return the one-time code for initial terminal display only."""
        with self._state_lock:
            return self._pairing_code


class _RequestHandler(BaseHTTPRequestHandler):
    server: LocalRunnerHTTPServer
    protocol_version = "HTTP/1.1"
    server_version = "BioToolsKitDock"
    sys_version = ""

    def log_message(self, format: str, *args: object) -> None:
        # Do not write request bodies, pairing codes, or authorization values
        # to terminal logs. This API currently needs no access log.
        return

    def _send_json(
        self,
        status: int,
        payload: dict[str, object],
        *,
        allow_cors: bool = True,
    ) -> None:
        body = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Vary", "Origin")
        if allow_cors and self.headers.get("Origin") == self.server.allowed_origin:
            self.send_header("Access-Control-Allow-Origin", self.server.allowed_origin)
        self.end_headers()
        self.wfile.write(body)

    def _send_file(self, path: Path, filename: str) -> None:
        size = path.stat().st_size
        self.send_response(200)
        self.send_header("Content-Type", "application/octet-stream")
        self.send_header("Content-Length", str(size))
        self.send_header("Content-Disposition", "attachment; filename=" + filename)
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Vary", "Origin")
        if self.headers.get("Origin") == self.server.allowed_origin:
            self.send_header("Access-Control-Allow-Origin", self.server.allowed_origin)
        self.end_headers()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                self.wfile.write(chunk)
    def _send_empty(self, status: int = 204) -> None:
        self.send_response(status)
        self.send_header("Content-Length", "0")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Vary", "Origin")
        self.send_header("Access-Control-Allow-Origin", self.server.allowed_origin)
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Authorization, Content-Type")
        self.send_header("Access-Control-Max-Age", "600")
        self.end_headers()

    def _validate_host_and_origin(self) -> bool:
        # Reject DNS-rebinding/custom-host requests even if they resolve to
        # 127.0.0.1. The website must call the literal loopback URL.
        expected_host = f"127.0.0.1:{self.server.server_port}"
        if self.headers.get("Host", "").lower() != expected_host.lower():
            self._send_json(403, {"error": "host_not_allowed"}, allow_cors=False)
            return False
        if self.headers.get("Origin") != self.server.allowed_origin:
            self._send_json(403, {"error": "origin_not_allowed"}, allow_cors=False)
            return False
        return True

    def _read_json(self, max_bytes: int = MAX_JSON_BYTES) -> dict[str, object] | None:
        if self.headers.get("Transfer-Encoding"):
            self.close_connection = True
            self._send_json(400, {"error": "transfer_encoding_not_supported"})
            return None
        content_type = self.headers.get("Content-Type", "")
        if content_type.split(";", 1)[0].strip().lower() != "application/json":
            self.close_connection = True
            self._send_json(415, {"error": "content_type_must_be_application_json"})
            return None
        raw_length = self.headers.get("Content-Length")
        try:
            length = int(raw_length) if raw_length is not None else -1
        except ValueError:
            length = -1
        if length < 0:
            self.close_connection = True
            self._send_json(411, {"error": "content_length_required"})
            return None
        if length > max_bytes:
            self.close_connection = True
            self._send_json(413, {"error": "request_body_too_large"})
            return None
        try:
            body = self.rfile.read(length)
            if len(body) != length:
                self._send_json(400, {"error": "incomplete_request_body"})
                return None
            value = json.loads(body.decode("utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            self._send_json(400, {"error": "invalid_json"})
            return None
        if not isinstance(value, dict):
            self._send_json(400, {"error": "json_object_required"})
            return None
        return value

    def _require_empty_body(self) -> bool:
        raw_length = self.headers.get("Content-Length", "0")
        try:
            length = int(raw_length)
        except ValueError:
            length = -1
        if self.headers.get("Transfer-Encoding") or length != 0:
            self.close_connection = True
            self._send_json(400, {"error": "request_body_not_allowed"})
            return False
        return True

    def _authorized(self) -> bool:
        header = self.headers.get("Authorization", "")
        scheme, separator, supplied = header.partition(" ")
        with self.server._state_lock:
            expected = self.server._auth_token
        valid = (
            bool(expected)
            and separator == " "
            and scheme.lower() == "bearer"
            and bool(supplied)
            and hmac.compare_digest(
                supplied.encode("utf-8"),
                (expected or "").encode("utf-8"),
            )
        )
        if not valid:
            self._send_json(401, {"error": "pairing_required"})
        return valid

    def do_OPTIONS(self) -> None:
        if not self._validate_host_and_origin():
            return
        requested_method = self.headers.get("Access-Control-Request-Method", "").upper()
        requested_headers = {
            item.strip().lower()
            for item in self.headers.get("Access-Control-Request-Headers", "").split(",")
            if item.strip()
        }
        if requested_method not in {"GET", "POST"} or not requested_headers.issubset(
            {"authorization", "content-type"}
        ):
            self._send_json(403, {"error": "preflight_not_allowed"})
            return
        self._send_empty()

    def do_GET(self) -> None:
        if not self._validate_host_and_origin():
            return
        path = urlsplit(self.path).path
        if path == "/v1/health":
            with self.server._state_lock:
                paired = self.server._auth_token is not None
            self._send_json(200, {
                "service": "BioToolsKit Dock",
                "api_version": 1,
                "runner_version": __version__,
                "status": "ready",
                "paired": paired,
                "job_submission_enabled": True,
                "preparation_submission_enabled": True,
            })
            return
        if path == "/v1/capabilities":
            if not self._authorized():
                return
            p2rank_info = _p2rank_capability()
            structure_tools_info = structure_tools_status()
            self._send_json(200, {
                "api_version": 1,
                "runner_version": __version__,
                "stage": "job_execution_v1",
                "operations": [
                    "health", "pair", "capabilities", "submit_docking",
                    "job_status", "cancel_job", "download_artifact", "cleanup_job",
                    "inspect_structure", "enumerate_ligand_states",
                    "prepare_receptor", "prepare_ligand", "preparation_status",
                    "download_preparation_artifact", "cleanup_preparation",
                    "predict_pockets", "pocket_prediction_status",
                    "download_pocket_artifact", "cleanup_pocket_prediction",
                ],
                "job_submission_enabled": True,
                "preparation_submission_enabled": True,
                "structure_inspection_enabled": True,
                "pocket_prediction_enabled": p2rank_info["installed"],
                "pocket_prediction": {
                    **p2rank_info,
                    "supported_formats": ["pdb", "cif"],
                    "maximum_input_bytes": MAX_POCKET_INPUT_BYTES,
                    "maximum_pockets": 25,
                    "box_margin_angstrom_default": 6.0,
                    "ligand_aware_margin": True,
                    "blind_docking": False,
                },
                "structure_tools": structure_tools_info,
                "preparation": {
                    "receptor_formats": ["pdb", "cif", "mmcif"],
                    "ligand_file_formats": ["sdf", "mol2", "pdb"],
                    "guided_receptor_workflow": True,
                    "requires_model_selection_for_ensembles": True,
                    "component_retention_default": "preserve",
                    "missing_heavy_atom_repair": True,
                    "missing_loop_repair": True,
                    "hydrogen_protonation": True,
                    "meeko_template_overrides": True,
                    "pdbqt_quality_control": True,
                    "ligand_charge_models": ["gasteiger", "nagl", "espaloma", "zero"],
                    "ligand_state_enumeration": True,
                    "ligand_file_formats": ["sdf", "mol2", "pdb"],
                    "ligand_text_formats": ["smiles"],
                    "maximum_input_bytes": MAX_PREPARATION_INPUT_BYTES,
                    "inspection_formats": {
                        "receptor": ["pdb", "cif", "mmcif"],
                        "ligand": ["sdf", "mol2", "pdb", "smiles"],
                    },
                    "inspection_maximum_input_bytes": MAX_INSPECTION_BYTES,
                    "pH_enumeration": structure_tools_info["ligand_state_enumeration_enabled"],
                    "pocket_prediction": False,
                },
                "resources": {
                    "logical_cpu_count": max(1, os.cpu_count() or 1),
                    "max_job_cpu": max(1, min(8, os.cpu_count() or 1)),
                },
                "message": "Local PDBQT docking jobs are enabled.",

            })
            return

        preparation_status_match = re.fullmatch(r"/v1/preparations/([0-9a-f]{32})", path)
        if preparation_status_match:
            if not self._authorized():
                return
            try:
                self._send_json(
                    200, self.server.preparation_manager.get(preparation_status_match.group(1))
                )
            except PreparationNotFoundError as exc:
                self._send_json(404, {"error": "preparation_not_found", "message": str(exc)})
            return

        preparation_file_match = re.fullmatch(
            r"/v1/preparations/([0-9a-f]{32})/files/([A-Za-z0-9._-]+)", path
        )
        if preparation_file_match:
            if not self._authorized():
                return
            try:
                artifact_path, filename = self.server.preparation_manager.artifact(
                    preparation_file_match.group(1), preparation_file_match.group(2)
                )
                self._send_file(artifact_path, filename)
            except PreparationNotFoundError as exc:
                self._send_json(404, {"error": "preparation_not_found", "message": str(exc)})
            except PreparationArtifactNotFoundError as exc:
                self._send_json(404, {"error": "preparation_artifact_not_found", "message": str(exc)})
            except PreparationConflictError as exc:
                self._send_json(409, {"error": "preparation_not_completed", "message": str(exc)})
            return

        pocket_status_match = re.fullmatch(r"/v1/pockets/([0-9a-f]{32})", path)
        if pocket_status_match:
            if not self._authorized():
                return
            try:
                self._send_json(200, self.server.pocket_manager.get(pocket_status_match.group(1)))
            except PocketNotFoundError as exc:
                self._send_json(404, {"error": "pocket_prediction_not_found", "message": str(exc)})
            return

        pocket_file_match = re.fullmatch(
            r"/v1/pockets/([0-9a-f]{32})/files/([A-Za-z0-9._-]+)", path
        )
        if pocket_file_match:
            if not self._authorized():
                return
            try:
                artifact_path, filename = self.server.pocket_manager.artifact(
                    pocket_file_match.group(1), pocket_file_match.group(2)
                )
                self._send_file(artifact_path, filename)
            except PocketNotFoundError as exc:
                self._send_json(404, {"error": "pocket_prediction_not_found", "message": str(exc)})
            except PocketArtifactNotFoundError as exc:
                self._send_json(404, {"error": "pocket_artifact_not_found", "message": str(exc)})
            except PocketConflictError as exc:
                self._send_json(409, {"error": "pocket_prediction_not_completed", "message": str(exc)})
            return

        status_match = re.fullmatch(r"/v1/jobs/([0-9a-f]{32})", path)
        if status_match:
            if not self._authorized():
                return
            try:
                self._send_json(200, self.server.job_manager.get(status_match.group(1)))
            except JobNotFoundError as exc:
                self._send_json(404, {"error": "job_not_found", "message": str(exc)})
            return

        file_match = re.fullmatch(
            r"/v1/jobs/([0-9a-f]{32})/files/([A-Za-z0-9._-]+)", path
        )
        if file_match:
            if not self._authorized():
                return
            try:
                artifact_path, filename = self.server.job_manager.artifact(
                    file_match.group(1), file_match.group(2)
                )
                self._send_file(artifact_path, filename)
            except JobNotFoundError as exc:
                self._send_json(404, {"error": "job_not_found", "message": str(exc)})
            except JobArtifactNotFoundError as exc:
                self._send_json(404, {"error": "artifact_not_found", "message": str(exc)})
            except JobConflictError as exc:
                self._send_json(409, {"error": "job_not_completed", "message": str(exc)})
            return
        self._send_json(404, {"error": "not_found"})

    def do_POST(self) -> None:
        if not self._validate_host_and_origin():
            return
        path = urlsplit(self.path).path

        if path == "/v1/pair":
            payload = self._read_json()
            if payload is None:
                return
            if set(payload) != {"code"} or not isinstance(payload.get("code"), str):
                self._send_json(400, {"error": "body_must_contain_only_code"})
                return

            with self.server._state_lock:
                if self.server._auth_token is not None:
                    self._send_json(409, {"error": "already_paired_restart_runner_to_pair_again"})
                    return
                if self.server._pairing_attempts >= MAX_PAIRING_ATTEMPTS:
                    self._send_json(429, {"error": "pairing_attempt_limit_reached"})
                    return
                if time.monotonic() > self.server._pairing_expires_at:
                    self.server._pairing_code = None
                    self._send_json(410, {"error": "pairing_code_expired_restart_runner"})
                    return
                self.server._pairing_attempts += 1
                expected_code = self.server._pairing_code
                # Pairing codes are URL-safe ASCII tokens. JSON can represent an
                # unpaired Unicode surrogate, so encode strictly as ASCII and
                # treat any non-ASCII credential as a failed attempt.
                try:
                    supplied_code = payload["code"].encode("ascii")
                except UnicodeEncodeError:
                    supplied_code = b""
                if not expected_code or not hmac.compare_digest(
                    supplied_code,
                    expected_code.encode("ascii") if expected_code else b"",
                ):
                    self._send_json(401, {"error": "invalid_pairing_code"})
                    return
                token = secrets.token_urlsafe(32)
                self.server._auth_token = token
                self.server._pairing_code = None

            self._send_json(200, {"paired": True, "token_type": "Bearer", "token": token})
            return

        if path == "/v1/pockets":
            if not self._authorized():
                self.close_connection = True
                return
            payload = self._read_json(MAX_POCKET_JSON_BYTES)
            if payload is None:
                return
            try:
                request_data = _parse_pocket_request(payload)
                with self.server._operation_lock:
                    if self.server.job_manager.is_busy():
                        raise PocketBusyError(
                            "A docking job is active. Wait for it to finish before predicting pockets."
                        )
                    if self.server.preparation_manager.is_busy():
                        raise PocketBusyError(
                            "A structure-preparation task is active. Wait for it to finish before predicting pockets."
                        )
                    pocket_job = self.server.pocket_manager.submit(
                        request_data["data"],
                        input_format=request_data["input_format"],
                        profile=request_data["profile"],
                        chains=request_data["chains"],
                        max_pockets=request_data["max_pockets"],
                        margin=request_data["margin"],
                        ligand_pdbqt=request_data["ligand_pdbqt"],
                    )
            except P2RankNotInstalledError as exc:
                self._send_json(503, {"error": "p2rank_not_installed", "message": str(exc)})
                return
            except PocketBusyError as exc:
                self._send_json(409, {"error": "pocket_prediction_busy", "message": str(exc)})
                return
            except (ValueError, TypeError, binascii.Error) as exc:
                self._send_json(400, {"error": "invalid_pocket_request", "message": str(exc)})
                return
            except OSError as exc:
                self._send_json(500, {"error": "pocket_storage_error", "message": str(exc)})
                return
            pocket_id = str(pocket_job["pocket_prediction_id"])
            self._send_json(202, {
                "pocket_prediction": pocket_job,
                "status_url": f"/v1/pockets/{pocket_id}",
                "files_url": f"/v1/pockets/{pocket_id}/files",
            })
            return

        if path == "/v1/structures/inspect":
            if not self._authorized():
                self.close_connection = True
                return
            payload = self._read_json(MAX_STRUCTURE_INSPECTION_JSON_BYTES)
            if payload is None:
                return
            try:
                inspection = inspect_structure_request(payload)
            except (ValueError, TypeError) as exc:
                self._send_json(400, {
                    "error": "invalid_structure_inspection_request",
                    "message": str(exc),
                })
                return
            except RuntimeError as exc:
                self._send_json(503, {
                    "error": "structure_inspection_unavailable",
                    "message": str(exc),
                })
                return
            self._send_json(200, {"inspection": inspection})
            return

        if path == "/v1/preparations":
            if not self._authorized():
                self.close_connection = True
                return
            payload = self._read_json(MAX_PREPARATION_JSON_BYTES)
            if payload is None:
                return
            try:
                request_data = _parse_preparation_request(payload)
                with self.server._operation_lock:
                    if self.server.job_manager.is_busy():
                        raise PreparationBusyError(
                            "A docking job is active. Wait for it to finish before preparing another structure."
                        )
                    if self.server.pocket_manager.is_busy():
                        raise PreparationBusyError(
                            "A pocket-prediction task is active. Wait for it to finish before preparing another structure."
                        )
                    if request_data["structure_type"] == "receptor":
                        preparation = self.server.preparation_manager.submit_receptor(
                            request_data["data"],
                            input_format=request_data["input_format"],
                            filename=request_data["filename"],
                            options=request_data["options"],
                            parser=request_data["parser"],
                        )
                    elif request_data["input_format"] in {"sdf", "mol2", "pdb"}:
                        preparation = self.server.preparation_manager.submit_ligand_file(
                            request_data["data"],
                            input_format=request_data["input_format"],
                            filename=request_data["filename"],
                            seed=request_data["seed"],
                            optimize=request_data["optimize"],
                            charge_model=request_data["charge_model"],
                        )
                    else:
                        preparation = self.server.preparation_manager.submit_ligand_smiles(
                            request_data["smiles"],
                            name=request_data["name"],
                            seed=request_data["seed"],
                            optimize=request_data["optimize"],
                            charge_model=request_data["charge_model"],
                        )
            except PreparationBusyError as exc:
                self._send_json(409, {"error": "preparation_busy", "message": str(exc)})
                return
            except (ValueError, TypeError, binascii.Error) as exc:
                self._send_json(400, {"error": "invalid_preparation_request", "message": str(exc)})
                return
            except OSError as exc:
                self._send_json(500, {"error": "preparation_storage_error", "message": str(exc)})
                return
            preparation_id = str(preparation["preparation_id"])
            self._send_json(202, {
                "preparation": preparation,
                "status_url": f"/v1/preparations/{preparation_id}",
                "files_url": f"/v1/preparations/{preparation_id}/files",
            })
            return

        if path == "/v1/jobs":
            if not self._authorized():
                self.close_connection = True
                return
            payload = self._read_json(MAX_JOB_JSON_BYTES)
            if payload is None:
                return
            try:
                receptor_bytes, ligand_bytes, settings = _parse_job_request(payload)
                with self.server._operation_lock:
                    if self.server.preparation_manager.is_busy():
                        raise JobBusyError(
                            "A structure-preparation task is active. Wait for it to finish before docking."
                        )
                    if self.server.pocket_manager.is_busy():
                        raise JobBusyError(
                            "A pocket-prediction task is active. Wait for it to finish before docking."
                        )
                    job = self.server.job_manager.submit(
                        receptor_bytes,
                        ligand_bytes,
                        settings,
                        timeout_seconds=MAX_JOB_TIMEOUT_SECONDS,
                    )
            except JobBusyError as exc:
                self._send_json(409, {"error": "runner_busy", "message": str(exc)})
                return
            except (ValueError, TypeError, binascii.Error) as exc:
                self._send_json(400, {"error": "invalid_job_request", "message": str(exc)})
                return
            except OSError as exc:
                self._send_json(500, {"error": "job_storage_error", "message": str(exc)})
                return
            job_id = str(job["job_id"])
            self._send_json(202, {
                "job": job,
                "status_url": f"/v1/jobs/{job_id}",
                "cancel_url": f"/v1/jobs/{job_id}/cancel",
            })
            return

        pocket_cleanup_match = re.fullmatch(
            r"/v1/pockets/([0-9a-f]{32})/cleanup", path
        )
        if pocket_cleanup_match:
            if not self._authorized():
                self.close_connection = True
                return
            if not self._require_empty_body():
                return
            try:
                self._send_json(
                    200, self.server.pocket_manager.cleanup(pocket_cleanup_match.group(1))
                )
            except PocketNotFoundError as exc:
                self._send_json(404, {"error": "pocket_prediction_not_found", "message": str(exc)})
            except PocketConflictError as exc:
                self._send_json(409, {"error": "pocket_prediction_cannot_be_deleted", "message": str(exc)})
            except OSError as exc:
                self._send_json(500, {"error": "pocket_prediction_cleanup_failed", "message": str(exc)})
            return

        preparation_cleanup_match = re.fullmatch(
            r"/v1/preparations/([0-9a-f]{32})/cleanup", path
        )
        if preparation_cleanup_match:
            if not self._authorized():
                self.close_connection = True
                return
            if not self._require_empty_body():
                return
            try:
                self._send_json(
                    200,
                    self.server.preparation_manager.cleanup(preparation_cleanup_match.group(1)),
                )
            except PreparationNotFoundError as exc:
                self._send_json(404, {"error": "preparation_not_found", "message": str(exc)})
            except PreparationConflictError as exc:
                self._send_json(409, {"error": "preparation_cannot_be_deleted", "message": str(exc)})
            except OSError as exc:
                self._send_json(500, {"error": "preparation_cleanup_failed", "message": str(exc)})
            return

        cleanup_match = re.fullmatch(r"/v1/jobs/([0-9a-f]{32})/cleanup", path)
        if cleanup_match:
            if not self._authorized():
                self.close_connection = True
                return
            if not self._require_empty_body():
                return
            try:
                self._send_json(
                    200, self.server.job_manager.cleanup(cleanup_match.group(1))
                )
            except JobNotFoundError as exc:
                self._send_json(404, {"error": "job_not_found", "message": str(exc)})
            except JobConflictError as exc:
                self._send_json(409, {"error": "job_cannot_be_deleted", "message": str(exc)})
            except OSError as exc:
                self._send_json(500, {"error": "job_cleanup_failed", "message": str(exc)})
            return

        cancel_match = re.fullmatch(r"/v1/jobs/([0-9a-f]{32})/cancel", path)
        if cancel_match:
            if not self._authorized():
                self.close_connection = True
                return
            if not self._require_empty_body():
                return
            try:
                job = self.server.job_manager.cancel(cancel_match.group(1))
                self._send_json(202, {"job": job})
            except JobNotFoundError as exc:
                self._send_json(404, {"error": "job_not_found", "message": str(exc)})
            except JobConflictError as exc:
                self._send_json(409, {"error": "job_cannot_be_cancelled", "message": str(exc)})
            return

        self._send_json(404, {"error": "not_found"})


def create_local_server(
    *,
    allowed_origin: str = DEFAULT_ALLOWED_ORIGIN,
    port: int = 0,
    pairing_code: str | None = None,
    job_manager: DockingJobManager | None = None,
    preparation_manager: PreparationJobManager | None = None,
    pocket_manager: PocketJobManager | None = None,
) -> LocalRunnerHTTPServer:
    """Create (but do not start) a loopback-only API server."""
    return LocalRunnerHTTPServer(
        allowed_origin=allowed_origin,
        port=port,
        pairing_code=pairing_code,
        job_manager=job_manager,
        preparation_manager=preparation_manager,
        pocket_manager=pocket_manager,
    )


def serve_local_api(
    *,
    allowed_origin: str = DEFAULT_ALLOWED_ORIGIN,
    port: int = 0,
) -> None:
    """Run the local API until interrupted by the user."""
    server = create_local_server(allowed_origin=allowed_origin, port=port)
    print("BioToolsKit Dock API")
    print(f"Listening: http://127.0.0.1:{server.server_port}")
    print(f"Allowed website origin: {server.allowed_origin}")
    print(f"One-time pairing code (valid for {PAIRING_TTL_SECONDS // 60} minutes):")
    print(server.pairing_code_for_display)
    print("Press Ctrl+C to stop. One local docking, preparation, or pocket-prediction task can run at a time.", flush=True)
    try:
        server.serve_forever(poll_interval=0.25)
    except KeyboardInterrupt:
        print("\nStopping BioToolsKit Dock API.")
    finally:
        server.server_close()
