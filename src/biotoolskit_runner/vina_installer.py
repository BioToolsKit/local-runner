"""Download and install the pinned AutoDock Vina Windows executable."""

from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

VINA_VERSION = "1.2.7"
RELEASE_TAG = f"v{VINA_VERSION}"
RELEASE_API_URL = (
    "https://api.github.com/repos/forlilab/AutoDock-Vina/releases/tags/"
    f"{RELEASE_TAG}"
)
EXPECTED_ASSET_NAME = f"vina_{VINA_VERSION}_win.exe"
EXPECTED_ASSET_URL = (
    "https://github.com/forlilab/AutoDock-Vina/releases/download/"
    f"{RELEASE_TAG}/{EXPECTED_ASSET_NAME}"
)
USER_AGENT = "BioToolsKit-Local-Runner"
MAX_DOWNLOAD_BYTES = 20 * 1024 * 1024


@dataclass(frozen=True)
class VinaInstallResult:
    """Details about the installed Vina executable."""

    executable: Path
    version: str
    sha256: str
    downloaded: bool


def default_vina_directory() -> Path:
    """Return a persistent, per-user tools directory on Windows."""
    if platform.system() != "Windows":
        raise OSError("The automatic Vina installer currently supports Windows only.")
    local_app_data = os.environ.get("LOCALAPPDATA")
    if local_app_data:
        base = Path(local_app_data)
    else:
        base = Path.home() / "AppData" / "Local"
    return base / "BioToolsKit" / "tools" / "AutoDock-Vina" / VINA_VERSION


def default_vina_path() -> Path:
    """Return the default installed executable path."""
    return default_vina_directory() / "vina.exe"


def _request_bytes(url: str, *, accept: str, timeout: int) -> tuple[bytes, str]:
    request = Request(
        url,
        headers={"User-Agent": USER_AGENT, "Accept": accept},
    )
    with urlopen(request, timeout=timeout) as response:
        final_url = response.geturl()
        if not final_url.startswith("https://"):
            raise ValueError("The download did not remain on HTTPS.")
        payload = response.read(MAX_DOWNLOAD_BYTES + 1)
    if len(payload) > MAX_DOWNLOAD_BYTES:
        raise ValueError("The Vina download exceeded the allowed size.")
    return payload, final_url


def _read_and_validate_release(timeout: int) -> dict:
    payload, final_url = _request_bytes(
        RELEASE_API_URL,
        accept="application/vnd.github+json",
        timeout=timeout,
    )
    if final_url != RELEASE_API_URL:
        raise ValueError("GitHub release metadata URL did not match the pinned release.")
    release = json.loads(payload.decode("utf-8"))
    if release.get("tag_name") != RELEASE_TAG or release.get("draft") or release.get("prerelease"):
        raise ValueError(f"GitHub did not return the expected stable release {RELEASE_TAG}.")
    assets = [
        item for item in release.get("assets", [])
        if item.get("name") == EXPECTED_ASSET_NAME
    ]
    if len(assets) != 1:
        raise ValueError(f"Could not uniquely identify {EXPECTED_ASSET_NAME} in the release.")
    asset = assets[0]
    if asset.get("browser_download_url") != EXPECTED_ASSET_URL:
        raise ValueError("The release asset URL did not match the official pinned URL.")
    size = asset.get("size")
    if not isinstance(size, int) or size <= 0 or size > MAX_DOWNLOAD_BYTES:
        raise ValueError("The release asset has an invalid or unsupported file size.")
    return asset


def _validate_windows_x64_pe(payload: bytes) -> None:
    """Reject truncated, non-PE, or non-x86-64 downloads before execution."""
    if len(payload) < 0x86 or payload[:2] != b"MZ":
        raise ValueError("The downloaded file does not have a valid Windows executable header.")
    pe_offset = int.from_bytes(payload[0x3C:0x40], byteorder="little")
    if pe_offset < 0x40 or pe_offset + 6 > len(payload):
        raise ValueError("The downloaded Windows executable has an invalid PE header offset.")
    if payload[pe_offset:pe_offset + 4] != b"PE\\x00\\x00":
        raise ValueError("The downloaded file is not a valid Windows PE executable.")
    machine = int.from_bytes(payload[pe_offset + 4:pe_offset + 6], byteorder="little")
    if machine != 0x8664:
        raise ValueError(
            f"The downloaded Windows executable has machine type 0x{machine:04x}; "
            "64-bit x86 (AMD64) is required."
        )


def _run_version(executable: Path, timeout: int = 15) -> str:
    try:
        completed = subprocess.run(
            [str(executable), "--version"],
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
            shell=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise ValueError(f"Could not execute the downloaded Vina binary: {exc}") from exc
    output = "\n".join(
        part.strip() for part in (completed.stdout, completed.stderr) if part.strip()
    )
    if completed.returncode != 0 or not re.search(
        rf"(?<![0-9]){re.escape(VINA_VERSION)}(?![0-9])", output
    ):
        raise ValueError(
            f"The executable did not identify itself as AutoDock Vina {VINA_VERSION}. "
            f"Exit code: {completed.returncode}; output: {output[:500]}"
        )
    return output


def install_vina(
    install_directory: str | Path | None = None,
    *,
    force: bool = False,
    timeout_seconds: int = 60,
) -> VinaInstallResult:
    """Download the official Vina Windows release and install it per-user.

    GitHub currently publishes no SHA-256 digest for this release asset. The
    installer therefore verifies HTTPS origin, pinned release/tag/asset URL,
    release-reported byte size, the Windows PE signature, and the executable's
    own version response before atomically installing it.
    """
    if timeout_seconds < 1:
        raise ValueError("Download timeout must be at least one second.")
    if platform.system() != "Windows":
        raise OSError("Automatic Vina installation is currently supported on Windows only.")
    if platform.machine().lower() not in {"amd64", "x86_64"}:
        raise OSError("The Vina Windows release is available here for 64-bit x86 Windows only.")

    destination_dir = (
        Path(install_directory).expanduser().resolve()
        if install_directory is not None
        else default_vina_directory()
    )
    destination = destination_dir / "vina.exe"
    destination_dir.mkdir(parents=True, exist_ok=True)

    if destination.is_file() and not force:
        try:
            version = _run_version(destination)
            return VinaInstallResult(
                executable=destination,
                version=version,
                sha256=_sha256_file(destination),
                downloaded=False,
            )
        except ValueError:
            pass

    try:
        asset = _read_and_validate_release(timeout_seconds)
        payload, final_url = _request_bytes(
            EXPECTED_ASSET_URL,
            accept="application/octet-stream",
            timeout=timeout_seconds,
        )
    except (HTTPError, URLError, TimeoutError, OSError, ValueError, json.JSONDecodeError) as exc:
        raise ValueError(f"Could not retrieve the official AutoDock Vina release: {exc}") from exc

    if not final_url.startswith("https://"):
        raise ValueError("The Vina asset download did not remain on HTTPS.")
    if len(payload) != asset["size"]:
        raise ValueError(
            f"Downloaded asset size mismatch: expected {asset['size']} bytes, "
            f"received {len(payload)} bytes."
        )
    _validate_windows_x64_pe(payload)

    expected_digest = asset.get("digest")
    digest = hashlib.sha256(payload).hexdigest()
    if expected_digest:
        algorithm, separator, expected_hash = expected_digest.partition(":")
        if not separator or algorithm.lower() != "sha256":
            raise ValueError(f"Unsupported GitHub release digest format: {expected_digest}")
        if digest.lower() != expected_hash.lower():
            raise ValueError("The downloaded Vina executable failed its SHA-256 check.")

    temp_path: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="wb",
            prefix="vina-",
            suffix=".exe",
            dir=destination_dir,
            delete=False,
        ) as handle:
            temp_path = Path(handle.name)
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())

        version_output = _run_version(temp_path)
        os.replace(temp_path, destination)
        temp_path = None
    except (OSError, ValueError) as exc:
        raise ValueError(f"Vina could not be installed or validated: {exc}") from exc
    finally:
        if temp_path is not None:
            try:
                temp_path.unlink(missing_ok=True)
            except OSError:
                pass

    return VinaInstallResult(
        executable=destination,
        version=version_output,
        sha256=digest,
        downloaded=True,
    )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
