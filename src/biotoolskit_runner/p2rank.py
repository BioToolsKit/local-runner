"""Pinned local P2Rank installation and execution helpers."""

from __future__ import annotations

import csv
import gzip
import hashlib
import math
import json
import os
import platform
import re
import shutil
import subprocess
import tarfile
import tempfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath, PureWindowsPath
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

P2RANK_VERSION = "2.5.1"
P2RANK_RELEASE_API = "https://api.github.com/repos/rdk/p2rank/releases/tags/2.5.1"
P2RANK_ASSET_URL = "https://github.com/rdk/p2rank/releases/download/2.5.1/p2rank_2.5.1.tar.gz"
P2RANK_ASSET_NAME = "p2rank_2.5.1.tar.gz"
MAX_P2RANK_DOWNLOAD_BYTES = 350 * 1024 * 1024
USER_AGENT = "BioToolsKit-Dock"


class P2RankNotInstalledError(RuntimeError):
    """P2Rank is not installed or its runtime requirements are unavailable."""


class P2RankExecutionError(RuntimeError):
    """P2Rank failed or produced incomplete outputs."""


@dataclass(frozen=True)
class P2RankInstallResult:
    install_directory: Path
    version: str
    sha256: str
    downloaded: bool


def default_p2rank_directory() -> Path:
    """Return the per-user P2Rank installation directory."""
    if os.name == "nt":
        base = Path(os.environ.get("LOCALAPPDATA") or (Path.home() / "AppData" / "Local"))
    else:
        base = Path(os.environ.get("XDG_DATA_HOME") or (Path.home() / ".local" / "share"))
    return (base / "BioToolsKit" / "tools" / "P2Rank" / P2RANK_VERSION).expanduser().resolve()


def _find_git_bash() -> str | None:
    if os.name != "nt":
        return None
    candidates: list[Path] = []
    for variable in ("ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"):
        root = os.environ.get(variable)
        if root:
            candidates.append(Path(root) / "Git" / "bin" / "bash.exe")
    found = shutil.which("bash")
    if found:
        candidates.append(Path(found))
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate.resolve())
    return None


def _find_cygpath(bash_path: str) -> str | None:
    found = shutil.which("cygpath")
    if found:
        return found
    candidate = Path(bash_path).parent.parent / "usr" / "bin" / "cygpath.exe"
    return str(candidate) if candidate.is_file() else None


def _java_info() -> tuple[int, str]:
    java = shutil.which("java")
    if not java:
        raise P2RankNotInstalledError(
            "Java 17 or later is required for P2Rank. Install a 64-bit Java 17+ runtime, "
            "add java to PATH, then restart BioToolsKit Dock."
        )
    try:
        result = subprocess.run(
            [java, "-version"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
            shell=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise P2RankNotInstalledError(f"Could not check Java: {exc}") from exc
    output = "\n".join(part for part in (result.stdout, result.stderr) if part)
    match = re.search(r'(?:version\s+|openjdk\s+)[\"]?(\d+)', output, re.IGNORECASE)
    if result.returncode != 0 or not match:
        raise P2RankNotInstalledError("Could not determine the installed Java version.")
    major = int(match.group(1))
    if major < 17:
        raise P2RankNotInstalledError(
            f"Java {major} is installed, but P2Rank requires Java 17 or later."
        )
    return major, output.strip()


def _installed_root(directory: Path | None = None) -> Path:
    configured = os.environ.get("BIOTOOLSKIT_P2RANK_HOME")
    root = Path(configured).expanduser().resolve() if configured else (
        Path(directory).expanduser().resolve() if directory is not None else default_p2rank_directory()
    )
    if (root / "prank").is_file():
        return root
    candidates = list(root.glob("*/prank"))[:2] if root.is_dir() else []
    if candidates:
        return candidates[0].parent.resolve()
    raise P2RankNotInstalledError(
        "P2Rank is not installed. Run 'biotoolskit-dock install-p2rank' first."
    )


def check_p2rank(directory: str | Path | None = None) -> dict[str, object]:
    """Check the pinned P2Rank bundle and all platform runtime requirements."""
    root = _installed_root(Path(directory) if directory is not None else None)
    java_major, _ = _java_info()
    bash_path = _find_git_bash()
    if os.name == "nt" and not bash_path:
        raise P2RankNotInstalledError(
            "Git Bash was not found. Install Git for Windows, then restart BioToolsKit Dock."
        )
    marker = root / ".biotoolskit-p2rank-version"
    version = marker.read_text(encoding="utf-8").strip() if marker.is_file() else P2RANK_VERSION
    if version != P2RANK_VERSION:
        raise P2RankNotInstalledError(
            f"Unsupported managed P2Rank version {version}; expected {P2RANK_VERSION}."
        )
    return {
        "installed": True,
        "version": version,
        "directory": str(root),
        "java_major": java_major,
        "git_bash": bash_path,
    }


def _release_asset(timeout_seconds: int) -> dict[str, object]:
    request = Request(
        P2RANK_RELEASE_API,
        headers={"User-Agent": USER_AGENT, "Accept": "application/vnd.github+json"},
    )
    try:
        with urlopen(request, timeout=timeout_seconds) as response:
            if not response.geturl().startswith("https://"):
                raise ValueError("P2Rank release metadata did not remain on HTTPS.")
            payload = response.read(1024 * 1024)
    except (HTTPError, URLError, TimeoutError, OSError) as exc:
        raise ValueError(f"Could not retrieve P2Rank release metadata: {exc}") from exc
    release = json.loads(payload.decode("utf-8"))
    if (
        release.get("tag_name") != P2RANK_VERSION
        or release.get("draft")
        or release.get("prerelease")
    ):
        raise ValueError(f"P2Rank release {P2RANK_VERSION} is not available as a stable release.")
    assets = [item for item in release.get("assets", []) if item.get("name") == P2RANK_ASSET_NAME]
    if len(assets) != 1:
        raise ValueError("Could not uniquely identify the official P2Rank release archive.")
    asset = assets[0]
    if asset.get("browser_download_url") != P2RANK_ASSET_URL:
        raise ValueError("P2Rank release asset URL did not match the pinned HTTPS URL.")
    size = asset.get("size")
    if not isinstance(size, int) or size <= 0 or size > MAX_P2RANK_DOWNLOAD_BYTES:
        raise ValueError("P2Rank release archive size is invalid or exceeds the 350 MiB limit.")
    return asset


def install_p2rank(
    install_directory: str | Path | None = None,
    *,
    force: bool = False,
    timeout_seconds: int = 120,
) -> P2RankInstallResult:
    """Download the stable, pinned P2Rank CLI into the BioToolsKit tools folder."""
    if timeout_seconds < 1:
        raise ValueError("Download timeout must be at least one second.")
    # Check Java and the Windows Git Bash dependency before downloading 276 MiB.
    java_major, _ = _java_info()
    if os.name == "nt" and not _find_git_bash():
        raise P2RankNotInstalledError(
            "P2Rank on Windows requires Git Bash. Install Git for Windows before installing P2Rank."
        )

    destination = (
        Path(install_directory).expanduser().resolve()
        if install_directory is not None
        else default_p2rank_directory()
    )
    if (destination / "prank").is_file() and not force:
        check_p2rank(destination)
        return P2RankInstallResult(destination, P2RANK_VERSION, "", False)

    asset = _release_asset(timeout_seconds)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temp_archive: Path | None = None
    staging: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(
            prefix="p2rank-", suffix=".tar.gz", dir=destination.parent, delete=False
        ) as handle:
            temp_archive = Path(handle.name)
            request = Request(
                P2RANK_ASSET_URL,
                headers={"User-Agent": USER_AGENT, "Accept": "application/octet-stream"},
            )
            digest = hashlib.sha256()
            total = 0
            with urlopen(request, timeout=timeout_seconds) as response:
                if not response.geturl().startswith("https://"):
                    raise ValueError("P2Rank archive download did not remain on HTTPS.")
                while True:
                    chunk = response.read(1024 * 1024)
                    if not chunk:
                        break
                    total += len(chunk)
                    if total > MAX_P2RANK_DOWNLOAD_BYTES:
                        raise ValueError("P2Rank download exceeded the 350 MiB safety limit.")
                    handle.write(chunk)
                    digest.update(chunk)
            handle.flush()
            os.fsync(handle.fileno())
        if total != asset["size"]:
            raise ValueError(
                f"P2Rank archive size mismatch: expected {asset['size']} bytes, downloaded {total}."
            )
        expected_digest = asset.get("digest")
        if expected_digest:
            algorithm, separator, expected = str(expected_digest).partition(":")
            if not separator or algorithm.lower() != "sha256" or digest.hexdigest().lower() != expected.lower():
                raise ValueError("P2Rank archive SHA-256 verification failed.")

        staging = Path(tempfile.mkdtemp(prefix="p2rank-stage-", dir=destination.parent))
        with tarfile.open(temp_archive, mode="r:gz") as archive:
            members = archive.getmembers()
            safe_members: list[tarfile.TarInfo] = []
            for member in members:
                relative = PurePosixPath(member.name)
                windows_relative = PureWindowsPath(member.name)
                if (
                    relative.is_absolute()
                    or windows_relative.is_absolute()
                    or windows_relative.drive
                    or "\\" in member.name
                    or not relative.parts
                    or any(part in {"..", ""} for part in relative.parts)
                ):
                    raise ValueError("P2Rank archive contains an unsafe path.")
                if member.issym() or member.islnk() or not (member.isfile() or member.isdir()):
                    raise ValueError("P2Rank archive contains an unsupported link or special file.")
                safe_members.append(member)
            archive.extractall(staging, members=safe_members)

        prank_files = list(staging.rglob("prank"))
        prank_files = [path for path in prank_files if path.is_file()]
        if len(prank_files) != 1:
            raise ValueError("The P2Rank archive did not contain exactly one prank launcher.")
        extracted_root = prank_files[0].parent
        marker = extracted_root / ".biotoolskit-p2rank-version"
        marker.write_text(P2RANK_VERSION + "\n", encoding="utf-8")
        if os.name != "nt":
            prank_files[0].chmod(prank_files[0].stat().st_mode | 0o755)

        if destination.exists():
            backup = destination.with_name(destination.name + ".previous")
            if backup.exists():
                shutil.rmtree(backup)
            os.replace(destination, backup)
        else:
            backup = None
        try:
            os.replace(extracted_root, destination)
        except OSError:
            if backup is not None and backup.exists() and not destination.exists():
                os.replace(backup, destination)
            raise
        if backup is not None and backup.exists():
            shutil.rmtree(backup)
        check_p2rank(destination)
        return P2RankInstallResult(destination, P2RANK_VERSION, digest.hexdigest(), True)
    except (HTTPError, URLError, TimeoutError, OSError, tarfile.TarError, json.JSONDecodeError) as exc:
        raise ValueError(f"Could not install P2Rank {P2RANK_VERSION}: {exc}") from exc
    finally:
        if temp_archive is not None:
            temp_archive.unlink(missing_ok=True)
        if staging is not None and staging.exists():
            shutil.rmtree(staging, ignore_errors=True)


def _to_git_bash_path(path: Path, cygpath: str) -> str:
    result = subprocess.run(
        [cygpath, "-u", str(path)],
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
        shell=False,
    )
    if result.returncode != 0 or not result.stdout.strip():
        raise P2RankNotInstalledError("Git Bash could not translate a local P2Rank path.")
    return result.stdout.strip()


def _convert_sas_points_pdb_gz(points_pdb_gz: Path, points_csv: Path) -> int:
    """Convert P2Rank 2.5.1 visualization SAS points to a ranked CSV.

    P2Rank stores the pocket rank in the PDB residue-sequence field (columns
    23-26) and the predicted ligandability score in the B-factor field
    (columns 61-66). Points assigned to no pocket have rank 0 and are omitted.
    """
    points_csv.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    try:
        with gzip.open(points_pdb_gz, "rt", encoding="ascii", errors="replace") as source:
            with points_csv.open("w", encoding="utf-8", newline="") as target:
                writer = csv.writer(target)
                writer.writerow(("x", "y", "z", "score", "pocket"))
                for line in source:
                    if not line.startswith(("ATOM  ", "HETATM")) or len(line) < 66:
                        continue
                    try:
                        pocket = int(line[22:26].strip() or "0")
                        x = float(line[30:38])
                        y = float(line[38:46])
                        z = float(line[46:54])
                        score_text = line[60:66].strip()
                        score = float(score_text) if score_text else 0.0
                    except ValueError:
                        continue
                    if pocket <= 0 or not all(math.isfinite(value) for value in (x, y, z, score)):
                        continue
                    writer.writerow((f"{x:.3f}", f"{y:.3f}", f"{z:.3f}", f"{score:.4f}", pocket))
                    count += 1
    except (OSError, EOFError) as exc:
        points_csv.unlink(missing_ok=True)
        raise P2RankExecutionError(
            f"Could not read P2Rank SAS-points file {points_pdb_gz.name}: {exc}"
        ) from exc

    if count == 0:
        points_csv.unlink(missing_ok=True)
        raise P2RankExecutionError(
            "P2Rank produced a SAS-points PDB, but it contained no points assigned to a predicted pocket."
        )
    return count


def run_p2rank_prediction(
    input_file: str | Path,
    output_directory: str | Path,
    *,
    profile: str = "default",
    chains: str | None = None,
    max_pockets: int = 12,
    timeout_seconds: int = 900,
) -> tuple[Path, Path, str]:
    """Run local P2Rank and return prediction CSV, point CSV, and combined log."""
    if profile not in {"default", "alphafold"}:
        raise ValueError("P2Rank profile must be default or alphafold.")
    if isinstance(max_pockets, bool) or not isinstance(max_pockets, int) or not 1 <= max_pockets <= 25:
        raise ValueError("Maximum pockets must be an integer from 1 to 25.")
    root = _installed_root()
    _java_info()
    source = Path(input_file).resolve()
    outdir = Path(output_directory).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    prediction_file = outdir / f"{source.name}_predictions.csv"
    points_file = outdir / f"{source.name}_points.csv"
    log_file = outdir / "run.log"

    args = [
        "predict", "-f", str(source), "-o", str(outdir),
        "-pred_max_pockets", str(max_pockets), "-visualizations", "1",
    ]
    if profile == "alphafold":
        args.extend(["-c", "alphafold"])
    if chains:
        args.extend(["-chains", chains])

    try:
        if os.name == "nt":
            bash = _find_git_bash()
            cygpath = _find_cygpath(bash or "")
            if not bash or not cygpath:
                raise P2RankNotInstalledError("Git Bash and cygpath are required to run P2Rank on Windows.")
            bash_root = _to_git_bash_path(root, cygpath)
            bash_source = _to_git_bash_path(source, cygpath)
            bash_out = _to_git_bash_path(outdir, cygpath)
            # Paths and optional settings are passed as positional parameters;
            # no user-provided path, chain identifier, or profile is interpolated.
            script = (
                'cd "$1" || exit 20; '
                'args=(predict -f "$2" -o "$3" -export_points 1 '
                '-export_points_format csv -pred_max_pockets "$4" -visualizations 0); '
                'if [ "$5" = "alphafold" ]; then args+=(-c alphafold); fi; '
                'if [ -n "$6" ]; then args+=(-chains "$6"); fi; '
                'bash ./prank "${args[@]}"'
            )
            command = [
                bash, "-lc", script, "biotoolskit-dock",
                bash_root, bash_source, bash_out, str(max_pockets),
                profile, chains or "",
            ]
            shell = False
        else:
            prank = root / "prank"
            command = [str(prank), *args]
            shell = False
        completed = subprocess.run(
            command,
            cwd=str(root) if os.name != "nt" else None,
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
            check=False,
            shell=shell,
        )
    except subprocess.TimeoutExpired as exc:
        log_file.write_text(
            (exc.stdout or "") + "\n" + (exc.stderr or "") + "\nP2Rank timed out.\n",
            encoding="utf-8",
            errors="replace",
        )
        raise P2RankExecutionError(f"P2Rank exceeded the {timeout_seconds}-second time limit.") from exc
    except OSError as exc:
        raise P2RankExecutionError(f"Could not start P2Rank: {exc}") from exc

    log_file.write_text(
        (completed.stdout or "") + "\n" + (completed.stderr or ""),
        encoding="utf-8",
        errors="replace",
    )
    if completed.returncode != 0:
        tail = log_file.read_text(encoding="utf-8", errors="replace")[-1600:]
        raise P2RankExecutionError(
            f"P2Rank exited with code {completed.returncode}. {tail}"
        )
    if not prediction_file.is_file():
        candidates = list(outdir.rglob("*_predictions.csv"))
        if len(candidates) == 1:
            prediction_file = candidates[0]
        else:
            raise P2RankExecutionError(
                "P2Rank finished without a unique pocket-predictions CSV. Inspect the run log."
            )
    if not points_file.is_file():
        candidates = list(outdir.rglob("*_points.pdb.gz"))
        if len(candidates) != 1:
            raise P2RankExecutionError(
                "P2Rank finished without a unique visualizations/data/*_points.pdb.gz file. "
                "Check the P2Rank run log and confirm visualization output is enabled."
            )
        _convert_sas_points_pdb_gz(candidates[0], points_file)
    return prediction_file, points_file, str(log_file)
