from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from biotoolskit_runner import vina
from biotoolskit_runner import vina_installer


class FakeResponse:
    def __init__(self, payload: bytes, url: str):
        self.payload = payload
        self.url = url

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def geturl(self):
        return self.url

    def read(self, limit=-1):
        return self.payload if limit < 0 else self.payload[:limit]


def valid_pe_bytes() -> bytes:
    data = bytearray(1024)
    data[:2] = bytes.fromhex("4d5a")
    data[0x3C:0x40] = (0x80).to_bytes(4, byteorder="little")
    data[0x80:0x84] = bytes.fromhex("50450000")
    data[0x84:0x86] = (0x8664).to_bytes(2, byteorder="little")
    return bytes(data)


def release_payload(asset_bytes: bytes) -> bytes:
    asset = {
        "name": vina_installer.EXPECTED_ASSET_NAME,
        "browser_download_url": vina_installer.EXPECTED_ASSET_URL,
        "size": len(asset_bytes),
        "digest": None,
    }
    return json.dumps({
        "tag_name": vina_installer.RELEASE_TAG,
        "draft": False,
        "prerelease": False,
        "assets": [asset],
    }).encode("utf-8")


def fake_version_run(command, **kwargs):
    return subprocess.CompletedProcess(
        command, 0, "AutoDock Vina v1.2.7\n", ""
    )


def mock_windows(monkeypatch, tmp_path: Path):
    monkeypatch.setattr(vina_installer.platform, "system", lambda: "Windows")
    monkeypatch.setattr(vina_installer.platform, "machine", lambda: "AMD64")
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "LocalAppData"))


def test_installs_official_vina_release_and_checks_version(monkeypatch, tmp_path: Path):
    mock_windows(monkeypatch, tmp_path)
    binary_bytes = valid_pe_bytes()
    api_response = FakeResponse(
        release_payload(binary_bytes), vina_installer.RELEASE_API_URL
    )
    asset_response = FakeResponse(
        binary_bytes, vina_installer.EXPECTED_ASSET_URL
    )
    calls = iter([api_response, asset_response])
    monkeypatch.setattr(
        vina_installer, "urlopen", lambda request, timeout: next(calls)
    )
    monkeypatch.setattr(vina_installer.subprocess, "run", fake_version_run)

    result = vina_installer.install_vina()

    assert result.downloaded is True
    assert "1.2.7" in result.version
    assert result.executable == (
        tmp_path / "LocalAppData" / "BioToolsKit" / "tools"
        / "AutoDock-Vina" / "1.2.7" / "vina.exe"
    )
    assert result.executable.read_bytes() == binary_bytes
    assert result.sha256 == hashlib.sha256(binary_bytes).hexdigest()


def test_rejects_non_x64_pe_download():
    data = bytearray(valid_pe_bytes())
    data[0x84:0x86] = (0x014C).to_bytes(2, byteorder="little")
    try:
        vina_installer._validate_windows_x64_pe(bytes(data))
    except ValueError as exc:
        assert "64-bit x86 (AMD64) is required" in str(exc)
    else:
        raise AssertionError("Expected x86 PE rejection")


def test_existing_valid_vina_is_not_downloaded_again(monkeypatch, tmp_path: Path):
    mock_windows(monkeypatch, tmp_path)
    install_dir = tmp_path / "managed-vina"
    install_dir.mkdir()
    executable = install_dir / "vina.exe"
    executable.write_bytes(valid_pe_bytes())
    monkeypatch.setattr(vina_installer.subprocess, "run", fake_version_run)

    def unexpected_download(*args, **kwargs):
        raise AssertionError("Existing verified Vina should not be downloaded again")

    monkeypatch.setattr(vina_installer, "urlopen", unexpected_download)
    result = vina_installer.install_vina(install_dir)

    assert result.downloaded is False
    assert result.executable == executable


def test_rejects_download_with_wrong_asset_size(monkeypatch, tmp_path: Path):
    mock_windows(monkeypatch, tmp_path)
    api_asset_bytes = b"MZ" + b"\x00" * 20
    release = json.loads(release_payload(api_asset_bytes).decode("utf-8"))
    release["assets"][0]["size"] = len(api_asset_bytes) + 1
    api_response = FakeResponse(
        json.dumps(release).encode("utf-8"), vina_installer.RELEASE_API_URL
    )
    asset_response = FakeResponse(
        api_asset_bytes, vina_installer.EXPECTED_ASSET_URL
    )
    calls = iter([api_response, asset_response])
    monkeypatch.setattr(
        vina_installer, "urlopen", lambda request, timeout: next(calls)
    )

    try:
        vina_installer.install_vina(tmp_path / "target")
    except ValueError as exc:
        assert "size mismatch" in str(exc)
    else:
        raise AssertionError("Expected a size validation error")


def test_runner_discovers_default_managed_windows_vina(monkeypatch, tmp_path: Path):
    monkeypatch.setattr(vina.platform, "system", lambda: "Windows")
    monkeypatch.setattr(vina.shutil, "which", lambda command: None)
    monkeypatch.delenv("BIOTOOLSKIT_VINA_BIN", raising=False)
    monkeypatch.setenv("LOCALAPPDATA", str(tmp_path / "LocalAppData"))
    executable = vina_installer.default_vina_path()
    executable.parent.mkdir(parents=True)
    executable.write_bytes(b"MZ" + b"mock executable")

    assert vina.resolve_vina_binary() == str(executable.resolve())
