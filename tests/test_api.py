from __future__ import annotations

import base64
import http.client
import json
import threading
import time
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

from biotoolskit_runner.api import (
    DEFAULT_ALLOWED_ORIGIN,
    _parse_job_request,
    _parse_preparation_request,
    PAIRING_TTL_SECONDS,
    create_local_server,
    validate_allowed_origin,
)
from biotoolskit_runner.errors import DockingCancelledError
from biotoolskit_runner.jobs import DockingJobManager
from biotoolskit_runner.preparation_jobs import PreparationJobManager

PAIR_CODE = "test-pairing-secret-which-is-long-enough"


@pytest.fixture
def api_server(tmp_path):
    manager = DockingJobManager(root=tmp_path / "jobs")
    server = create_local_server(
        allowed_origin=DEFAULT_ALLOWED_ORIGIN,
        pairing_code=PAIR_CODE,
        job_manager=manager,
        preparation_manager=PreparationJobManager(root=tmp_path / "jobs"),
    )
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield server
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


def request(server, method, path, *, body=None, headers=None):
    connection = http.client.HTTPConnection("127.0.0.1", server.server_port, timeout=3)
    request_headers = {
        "Origin": DEFAULT_ALLOWED_ORIGIN,
        "Host": f"127.0.0.1:{server.server_port}",
    }
    request_headers.update(headers or {})
    encoded = None
    if body is not None:
        encoded = json.dumps(body).encode("utf-8")
        request_headers.setdefault("Content-Type", "application/json")
        request_headers.setdefault("Content-Length", str(len(encoded)))
    connection.request(method, path, body=encoded, headers=request_headers)
    response = connection.getresponse()
    payload = response.read()
    result = json.loads(payload.decode("utf-8")) if payload else None
    status = response.status
    response_headers = dict(response.getheaders())
    connection.close()
    return status, result, response_headers




def test_pairing_code_lifetime_is_ten_minutes():
    assert PAIRING_TTL_SECONDS == 600

def test_server_binds_only_to_ipv4_loopback(api_server):
    assert api_server.server_address[0] == "127.0.0.1"


def test_health_endpoint_is_read_only_and_sets_exact_cors_origin(api_server):
    status, payload, headers = request(api_server, "GET", "/v1/health")
    assert status == 200
    assert payload["status"] == "ready"
    assert payload["service"] == "BioToolsKit Dock"
    assert payload["paired"] is False
    assert payload["job_submission_enabled"] is True
    assert headers["Access-Control-Allow-Origin"] == DEFAULT_ALLOWED_ORIGIN
    assert headers["Cache-Control"] == "no-store"


def test_unapproved_origin_is_rejected_without_cors_access(api_server):
    status, payload, headers = request(
        api_server,
        "GET",
        "/v1/health",
        headers={"Origin": "https://attacker.example"},
    )
    assert status == 403
    assert payload["error"] == "origin_not_allowed"
    assert "Access-Control-Allow-Origin" not in headers


def test_unapproved_host_is_rejected(api_server):
    status, payload, _ = request(
        api_server,
        "GET",
        "/v1/health",
        headers={"Host": f"localhost:{api_server.server_port}"},
    )
    assert status == 403
    assert payload["error"] == "host_not_allowed"


def test_preflight_allows_only_expected_headers_and_methods(api_server):
    status, payload, headers = request(
        api_server,
        "OPTIONS",
        "/v1/pair",
        headers={
            "Access-Control-Request-Method": "POST",
            "Access-Control-Request-Headers": "content-type",
        },
    )
    assert status == 204
    assert payload is None
    assert headers["Access-Control-Allow-Origin"] == DEFAULT_ALLOWED_ORIGIN
    assert headers["Access-Control-Allow-Methods"] == "GET, POST, OPTIONS"

    status, payload, _ = request(
        api_server,
        "OPTIONS",
        "/v1/pair",
        headers={
            "Access-Control-Request-Method": "DELETE",
            "Access-Control-Request-Headers": "content-type",
        },
    )
    assert status == 403
    assert payload["error"] == "preflight_not_allowed"


def test_pairing_is_one_time_and_capabilities_require_bearer_token(api_server):
    status, payload, _ = request(api_server, "GET", "/v1/capabilities")
    assert status == 401
    assert payload["error"] == "pairing_required"

    status, payload, _ = request(api_server, "POST", "/v1/pair", body={"code": PAIR_CODE})
    assert status == 200
    assert payload["paired"] is True
    token = payload["token"]
    assert len(token) >= 40

    status, payload, _ = request(
        api_server,
        "GET",
        "/v1/capabilities",
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 200
    assert payload["stage"] == "job_execution_v1"
    assert payload["job_submission_enabled"] is True
    assert "submit_docking" in payload["operations"]
    assert isinstance(payload["resources"]["logical_cpu_count"], int)
    assert payload["resources"]["logical_cpu_count"] >= 1
    assert payload["resources"]["max_job_cpu"] == max(
        1, min(8, payload["resources"]["logical_cpu_count"])
    )

    status, payload, _ = request(api_server, "POST", "/v1/pair", body={"code": PAIR_CODE})
    assert status == 409
    assert payload["error"] == "already_paired_restart_runner_to_pair_again"


def test_pairing_attempts_are_limited(api_server):
    for _ in range(5):
        status, payload, _ = request(
            api_server,
            "POST",
            "/v1/pair",
            body={"code": "incorrect-pairing-code-value"},
        )
        assert status == 401
        assert payload["error"] == "invalid_pairing_code"

    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/pair",
        body={"code": PAIR_CODE},
    )
    assert status == 429
    assert payload["error"] == "pairing_attempt_limit_reached"


@pytest.mark.parametrize(
    "origin",
    [
        "https://example.org/path",
        "https://example.org?x=1",
        "https://user:pass@example.org",
        "*",
        "http://example.org",
        "file://localhost",
    ],
)
def test_rejects_unsafe_allowed_origins(origin):
    with pytest.raises(ValueError):
        validate_allowed_origin(origin)


@pytest.mark.parametrize(
    "origin",
    [
        "https://biotoolskit.github.io",
        "https://example.org:8443",
        "http://localhost:5173",
        "http://127.0.0.1:3000",
    ],
)
def test_accepts_exact_secure_or_local_development_origins(origin):
    assert validate_allowed_origin(origin) == origin


def test_pair_endpoint_rejects_extra_json_fields(api_server):
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/pair",
        body={"code": PAIR_CODE, "command": "whoami"},
    )
    assert status == 400
    assert payload["error"] == "body_must_contain_only_code"


def test_pairing_rejects_non_ascii_code_without_server_error(api_server):
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/pair",
        body={"code": "wrong-密碼-code-which-is-not-valid"},
    )
    assert status == 401
    assert payload["error"] == "invalid_pairing_code"


def test_capabilities_reject_non_ascii_bearer_token(api_server):
    status, payload, _ = request(
        api_server,
        "GET",
        "/v1/capabilities",
        headers={"Authorization": "Bearer bad-ÿ-token"},
    )
    assert status == 401
    assert payload["error"] == "pairing_required"


def test_pair_endpoint_limits_json_body_size(api_server):
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/pair",
        headers={
            "Content-Type": "application/json",
            "Content-Length": str(16 * 1024 + 1),
        },
    )
    assert status == 413
    assert payload["error"] == "request_body_too_large"

def test_pairing_rejects_unpaired_unicode_surrogate_without_server_error(api_server):
    # json.dumps(ensure_ascii=True) transports this as a JSON escape. json.loads
    # recreates the lone surrogate, which must be treated as an invalid code.
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/pair",
        body={"code": "\ud800"},
    )
    assert status == 401
    assert payload["error"] == "invalid_pairing_code"

def _pair_token(server):
    status, payload, _ = request(server, "POST", "/v1/pair", body={"code": PAIR_CODE})
    assert status == 200
    return payload["token"]


def _pdbqt_bytes(atom_name="C", x=1.0, y=2.0, z=3.0):
    return (
        f"ATOM      1 {atom_name:<4} LIG A   1    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     0.000 C\nEND\n"
    ).encode("utf-8")


def _job_body():
    return {
        "receptor_base64": base64.b64encode(_pdbqt_bytes("N")).decode("ascii"),
        "ligand_base64": base64.b64encode(_pdbqt_bytes("C")).decode("ascii"),
        "settings": {
            "center_x": 0.0, "center_y": 0.0, "center_z": 0.0,
            "size_x": 20.0, "size_y": 20.0, "size_z": 20.0,
            "cpu": 1, "exhaustiveness": 8, "num_modes": 9,
        },
    }


def _wait_for_job(server, token, job_id, expected_status, timeout=3):
    deadline = time.monotonic() + timeout
    while time.monotonic() < deadline:
        status, payload, _ = request(
            server, "GET", f"/v1/jobs/{job_id}",
            headers={"Authorization": f"Bearer {token}"},
        )
        assert status == 200
        if payload["status"] == expected_status:
            return payload
        time.sleep(0.02)
    raise AssertionError(f"Job did not reach state {expected_status!r}.")


def test_job_submission_requires_pairing(api_server):
    status, payload, _ = request(api_server, "POST", "/v1/jobs", body=_job_body())
    assert status == 401
    assert payload["error"] == "pairing_required"


def test_job_submission_validates_payload_and_docking_settings(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}

    invalid = _job_body()
    invalid["command"] = "whoami"
    status, payload, _ = request(api_server, "POST", "/v1/jobs", body=invalid, headers=headers)
    assert status == 400
    assert payload["error"] == "invalid_job_request"

    invalid = _job_body()
    invalid["settings"]["size_x"] = 500
    status, payload, _ = request(api_server, "POST", "/v1/jobs", body=invalid, headers=headers)
    assert status == 400
    assert "dimension" in payload["message"]

    invalid = _job_body()
    invalid["settings"]["center_z"] = 1000.01
    status, payload, _ = request(api_server, "POST", "/v1/jobs", body=invalid, headers=headers)
    assert status == 400
    assert "does not overlap the receptor" in payload["message"]


def test_job_parser_accepts_receptor_translated_beyond_old_absolute_limit():
    body = _job_body()
    body["receptor_base64"] = base64.b64encode(
        _pdbqt_bytes("N", x=1501.0, y=1502.0, z=1503.0)
    ).decode("ascii")
    body["settings"].update({
        "center_x": 1501.0, "center_y": 1502.0, "center_z": 1503.0,
    })

    receptor, ligand, settings = _parse_job_request(body)

    assert receptor
    assert ligand
    assert settings.center_x == 1501.0
    assert settings.center_z == 1503.0


def test_job_submit_status_and_artifact_download(api_server, tmp_path):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}

    def fake_run_vina(receptor, ligand, settings, **kwargs):
        run_directory = Path(kwargs["workdir"])
        run_directory.mkdir()
        (run_directory / "docked_poses.pdbqt").write_text("MODEL 1\nENDMDL\n", encoding="utf-8")
        (run_directory / "docked_poses.pdb").write_text("MODEL        1\nENDMDL\nEND\n", encoding="utf-8")
        (run_directory / "best_affinity_complex.pdb").write_text(
            "REMARK   Best-affinity receptor-ligand complex\n"
            "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00  0.00           C\n"
            "HETATM    2  C1  LIG Z   1       4.000   5.000   6.000  1.00  0.00           C\nEND\n",
            encoding="utf-8",
        )
        (run_directory / "vina.log").write_text("mock Vina output\n", encoding="utf-8")
        (run_directory / "runner.log").write_text("mock runner log\n", encoding="utf-8")
        (run_directory / "run.json").write_text('{"status":"completed"}', encoding="utf-8")
        return SimpleNamespace(
            vina_version="AutoDock Vina 1.2.7",
            affinities=(),
            elapsed_seconds=0.1,
        )

    with patch("biotoolskit_runner.jobs.run_vina", side_effect=fake_run_vina):
        status, payload, _ = request(api_server, "POST", "/v1/jobs", body=_job_body(), headers=headers)
        assert status == 202
        job_id = payload["job"]["job_id"]
        completed = _wait_for_job(api_server, token, job_id, "completed")

    assert completed["vina_version"] == "AutoDock Vina 1.2.7"
    assert "docked_poses.pdb" in completed["files"]
    assert "docked_poses.pdbqt" in completed["files"]
    assert "best_affinity_complex.pdb" in completed["files"]
    assert "run.json" not in completed["files"]

    connection = http.client.HTTPConnection("127.0.0.1", api_server.server_port, timeout=3)
    connection.request(
        "GET", f"/v1/jobs/{job_id}/files/docked_poses.pdb",
        headers={
            "Origin": DEFAULT_ALLOWED_ORIGIN,
            "Host": f"127.0.0.1:{api_server.server_port}",
            "Authorization": f"Bearer {token}",
        },
    )
    response = connection.getresponse()
    content = response.read()
    response_headers = dict(response.getheaders())
    connection.close()
    assert response.status == 200
    assert content.replace(b"\r\n", b"\n") == b"MODEL        1\nENDMDL\nEND\n"
    assert response_headers["Access-Control-Allow-Origin"] == DEFAULT_ALLOWED_ORIGIN
    assert response_headers["Content-Disposition"] == "attachment; filename=docked_poses.pdb"

    status, payload, _ = request(
        api_server, "GET", f"/v1/jobs/{job_id}/files/run.json", headers=headers
    )
    assert status == 404
    assert payload["error"] == "artifact_not_found"

    job_directory = api_server.job_manager.root / job_id
    assert job_directory.is_dir()
    status, payload, _ = request(
        api_server, "POST", f"/v1/jobs/{job_id}/cleanup", headers=headers
    )
    assert status == 200
    assert payload == {"job_id": job_id, "deleted": True}
    assert not job_directory.exists()


def test_active_job_can_be_cancelled_and_only_one_job_runs(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}
    started = threading.Event()

    def cancellable_fake_run(receptor, ligand, settings, **kwargs):
        started.set()
        (Path(kwargs["workdir"])).mkdir()
        cancel_event = kwargs["cancel_event"]
        assert cancel_event.wait(3)
        raise DockingCancelledError("mock cancellation")

    with patch("biotoolskit_runner.jobs.run_vina", side_effect=cancellable_fake_run):
        status, first, _ = request(api_server, "POST", "/v1/jobs", body=_job_body(), headers=headers)
        assert status == 202
        job_id = first["job"]["job_id"]
        assert started.wait(2)

        status, busy, _ = request(api_server, "POST", "/v1/jobs", body=_job_body(), headers=headers)
        assert status == 409
        assert busy["error"] == "runner_busy"

        status, cleanup_busy, _ = request(
            api_server, "POST", f"/v1/jobs/{job_id}/cleanup", headers=headers
        )
        assert status == 409
        assert cleanup_busy["error"] == "job_cannot_be_deleted"

        status, cancelled, _ = request(
            api_server, "POST", f"/v1/jobs/{job_id}/cancel", headers=headers
        )
        assert status == 202
        assert cancelled["job"]["status"] == "running"
        final = _wait_for_job(api_server, token, job_id, "cancelled")

    assert final["status"] == "cancelled"
    assert final["error"] is None


def test_job_status_requires_bearer_token_and_rejects_unknown_id(api_server):
    status, payload, _ = request(api_server, "GET", "/v1/jobs/" + "a" * 32)
    assert status == 401
    assert payload["error"] == "pairing_required"

    token = _pair_token(api_server)
    status, payload, _ = request(
        api_server, "GET", "/v1/jobs/" + "a" * 32,
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 404
    assert payload["error"] == "job_not_found"



def test_preparation_endpoints_require_pairing(api_server):
    body = {
        "structure_type": "receptor",
        "input_format": "pdb",
        "file_base64": base64.b64encode(b"ATOM\n").decode("ascii"),
    }
    status, payload, _ = request(api_server, "POST", "/v1/preparations", body=body)
    assert status == 401
    assert payload["error"] == "pairing_required"


def test_capabilities_probes_structure_tools_once(monkeypatch, api_server):
    token = _pair_token(api_server)
    calls = []
    structure_tools = {
        "worker_available": True,
        "worker_python": "test-python",
        "pdbfixer_version": "1.0",
        "openmm_version": "8.0",
        "molscrub_version": "0.3",
        "receptor_repair_enabled": True,
        "ligand_state_enumeration_enabled": True,
        "setup_instructions": "test setup",
    }

    def fake_structure_tools_status():
        calls.append(True)
        return structure_tools

    monkeypatch.setattr("biotoolskit_runner.api.structure_tools_status", fake_structure_tools_status)
    monkeypatch.setattr(
        "biotoolskit_runner.api._p2rank_capability",
        lambda: {"installed": False, "reason": "not installed", "version": None},
    )
    status, payload, _ = request(
        api_server,
        "GET",
        "/v1/capabilities",
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 200
    assert calls == [True]
    assert payload["structure_tools"] == structure_tools
    assert payload["preparation"]["pH_enumeration"] is True


def test_capabilities_advertise_supported_preparation_formats(api_server):
    token = _pair_token(api_server)
    status, payload, _ = request(
        api_server,
        "GET",
        "/v1/capabilities",
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 200
    assert "inspect_structure" in payload["operations"]
    assert "enumerate_ligand_states" in payload["operations"]
    assert "prepare_receptor" in payload["operations"]
    assert "prepare_ligand" in payload["operations"]
    assert payload["preparation"]["inspection_formats"]["receptor"] == ["pdb", "cif", "mmcif"]
    assert payload["preparation"]["inspection_formats"]["ligand"] == ["sdf", "mol2", "pdb", "smiles"]
    assert payload["preparation"]["receptor_formats"] == ["pdb", "cif", "mmcif"]
    assert payload["preparation"]["ligand_file_formats"] == ["sdf", "mol2", "pdb"]
    assert payload["preparation"]["ligand_text_formats"] == ["smiles"]
    assert payload["preparation"]["pocket_prediction"] is False


def test_preparation_api_rejects_unsupported_formats_and_extra_fields(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}
    body = {
        "structure_type": "receptor",
        "input_format": "xyz",
        "file_base64": base64.b64encode(b"data").decode("ascii"),
    }
    status, payload, _ = request(api_server, "POST", "/v1/preparations", body=body, headers=headers)
    assert status == 400
    assert "PDB and mmCIF" in payload["message"]

    body = {
        "structure_type": "receptor",
        "input_format": "pdb",
        "file_base64": base64.b64encode(b"data").decode("ascii"),
        "path": "C:\\\\Users\\\\someone\\\\secret.pdb",
    }
    status, payload, _ = request(api_server, "POST", "/v1/preparations", body=body, headers=headers)
    assert status == 400
    assert payload["error"] == "invalid_preparation_request"


def test_receptor_preparation_api_job_download_and_cleanup(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}
    pdb_bytes = (
        b"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\\n"
        b"END\\n"
    )

    def fake_prepare_receptor(data, filename, input_format, output_directory, options, meeko_parser):
        output_dir = Path(output_directory)
        output = output_dir / "prepared_receptor.pdbqt"
        cleaned = output_dir / "cleaned_receptor.pdb"
        report = output.with_suffix(".prepare.json")
        log = output.with_suffix(".prepare.log")
        metadata = output.with_name(output.stem + ".meeko.json")
        cleaning_report = output_dir / "receptor_cleaning_report.json"
        repair_report = output_dir / "receptor_repair.json"
        output.write_text("ATOM receptor\nEND\n", encoding="utf-8")
        cleaned.write_text("ATOM cleaned\nEND\n", encoding="utf-8")
        report.write_text('{"status":"completed"}', encoding="utf-8")
        log.write_text("mock receptor preparation", encoding="utf-8")
        metadata.write_text('{"test":true}', encoding="utf-8")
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

    body = {
        "structure_type": "receptor",
        "input_format": "pdb",
        "file_base64": base64.b64encode(pdb_bytes).decode("ascii"),
        "parser": "auto",
    }
    with patch("biotoolskit_runner.preparation_jobs.prepare_guided_receptor", side_effect=fake_prepare_receptor):
        status, payload, _ = request(
            api_server, "POST", "/v1/preparations", body=body, headers=headers
        )
        assert status == 202
        preparation_id = payload["preparation"]["preparation_id"]

        deadline = time.monotonic() + 3
        while time.monotonic() < deadline:
            status, completed, _ = request(
                api_server, "GET", f"/v1/preparations/{preparation_id}", headers=headers
            )
            assert status == 200
            if completed["status"] in {"completed", "failed"}:
                break
            time.sleep(0.02)

    assert completed["status"] == "completed"
    assert "prepared_receptor.pdbqt" in completed["files"]

    connection = http.client.HTTPConnection("127.0.0.1", api_server.server_port, timeout=3)
    connection.request(
        "GET",
        f"/v1/preparations/{preparation_id}/files/prepared_receptor.pdbqt",
        headers={
            "Origin": DEFAULT_ALLOWED_ORIGIN,
            "Host": f"127.0.0.1:{api_server.server_port}",
            "Authorization": f"Bearer {token}",
        },
    )
    response = connection.getresponse()
    content = response.read()
    connection.close()
    assert response.status == 200
    assert content.replace(b"\r\n", b"\n") == b"ATOM receptor\nEND\n"

    status, cleaned, _ = request(
        api_server,
        "POST",
        f"/v1/preparations/{preparation_id}/cleanup",
        headers=headers,
    )
    assert status == 200
    assert cleaned == {"preparation_id": preparation_id, "deleted": True}


def test_ligand_sdf_preparation_api_returns_prepared_pdbqt_and_report(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}
    sdf_bytes = (
        b"ethanol test sdf\n  RDKit\n\n"
        b"  0  0  0  0  0  0            999 V2000\n"
        b"M  END\n$$$$\n"
    )

    def fake_prepare_ligand(input_file, output_file, **kwargs):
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

    body = {
        "structure_type": "ligand",
        "input_format": "sdf",
        "file_base64": base64.b64encode(sdf_bytes).decode("ascii"),
        "seed": 2026,
        "optimize": True,
    }
    with patch("biotoolskit_runner.preparation_jobs.prepare_ligand_from_file", side_effect=fake_prepare_ligand):
        status, payload, _ = request(
            api_server, "POST", "/v1/preparations", body=body, headers=headers
        )
        assert status == 202
        preparation_id = payload["preparation"]["preparation_id"]

        deadline = time.monotonic() + 3
        while time.monotonic() < deadline:
            status, completed, _ = request(
                api_server, "GET", f"/v1/preparations/{preparation_id}", headers=headers
            )
            assert status == 200
            if completed["status"] in {"completed", "failed"}:
                break
            time.sleep(0.02)

    assert completed["status"] == "completed"
    assert completed["result"]["output_file"] == "prepared_ligand.pdbqt"
    assert "prepared_ligand.normalized.sdf" in completed["files"]


def test_pocket_prediction_endpoint_requires_pairing(api_server):
    body = {
        "input_format": "pdb",
        "file_base64": base64.b64encode(b"ATOM test\\n").decode("ascii"),
    }
    status, payload, _ = request(api_server, "POST", "/v1/pockets", body=body)
    assert status == 401
    assert payload["error"] == "pairing_required"


def test_capabilities_advertise_optional_local_p2rank(monkeypatch, api_server):
    monkeypatch.setattr(
        "biotoolskit_runner.api._p2rank_capability",
        lambda: {"installed": True, "version": "2.5.1", "java_major": 17, "directory": "local"},
    )
    token = _pair_token(api_server)
    status, payload, _ = request(
        api_server,
        "GET",
        "/v1/capabilities",
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 200
    assert payload["stage"] == "job_execution_v1"
    assert payload["pocket_prediction_enabled"] is True
    assert payload["pocket_prediction"]["version"] == "2.5.1"
    assert "predict_pockets" in payload["operations"]


def test_pocket_prediction_api_rejects_unsupported_formats_and_extra_paths(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}
    body = {
        "input_format": "bcif",
        "file_base64": base64.b64encode(b"not used").decode("ascii"),
    }
    status, payload, _ = request(api_server, "POST", "/v1/pockets", body=body, headers=headers)
    assert status == 400
    assert "PDB or mmCIF" in payload["message"]

    body = {
        "input_format": "pdb",
        "file_base64": base64.b64encode(b"ATOM test\\n").decode("ascii"),
        "path": "C:\\\\Users\\\\private\\\\protein.pdb",
    }
    status, payload, _ = request(api_server, "POST", "/v1/pockets", body=body, headers=headers)
    assert status == 400
    assert payload["error"] == "invalid_pocket_request"


def test_pocket_prediction_api_runs_locally_returns_boxes_and_cleans_up(api_server):
    token = _pair_token(api_server)
    headers = {"Authorization": f"Bearer {token}"}
    pdb_bytes = (
        b"ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 20.00           C\n"
        b"END\n"
    )
    predictions_text = (
        "name,rank,score,probability,sas_points,surf_atoms,center_x,center_y,center_z,residue_ids,surf_atom_ids\n"
        "pocket1,1,8.4,0.82,100,25,10,20,30,A_10 A_11,1 2\n"
    )
    points_text = (
        "x,y,z,score,pocket\n"
        "4,14,24,0.9,1\n"
        "16,26,36,0.7,1\n"
    )

    def fake_p2rank(input_file, output_directory, **kwargs):
        output = Path(output_directory)
        output.mkdir(parents=True, exist_ok=True)
        predictions = output / f"{Path(input_file).name}_predictions.csv"
        points = output / f"{Path(input_file).name}_points.csv"
        log = output / "run.log"
        predictions.write_text(predictions_text, encoding="utf-8")
        points.write_text(points_text, encoding="utf-8")
        log.write_text("mock P2Rank run", encoding="utf-8")
        return predictions, points, str(log)

    body = {
        "input_format": "pdb",
        "file_base64": base64.b64encode(pdb_bytes).decode("ascii"),
        "profile": "alphafold",
        "chains": "A",
        "max_pockets": 8,
        "margin": 6.0,
    }
    with (
        patch("biotoolskit_runner.pocket_jobs.check_p2rank", return_value={"installed": True}),
        patch("biotoolskit_runner.pocket_jobs.run_p2rank_prediction", side_effect=fake_p2rank),
    ):
        status, payload, _ = request(
            api_server, "POST", "/v1/pockets", body=body, headers=headers
        )
        assert status == 202
        pocket_id = payload["pocket_prediction"]["pocket_prediction_id"]

        deadline = time.monotonic() + 3
        while time.monotonic() < deadline:
            status, completed, _ = request(
                api_server, "GET", f"/v1/pockets/{pocket_id}", headers=headers
            )
            assert status == 200
            if completed["status"] in {"completed", "failed"}:
                break
            time.sleep(0.02)

    assert completed["status"] == "completed", completed.get("error")
    assert completed["profile"] == "alphafold"
    assert completed["pockets"][0]["rank"] == 1
    assert completed["pockets"][0]["box"]["valid_for_vina"] is True
    assert completed["pockets"][0]["box"]["size_x"] == 24.0

    connection = http.client.HTTPConnection("127.0.0.1", api_server.server_port, timeout=3)
    connection.request(
        "GET",
        f"/v1/pockets/{pocket_id}/files/pockets.csv",
        headers={
            "Origin": DEFAULT_ALLOWED_ORIGIN,
            "Host": f"127.0.0.1:{api_server.server_port}",
            "Authorization": f"Bearer {token}",
        },
    )
    response = connection.getresponse()
    content = response.read()
    connection.close()
    assert response.status == 200
    assert b"pocket1" in content

    status, cleaned, _ = request(
        api_server, "POST", f"/v1/pockets/{pocket_id}/cleanup", headers=headers
    )
    assert status == 200
    assert cleaned == {"pocket_prediction_id": pocket_id, "deleted": True}


def test_structure_inspection_endpoint_requires_pairing(api_server):
    body = {
        "structure_type": "ligand",
        "input_format": "smiles",
        "smiles": "CCO",
    }
    status, payload, _ = request(api_server, "POST", "/v1/structures/inspect", body=body)
    assert status == 401
    assert payload["error"] == "pairing_required"


def test_structure_inspection_endpoint_inspects_ligand_smiles_locally(api_server):
    pytest.importorskip("rdkit")
    token = _pair_token(api_server)
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/structures/inspect",
        body={
            "structure_type": "ligand",
            "input_format": "smiles",
            "filename": "ethanol",
            "smiles": "CCO",
        },
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 200
    inspection = payload["inspection"]
    assert inspection["structure_type"] == "ligand"
    assert inspection["molecular_formula"] == "C2H6O"
    assert inspection["heavy_atom_count"] == 3
    assert inspection["assessment"]["structure_modified"] is False


def test_structure_inspection_endpoint_inspects_original_pdb_without_modifying_it(api_server):
    pytest.importorskip("gemmi")
    token = _pair_token(api_server)
    pdb = (
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 20.00           N  \n"
        "ATOM      2  CA  ALA A   1       1.000   0.000   0.000  1.00 20.00           C  \n"
        "ATOM      3  C   ALA A   1       2.000   0.000   0.000  1.00 20.00           C  \n"
        "ATOM      4  O   ALA A   1       3.000   0.000   0.000  1.00 20.00           O  \n"
        "TER\nEND\n"
    ).encode("ascii")
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/structures/inspect",
        body={
            "structure_type": "receptor",
            "input_format": "pdb",
            "filename": "receptor.pdb",
            "file_base64": base64.b64encode(pdb).decode("ascii"),
        },
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 200
    inspection = payload["inspection"]
    assert inspection["structure_type"] == "receptor"
    assert inspection["input_format"] == "pdb"
    assert inspection["filename"] == "receptor.pdb"
    assert inspection["summary"]["polymer_residue_count"] == 1
    assert inspection["assessment"]["structure_modified"] is False


def test_structure_inspection_endpoint_rejects_extra_fields(api_server):
    token = _pair_token(api_server)
    status, payload, _ = request(
        api_server,
        "POST",
        "/v1/structures/inspect",
        body={
            "structure_type": "ligand",
            "input_format": "smiles",
            "smiles": "CCO",
            "local_path": "C:/should/not/be/accepted.sdf",
        },
        headers={"Authorization": f"Bearer {token}"},
    )
    assert status == 400
    assert payload["error"] == "invalid_structure_inspection_request"


@pytest.mark.parametrize(
    ("input_format", "filename", "payload_bytes"),
    [
        ("pdb", "ligand.pdb", b"HETATM ligand\\n"),
        ("mol2", "ligand.mol2", b"@<TRIPOS>MOLECULE\\nligand\\n"),
        ("sdf", "ligand.sdf", b"ligand\\n"),
    ],
)
def test_preparation_parser_accepts_supported_ligand_file_formats(
    input_format: str, filename: str, payload_bytes: bytes
):
    parsed = _parse_preparation_request({
        "structure_type": "ligand",
        "input_format": input_format,
        "filename": filename,
        "file_base64": base64.b64encode(payload_bytes).decode("ascii"),
    })
    assert parsed["structure_type"] == "ligand"
    assert parsed["input_format"] == input_format
    assert parsed["filename"] == filename
    assert parsed["data"] == payload_bytes


def test_preparation_parser_rejects_mismatched_ligand_extension():
    with pytest.raises(ValueError, match="valid .mol2"):
        _parse_preparation_request({
            "structure_type": "ligand",
            "input_format": "mol2",
            "filename": "ligand.pdb",
            "file_base64": base64.b64encode(b"@<TRIPOS>MOLECULE\\nligand\\n").decode("ascii"),
        })
