from __future__ import annotations

import http.client
import json
import threading

import pytest

from biotoolskit_runner.api import (
    DEFAULT_ALLOWED_ORIGIN,
    create_local_server,
    validate_allowed_origin,
)

PAIR_CODE = "test-pairing-secret-which-is-long-enough"


@pytest.fixture
def api_server():
    server = create_local_server(
        allowed_origin=DEFAULT_ALLOWED_ORIGIN,
        pairing_code=PAIR_CODE,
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


def test_server_binds_only_to_ipv4_loopback(api_server):
    assert api_server.server_address[0] == "127.0.0.1"


def test_health_endpoint_is_read_only_and_sets_exact_cors_origin(api_server):
    status, payload, headers = request(api_server, "GET", "/v1/health")
    assert status == 200
    assert payload["status"] == "ready"
    assert payload["paired"] is False
    assert payload["job_submission_enabled"] is False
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
    assert payload["stage"] == "connectivity_only"
    assert payload["job_submission_enabled"] is False
    assert "dock" not in payload["operations"]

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
\n