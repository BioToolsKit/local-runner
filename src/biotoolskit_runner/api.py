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
from .jobs import MAX_JOB_TIMEOUT_SECONDS, DockingJobManager, JobArtifactNotFoundError, JobBusyError, JobConflictError, JobNotFoundError
from .vina import DockingSettings, _validate_settings

DEFAULT_ALLOWED_ORIGIN = "https://biotoolskit.github.io"
MAX_JSON_BYTES = 16 * 1024
MAX_JOB_JSON_BYTES = 24 * 1024 * 1024
PAIRING_TTL_SECONDS = 300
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
        super().__init__(("127.0.0.1", port), _RequestHandler)

    @property
    def pairing_code_for_display(self) -> str | None:
        """Return the one-time code for initial terminal display only."""
        with self._state_lock:
            return self._pairing_code


class _RequestHandler(BaseHTTPRequestHandler):
    server: LocalRunnerHTTPServer
    protocol_version = "HTTP/1.1"
    server_version = "BioToolsKitLocalRunner"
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
        if self.path == "/v1/health":
            with self.server._state_lock:
                paired = self.server._auth_token is not None
            self._send_json(200, {
                "service": "BioToolsKit Local Runner",
                "api_version": 1,
                "runner_version": __version__,
                "status": "ready",
                "paired": paired,
                "job_submission_enabled": False,
            })
            return
        if self.path == "/v1/capabilities":
            if not self._authorized():
                return
            self._send_json(200, {
                "api_version": 1,
                "runner_version": __version__,
                "stage": "connectivity_only",
                "operations": ["health", "pair", "capabilities"],
                "job_submission_enabled": False,
                "message": "Scientific job submission is not enabled in this API milestone.",
            })
            return
        self._send_json(404, {"error": "not_found"})

    def do_POST(self) -> None:
        if not self._validate_host_and_origin():
            return
        if self.path != "/v1/pair":
            self._send_json(404, {"error": "not_found"})
            return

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


def create_local_server(
    *,
    allowed_origin: str = DEFAULT_ALLOWED_ORIGIN,
    port: int = 0,
    pairing_code: str | None = None,
) -> LocalRunnerHTTPServer:
    """Create (but do not start) a loopback-only API server."""
    return LocalRunnerHTTPServer(
        allowed_origin=allowed_origin,
        port=port,
        pairing_code=pairing_code,
    )


def serve_local_api(
    *,
    allowed_origin: str = DEFAULT_ALLOWED_ORIGIN,
    port: int = 0,
) -> None:
    """Run the local API until interrupted by the user."""
    server = create_local_server(allowed_origin=allowed_origin, port=port)
    print("BioToolsKit Local Runner API")
    print(f"Listening: http://127.0.0.1:{server.server_port}")
    print(f"Allowed website origin: {server.allowed_origin}")
    print(f"One-time pairing code (valid for {PAIRING_TTL_SECONDS // 60} minutes):")
    print(server.pairing_code_for_display)
    print("Press Ctrl+C to stop. Scientific job submission is not enabled yet.", flush=True)
    try:
        server.serve_forever(poll_interval=0.25)
    except KeyboardInterrupt:
        print("\nStopping BioToolsKit Local Runner API.")
    finally:
        server.server_close()
