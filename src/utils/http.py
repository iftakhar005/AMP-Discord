"""Polite HTTP client: rate limited, retrying, resumable-friendly.

These are other people's academic servers. Every request goes through here so
the rate limit cannot be bypassed by accident.
"""

from __future__ import annotations

import logging
import time
from typing import Any

import requests
from urllib3.util.ssl_ import create_urllib3_context

from .config import load_config

log = logging.getLogger(__name__)


class LegacyTLSAdapter(requests.adapters.HTTPAdapter):
    """Adapter that lowers the OpenSSL cipher security level for one host.

    Some academic servers (dbAMP's, as of 2026-08-16) offer only
    `AES128-GCM-SHA256` — a non-forward-secrecy RSA suite that OpenSSL 3.0
    refuses at its default SECLEVEL=2, producing a handshake failure that looks
    like the host is down. Browsers still accept it, which is why the site
    appears reachable by hand.

    This lowers the *cipher* security level only. Certificate verification and
    hostname checking stay on, so we are still confirming we are talking to the
    real host — we are only accepting an older cipher suite to get there.
    """

    def __init__(self, security_level: int = 1, **kwargs: Any) -> None:
        self._security_level = security_level
        super().__init__(**kwargs)

    def _context(self):
        ctx = create_urllib3_context(ciphers=f"DEFAULT@SECLEVEL={self._security_level}")
        ctx.options |= 0x4          # OP_LEGACY_SERVER_CONNECT
        return ctx

    def init_poolmanager(self, *args: Any, **kwargs: Any):
        kwargs["ssl_context"] = self._context()
        return super().init_poolmanager(*args, **kwargs)

    def proxy_manager_for(self, *args: Any, **kwargs: Any):
        kwargs["ssl_context"] = self._context()
        return super().proxy_manager_for(*args, **kwargs)


class PoliteSession:
    """A requests.Session with a floor on inter-request delay and bounded retries.

    Retries only on the transient status codes listed in config (`retry_on_status`)
    and on connection errors. A 404 is a real answer, not something to hammer.
    """

    def __init__(self, rate_limit_seconds: float,
                 tls_security_level: int | None = None) -> None:
        cfg = load_config()["http"]
        self.rate_limit = rate_limit_seconds
        self.timeout = cfg["timeout_seconds"]
        self.max_retries = cfg["max_retries"]
        self.backoff = cfg["backoff_factor"]
        self.retry_on = set(cfg["retry_on_status"])
        self._last_request_at = 0.0

        self.session = requests.Session()
        self.session.headers.update({"User-Agent": cfg["user_agent"]})
        if tls_security_level is not None:
            log.info("using OpenSSL SECLEVEL=%d for this source "
                     "(cert verification unchanged)", tls_security_level)
            self.session.mount("https://", LegacyTLSAdapter(tls_security_level))

    def _wait_turn(self) -> None:
        elapsed = time.monotonic() - self._last_request_at
        if elapsed < self.rate_limit:
            time.sleep(self.rate_limit - elapsed)
        self._last_request_at = time.monotonic()

    def get(self, url: str, **kwargs: Any) -> requests.Response:
        """GET with rate limiting and retry. Raises on final failure."""
        kwargs.setdefault("timeout", self.timeout)
        last_error: Exception | None = None

        for attempt in range(self.max_retries + 1):
            self._wait_turn()
            try:
                resp = self.session.get(url, **kwargs)
            except requests.RequestException as exc:
                last_error = exc
                log.warning("attempt %d/%d failed for %s: %s",
                            attempt + 1, self.max_retries + 1, url, exc)
            else:
                if resp.status_code not in self.retry_on:
                    resp.raise_for_status()
                    return resp
                last_error = requests.HTTPError(
                    f"{resp.status_code} for {url}", response=resp)
                log.warning("attempt %d/%d got HTTP %d for %s",
                            attempt + 1, self.max_retries + 1, resp.status_code, url)

            if attempt < self.max_retries:
                time.sleep(self.backoff * (2 ** attempt))

        raise RuntimeError(f"giving up on {url} after "
                           f"{self.max_retries + 1} attempts") from last_error

    def get_json(self, url: str, **kwargs: Any) -> Any:
        return self.get(url, **kwargs).json()

    def close(self) -> None:
        self.session.close()

    def __enter__(self) -> "PoliteSession":
        return self

    def __exit__(self, *exc_info: object) -> None:
        self.close()
