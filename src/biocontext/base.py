"""Base adapter and caching abstractions for biological data sources."""

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Any, Collection, Dict, Optional, TypeVar
import asyncio
import json
import os
import sqlite3
import time
from pathlib import Path

import httpx
from pydantic import BaseModel

from biocontext.logging import get_logger
from biocontext.provenance import SourceProvenance, utc_now

logger = get_logger("base")

ModelT = TypeVar("ModelT", bound=BaseModel)


class UpstreamError(RuntimeError):
    """An upstream database could not be queried.

    Raised instead of returning an empty result, so callers can tell "the source
    has no data" apart from "the source did not answer".
    """

    def __init__(self, source: str, detail: str):
        super().__init__(f"{source} unavailable: {detail}")
        self.source = source
        self.detail = detail


DEFAULT_CACHE_PATH = ".cache/biocontext.db"
DEFAULT_TTL_SEC = 7 * 86400
# Publication lists and citation counts change daily, unlike identifiers and ontologies
LITERATURE_TTL_SEC = 86400


class SQLiteCache:
    """Persistent SQLite key-value cache with optional TTL.

    The file is db_path if given, else the BIOCONTEXT_CACHE_PATH environment
    variable, else .cache/biocontext.db under the working directory.
    """

    def __init__(self, db_path: Optional[str] = None, default_ttl_sec: int = DEFAULT_TTL_SEC):
        self.db_path = Path(db_path or os.environ.get("BIOCONTEXT_CACHE_PATH") or DEFAULT_CACHE_PATH)
        self.db_path.parent.mkdir(parents=True, exist_ok=True)
        self.default_ttl_sec = default_ttl_sec
        self._init_db()

    def _init_db(self) -> None:
        with sqlite3.connect(self.db_path) as conn:
            conn.execute(
                """
                CREATE TABLE IF NOT EXISTS cache_store (
                    namespace TEXT NOT NULL,
                    cache_key TEXT NOT NULL,
                    data_json TEXT NOT NULL,
                    created_at REAL NOT NULL,
                    expires_at REAL NOT NULL,
                    PRIMARY KEY (namespace, cache_key)
                )
                """
            )
            conn.commit()

    def get(self, namespace: str, key: str) -> Optional[Dict[str, Any]]:
        now = time.time()
        with sqlite3.connect(self.db_path) as conn:
            cursor = conn.cursor()
            cursor.execute(
                "SELECT data_json, expires_at FROM cache_store WHERE namespace = ? AND cache_key = ?",
                (namespace, key)
            )
            row = cursor.fetchone()
            if not row:
                return None
            data_json, expires_at = row
            if now > expires_at:
                cursor.execute(
                    "DELETE FROM cache_store WHERE namespace = ? AND cache_key = ?",
                    (namespace, key)
                )
                conn.commit()
                return None
            return json.loads(data_json)

    def set(self, namespace: str, key: str, value: Dict[str, Any], ttl_sec: Optional[int] = None) -> None:
        ttl = ttl_sec if ttl_sec is not None else self.default_ttl_sec
        now = time.time()
        expires_at = now + ttl
        data_json = json.dumps(value)
        with sqlite3.connect(self.db_path) as conn:
            conn.execute(
                """
                INSERT OR REPLACE INTO cache_store (namespace, cache_key, data_json, created_at, expires_at)
                VALUES (?, ?, ?, ?, ?)
                """,
                (namespace, key, data_json, now, expires_at)
            )
    def clear(self) -> int:
        """Purge all entries from cache store and return number of deleted rows."""
        with sqlite3.connect(self.db_path) as conn:
            cursor = conn.cursor()
            cursor.execute("SELECT COUNT(*) FROM cache_store")
            count = cursor.fetchone()[0]
            cursor.execute("DELETE FROM cache_store")
            conn.commit()
            return count

    def stats(self) -> Dict[str, Any]:
        """Return cache store item counts and namespace distribution."""
        with sqlite3.connect(self.db_path) as conn:
            cursor = conn.cursor()
            cursor.execute("SELECT COUNT(*) FROM cache_store")
            total = cursor.fetchone()[0]
            cursor.execute("SELECT namespace, COUNT(*) FROM cache_store GROUP BY namespace")
            by_ns = dict(cursor.fetchall())
            return {"total_entries": total, "by_namespace": by_ns, "db_path": str(self.db_path)}


class AsyncRateLimiter:
    """Token-bucket async rate limiter preventing HTTP 429 penalties."""

    def __init__(self, requests_per_second: float):
        self.rate = requests_per_second
        self.interval = 1.0 / requests_per_second if requests_per_second > 0 else 0.0
        self.lock = asyncio.Lock()
        self.last_request_time = 0.0

    async def acquire(self) -> None:
        if self.rate <= 0:
            return
        async with self.lock:
            now = asyncio.get_event_loop().time()
            elapsed = now - self.last_request_time
            if elapsed < self.interval:
                await asyncio.sleep(self.interval - elapsed)
            self.last_request_time = asyncio.get_event_loop().time()


RETRYABLE_STATUS = frozenset({408, 429, 500, 502, 503, 504})
RETRY_BACKOFF_SEC = 0.8

CONNECT_TIMEOUT_SEC = 10.0
# Limit for one attempt as a whole. The timeout of an adapter only limits the wait for the next data.
REQUEST_TIMEOUT_SEC = 30.0
MAX_BODY_BYTES = 8 * 1024 * 1024


class _BodyTooLarge(Exception):
    """A response exceeded MAX_BODY_BYTES."""


async def _read_body(resp: httpx.Response) -> bytes:
    """Read a streamed response, giving up as soon as its decompressed size exceeds MAX_BODY_BYTES."""
    body = bytearray()
    async for chunk in resp.aiter_bytes():
        body += chunk
        if len(body) > MAX_BODY_BYTES:
            raise _BodyTooLarge
    return bytes(body)


# Part of every adapter cache key: change it when stored records lack fields that new ones have
CACHE_FORMAT = "f2"

VERSION_TTL_SEC = 3600
VERSION_FAILURE_TTL_SEC = 300
VERSION_TIMEOUT_SEC = 5.0


@dataclass(frozen=True)
class SourceResponse:
    """Answer of a source, with the time it was retrieved and the release it came from."""

    data: Any
    retrieved_at: str
    source_version: Optional[str] = None


class BaseBioAdapter(ABC):
    """Abstract Base Class for external biological resource adapters.

    Data passes through three steps:
        fetch              request the source and note the time and the release
        normalize          validate a raw record and turn it into a BioContext model
        attach_provenance  record on the model where it came from
    The model is cached with its provenance, so retrieved_at survives cache reads.
    """

    CACHE_NAMESPACE: str
    LICENCE: Optional[str] = None
    # Endpoint that states the current release, for sources whose answers do not include it
    VERSION_URL: Optional[str] = None

    def __init__(self, name: str, cache: Optional[SQLiteCache] = None):
        self.name = name
        self.cache = cache or SQLiteCache()
        self.headers: Dict[str, str] = {}
        self.rate_limiter: Optional[AsyncRateLimiter] = None

    async def _request_json(
        self,
        url: str,
        *,
        params: Optional[Dict[str, Any]] = None,
        json_body: Optional[Dict[str, Any]] = None,
        timeout: float = 15.0,
        attempts: int = 3,
        not_found: Collection[int] = (400, 404),
        response_headers: Optional[Dict[str, str]] = None,
    ) -> Optional[Any]:
        """Request JSON from the upstream source, retrying transient failures.

        Sends a POST when json_body is given, otherwise a GET. Returns None when the
        status is in not_found. Raises UpstreamError when the source stays
        unreachable, keeps failing, or rejects the request. The headers of a successful
        response are added to response_headers when it is given, with lower-case names.

        Each attempt is limited to CONNECT_TIMEOUT_SEC for connecting, timeout for every wait
        for data, REQUEST_TIMEOUT_SEC in total, and MAX_BODY_BYTES of response body.
        """
        method = "GET" if json_body is None else "POST"
        detail = "no attempt made"
        for attempt in range(1, attempts + 1):
            if self.rate_limiter:
                await self.rate_limiter.acquire()
            try:
                async with (
                    asyncio.timeout(REQUEST_TIMEOUT_SEC),
                    httpx.AsyncClient(timeout=httpx.Timeout(timeout, connect=CONNECT_TIMEOUT_SEC)) as client,
                    client.stream(method, url, params=params, json=json_body, headers=self.headers) as resp,
                ):
                    body = await _read_body(resp) if resp.status_code == 200 else b""
                if resp.status_code == 200:
                    data = json.loads(body)
                    if response_headers is not None:
                        response_headers.update({k.lower(): v for k, v in resp.headers.items()})
                    return data
                if resp.status_code in not_found:
                    return None
                detail = f"HTTP {resp.status_code}"
                if resp.status_code not in RETRYABLE_STATUS:
                    break
            except _BodyTooLarge:
                detail = f"response exceeds {MAX_BODY_BYTES // 1024 ** 2} MiB, request fewer results"
                break
            except (httpx.TransportError, httpx.DecodingError, TimeoutError, ValueError) as e:
                # ValueError covers a 200 response whose body is not JSON (e.g. a maintenance page)
                detail = type(e).__name__
            logger.warning("%s request attempt %d/%d failed | url=%s error=%s", self.name, attempt, attempts, url, detail)
            if attempt < attempts:
                await asyncio.sleep(RETRY_BACKOFF_SEC * attempt)
        raise UpstreamError(self.name, detail)

    async def fetch(self, url: str, *, versioned: bool = True, **request: Any) -> Optional[SourceResponse]:
        """Request a record from the source, noting when it was retrieved and from which release.

        Takes the options of _request_json, and like it returns None for "not found" and raises
        UpstreamError when the source does not answer. Pass versioned=False when the release of
        the source does not describe the requested data.
        """
        headers: Dict[str, str] = {}
        data = await self._request_json(url, response_headers=headers, **request)
        if data is None:
            return None
        retrieved_at = utc_now()
        version = None
        if versioned:
            version = self._stated_version(data, headers) or await self._current_version()
        return SourceResponse(data=data, retrieved_at=retrieved_at, source_version=version)

    @abstractmethod
    def normalize(self, record: Dict[str, Any]) -> Optional[BaseModel]:
        """Validate a raw record of the source's main type and convert it to a BioContext model.

        Returns None if the record lacks the data that identifies it.
        """

    def provenance(self, response: SourceResponse, source_id: Optional[str] = None) -> SourceProvenance:
        """Describe the origin of data taken from a response."""
        return SourceProvenance(
            source_database=self.name,
            source_id=source_id,
            retrieved_at=response.retrieved_at,
            source_version=response.source_version,
            licence=self.LICENCE,
        )

    def attach_provenance(self, item: ModelT, response: SourceResponse, source_id: Optional[str] = None) -> ModelT:
        """Record on a normalized model which response it came from."""
        item.provenance = [self.provenance(response, source_id)]
        return item

    def _stated_version(self, data: Any, headers: Dict[str, str]) -> Optional[str]:
        """Return the release stated in a response itself, if the source does so."""
        return None

    def _parse_version(self, data: Any) -> Optional[str]:
        """Extract the release from the answer of VERSION_URL."""
        return None

    async def _current_version(self) -> Optional[str]:
        """Return the release stated by VERSION_URL, or None if it is unknown.

        The answer is reused for an hour, so records fetched within an hour after a new release
        may still name the previous one. A failure never affects the data itself.
        """
        if not self.VERSION_URL:
            return None
        cached = self._cache_get("version")
        if cached:
            return cached["version"]
        try:
            version = self._parse_version(
                await self._request_json(self.VERSION_URL, timeout=VERSION_TIMEOUT_SEC, attempts=1)
            )
        except (UpstreamError, AttributeError, LookupError, TypeError, ValueError) as e:
            logger.info("%s release could not be determined | error=%s", self.name, e)
            version = None
        self._cache_set("version", {"version": version}, VERSION_TTL_SEC if version else VERSION_FAILURE_TTL_SEC)
        return version

    def _cache_get(self, key: str) -> Optional[Dict[str, Any]]:
        return self.cache.get(self.CACHE_NAMESPACE, f"{CACHE_FORMAT}:{key}")

    def _cache_set(self, key: str, value: Dict[str, Any], ttl_sec: Optional[int] = None) -> None:
        self.cache.set(self.CACHE_NAMESPACE, f"{CACHE_FORMAT}:{key}", value, ttl_sec=ttl_sec)
