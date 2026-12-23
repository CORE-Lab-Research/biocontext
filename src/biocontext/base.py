"""Base adapter and caching abstractions for biological data sources."""

from abc import ABC, abstractmethod
from typing import Any, Collection, Dict, Optional
import asyncio
import json
import os
import sqlite3
import time
from pathlib import Path

import httpx

from biocontext.logging import get_logger

logger = get_logger("base")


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


class BaseBioAdapter(ABC):
    """Abstract Base Class for external biological resource adapters."""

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
    ) -> Optional[Any]:
        """Request JSON from the upstream source, retrying transient failures.

        Sends a POST when json_body is given, otherwise a GET. Returns None when the
        status is in not_found. Raises UpstreamError when the source stays
        unreachable, keeps failing, or rejects the request.
        """
        method = "GET" if json_body is None else "POST"
        detail = "no attempt made"
        for attempt in range(1, attempts + 1):
            if self.rate_limiter:
                await self.rate_limiter.acquire()
            try:
                async with httpx.AsyncClient(timeout=timeout) as client:
                    resp = await client.request(method, url, params=params, json=json_body, headers=self.headers)
                if resp.status_code == 200:
                    return resp.json()
                if resp.status_code in not_found:
                    return None
                detail = f"HTTP {resp.status_code}"
                if resp.status_code not in RETRYABLE_STATUS:
                    break
            except (httpx.TransportError, ValueError) as e:
                # ValueError covers a 200 response whose body is not JSON (e.g. a maintenance page)
                detail = type(e).__name__
            logger.warning("%s request attempt %d/%d failed | url=%s error=%s", self.name, attempt, attempts, url, detail)
            if attempt < attempts:
                await asyncio.sleep(RETRY_BACKOFF_SEC * attempt)
        raise UpstreamError(self.name, detail)

    @abstractmethod
    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        """Resolve a gene query string against the authoritative database."""
        pass
