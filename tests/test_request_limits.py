"""Offline tests of the limits on upstream requests, against a local HTTP server."""

import asyncio
import gzip
import json
import time

import httpx
import pytest
import pytest_asyncio

from biocontext import adapters, base
from biocontext.base import SQLiteCache, UpstreamError


@pytest.fixture
def adapter(tmp_path, monkeypatch):
    monkeypatch.setattr(base, "RETRY_BACKOFF_SEC", 0.0)
    return adapters.HGNCAdapter(cache=SQLiteCache(db_path=str(tmp_path / "cache.db")))


@pytest_asyncio.fixture
async def serve():
    """Start a server that sends the given chunks, waiting `pause` seconds after each."""
    servers = []

    async def start(chunks, headers=(), pause=0.0):
        requests = []

        async def answer(reader, writer):
            requests.append(await reader.readuntil(b"\r\n\r\n"))
            try:
                writer.write("\r\n".join(["HTTP/1.1 200 OK", "Connection: close", *headers, "", ""]).encode())
                for chunk in chunks:
                    writer.write(chunk)
                    await writer.drain()
                    await asyncio.sleep(pause)
            except ConnectionError:
                pass  # the client gave up, which is what the tests expect
            finally:
                writer.close()

        server = await asyncio.start_server(answer, "127.0.0.1", 0)
        servers.append(server)
        return f"http://127.0.0.1:{server.sockets[0].getsockname()[1]}/", requests

    yield start
    for server in servers:
        server.close()


def _json_of_size(size):
    return b'"' + b"x" * (size - 2) + b'"'


@pytest.mark.asyncio
async def test_body_up_to_the_limit_is_accepted(adapter, serve, monkeypatch):
    monkeypatch.setattr(base, "MAX_BODY_BYTES", 2 * 1024 ** 2)
    url, _ = await serve([_json_of_size(2 * 1024 ** 2)])
    assert len(await adapter._request_json(url)) == 2 * 1024 ** 2 - 2


@pytest.mark.asyncio
async def test_larger_body_is_refused_without_retry(adapter, serve):
    url, requests = await serve([_json_of_size(base.MAX_BODY_BYTES + 1)])
    with pytest.raises(UpstreamError, match="exceeds 8 MiB, request fewer results"):
        await adapter._request_json(url)
    assert len(requests) == 1


@pytest.mark.asyncio
async def test_limit_applies_to_the_decompressed_size(adapter, serve):
    compressed = gzip.compress(_json_of_size(base.MAX_BODY_BYTES * 4))
    assert len(compressed) < base.MAX_BODY_BYTES / 100
    url, _ = await serve([compressed], headers=["Content-Encoding: gzip"])
    with pytest.raises(UpstreamError, match="exceeds 8 MiB"):
        await adapter._request_json(url)


@pytest.mark.asyncio
async def test_slow_response_is_limited_in_total(adapter, serve, monkeypatch):
    # Every chunk arrives well within the read timeout, but the response never ends
    monkeypatch.setattr(base, "REQUEST_TIMEOUT_SEC", 0.3)
    url, requests = await serve([b" "] * 100, pause=0.05)
    started = time.perf_counter()
    with pytest.raises(UpstreamError, match="TimeoutError"):
        await adapter._request_json(url, timeout=5.0, attempts=2)
    assert time.perf_counter() - started < 3
    assert len(requests) == 2


@pytest.mark.asyncio
async def test_corrupt_compressed_body_is_an_upstream_error(adapter, serve):
    url, _ = await serve([b"not gzip"], headers=["Content-Encoding: gzip"])
    with pytest.raises(UpstreamError, match="DecodingError"):
        await adapter._request_json(url)


@pytest.mark.asyncio
async def test_timeouts_passed_to_the_client(adapter, monkeypatch):
    seen = []

    async def respond(self, request):
        seen.append(request.extensions["timeout"])
        return httpx.Response(200, content=json.dumps({}))

    monkeypatch.setattr(httpx.AsyncHTTPTransport, "handle_async_request", respond)
    await adapter._request_json("https://example.org/", timeout=25.0)
    assert (seen[0]["connect"], seen[0]["read"]) == (10.0, 25.0)


def test_every_adapter_has_a_rate_limiter(tmp_path):
    cache = SQLiteCache(db_path=str(tmp_path / "cache.db"))
    for name in adapters.__all__:
        limiter = getattr(adapters, name)(cache=cache).rate_limiter
        assert limiter is not None and limiter.rate > 0, name
