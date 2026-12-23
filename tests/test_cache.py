"""Offline tests for cache location and expiry."""

import sqlite3

import pytest

from biocontext.adapters import LiteratureAdapter
from biocontext.base import DEFAULT_TTL_SEC, LITERATURE_TTL_SEC, SQLiteCache


def _lifetimes(cache):
    with sqlite3.connect(cache.db_path) as conn:
        return [round(row[0]) for row in conn.execute("SELECT expires_at - created_at FROM cache_store")]


def test_cache_path_comes_from_environment(tmp_path, monkeypatch):
    target = tmp_path / "data" / "cache.db"
    monkeypatch.setenv("BIOCONTEXT_CACHE_PATH", str(target))
    cache = SQLiteCache()
    cache.set("ns", "key", {"value": 1})
    assert target.is_file()
    assert cache.get("ns", "key") == {"value": 1}


def test_explicit_cache_path_wins_over_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOCONTEXT_CACHE_PATH", str(tmp_path / "env.db"))
    assert SQLiteCache(db_path=str(tmp_path / "explicit.db")).db_path == tmp_path / "explicit.db"


@pytest.mark.parametrize("value", [None, ""])
def test_cache_path_defaults_to_working_directory(tmp_path, monkeypatch, value):
    monkeypatch.chdir(tmp_path)
    if value is None:
        monkeypatch.delenv("BIOCONTEXT_CACHE_PATH", raising=False)
    else:
        monkeypatch.setenv("BIOCONTEXT_CACHE_PATH", value)
    SQLiteCache()
    assert (tmp_path / ".cache" / "biocontext.db").is_file()


def test_default_entries_expire_after_seven_days(tmp_path):
    cache = SQLiteCache(db_path=str(tmp_path / "cache.db"))
    cache.set("ns", "key", {"value": 1})
    assert _lifetimes(cache) == [DEFAULT_TTL_SEC]


@pytest.mark.asyncio
async def test_literature_entries_expire_after_one_day(tmp_path, monkeypatch):
    adapter = LiteratureAdapter(cache=SQLiteCache(db_path=str(tmp_path / "cache.db")))

    async def fake_request(url, **kwargs):
        return {"hitCount": 1, "resultList": {"result": [{"id": "1", "pmid": "1", "title": "Synthetic record"}]}}

    monkeypatch.setattr(adapter, "_request_json", fake_request)
    await adapter.search_publications("FAKEG1")
    await adapter.fetch_by_id("1")
    assert _lifetimes(adapter.cache) == [LITERATURE_TTL_SEC, LITERATURE_TTL_SEC]
