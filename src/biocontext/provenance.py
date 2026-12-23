"""Provenance of the data taken from each source."""

from datetime import datetime, timezone
from typing import Dict, Iterable, List, Optional, Tuple

from pydantic import BaseModel, Field


class SourceProvenance(BaseModel):
    """Where a piece of data comes from and when it was retrieved."""
    source_database: str = Field(..., description="Source the data was taken from (e.g. HGNC, UniProt, Reactome, OpenTargets)")
    source_id: Optional[str] = Field(None, description="Identifier the record was requested or returned under (e.g. HGNC:11998). None for text searches.")
    retrieved_at: Optional[str] = Field(None, description="UTC time the data was fetched from the source, not the time it was read from the cache (ISO 8601)")
    source_version: Optional[str] = Field(None, description="Release of the source database. None when the source does not state one.")
    licence: Optional[str] = Field(None, description="Licence or terms the source publishes the data under")


def utc_now() -> str:
    """Return the current UTC time as an ISO 8601 string with second precision."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def merge_provenance(*groups: Iterable[SourceProvenance]) -> List[SourceProvenance]:
    """Combine provenance lists, keeping one entry per source record.

    When the same record was fetched more than once, the oldest entry is kept, so that
    retrieved_at never makes the data look newer than it is.
    """
    merged: Dict[Tuple[str, Optional[str]], SourceProvenance] = {}
    for entry in (e for group in groups for e in group):
        key = (entry.source_database, entry.source_id)
        known = merged.get(key)
        if known is None or (entry.retrieved_at or "") < (known.retrieved_at or ""):
            merged[key] = entry
    return list(merged.values())
