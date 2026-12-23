"""URL helper shared by the adapters."""

from urllib.parse import quote


def quote_path(text: str) -> str:
    """Quote user text for a URL path. Slashes stay: HGNC answers 404 to %2F (alias Oct3/4)."""
    return quote(text, safe="/:")
