"""JSON answers of the MCP tools and the CLI when there is no result to return."""

import json
from typing import Any, Optional

from biocontext.base import UpstreamError


def no_result(reason: Optional[str] = None, **query: Any) -> str:
    """Say that a query has no result, repeating the query fields.

    The status is 'inapplicable' if a reason is given why the question does not apply to what
    the query matched, otherwise 'not_found'.
    """
    if reason:
        return json.dumps({"status": "inapplicable", **query, "reason": reason}, indent=2)
    return json.dumps({"status": "not_found", **query}, indent=2)


def upstream_error(error: UpstreamError) -> str:
    """Say that a source did not answer, so the result is unknown."""
    return json.dumps({"status": "upstream_error", "source": error.source, "error": str(error)}, indent=2)
