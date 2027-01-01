"""Recorded upstream responses for the offline adapter tests.

The files in tests/recordings/ are real answers of the sources, shortened: long lists are
cut and fields the adapters do not read are dropped (see _shorten). Record them again when
an adapter sends a different request or a source changes its format:

    uv run python tests/recorded_upstream.py [HGNC NCBI ...]

Parameters that identify the client are never stored.
"""

import asyncio
import json
import os
import sys
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional

import httpx

from biocontext import adapters
from biocontext.base import SQLiteCache
from biocontext.provenance import utc_now

RECORDINGS = Path(__file__).parent / "recordings"
PRIVATE_PARAMS = {"email", "tool", "api_key"}
KEPT_HEADERS = ("content-type", "x-uniprot-release")
MAX_LIST_ITEMS = 4

# Fields to drop because of their size or because they describe the authors of a publication,
# and the only fields to keep of an Alliance gene
DROPPED = {
    "comments", "features", "references", "uniProtKBCrossReferences", "keywords", "extraAttributes",
    "affiliation", "authorIdList", "authorList",
    "src", "stats",
}
ALLIANCE_GENE = {"geneSymbol", "geneFullName", "geneSynonyms", "crossReferences", "geneGenomicLocationAssociations"}

# The calls to record. Each adapter has at least one record that exists and one that does not.
CALLS = {
    "HGNC": (adapters.HGNCAdapter, [
        lambda a: a.fetch_by_symbol("TP53"),
        lambda a: a.fetch_by_entrez_id("7157"),
        lambda a: a.search_alias("HER2"),
        lambda a: a.search_fuzzy("TP54"),
        lambda a: a.fetch_by_symbol("NOTAGENE1"),
    ]),
    "NCBI": (adapters.NCBIAdapter, [
        lambda a: a.fetch_by_id("7157"),
        lambda a: a.resolve_gene("Trp53", taxon_id=10090),
        lambda a: a.fetch_by_id("999999999"),
        lambda a: a.resolve_gene("NOTAGENE1"),
    ]),
    "UniProt": (adapters.UniProtAdapter, [
        lambda a: a.fetch_by_accession("P04637"),
        lambda a: a.resolve_gene("TP53"),
        lambda a: a.fetch_by_accession("Q00000"),
        lambda a: a.resolve_gene("NOTAGENE1"),
    ]),
    "Ensembl": (adapters.EnsemblAdapter, [
        lambda a: a.fetch_by_id("ENSG00000141510"),
        lambda a: a.fetch_by_symbol("homo_sapiens", "TP53"),
        lambda a: a.fetch_orthologs("ENSG00000141510"),
        lambda a: a.fetch_mgi_id("ENSMUSG00000059552"),
        lambda a: a.fetch_by_id("ENSG00000000000"),
    ]),
    "MGI": (adapters.MGIAdapter, [
        lambda a: a.fetch_by_mgi_id("MGI:98834"),
        lambda a: a.fetch_by_mgi_id("MGI:999999999"),
    ]),
    "MyGene.info": (adapters.MyGeneAdapter, [
        lambda a: a.fetch_by_id("7157"),
        lambda a: a.fetch_by_id("ENSG00000204520"),
        lambda a: a.fetch_by_id("22059"),
        lambda a: a.fetch_by_id("6473"),
        lambda a: a.search_by_name("PSA"),
        lambda a: a.search_by_name("tp53"),
        lambda a: a.fetch_by_id("999999999"),
        lambda a: a.search_by_name("NOTAGENE1"),
    ]),
    "GeneOntology": (adapters.GeneOntologyAdapter, [
        lambda a: a.fetch_term("GO:0006915"),
        lambda a: a.fetch_annotations("P04637", aspect="biological_process", limit=4),
        lambda a: a.fetch_term("GO:9999999"),
        lambda a: a.fetch_annotations("Q99ZZ9"),
    ]),
    "Reactome": (adapters.ReactomeAdapter, [
        lambda a: a.fetch_pathways_by_uniprot("P04637", limit=3),
        lambda a: a.fetch_pathway_details("R-HSA-5357801"),
        lambda a: a.fetch_pathways_by_uniprot("Q99ZZ9"),
        lambda a: a.fetch_pathway_details("R-HSA-999999999"),
    ]),
    "MONDO": (adapters.MondoAdapter, [
        lambda a: a.fetch_by_id("MONDO:0018875"),
        lambda a: a.search_disease("Li-Fraumeni syndrome", limit=3),
        lambda a: a.fetch_by_id("MONDO:9999999"),
        lambda a: a.search_disease("notadisease1"),
    ]),
    "OpenTargets": (adapters.OpenTargetsAdapter, [
        lambda a: a.fetch_target_diseases("ENSG00000157764", limit=3),
        lambda a: a.fetch_target_diseases("ENSG00000000000", limit=3),
    ]),
    "EuropePMC": (adapters.LiteratureAdapter, [
        lambda a: a.fetch_by_id("30514107"),
        lambda a: a.search_publications("TP53", limit=2),
        lambda a: a.fetch_by_id("999999999"),
        lambda a: a.search_publications("notagene1", limit=2),
    ]),
}


def request_key(request: httpx.Request) -> Dict[str, Any]:
    """Describe a request without the parameters that identify the client."""
    key: Dict[str, Any] = {
        "method": request.method,
        "url": str(request.url.copy_with(query=None)),
        "params": {k: v for k, v in sorted(request.url.params.items()) if k not in PRIVATE_PARAMS},
    }
    if request.content:
        body = json.loads(request.content)
        if "query" in body:
            body["query"] = " ".join(body["query"].split())
        key["json"] = body
    return key


def _shorten(value: Any, field: Optional[str] = None) -> Any:
    if isinstance(value, list):
        # All of these matter: cross-references are looked up by prefix, and the genes of a
        # MyGene.info record are compared with each other
        if field not in ("crossReferences", "ensembl", "genomic_pos", "hits", "alias"):
            value = sorted(value, key=lambda v: not (isinstance(v, dict) and v.get("is_canonical")))[:MAX_LIST_ITEMS]
        return [_shorten(v) for v in value]
    if not isinstance(value, dict):
        return value
    if "geneSymbol" in value and "crossReferences" in value:
        value = {k: v for k, v in value.items() if k in ALLIANCE_GENE}
    if "abstractText" in value and value.get("license") != "cc by":
        # Abstracts belong to the publisher unless the article is openly licensed
        value = {**value, "abstractText": "[abstract removed from the recording]"}
    return {k: _shorten(v, k) for k, v in value.items() if k not in DROPPED}


class Recording:
    """The recorded exchanges with one source."""

    def __init__(self, source: str):
        self.source = source
        self.path = RECORDINGS / f"{source.lower()}.json"
        self.exchanges: List[Dict[str, Any]] = []

    @classmethod
    def load(cls, source: str) -> "Recording":
        recording = cls(source)
        recording.exchanges = json.loads(recording.path.read_text(encoding="utf-8"))["exchanges"]
        return recording

    def find(self, request: httpx.Request) -> Optional[httpx.Response]:
        key = request_key(request)
        for e in self.exchanges:
            if e["request"] == key:
                return httpx.Response(e["status"], headers=e["headers"], content=json.dumps(e["body"]).encode())
        return None

    def add(self, request: httpx.Request, status: int, headers: httpx.Headers, body: Any) -> None:
        kept = {name: headers[name] for name in KEPT_HEADERS if name in headers}
        self.exchanges.append(
            {"request": request_key(request), "status": status, "headers": kept, "body": _shorten(body)}
        )

    def save(self, licence: str) -> None:
        RECORDINGS.mkdir(exist_ok=True)
        content = {
            "source": self.source,
            "licence": licence,
            "recorded_at": utc_now(),
            "note": "Real responses, shortened by tests/recorded_upstream.py",
            "exchanges": self.exchanges,
        }
        text = json.dumps(content, indent=1, ensure_ascii=False) + "\n"
        self.path.write_text(text, encoding="utf-8", newline="\n")


async def record(source: str) -> None:
    """Call a source and store its answers."""
    adapter_class, calls = CALLS[source]
    recording = Recording(source)
    send = httpx.AsyncHTTPTransport.handle_async_request

    async def record_request(self, request: httpx.Request) -> httpx.Response:
        known = recording.find(request)
        if known:
            return known
        response = await send(self, request)
        try:
            body = json.loads(await response.aread())
        except ValueError:
            body = None  # some sources answer "not found" with an HTML page
        if response.status_code >= 500 or response.status_code == 429:
            raise SystemExit(f"{source} answered HTTP {response.status_code}; try again later")
        recording.add(request, response.status_code, response.headers, body)
        return recording.find(request)

    httpx.AsyncHTTPTransport.handle_async_request = record_request
    try:
        with tempfile.TemporaryDirectory() as directory:
            adapter = adapter_class(cache=SQLiteCache(db_path=os.path.join(directory, "cache.db")))
            for call in calls:
                await call(adapter)
    finally:
        httpx.AsyncHTTPTransport.handle_async_request = send
    recording.save(adapter_class.LICENCE)
    print(f"{source}: {len(recording.exchanges)} exchanges, {recording.path.stat().st_size // 1024} KiB")


if __name__ == "__main__":
    for name in sys.argv[1:] or CALLS:
        asyncio.run(record(name))
