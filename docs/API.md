# BioContext Architecture & API Reference

BioContext provides authoritative biological entity resolution, functional annotation, pathway intelligence, and batch processing through both a Python SDK, a CLI, and the Model Context Protocol (MCP).

---

## 1. Core Architecture

```
[ AI Agent / LLM Client ] (Claude, Cursor, Goose, Custom)
            │
      MCP Protocol (JSON-RPC over stdio / SSE)
            │
            ▼
┌────────────────────────────────────────────────────────┐
│                   FastMCP Server                       │
│    src/biocontext/server.py                            │
└────────────────────────────────────────────────────────┘
            │
            ▼
┌────────────────────────────────────────────────────────┐
│                  Entity Resolver                       │
│    src/biocontext/resolver.py                          │
│    • Hierarchical disambiguation & scoring             │
│    • High-Throughput Batch Engine (asyncio.Semaphore)  │
└────────────────────────────────────────────────────────┘
     │            │           │            │           │
     ▼            ▼           ▼            ▼           ▼
┌─────────┐ ┌──────────┐ ┌─────────┐ ┌───────────┐ ┌───────────┐
│  HGNC   │ │ NCBI/Uni │ │ Ensembl │ │ QuickGO   │ │ Reactome  │
│ Adapter │ │ Adapters │ │ & MGI   │ │ (Function)│ │ (Pathway) │
└─────────┘ └──────────┘ └─────────┘ └───────────┘ └───────────┘
     │            │           │            │           │
     └────────────┴─────┬─────┴────────────┴───────────┘
                        ▼
         ┌──────────────────────────────┐
         │     SQLite Persistent Cache  │
         │     (.cache/biocontext.db)   │
         └──────────────────────────────┘
```

---

## 2. MCP Tools Reference

When running `biocontext serve`, the server exposes the following MCP tools:

### `resolve_gene(query, taxon_id=9606, chromosome=None, locus_type=None)`
Resolves any biological query (canonical symbol, historical alias, Entrez ID, UniProt accession, Ensembl ID, or MGI ID) into a standardized `GeneEntity`.
- **Arguments**:
  - `query` (str): Search term (e.g. `"TP53"`, `"HER2"`, `"7157"`, `"P04637"`, `"Trp53"`).
  - `taxon_id` (int): NCBI taxonomy ID (default `9606` for Human, `10090` for Mouse).
  - `chromosome` (str, optional): Chromosome clue for disambiguation.
  - `locus_type` (str, optional): Locus type clue (e.g. `"gene with protein product"`).
- **Returns**: JSON `ResolutionResult` with confidence score and match reasons.
- **Qualifier words**: `human`, `homo sapiens`, `mouse`, `mus musculus`, `gene` and `protein` at the start or end of the query are interpreted, e.g. `"p53 mouse"` resolves to `Trp53`. An organism named in the query takes precedence over `taxon_id`. The `query_interpreted` match reason states the interpretation. No other words are removed.
- **Free text**: multi-word text that matches no symbol or alias exactly (e.g. `"breast cancer"`) is `unresolved`. Typo correction applies to single-word queries only.
- **Shared human aliases**: when several genes in HGNC share an alias or previous symbol, up to 10 others are listed in `alternative_matches` with a `shared_alias` match reason. The status stays `alias` (0.85) if one gene stands out: it is the only one that had the text as a former official symbol, or the only one of the top-ranked genes whose name mentions it (`p21`). Otherwise the status is `ambiguous` (below 0.60) and `resolved_entity` is only the best candidate (`PSA`).

### `batch_resolve_genes(queries, taxon_id=9606, concurrency=5)`
High-throughput concurrent resolution engine with rate-limiting and performance tracking.
- **Arguments**:
  - `queries` (list[str]): List of gene identifiers or symbols.
  - `taxon_id` (int): NCBI taxonomy ID.
  - `concurrency` (int): Number of concurrent tasks (default `5`).
- **Returns**: JSON `BatchResolutionSummary` (`total_queries`, `resolved_count`, `ambiguous_count`, `unresolved_count`, `success_rate`, `execution_time_seconds`, and individual `results`). Ambiguous queries do not count as resolved.

### `get_gene_summary(query, taxon_id=9606)`
Describes what a gene does in a short text, usually written by RefSeq, via MyGene.info. The answer is much shorter than that of `resolve_gene`, which also lists all transcripts.
- **Arguments**: `query` (str) and `taxon_id` (int), interpreted as in `resolve_gene`.
- **Returns**: JSON `GeneSummary` with `gene` (name and identifiers), `summary`, `match_status`, `confidence_score`, `alternative_matches` and `match_reasons`.
- **Which gene**: decided by the same resolution as `resolve_gene`; MyGene.info only supplies the text. If `match_status` is `ambiguous`, the summary describes only the best candidate and `alternative_matches` lists the other genes.
- **No text**: `summary` is `null` if the gene has no description. A query that matches no gene returns `{"status": "not_found", ...}`, and a source that does not answer returns `{"status": "upstream_error", ...}`.

### `get_protein(accession)`
Fetches protein structural metadata, description, and sequence length from UniProtKB.
- **Arguments**: `accession` (str, e.g. `"P04637"`).
- **Returns**: JSON `ProteinEntity`.

### `annotate_function(query, taxon_id=9606, aspect=None, limit=25)`
Fetches standardized Gene Ontology (GO) annotations (Molecular Function, Biological Process, Cellular Component) with evidence codes via EMBL-EBI QuickGO.
- **Arguments**:
  - `query` (str): Gene query.
  - `aspect` (str, optional): Filter by `"molecular_function"`, `"biological_process"`, or `"cellular_component"`. The abbreviations `MF`, `BP` and `CC` also work, and case does not matter. Any other value returns `{"error": ...}` with the valid values (CLI: exit code `2`, Python SDK: `ValueError`).
  - `limit` (int): Max terms per aspect (default `25`).
- **Returns**: JSON `FunctionalAnnotation`.

### `get_go_term(go_id)`
Inspects a specific Gene Ontology term definition and aspect.
- **Arguments**: `go_id` (str, e.g. `"GO:0006915"`).
- **Returns**: JSON `GOAnnotation`.

### `get_pathways(query, taxon_id=9606, species=None, limit=10)`
Maps a gene/protein to biological pathways via the Reactome Content Service.
- **Arguments**:
  - `query` (str): Gene symbol or accession.
  - `species` (str, optional): Species name, e.g. `"Mus musculus"`. Defaults to the species of the resolved gene.
  - `limit` (int): Maximum pathways to return.
- **Returns**: JSON `PathwayContext`.

### `get_pathway_details(st_id)`
Retrieves full descriptive summary and metadata for a Reactome pathway.
- **Arguments**: `st_id` (str, e.g. `"R-HSA-5357801"`).
- **Returns**: JSON `PathwayEntity`.

### `get_mouse_gene(mgi_id)`
Performs direct lookup of mouse gene models from Mouse Genome Informatics (MGI).
- **Arguments**: `mgi_id` (str, e.g. `"MGI:98834"`).
- **Returns**: JSON `GeneEntity`.

---

## 3. Python SDK Usage

```python
import asyncio
from biocontext.resolver import EntityResolver

async def main():
    resolver = EntityResolver()

    # 1. Resolve a single gene query
    res = await resolver.resolve("HER2")
    print(f"Symbol: {res.resolved_entity.symbol} | Match: {res.match_status} | Conf: {res.confidence_score}")

    # 2. Batch resolution
    batch_res = await resolver.resolve_batch(["TP53", "BRCA1", "EGFR", "PTEN"], concurrency=4)
    print(f"Resolved {batch_res.resolved_count}/{batch_res.total_queries} in {batch_res.execution_time_seconds:.2f}s")

    # 3. Functional GO annotations
    func = await resolver.annotate_gene("TP53", max_terms_per_aspect=5)
    print("Biological Processes:", [bp.name for bp in func.biological_processes])

    # 4. Pathways
    pathways = await resolver.get_pathways("TP53", limit=5)
    print("Reactome Pathways:", [p.name for p in pathways.pathways])

    # 5. Disease Ontology (MONDO) & Open Targets
    diseases = await resolver.resolve_disease("Li-Fraumeni", limit=2)
    print("MONDO Disease:", diseases[0].mondo_id, diseases[0].name)

    target_assocs = await resolver.get_target_diseases("TP53", limit=3)
    print("Associated Diseases:", [(a.disease_name, a.score) for a in target_assocs.associations])

    # 6. Gene descriptions and name search (MyGene.info)
    described = await resolver.get_gene_summary("HER2")
    print(described.gene.symbol, described.match_status, described.summary)
    print("Genes named PSA:", [g.symbol for g in await resolver.mygene.search_by_name("PSA")])

asyncio.run(main())
```

`resolver.mygene` is separate from gene resolution: `resolve` does not use it, because MyGene.info combines other databases and is no authority for gene names. When a gene has Ensembl IDs on more than one chromosome, such as `SHOX` on X and Y, `ensembl_gene_id` and `location` are `None`. Coordinates are given for human and mouse only.

---

## 4. CLI Commands Reference

| Command | Syntax | Description |
| :--- | :--- | :--- |
| `resolve` | `biocontext resolve <query> [--taxon INT]` | Resolve gene symbol, alias, or ID. |
| `batch` | `biocontext batch [<queries>...] [-f FILE] [-o OUT.csv]` | High-throughput batch resolution. |
| `gene-info` | `biocontext gene-info <query> [--taxon INT]` | Describe what a gene does in a short text. |
| `annotate` | `biocontext annotate <query> [--aspect ASPECT] [--limit INT]` | Fetch QuickGO annotations. |
| `go` | `biocontext go <GO_ID>` | Inspect GO term metadata. |
| `pathway` | `biocontext pathway <query> [--limit INT]` | Retrieve Reactome pathways. |
| `pathway-info` | `biocontext pathway-info <ST_ID>` | Retrieve Reactome pathway summation. |
| `disease` | `biocontext disease <query> [--limit INT]` | Resolve disease name or MONDO identifier. |
| `targets` | `biocontext targets <gene> [--limit INT]` | Retrieve Open Targets evidence-backed disease associations. |
| `literature` | `biocontext literature <query> [--limit INT]` | Search supporting peer-reviewed publications from Europe PMC / PubMed. |
| `paper` | `biocontext paper <identifier>` | Fetch detailed paper metadata and abstract by PMID, PMCID, or DOI. |
| `graph` | `biocontext graph <query> [--taxon INT]` | Construct connected biological Knowledge Subgraph (PRD-21). |
| `traverse` | `biocontext traverse <source> <target> [--target-type TYPE] [--max-hops INT] [--min-score FLOAT]` | Find and explain deterministic multi-hop reasoning paths (PRD-22). |
| `api` | `biocontext api [--host HOST] [--port PORT] [--cors-origin ORIGIN]` | Start standalone BioContext REST API v1 server (PRD-18). |
| `mouse` | `biocontext mouse <MGI_ID>` | Lookup mouse gene model via MGI. |
| `cache` | `biocontext cache [stats|clear]` | Inspect or clear SQLite cache. |
| `serve` | `biocontext serve` (alias `server`) | Start stdio MCP server for AI clients. |

---

## 5. REST API v1 Endpoints Reference

Start the server using: `biocontext api --port 8000 [--cors-origin "http://localhost:3000"]`

| Method | Endpoint | Description | Example |
| :--- | :--- | :--- | :--- |
| `GET` | `/health` | Service health status and version info | `curl http://127.0.0.1:8000/health` |
| `GET` | `/v1/gene/{symbol}` | Resolve gene symbol to canonical entity | `curl http://127.0.0.1:8000/v1/gene/TP53` |
| `GET` | `/v1/protein/{accession}` | Fetch UniProt protein model | `curl http://127.0.0.1:8000/v1/protein/P04637` |
| `GET` | `/v1/disease/{query}?limit=5` | Search MONDO disease ontology (limit 1-25) | `curl "http://127.0.0.1:8000/v1/disease/cancer?limit=5"` |
| `GET` | `/v1/graph/{symbol}` | Construct interconnected Knowledge Subgraph | `curl http://127.0.0.1:8000/v1/graph/TP53` |
| `GET` | `/v1/traverse?source=X&target=Y&target_type=disease` | Deterministic multi-hop path reasoning | `curl "http://127.0.0.1:8000/v1/traverse?source=TP53&target=cancer&target_type=disease&max_hops=3"` |

### Query Parameters for `/v1/traverse`
- `source` (required, str): Seed gene symbol or query.
- `target` (required, str): Target name or query.
- `target_type` (optional, str): Restrict matching target nodes by `NodeType` (`gene`, `protein`, `disease`, `pathway`, `go_term`, `publication`). Defaults to all node types except publications.
- `max_hops` (optional, int, default `3`, range `1..6`): Maximum allowed edges along the path.
- `min_score` (optional, float, default `0.0`, range `0.0..1.0`): Filter paths by cumulative score (unscored paths are retained when `min_score == 0.0`).

---

## 6. Graph Semantics & Known Limitations

### Edge Scoring Semantics
- **Curated / Definitional Edges** (`ENCODES`, `ANNOTATED_WITH`, `PARTICIPATES_IN`) have **no artificial confidence** (`weight=None`, confidence unscored).
- **Evidence-Based Associations** (`ASSOCIATED_WITH` via Open Targets Platform) retain empirical association weights provided by the source database.
- **Literature Co-occurrences** (`MENTIONED_IN`) carry `relation_basis="keyword_search_hit"` with unscored weights (`weight=None`).
- **Cumulative Traversal Score**: Calculated as the product of source-provided edge weights. Unscored edges act as neutral factors. If no edge on a path is scored, the cumulative score is `None`.

### Observability & Gaps
- `SubGraphContext.layer_status` records the execution status of each subgraph layer (`ok`, `empty`, `skipped: <reason>`, or `failed: <reason>`).
- `SubGraphContext.warnings` and `TraversalResult.warnings` transparently list any upstream adapter failures and ambiguous or unresolved seeds.

### No Result
MCP tools and CLI commands that look up one gene, protein, term, pathway or paper answer with a status when there is nothing to return. The CLI exits with code `1`.

| Status | Meaning |
| :--- | :--- |
| `not_found` | The query matches nothing. The query fields are repeated. |
| `inapplicable` | The query matches a gene, but the question does not apply to it. `reason` explains why. |

`inapplicable` is used when:
- Open Targets is asked about a gene that is not human.
- GO annotations or Reactome pathways are requested for a gene without a UniProt accession, such as the non-coding `MALAT1`. For species other than human and mouse, use the UniProt accession as the query, because BioContext does not look it up.
- `get_mouse_gene` (CLI: `mouse`) receives an identifier of another species, such as the human Gene ID `7157`.

Searches that return a list (`resolve_disease`, `find_orthologs`) return an empty list instead. In the Python SDK, methods return `None` or an empty result in both cases; `resolver.inapplicable_reason(query, source)` gives the reason, where `source` is `resolver.go.name`, `resolver.reactome.name` or `resolver.opentargets.name`.

### Upstream Outages
An empty result means the source has no data. A source that does not answer after retries is reported explicitly:

| Interface | Signal |
| :--- | :--- |
| Python SDK | Raises `biocontext.UpstreamError` |
| MCP tools | `{"status": "upstream_error", "source": ..., "error": ...}` |
| CLI | Same JSON object, exit code `3` |
| REST API | HTTP `502` with an `error` message |
| `resolve_gene`, batch, `/v1/gene` | Normal result with `upstream_unavailable` or `enrichment_incomplete` in `match_reasons`; not cached |

An `unresolved` result that carries `upstream_unavailable` means the entity could not be checked, not that it does not exist.

### Request Limits
Every request to a source is limited, so that a slow or oversized answer cannot block a client or fill its memory:

| Limit | Value |
| :--- | :--- |
| Connecting | 10 s |
| One attempt in total | 30 s |
| Response body, decompressed | 8 MiB |
| Requests per second | Set per source in `RateLimitConfig` |

A timeout is retried like other transient failures. A response that is too large is not: it is reported as an upstream error that asks for fewer results. In practice only literature searches with a `limit` of about 300 or more get that large.

### Provenance
Genes, proteins, orthologs, diseases, publications, GO terms, pathway details and the annotation, pathway, disease association and literature results have a `provenance` list with one entry per source record used. For `resolve_gene` it is in `resolved_entity` and in each of the `alternative_matches`.

```json
"provenance": [
  {
    "source_database": "UniProt",
    "source_id": "P04637",
    "retrieved_at": "2026-12-23T05:45:17Z",
    "source_version": "2026_04",
    "licence": "CC-BY-4.0"
  }
]
```

- `source_id`: identifier the record was requested or returned under; `null` for text searches. For GO annotations and Reactome pathways it is the UniProt accession they were requested for.
- `retrieved_at`: UTC time the data was fetched from the source. Reading it from the cache does not change it.
- `source_version`: release stated by the source, otherwise `null`. HGNC, NCBI, Europe PMC and GO annotations have none. Ensembl, Reactome, MONDO, MGI (release of the Alliance of Genome Resources), MyGene.info and GO terms state it on a separate endpoint that is checked at most once an hour, so for up to an hour after a release the previous one may be named.
- `licence`: terms the source publishes its data under. The page each one was taken from is noted in the adapter.

Graph nodes and edges have a single `provenance` object with the same fields plus `confidence` and `evidence_code`. The time, release and licence are `null` if the database itself was not queried, e.g. for a UniProt accession listed by HGNC.

| Source | Licence |
| :--- | :--- |
| HGNC, Open Targets, Reactome | CC0 1.0 |
| UniProt, Gene Ontology, MONDO, MGI | CC BY 4.0 |
| Ensembl | No restrictions placed by Ensembl; third-party constraints may apply |
| NCBI Gene | No restrictions placed by NCBI; submitters may claim rights |
| MyGene.info | [Terms of use](https://mygene.info/terms); rights of the original sources apply |
| Europe PMC | No additional restrictions placed by EMBL-EBI; publishers and authors may hold rights |

### Documented Limitations
- **Traversal Direction**: Currently explores outgoing edges from the seed entity.
- **Seed Types**: Subgraph generation seeds from gene symbols (with protein expansion); arbitrary disease-seeded graph construction is planned for future versions.
- **Network Dependency**: Live tests rely on upstream biomedical APIs; transient 5xx responses from external services are handled via retry logic.




