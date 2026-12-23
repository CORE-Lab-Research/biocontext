"""Offline tests for the adapter contract and for the provenance attached to results.

[SYNTHETIC MOCK / SIMULATION] Upstream traffic is served by FakeUpstream from
test_resolver_integrity; release endpoints are answered by the overrides below.
"""

import json
import re

import pytest

from biocontext import adapters
from biocontext.base import BaseBioAdapter, SQLiteCache, UpstreamError
from biocontext.graph.builder import KnowledgeGraphBuilder
from biocontext.provenance import SourceProvenance, merge_provenance
from biocontext.resolver import EntityResolver
from test_resolver_integrity import resolver, upstream  # noqa: F401  (fixtures)

EARLIER, LATER = "2026-01-01T00:00:00Z", "2026-01-02T00:00:00Z"


@pytest.fixture
def clock(monkeypatch):
    now = {"value": EARLIER}
    monkeypatch.setattr("biocontext.base.utc_now", lambda: now["value"])
    return now


def _by_source(provenance):
    return {p.source_database: p for p in provenance}


def test_every_adapter_follows_the_contract():
    for name in adapters.__all__:
        cls = getattr(adapters, name)
        assert issubclass(cls, BaseBioAdapter)
        assert cls.CACHE_NAMESPACE and cls.LICENCE, name
        assert "normalize" in cls.__dict__, name
    assert "resolve_gene" not in BaseBioAdapter.__dict__


def test_normalize_rejects_records_without_identifier(tmp_path):
    cache = SQLiteCache(db_path=str(tmp_path / "cache.db"))
    for name in adapters.__all__:
        if name != "LiteratureAdapter":  # publications may lack any identifier
            assert getattr(adapters, name)(cache=cache).normalize({}) is None, name


def test_merge_keeps_the_oldest_entry_per_record():
    old = SourceProvenance(source_database="HGNC", source_id="HGNC:1", retrieved_at=EARLIER, source_version="1")
    new = SourceProvenance(source_database="HGNC", source_id="HGNC:1", retrieved_at=LATER, source_version="2")
    other = SourceProvenance(source_database="HGNC", source_id="HGNC:2", retrieved_at=LATER)
    assert merge_provenance([new], [old, other]) == [old, other]


@pytest.mark.asyncio
async def test_gene_lists_every_source_used(resolver, clock):
    result = await resolver.resolve("Brca1", taxon_id=10090)
    sources = _by_source(result.resolved_entity.provenance)
    assert set(sources) == {"NCBI", "Ensembl", "MGI", "UniProt"}
    assert {s: p.source_id for s, p in sources.items()} == {
        "NCBI": "12189", "Ensembl": "ENSMUSG00000017146", "MGI": "MGI:104537", "UniProt": "P48754"}
    assert all(p.retrieved_at == EARLIER and p.licence for p in sources.values())


@pytest.mark.asyncio
async def test_retrieved_at_is_the_fetch_time_not_the_cache_read_time(resolver, clock):
    first = await resolver.resolve("TP53")
    clock["value"] = LATER
    assert (await resolver.resolve("TP53")).resolved_entity.provenance == first.resolved_entity.provenance
    # A new result assembled from cached adapter records keeps their times as well
    by_alias = EntityResolver(cache=resolver.cache)
    gene = await by_alias.hgnc.fetch_by_symbol("TP53")
    assert [p.retrieved_at for p in gene.provenance] == [EARLIER]


@pytest.mark.asyncio
async def test_candidates_carry_their_own_provenance(resolver):
    result = await resolver.resolve("PSA")
    for gene in (result.resolved_entity, *result.alternative_matches):
        assert _by_source(gene.provenance)["HGNC"].source_id == gene.hgnc_id


@pytest.mark.asyncio
async def test_version_is_stated_by_the_source_or_none(resolver, monkeypatch, tmp_path):
    ensembl = resolver.ensembl
    real_request = ensembl._request_json
    requested = []

    async def request(url, **kwargs):
        if url == ensembl.VERSION_URL:
            requested.append(url)
            return {"releases": [116]}
        return await real_request(url, **kwargs)

    monkeypatch.setattr(ensembl, "_request_json", request)
    for gene_id in ("ENSG00000141510", "ENSG00000012048"):
        gene = await ensembl.fetch_by_id(gene_id)
        assert gene.provenance[0].source_version == "116"
    assert len(requested) == 1

    assert (await resolver.hgnc.fetch_by_symbol("TP53")).provenance[0].source_version is None


@pytest.mark.asyncio
@pytest.mark.parametrize("answer", [UpstreamError("Ensembl", "HTTP 503"), {}, {"releases": []}, None, "text"])
async def test_unknown_version_does_not_affect_the_data(resolver, monkeypatch, answer):
    ensembl = resolver.ensembl
    real_request = ensembl._request_json

    async def request(url, **kwargs):
        if url != ensembl.VERSION_URL:
            return await real_request(url, **kwargs)
        if isinstance(answer, Exception):
            raise answer
        return answer

    monkeypatch.setattr(ensembl, "_request_json", request)
    gene = await ensembl.fetch_by_id("ENSG00000141510")
    assert gene.ensembl_gene_id == "ENSG00000141510"
    assert gene.provenance[0].source_version is None


def test_versions_stated_in_responses(resolver):
    assert resolver.uniprot._stated_version({}, {"x-uniprot-release": "2026_04"}) == "2026_04"
    meta = {"data": {"meta": {"dataVersion": {"year": "26", "month": "09", "iteration": None}}}}
    assert resolver.opentargets._stated_version(meta, {}) == "26.09"
    assert resolver.opentargets._stated_version({"data": None}, {}) is None
    assert resolver.reactome._parse_version(99) == "99"
    assert resolver.mgi._parse_version({"releaseVersion": "9.3.0"}) == "Alliance 9.3.0"


@pytest.mark.asyncio
async def test_contexts_credit_the_layer_and_the_mapping(resolver, clock):
    for _ in range(2):  # fetched, then read from the cache
        pathways = await resolver.get_pathways("Brca1", taxon_id=10090)
        annotation = await resolver.annotate_gene("Brca1", taxon_id=10090)
        assert pathways.pathways and annotation.total_annotations
        for provenance, layer in ((pathways.provenance, "Reactome"), (annotation.provenance, "GeneOntology")):
            sources = _by_source(provenance)
            assert {layer, "NCBI", "UniProt"} <= set(sources)
            assert len(sources) == len(provenance)
            assert sources[layer].retrieved_at == EARLIER
        clock["value"] = LATER


@pytest.mark.asyncio
async def test_records_cached_without_provenance_are_fetched_again(resolver, upstream):
    old = (await resolver.hgnc.fetch_by_symbol("TP53")).model_dump(exclude={"provenance"})
    resolver.cache.clear()
    resolver.cache.set("hgnc", "symbol:TP53", old)
    assert (await resolver.hgnc.fetch_by_symbol("TP53")).provenance


@pytest.mark.asyncio
async def test_graph_nodes_carry_time_and_licence(resolver, clock):
    graph = await KnowledgeGraphBuilder(resolver).build_gene_subgraph("Brca1", taxon_id=10090, include_literature=False)
    nodes = {n.id: n.provenance for n in graph.nodes}
    assert nodes["gene:Brca1"].source_database == "MGI"
    assert nodes["gene:Brca1"].confidence is not None
    assert nodes["pathway:R-MMU-1"].source_id == "R-MMU-1"
    for provenance in (nodes["gene:Brca1"], nodes["protein:P48754"], nodes["pathway:R-MMU-1"]):
        assert provenance.retrieved_at == EARLIER and provenance.licence
    # MGI lists this accession; UniProt was not asked about it
    unchecked = nodes["protein:A0A087WP26"]
    assert (unchecked.source_database, unchecked.retrieved_at) == ("UniProt", None)


@pytest.mark.asyncio
async def test_result_keys_are_only_extended(resolver):
    result = json.loads((await resolver.resolve("TP53")).model_dump_json())
    assert set(result) == {"query", "match_status", "confidence_score", "resolved_entity", "alternative_matches",
                           "match_reasons"}
    entry = result["resolved_entity"]["provenance"][0]
    assert set(entry) == {"source_database", "source_id", "retrieved_at", "source_version", "licence"}
    assert re.fullmatch(r"\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ", entry["retrieved_at"])
