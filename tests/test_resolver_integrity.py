"""Offline regression tests: species safety, outage reporting and caching.

[SYNTHETIC MOCK / SIMULATION]
Upstream HTTP traffic is replaced by FakeUpstream, which serves a minimal set of
hand-written responses. They follow the shape of the real APIs but are not recordings.
"""

import argparse
import json

import httpx
import pytest

from biocontext.base import SQLiteCache
from biocontext.graph.builder import KnowledgeGraphBuilder
from biocontext.resolver import EntityResolver, chromosome_name
from biocontext.schemas import ResolutionContext

HGNC_GENES = {
    "TP53": {"symbol": "TP53", "name": "tumor protein p53", "hgnc_id": "HGNC:11998", "entrez_id": "7157",
             "ensembl_gene_id": "ENSG00000141510", "uniprot_ids": ["P04637"], "alias_symbol": ["p53"],
             "location": "17p13.1", "locus_type": "gene with protein product"},
    "BRCA1": {"symbol": "BRCA1", "name": "BRCA1 DNA repair associated", "hgnc_id": "HGNC:1100", "entrez_id": "672",
              "ensembl_gene_id": "ENSG00000012048", "uniprot_ids": ["P38398"], "alias_symbol": ["RNF53"],
              "location": "17q21.31", "locus_type": "gene with protein product"},
}
MOUSE_BRCA1 = {"name": "Brca1", "description": "breast cancer 1, early onset",
               "organism": {"scientificname": "Mus musculus", "commonname": "house mouse", "taxid": 10090}}


class FakeUpstream:
    """[SYNTHETIC MOCK] Routes adapter requests to canned responses; hosts in `down` answer 503."""

    def __init__(self):
        self.down = set()
        self.fail_next = {}
        self.calls = []

    def handle(self, url, params):
        host = httpx.URL(url).host
        path = httpx.URL(url).path
        self.calls.append(url)
        if self.fail_next.get(host, 0) > 0:
            self.fail_next[host] -= 1
            return 503, {}
        if host in self.down or "*" in self.down:
            return 503, {}

        if host == "rest.genenames.org":
            _, action, field, value = path.split("/", 3)
            docs = []
            if (action, field) == ("fetch", "symbol"):
                docs = [HGNC_GENES[value]] if value in HGNC_GENES else []
            elif (action, field) == ("fetch", "entrez_id"):
                docs = [g for g in HGNC_GENES.values() if g["entrez_id"] == value]
            elif (action, field) == ("search", "symbol"):
                docs = [{"symbol": s} for s in HGNC_GENES if s.startswith(value.rstrip("*"))]
            return 200, {"response": {"docs": docs}}
        if host == "rest.ensembl.org" and path.startswith("/lookup/"):
            gene_id = path.rsplit("/", 1)[-1]
            if path.startswith("/lookup/symbol/mus_musculus/BRCA1"):
                gene_id = "ENSMUSG00000017146"
            species = "mus_musculus" if gene_id.startswith("ENSMUSG") else "homo_sapiens"
            return 200, {"id": gene_id, "display_name": "GENE", "species": species, "seq_region_name": "17",
                         "start": 100, "end": 200, "strand": 1, "Transcript": [{"id": "ENST1", "is_canonical": 1}]}
        if host == "rest.ensembl.org" and path.startswith("/xrefs/"):
            return 200, [{"primary_id": "MGI:104537"}]
        if host == "eutils.ncbi.nlm.nih.gov":
            if path.endswith("esearch.fcgi"):
                hit = "Brca1[Gene Name]" in params["term"] and "10090" in params["term"]
                return 200, {"esearchresult": {"idlist": ["12189"] if hit else []}}
            if params["id"] == "12189":
                return 200, {"result": {"uids": ["12189"], "12189": MOUSE_BRCA1}}
            return 200, {"result": {"uids": []}}
        if host == "www.alliancegenome.org" and path.endswith("/MGI:104537"):
            # Real records list accessions alphabetically, unreviewed entries first
            return 200, {"gene": {"geneSymbol": {"displayText": "Brca1"}, "crossReferences": [
                {"name": "UniProtKB:A0A087WP26"}, {"name": "UniProtKB:P48754"}, {"name": "NCBI_Gene:12189"}]}}
        if host == "rest.uniprot.org" and path.endswith("/search"):
            hit = "gene:Brca1)" in params["query"] and "10090" in params["query"]
            return 200, {"results": [{"primaryAccession": "P48754"}] if hit else []}
        if host == "reactome.org" and "/mapping/UniProt/P48754/" in path:
            return 200, [{"stId": "R-MMU-1", "displayName": "fake mouse pathway", "speciesName": "Mus musculus"}]
        if host == "www.ebi.ac.uk" and path.endswith("/annotation/search"):
            if params["geneProductId"] == "P48754" and params["taxonId"] == 10090:
                return 200, {"results": [{"goId": "GO:0000001", "goName": "fake process",
                                          "goAspect": params["aspect"], "goEvidence": "IDA"}]}
            return 200, {"results": []}
        if host == "rest.uniprot.org" and path.endswith("/P48754.json"):
            return 200, {"primaryAccession": "P48754", "genes": [{"geneName": {"value": "Brca1"}}],
                         "organism": {"taxonId": 10090, "scientificName": "Mus musculus"}}
        if host == "api.platform.opentargets.org":
            return 200, {"data": None, "errors": [{"message": "simulated backend error"}]}
        return 404, {}


@pytest.fixture
def upstream(monkeypatch):
    fake = FakeUpstream()

    async def respond(url, params=None):
        status, body = fake.handle(str(url), params or {})
        return httpx.Response(status, json=body, request=httpx.Request("GET", str(url)))

    async def request(self, method, url, params=None, **kwargs):
        return await respond(url, params)

    async def get_or_post(self, url, params=None, **kwargs):
        return await respond(url, params)

    monkeypatch.setattr(httpx.AsyncClient, "request", request)
    monkeypatch.setattr(httpx.AsyncClient, "get", get_or_post)
    monkeypatch.setattr(httpx.AsyncClient, "post", get_or_post)
    monkeypatch.setattr("biocontext.base.RETRY_BACKOFF_SEC", 0.0, raising=False)
    return fake


@pytest.fixture
def resolver(upstream, tmp_path):
    return EntityResolver(cache=SQLiteCache(db_path=str(tmp_path / "cache.db")))


def _rules(result):
    return [r.rule for r in result.match_reasons]


@pytest.mark.asyncio
@pytest.mark.parametrize("query", ["12189", "P48754"])
async def test_mouse_identifier_is_not_converted_to_the_human_gene(resolver, query):
    result = await resolver.resolve(query)  # default taxon is human
    gene = result.resolved_entity
    assert (gene.symbol, gene.taxon_id, gene.ncbi_gene_id) == ("Brca1", 10090, "12189")
    assert gene.hgnc_id is None
    assert gene.mgi_id == "MGI:104537"
    assert "taxon_mismatch" in _rules(result)


@pytest.mark.asyncio
async def test_mouse_symbol_with_mouse_taxon_is_enriched(resolver):
    result = await resolver.resolve("Brca1", taxon_id=10090)
    gene = result.resolved_entity
    assert (gene.symbol, gene.taxon_id, gene.mgi_id) == ("Brca1", 10090, "MGI:104537")
    assert gene.ensembl_gene_id == "ENSMUSG00000017146"
    assert "taxon_mismatch" not in _rules(result)


@pytest.mark.asyncio
@pytest.mark.parametrize("query", ["TP53", "7157", "TP54"])
async def test_every_resolution_path_enriches_transcripts_and_coordinates(resolver, query):
    gene = (await resolver.resolve(query)).resolved_entity
    assert gene.symbol == "TP53"
    assert len(gene.transcripts) == 1
    assert gene.location.start == 100


@pytest.mark.asyncio
async def test_incomplete_result_is_reported_and_not_cached(resolver, upstream):
    upstream.down = {"rest.ensembl.org"}
    degraded = await resolver.resolve("TP53")
    assert degraded.resolved_entity.transcripts == []
    assert "enrichment_incomplete" in _rules(degraded)

    upstream.down = set()
    recovered = await resolver.resolve("TP53")
    assert len(recovered.resolved_entity.transcripts) == 1
    assert "enrichment_incomplete" not in _rules(recovered)


@pytest.mark.asyncio
async def test_complete_result_is_served_from_cache(resolver, upstream):
    await resolver.resolve("TP53")
    upstream.calls.clear()
    assert (await resolver.resolve("TP53")).resolved_entity.symbol == "TP53"
    assert upstream.calls == []


@pytest.mark.asyncio
async def test_outage_is_distinguished_from_no_match(resolver, upstream):
    assert "upstream_unavailable" not in _rules(await resolver.resolve("NOTAGENE"))
    upstream.down = {"*"}
    result = await resolver.resolve("TP53")
    assert result.match_status == "unresolved"
    assert "upstream_unavailable" in _rules(result)


@pytest.mark.asyncio
async def test_fuzzy_match_is_not_attempted_when_a_source_is_down(resolver, upstream):
    upstream.down = {"eutils.ncbi.nlm.nih.gov"}
    assert (await resolver.resolve("TP54")).match_status == "unresolved"


@pytest.mark.asyncio
async def test_transient_failure_is_retried(resolver, upstream):
    upstream.fail_next = {"rest.genenames.org": 2}
    result = await resolver.resolve("TP53")
    assert result.match_status == "exact"
    assert "upstream_unavailable" not in _rules(result)


@pytest.mark.asyncio
async def test_graph_layers_report_outage_as_failed(resolver, upstream):
    await resolver.resolve("TP53")  # seed comes from the cache
    upstream.down = {"*"}
    sub = await KnowledgeGraphBuilder(resolver).build_gene_subgraph("TP53")
    assert set(sub.layer_status) == {"pathways", "go", "diseases", "literature"}
    assert all(status.startswith("failed:") for status in sub.layer_status.values()), sub.layer_status
    assert len(sub.warnings) == 4


@pytest.mark.asyncio
async def test_adapters_raise_on_outage_and_return_empty_on_404(resolver, upstream):
    from biocontext.base import UpstreamError

    assert await resolver.reactome.fetch_pathways_by_uniprot("P04637") == []
    with pytest.raises(UpstreamError, match="GraphQL error"):
        await resolver.opentargets.fetch_target_diseases("ENSG00000141510")
    upstream.down = {"*"}
    for call in (
        resolver.reactome.fetch_pathways_by_uniprot("Q00000"),
        resolver.go.fetch_annotations("Q00000"),
        resolver.mondo.search_disease("gout"),
        resolver.literature.search_publications("gout"),
        resolver.ensembl.fetch_orthologs("ENSG00000141510"),
    ):
        with pytest.raises(UpstreamError):
            await call


@pytest.mark.asyncio
async def test_mcp_and_cli_report_upstream_error(resolver, upstream, monkeypatch, capsys):
    from biocontext import cli, server

    monkeypatch.setattr(server, "resolver", resolver)
    monkeypatch.setattr(cli, "EntityResolver", lambda: resolver)
    upstream.down = {"*"}

    assert json.loads(await server.resolve_disease("gout"))["status"] == "upstream_error"
    assert await cli.run_cli_async(argparse.Namespace(command="disease", query="gout", limit=5)) == 3
    assert json.loads(capsys.readouterr().out)["status"] == "upstream_error"


@pytest.mark.asyncio
async def test_mcp_tool_schemas_keep_their_parameters():
    from biocontext.server import mcp

    tools = {t.name: t for t in await mcp.list_tools()}
    assert len(tools) == 16
    schema = tools["resolve_gene"].model_dump(by_alias=True)["inputSchema"]
    assert set(schema["properties"]) == {"query", "taxon_id", "chromosome", "locus_type"}


@pytest.mark.asyncio
@pytest.mark.parametrize("query,taxon_id", [("Brca1", 10090), ("P48754", 9606), ("MGI:104537", 9606)])
async def test_mouse_graph_uses_mouse_data(resolver, query, taxon_id):
    sub = await KnowledgeGraphBuilder(resolver).build_gene_subgraph(query, taxon_id=taxon_id, include_literature=False)
    assert sub.layer_status["go"] == "ok"
    assert sub.layer_status["pathways"] == "ok"
    assert sub.layer_status["diseases"].startswith("skipped: Open Targets")
    assert [n.id for n in sub.nodes[:3]] == ["gene:Brca1", "protein:P48754", "protein:A0A087WP26"]  # stable order
    assert sub.nodes[0].provenance.source_database == "MGI"
    assert sub.nodes[0].provenance.source_id == "MGI:104537"
    pathway_edges = [e for e in sub.edges if e.target_id == "pathway:R-MMU-1"]
    assert [e.source_id for e in pathway_edges] == ["protein:P48754"]  # the reviewed entry is the anchor


@pytest.mark.asyncio
async def test_explicit_species_still_filters_pathways(resolver):
    assert (await resolver.get_pathways("P48754")).total_pathways == 1
    assert (await resolver.get_pathways("P48754", species="Homo sapiens")).total_pathways == 0


@pytest.mark.asyncio
@pytest.mark.parametrize("hint,matches", [
    ("17", True), ("chr17", True), ("17p13.1", True), ("1", False), ("7", False), ("X", False),
])
async def test_chromosome_hint_compares_whole_chromosomes(resolver, hint, matches):
    result = await resolver.resolve("TP53", context=ResolutionContext(chromosome=hint))
    assert ("chromosome_match" in _rules(result)) is matches
    assert ("chromosome_mismatch" in _rules(result)) is not matches


@pytest.mark.parametrize("location,expected", [
    ("1p36.33", "1"), ("17cen-q21", "17"), ("Xq28", "X"), ("xq28", "X"), ("chrM", "MT"), ("MT", "MT"),
    ("mitochondria", "MT"), ("Xp22.33 and Yp11.32", "X"), ("KI270728.1", "KI270728.1"),
])
def test_chromosome_name(location, expected):
    assert chromosome_name(location) == expected


def test_versions_come_from_package_metadata():
    from importlib.metadata import version

    from biocontext.api import API_VERSION
    from biocontext.config import ClientConfig

    assert API_VERSION == version("biocontext-mcp")
    assert f"BioContext/{API_VERSION} " in ClientConfig.DEFAULT_USER_AGENT
