"""Offline regression tests: species safety, outage reporting and caching.

[SYNTHETIC MOCK / SIMULATION]
Upstream HTTP traffic is replaced by FakeUpstream, which serves a minimal set of
hand-written responses. They follow the shape of the real APIs but are not recordings.
"""

import argparse
import json

import httpx
import pytest

from biocontext.base import SourceResponse, SQLiteCache
from biocontext.graph.builder import KnowledgeGraphBuilder
from biocontext.resolver import EntityResolver, chromosome_name, interpret_query
from biocontext.schemas import LiteratureContext, ResolutionContext, TargetAssociationContext

HGNC_GENES = {
    "TP53": {"symbol": "TP53", "name": "tumor protein p53", "hgnc_id": "HGNC:11998", "entrez_id": "7157",
             "ensembl_gene_id": "ENSG00000141510", "uniprot_ids": ["P04637"], "alias_symbol": ["p53"],
             "location": "17p13.1", "locus_type": "gene with protein product"},
    "BRCA1": {"symbol": "BRCA1", "name": "BRCA1 DNA repair associated", "hgnc_id": "HGNC:1100", "entrez_id": "672",
              "ensembl_gene_id": "ENSG00000012048", "uniprot_ids": ["P38398"], "alias_symbol": ["RNF53"],
              "location": "17q21.31", "locus_type": "gene with protein product"},
}


def _doc(symbol, name, hgnc_id, **fields):
    return {"symbol": symbol, "name": name, "hgnc_id": hgnc_id, "ensembl_gene_id": f"ENSG_{symbol}",
            "uniprot_ids": [f"UP_{symbol}"], "locus_type": "gene with protein product", **fields}


HGNC_GENES.update({d["symbol"]: d for d in (
    # Six genes share the alias CAP; only CAP1 is also named so
    _doc("HACD1", "3-hydroxyacyl-CoA dehydratase 1", "HGNC:9639", alias_symbol=["CAP"], prev_symbol=["PTPLA"],
         alias_name=["cementum attachment protein"]),
    _doc("CAP1", "cyclase associated actin cytoskeleton regulatory protein 1", "HGNC:20040", alias_symbol=["CAP"],
         prev_name=["CAP, adenylate cyclase-associated protein 1 (yeast)"]),
    _doc("SERPINB6", "serpin family B member 6", "HGNC:8950", alias_symbol=["PTI", "CAP"]),
    _doc("LNPEP", "leucyl and cystinyl aminopeptidase", "HGNC:6656", alias_symbol=["CAP", "PLAP"]),
    _doc("BRD4", "bromodomain containing 4", "HGNC:13575", alias_symbol=["HUNKI", "MCAP", "CAP"]),
    _doc("SORBS1", "sorbin and SH3 domain containing 1", "HGNC:14565", alias_symbol=["FLJ12406", "CAP"]),
    # No name mentions PSA
    _doc("KLK3", "kallikrein related peptidase 3", "HGNC:6364", alias_symbol=["PSA"], omim_id=["176820"],
         pubmed_id=[1, 2, 3, 4], prev_name=["kallikrein 3, (prostate specific antigen)"]),
    _doc("NPEPPS", "aminopeptidase puromycin sensitive", "HGNC:7900", alias_symbol=["PSA", "MP100"]),
    _doc("PSAT1", "phosphoserine aminotransferase 1", "HGNC:19129", alias_symbol=["PSA", "PSAT"]),
    # Former symbol of one gene, alias of another
    _doc("WNT1", "Wnt family member 1", "HGNC:12774", prev_symbol=["INT1"]),
    _doc("INTS1", "integrator complex subunit 1", "HGNC:24555", alias_symbol=["KIAA1440", "INT1"]),
    # Former symbol of three genes
    _doc("AMY1A", "amylase alpha 1A", "HGNC:474", prev_symbol=["AMY1"]),
    _doc("AMY1B", "amylase alpha 1B", "HGNC:475", prev_symbol=["AMY1"]),
    _doc("AMY1C", "amylase alpha 1C", "HGNC:476", prev_symbol=["AMY1"]),
    # What the free-text search returns for unrelated multi-word text
    _doc("HCVS", "human coronavirus sensitivity", "HGNC:4850", locus_type="phenotype only"),
    _doc("MALAT1", "metastasis associated lung adenocarcinoma transcript 1", "HGNC:29665", uniprot_ids=[],
         locus_type="RNA, long non-coding"),
    _doc("POU5F1", "POU class 5 homeobox 1", "HGNC:9221", alias_symbol=["OCT3", "Oct4", "Oct3/4"]),
)})
MOUSE_BRCA1 = {"name": "Brca1", "description": "breast cancer 1, early onset",
               "organism": {"scientificname": "Mus musculus", "commonname": "house mouse", "taxid": 10090}}
# The symbols differ from HGNC and MGI on purpose: MyGene.info must not decide the name
MYGENE_RECORDS = {
    "7157": {"_id": "7157", "taxid": 9606, "symbol": "P53X", "entrezgene": "7157", "summary": "fake human summary"},
    "12189": {"_id": "12189", "taxid": 10090, "symbol": "P53X", "entrezgene": "12189", "summary": "fake mouse summary"},
    "ENSG_KLK3": {"_id": "354", "taxid": 9606, "symbol": "KLK3", "entrezgene": "354", "summary": "fake KLK3 summary"},
    "672": {"_id": "672", "taxid": 9606, "symbol": "BRCA1", "entrezgene": "672"},
}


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
                docs = [g for g in HGNC_GENES.values() if g.get("entrez_id") == value]
            elif action == "fetch":  # exact and case-insensitive, returns full records
                docs = [g for g in HGNC_GENES.values() if value.upper() in (s.upper() for s in g.get(field, []))]
            elif (action, field) == ("search", "prev_symbol"):  # words after the first match any field
                docs = [{"symbol": "HCVS", "hgnc_id": "HGNC:4850", "score": 124.2}] if " " in value else [
                    {"symbol": s} for s, g in HGNC_GENES.items() if value in g.get("prev_symbol", [])]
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
                if " OR " in params["term"]:  # Entrez parses operators in the query text
                    return 200, {"esearchresult": {"idlist": ["1956"]}}
                hit = "Brca1[Gene Name]" in params["term"] and "10090" in params["term"]
                return 200, {"esearchresult": {"idlist": ["12189"] if hit else []}}
            if params["id"] == "12189":
                return 200, {"result": {"uids": ["12189"], "12189": MOUSE_BRCA1}}
            if params["id"] == "1956":
                return 200, {"result": {"uids": ["1956"], "1956": {
                    "name": "EGFR", "description": "epidermal growth factor receptor", "otheraliases": "ERBB, HER1",
                    "organism": {"scientificname": "Homo sapiens", "taxid": 9606}}}}
            if params["id"] == "24842":
                return 200, {"result": {"uids": ["24842"], "24842": {
                    "name": "Tp53", "organism": {"scientificname": "Rattus norvegicus", "taxid": 10116}}}}
            return 200, {"result": {"uids": []}}
        if host == "www.alliancegenome.org" and path.endswith("/MGI:104537"):
            # Real records list accessions alphabetically, unreviewed entries first
            return 200, {"gene": {"geneSymbol": {"displayText": "Brca1"}, "crossReferences": [
                {"name": "UniProtKB:A0A087WP26"}, {"name": "UniProtKB:P48754"}, {"name": "NCBI_Gene:12189"}]}}
        if host == "mygene.info":
            gene_id = path.rsplit("/", 1)[-1]
            return (200, MYGENE_RECORDS[gene_id]) if gene_id in MYGENE_RECORDS else (404, {})
        if host == "rest.uniprot.org" and path.endswith("/search"):
            hit = "gene:Brca1)" in params["query"] and "10090" in params["query"]
            return 200, {"results": [{"primaryAccession": "P48754"}] if hit else []}
        if host == "reactome.org" and "/mapping/UniProt/P48754/" in path:
            return 200, [{"stId": "R-MMU-1", "displayName": "fake mouse pathway", "speciesName": "Mus musculus"}]
        if host == "www.ebi.ac.uk" and path.endswith("/annotation/search"):
            if params["geneProductId"] == "P48754" and params["taxonId"] == "10090":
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

    async def respond(self, request):
        status, body = fake.handle(str(request.url.copy_with(query=None)), dict(request.url.params))
        return httpx.Response(status, json=body)

    monkeypatch.setattr(httpx.AsyncHTTPTransport, "handle_async_request", respond)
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
@pytest.mark.parametrize("query,taxon_id,symbol,gene_id,summary", [
    ("TP53", 9606, "TP53", "7157", "fake human summary"),
    ("Brca1", 10090, "Brca1", "12189", "fake mouse summary"),
    ("Brca1 mouse", 9606, "Brca1", "12189", "fake mouse summary"),
])
async def test_gene_summary_adds_the_description_to_the_resolved_gene(resolver, query, taxon_id, symbol, gene_id, summary):
    result = await resolver.get_gene_summary(query, taxon_id=taxon_id)
    assert (result.gene.symbol, result.gene.ncbi_gene_id, result.summary) == (symbol, gene_id, summary)
    resolved = await resolver.resolve(query, taxon_id=taxon_id)
    assert (result.match_status, result.match_reasons) == (resolved.match_status, resolved.match_reasons)
    sources = [(p.source_database, p.source_id) for p in result.provenance]
    assert sources == [(p.source_database, p.source_id) for p in resolved.resolved_entity.provenance] + [
        ("MyGene.info", gene_id)]


@pytest.mark.asyncio
async def test_gene_summary_keeps_an_ambiguous_match_visible(resolver):
    result = await resolver.get_gene_summary("PSA")
    assert result.match_status == "ambiguous" and result.confidence_score < 0.60
    # This record has no NCBI Gene ID, so the Ensembl ID is used
    assert (result.gene.symbol, result.summary) == ("KLK3", "fake KLK3 summary")
    assert {g.symbol for g in result.alternative_matches} == {"NPEPPS", "PSAT1"}


@pytest.mark.asyncio
async def test_gene_summary_tells_missing_gene_missing_text_and_outage_apart(resolver, upstream, monkeypatch, capsys):
    from biocontext import cli, server

    monkeypatch.setattr(server, "resolver", resolver)
    monkeypatch.setattr(cli, "EntityResolver", lambda: resolver)

    async def ask(query):
        answer = json.loads(await server.get_gene_summary(query))
        code = await cli.run_cli_async(argparse.Namespace(command="gene-info", query=query, taxon=9606))
        assert json.loads(capsys.readouterr().out) == answer
        return answer, code

    answer, code = await ask("BRCA1")
    assert (answer["gene"]["symbol"], answer["summary"], code) == ("BRCA1", None, 0)
    answer, code = await ask('NOT"AGENE')
    assert (answer, code) == ({"status": "not_found", "query": 'NOT"AGENE', "taxon_id": 9606}, 1)

    upstream.down = {"mygene.info"}
    answer, code = await ask("TP53")
    assert (answer["status"], answer["source"], code) == ("upstream_error", "MyGene.info", 3)
    upstream.down = {"*"}
    answer, code = await ask("EGFR")
    assert (answer["status"], answer["source"], code) == ("upstream_error", "HGNC", 3)


@pytest.fixture
def ask(resolver, monkeypatch, capsys):
    """Ask the MCP tool and the CLI command the same question, and check that they agree."""
    from biocontext import cli, server

    monkeypatch.setattr(server, "resolver", resolver)
    monkeypatch.setattr(cli, "EntityResolver", lambda: resolver)

    def without_times(answer):
        # The two requests may be made in different seconds
        sources = [{**p, "retrieved_at": None} for p in answer.get("provenance", [])]
        return {**answer, "provenance": sources}

    async def run(tool, command, **args):
        answer = json.loads(await getattr(server, tool)(**args))
        defaults = {"limit": 5, "aspect": None, "taxon": 9606}
        code = await cli.run_cli_async(argparse.Namespace(command=command, **{**defaults, **args}))
        assert without_times(json.loads(capsys.readouterr().out)) == without_times(answer)
        return answer, code

    return run


@pytest.mark.asyncio
@pytest.mark.parametrize("tool,command,field", [
    ("get_gene_summary", "gene-info", "query"),
    ("get_protein_info", "protein", "accession"),
    ("get_mouse_gene", "mouse", "query"),
    ("annotate_function", "annotate", "query"),
    ("get_go_term", "go", "go_id"),
    ("get_pathways", "pathway", "query"),
    ("get_pathway_details", "pathway-info", "st_id"),
    ("get_target_diseases", "targets", "gene"),
])
async def test_not_found_is_valid_json_for_any_query(ask, tool, command, field):
    query = 'NOT"A\\GENE'
    answer, code = await ask(tool, command, **{field: query})
    assert (answer["status"], answer[field], code) == ("not_found", query, 1)
    assert "reason" not in answer


@pytest.mark.asyncio
async def test_not_found_is_valid_json_for_transcripts_and_papers(resolver, monkeypatch):
    from biocontext import server

    async def nothing(*args, **kwargs):
        return None

    monkeypatch.setattr(server, "resolver", resolver)
    monkeypatch.setattr(resolver.ensembl, "fetch_by_symbol", nothing)
    monkeypatch.setattr(resolver, "get_publication_details", nothing)
    assert json.loads(await server.get_transcripts('A"B')) == {
        "status": "not_found", "query": 'A"B', "species": "homo_sapiens"}
    assert json.loads(await server.get_publication_details('A"B')) == {"status": "not_found", "identifier": 'A"B'}


@pytest.mark.asyncio
@pytest.mark.parametrize("tool,command,source", [
    ("annotate_function", "annotate", "GeneOntology"), ("get_pathways", "pathway", "Reactome"),
])
async def test_gene_without_a_protein_is_inapplicable_to_protein_sources(ask, upstream, tool, command, source):
    answer, code = await ask(tool, command, query="MALAT1")
    assert (answer["status"], code) == ("inapplicable", 1)
    assert answer["reason"] == f"{source} is searched by UniProt accession, and none is known for MALAT1 (Homo sapiens)"

    # The rat gene has a protein; the reason must not claim otherwise
    answer, _ = await ask(tool, command, query="24842")
    assert answer["status"] == "inapplicable"
    assert "human and mouse genes only" in answer["reason"] and "none is known" not in answer["reason"]


@pytest.mark.asyncio
@pytest.mark.parametrize("aspect", ["foo", "F", "go:mf", "molecular_function,biological_process", 'a"b'])
async def test_invalid_aspect_is_an_error_without_any_request(ask, resolver, upstream, aspect):
    answer, code = await ask("annotate_function", "annotate", query="P48754", aspect=aspect)
    assert answer == {"error": f"Invalid aspect '{aspect}'. Valid values: "
                               "molecular_function, biological_process, cellular_component"}
    assert code == 2
    with pytest.raises(ValueError, match="Invalid aspect"):
        await resolver.annotate_gene("P48754", target_aspect=aspect)
    with pytest.raises(ValueError, match="Invalid aspect"):
        await resolver.go.fetch_annotations("P48754", aspect=aspect)
    assert upstream.calls == []


@pytest.mark.asyncio
@pytest.mark.parametrize("aspect,field", [
    ("molecular_function", "molecular_functions"), ("MF", "molecular_functions"),
    ("Biological Process", "biological_processes"), (" bp ", "biological_processes"),
    ("CELLULAR_COMPONENT", "cellular_components"), ("cc", "cellular_components"),
])
async def test_aspect_may_be_abbreviated_and_in_any_case(ask, aspect, field):
    answer, code = await ask("annotate_function", "annotate", query="P48754", aspect=aspect)
    assert (len(answer[field]), answer["total_annotations"], code) == (1, 1, 0)


@pytest.mark.asyncio
@pytest.mark.parametrize("aspect", [None, "", " "])
async def test_no_aspect_means_all_aspects(ask, aspect):
    answer, code = await ask("annotate_function", "annotate", query="P48754", aspect=aspect)
    assert (answer["total_annotations"], code) == (3, 0)


@pytest.mark.asyncio
async def test_missing_identifier_during_an_outage_is_not_called_inapplicable(ask, upstream):
    upstream.down = {"rest.ensembl.org"}
    answer, code = await ask("annotate_function", "annotate", query="MALAT1")
    assert (answer["status"], answer["source"], code) == ("upstream_error", "Ensembl", 3)


@pytest.mark.asyncio
async def test_open_targets_is_inapplicable_to_mouse_genes(ask, resolver, monkeypatch):
    async def no_target(ensembl_gene_id, symbol=None, limit=10):
        return TargetAssociationContext(query=ensembl_gene_id, ensembl_gene_id=ensembl_gene_id, symbol=symbol)

    monkeypatch.setattr(resolver.opentargets, "fetch_target_diseases", no_target)
    answer, code = await ask("get_target_diseases", "targets", gene="Brca1 mouse")
    assert (answer["status"], code) == ("inapplicable", 1)
    assert "human genes only" in answer["reason"] and "Brca1 (Mus musculus)" in answer["reason"]
    # A human gene without associations is an empty result, and the SDK result is unchanged
    answer, code = await ask("get_target_diseases", "targets", gene="TP53")
    assert (answer["total_associations"], code) == (0, 0)
    assert (await resolver.get_target_diseases("Brca1 mouse")).associations == []


@pytest.mark.asyncio
async def test_mouse_tool_does_not_return_a_human_gene(ask):
    answer, code = await ask("get_mouse_gene", "mouse", query="1956")
    assert (answer["status"], code) == ("inapplicable", 1)
    assert answer["reason"] == "The query matches EGFR (Homo sapiens), which is not a mouse gene"
    answer, code = await ask("get_mouse_gene", "mouse", query="Brca1")
    assert (answer["symbol"], answer["taxon_id"], code) == ("Brca1", 10090, 0)


def test_gene_info_command_is_reachable(resolver, monkeypatch, capsys):
    from biocontext import cli

    monkeypatch.setattr(cli, "EntityResolver", lambda: resolver)
    monkeypatch.setattr("sys.argv", ["biocontext", "gene-info", "Brca1", "--taxon", "10090"])
    with pytest.raises(SystemExit) as stopped:
        cli.main()
    assert stopped.value.code == 0
    assert json.loads(capsys.readouterr().out)["summary"] == "fake mouse summary"


@pytest.mark.asyncio
async def test_mcp_tool_schemas_keep_their_parameters():
    from biocontext.server import mcp

    tools = {t.name: t for t in await mcp.list_tools()}
    assert len(tools) == 17
    assert set(tools["get_gene_summary"].model_dump(by_alias=True)["inputSchema"]["properties"]) == {"query", "taxon_id"}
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


def _reason(result, rule):
    return next(r.details for r in result.match_reasons if r.rule == rule)


@pytest.mark.asyncio
@pytest.mark.parametrize("query,taxon_id,symbol,found_taxon,status", [
    ("p53 human", 9606, "TP53", 9606, "alias"),
    ("p53 protein", 9606, "TP53", 9606, "alias"),
    ("TP53 human", 9606, "TP53", 9606, "exact"),
    ("BRCA1 gene", 9606, "BRCA1", 9606, "exact"),
    ("Homo sapiens BRCA1 protein", 9606, "BRCA1", 9606, "exact"),
    ("Brca1 mouse", 9606, "Brca1", 10090, "ncbi_matched"),
    ("mus musculus Brca1 gene", 9606, "Brca1", 10090, "ncbi_matched"),
    ("BRCA1 human", 10090, "BRCA1", 9606, "exact"),
    ("gene 7157", 9606, "TP53", 9606, "exact"),
])
async def test_qualifier_words_are_interpreted(resolver, query, taxon_id, symbol, found_taxon, status):
    result = await resolver.resolve(query, taxon_id=taxon_id)
    gene = result.resolved_entity
    assert (gene.symbol, gene.taxon_id, result.match_status) == (symbol, found_taxon, status)
    assert result.query == query
    details = _reason(result, "query_interpreted")
    assert query in details
    assert ("overrides" in details) is (taxon_id != found_taxon)
    assert "taxon_mismatch" not in _rules(result)


@pytest.mark.parametrize("query", [
    "TP53", "insulin receptor", "tumor necrosis factor", "breast cancer", "mouse", "human gene", "homo sapiens",
    "p53 human mouse", "protein C", "protein 14", "",
])
def test_other_words_are_not_stripped(query):
    assert interpret_query(query) is None


def test_interpretation_keeps_the_rest_of_the_name():
    assert interpret_query("human insulin receptor") == ("insulin receptor", 9606)


@pytest.mark.asyncio
@pytest.mark.parametrize("query", [
    "breast cancer", "EGFR lung cancer", "hello world", "HER2 receptor", "insulin receptor", "TP53 OR BRCA1",
    "human gene", "TP54 x", "TP54 protein", "what is TP53?",
])
async def test_text_without_exact_match_is_unresolved(resolver, query):
    result = await resolver.resolve(query)
    assert (result.match_status, result.resolved_entity, result.confidence_score) == ("unresolved", None, 0.0)
    assert result.query == query
    assert "upstream_unavailable" not in _rules(result)


@pytest.mark.asyncio
async def test_records_that_do_not_contain_the_alias_are_rejected(resolver, monkeypatch):
    async def loose_search(path):
        docs = [] if "/symbol/" in path else [HGNC_GENES["HCVS"], HGNC_GENES["KLK3"]]
        return docs, SourceResponse(data=None, retrieved_at="2026-01-01T00:00:00Z")

    monkeypatch.setattr(resolver.hgnc, "_fetch_docs", loose_search)
    assert await resolver.hgnc.search_alias("AAA") is None
    assert [g.symbol for g in (await resolver.hgnc.search_alias("psa"))["genes"]] == ["KLK3"]


@pytest.mark.asyncio
async def test_query_text_is_quoted_in_paths(resolver, upstream):
    assert (await resolver.resolve("oct3/4")).resolved_entity.symbol == "POU5F1"
    await resolver.resolve("A#B C%2FD")
    assert "https://rest.genenames.org/fetch/symbol/A%23B%20C%252FD" in upstream.calls


@pytest.mark.asyncio
async def test_shared_alias_with_decisive_name_lists_the_other_genes(resolver):
    result = await resolver.resolve("CAP")
    assert (result.resolved_entity.symbol, result.match_status, result.confidence_score) == ("CAP1", "alias", 0.85)
    others = {g.symbol for g in result.alternative_matches}
    assert others == {"HACD1", "SERPINB6", "LNPEP", "BRD4", "SORBS1"}
    assert all(symbol in _reason(result, "shared_alias") for symbol in others)


@pytest.mark.asyncio
@pytest.mark.parametrize("query,best,others", [
    ("PSA", "KLK3", {"NPEPPS", "PSAT1"}),
    ("PSA human", "KLK3", {"NPEPPS", "PSAT1"}),
    ("AMY1", "AMY1A", {"AMY1B", "AMY1C"}),  # shared previous symbol
])
async def test_shared_alias_without_decisive_signal_is_ambiguous(resolver, upstream, query, best, others):
    result = await resolver.resolve(query)
    assert (result.resolved_entity.symbol, result.match_status) == (best, "ambiguous")
    assert result.confidence_score < 0.60
    assert {g.symbol for g in result.alternative_matches} == others
    assert "shared_alias" in _rules(result)

    upstream.calls.clear()
    assert await resolver.resolve(query) == result  # the cache keeps the alternatives
    assert upstream.calls == []


@pytest.mark.asyncio
async def test_previous_symbol_outranks_alias_of_another_gene(resolver):
    result = await resolver.resolve("INT1")
    assert (result.resolved_entity.symbol, result.match_status, result.confidence_score) == ("WNT1", "alias", 0.85)
    assert [g.symbol for g in result.alternative_matches] == ["INTS1"]


@pytest.mark.asyncio
async def test_alternatives_are_bounded(resolver, monkeypatch):
    many = {f"GENE{i}": _doc(f"GENE{i}", "x", f"HGNC:{i}", alias_symbol=["MANY"]) for i in range(15)}
    monkeypatch.setitem(globals(), "HGNC_GENES", many)
    result = await resolver.resolve("MANY")
    assert len(result.alternative_matches) == 10
    assert "14 other gene(s)" in _reason(result, "shared_alias")


@pytest.mark.asyncio
async def test_results_cached_by_older_versions_are_ignored(resolver):
    wrong = (await resolver.resolve("BRCA1")).model_dump()
    resolver.cache.set("resolver", "res:v3:p53:9606", wrong)
    resolver.cache.set("hgnc", "alias:P53", wrong["resolved_entity"])
    assert (await resolver.resolve("p53")).resolved_entity.symbol == "TP53"


@pytest.mark.asyncio
async def test_outage_is_reported_for_interpreted_query(resolver, upstream):
    upstream.down = {"rest.genenames.org"}
    result = await resolver.resolve("p53 human")
    assert result.match_status == "unresolved"
    assert {"query_interpreted", "upstream_unavailable"} <= set(_rules(result))
    upstream.down = set()
    assert (await resolver.resolve("p53 human")).resolved_entity.symbol == "TP53"


@pytest.mark.asyncio
async def test_consumers_do_not_treat_ambiguous_as_resolved(resolver, monkeypatch):
    summary = await resolver.resolve_batch(["TP53", "PSA", "hello world"])
    assert (summary.resolved_count, summary.ambiguous_count, summary.unresolved_count) == (1, 1, 1)
    assert summary.success_rate == 0.3333

    sub = await KnowledgeGraphBuilder(resolver).build_gene_subgraph("PSA", include_literature=False)
    assert sub.root_node_id == "gene:KLK3"
    assert any("ambiguous" in w and "NPEPPS" in w for w in sub.warnings)

    searched = []

    async def search_publications(query, limit):
        searched.append(query)
        return LiteratureContext(query=query)

    monkeypatch.setattr(resolver.literature, "search_publications", search_publications)
    await resolver.get_supporting_publications("PSA")
    await resolver.get_supporting_publications("p53")
    assert searched == ["PSA", "TP53"]


def test_versions_come_from_package_metadata():
    from importlib.metadata import version

    from biocontext.api import API_VERSION
    from biocontext.config import ClientConfig

    assert API_VERSION == version("biocontext-mcp")
    assert f"BioContext/{API_VERSION} " in ClientConfig.DEFAULT_USER_AGENT
