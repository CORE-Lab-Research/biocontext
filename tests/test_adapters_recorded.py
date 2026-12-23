"""Offline tests of every adapter against recorded responses of its source.

The success and not-found cases replay the files in tests/recordings/ (see
recorded_upstream.py). Outages and rate limiting cannot be recorded on demand, so those
cases replace the status of the recorded exchanges with 503 or 429.
"""

import re

import httpx
import pytest
from recorded_upstream import CALLS, Recording

from biocontext import adapters
from biocontext.base import SQLiteCache, UpstreamError

SOURCES = list(CALLS)


class Replay:
    """Answers requests from the recordings, or with `status` for the first `failures` of each request."""

    def __init__(self):
        self.recordings = {source: Recording.load(source) for source in SOURCES}
        self.requests = []
        self.status = 503
        self.failures = 0

    def handle(self, request):
        same = sum(r.url == request.url and r.content == request.content for r in self.requests)
        self.requests.append(request)
        if same < self.failures:
            return httpx.Response(self.status, text="Too Many Requests" if self.status == 429 else "Unavailable")
        for recording in self.recordings.values():
            response = recording.find(request)
            if response:
                return response
        pytest.fail(f"Not recorded: {request.method} {request.url}. Run tests/recorded_upstream.py.")


@pytest.fixture
def replay(monkeypatch):
    replay = Replay()

    async def respond(self, request):
        return replay.handle(request)

    monkeypatch.setattr(httpx.AsyncHTTPTransport, "handle_async_request", respond)
    monkeypatch.setattr("biocontext.base.RETRY_BACKOFF_SEC", 0.0)
    return replay


@pytest.fixture
def adapter(replay, tmp_path):
    def create(source):
        return CALLS[source][0](cache=SQLiteCache(db_path=str(tmp_path / f"{source}.db")))
    return create


def test_every_adapter_is_recorded():
    assert {cls.__name__ for cls, _ in CALLS.values()} == set(adapters.__all__)


def _origin(item):
    (entry,) = item.provenance
    return entry.source_database, entry.source_id, entry.source_version


@pytest.mark.asyncio
async def test_hgnc(adapter):
    hgnc = adapter("HGNC")
    for gene in (await hgnc.fetch_by_symbol("TP53"), await hgnc.fetch_by_entrez_id("7157")):
        assert (gene.symbol, gene.hgnc_id, gene.ncbi_gene_id) == ("TP53", "HGNC:11998", "7157")
        assert (gene.ensembl_gene_id, gene.uniprot_ids) == ("ENSG00000141510", ["P04637"])
        assert gene.location.chromosome == "17p13.1"
        assert _origin(gene) == ("HGNC", "HGNC:11998", None)
    found = await hgnc.search_alias("HER2")
    assert ([g.symbol for g in found["genes"]], found["total"], found["decisive"]) == (["ERBB2"], 1, True)
    assert [g.symbol for g in await hgnc.search_fuzzy("TP54")] == ["TP53"]
    assert await hgnc.fetch_by_symbol("NOTAGENE1") is None


@pytest.mark.asyncio
async def test_ncbi(adapter):
    ncbi = adapter("NCBI")
    gene = await ncbi.fetch_by_id("7157")
    assert (gene.symbol, gene.taxon_id, gene.species) == ("TP53", 9606, "Homo sapiens")
    assert "P53" in gene.synonyms
    assert _origin(gene) == ("NCBI", "7157", None)
    mouse = (await ncbi.resolve_gene("Trp53", taxon_id=10090))["entity"]
    assert (mouse.symbol, mouse.ncbi_gene_id, mouse.taxon_id) == ("Trp53", "22059", 10090)
    # NCBI answers an unknown ID with HTTP 200 and a document that only has an error
    assert await ncbi.fetch_by_id("999999999") is None
    assert await ncbi.resolve_gene("NOTAGENE1") is None


@pytest.mark.asyncio
async def test_uniprot(adapter):
    uniprot = adapter("UniProt")
    protein = await uniprot.fetch_by_accession("P04637")
    assert (protein.accession, protein.entry_name, protein.gene_symbol) == ("P04637", "P53_HUMAN", "TP53")
    assert (protein.name, protein.sequence_length, protein.taxon_id) == ("Cellular tumor antigen p53", 393, 9606)
    assert _origin(protein) == ("UniProt", "P04637", "2026_04")
    assert (await uniprot.resolve_gene("TP53"))["accession"] == "P04637"
    assert await uniprot.fetch_by_accession("Q00000") is None
    assert await uniprot.resolve_gene("NOTAGENE1") is None


@pytest.mark.asyncio
async def test_ensembl(adapter):
    ensembl = adapter("Ensembl")
    for gene in (await ensembl.fetch_by_id("ENSG00000141510"), await ensembl.fetch_by_symbol("homo_sapiens", "TP53")):
        assert (gene.symbol, gene.ensembl_gene_id, gene.hgnc_id) == ("TP53", "ENSG00000141510", "HGNC:11998")
        assert gene.name == "tumor protein p53"
        location = gene.location
        assert (location.chromosome, location.strand, location.assembly) == ("17", "-", "GRCh38")
        assert location.start < location.end
        (canonical,) = [t for t in gene.transcripts if t.is_canonical]
        assert (canonical.transcript_id, canonical.protein_id) == ("ENST00000269305", "ENSP00000269305")
        assert canonical.exons and all(e.start <= e.end for e in canonical.exons)
        assert _origin(gene) == ("Ensembl", "ENSG00000141510", "116")
    (ortholog,) = await ensembl.fetch_orthologs("ENSG00000141510")
    assert (ortholog.target_gene_id, ortholog.orthology_type) == ("ENSMUSG00000059552", "ortholog_one2one")
    assert await ensembl.fetch_mgi_id("ENSMUSG00000059552") == "MGI:98834"
    assert await ensembl.fetch_by_id("ENSG00000000000") is None


@pytest.mark.asyncio
async def test_mgi(adapter):
    mgi = adapter("MGI")
    gene = await mgi.fetch_by_mgi_id("MGI:98834")
    assert (gene.symbol, gene.mgi_id, gene.ncbi_gene_id, gene.taxon_id) == ("Trp53", "MGI:98834", "22059", 10090)
    assert "P02340" in gene.uniprot_ids and "p53" in gene.synonyms
    assert (gene.location.chromosome, gene.location.assembly) == ("11", "GRCm39")
    assert _origin(gene) == ("MGI", "MGI:98834", "Alliance 9.3.0")
    assert await mgi.fetch_by_mgi_id("MGI:999999999") is None


@pytest.mark.asyncio
async def test_mygene(adapter):
    mygene = adapter("MyGene.info")
    gene = await mygene.fetch_by_id("7157")
    assert (gene.symbol, gene.hgnc_id, gene.ncbi_gene_id) == ("TP53", "HGNC:11998", "7157")
    assert (gene.ensembl_gene_id, gene.uniprot_ids[0]) == ("ENSG00000141510", "P04637")
    location = gene.location
    assert (location.chromosome, location.strand, location.assembly) == ("17", "-", "GRCh38")
    assert gene.summary.startswith("This gene encodes a tumor suppressor protein")
    source, source_id, version = _origin(gene)
    assert (source, source_id) == ("MyGene.info", "7157") and re.fullmatch(r"\d{8}", version)
    assert await mygene.fetch_by_id("999999999") is None


@pytest.mark.asyncio
async def test_mygene_picks_the_ensembl_gene_on_the_chromosome(adapter):
    mygene = adapter("MyGene.info")
    # MICA has copies on alternative haplotypes, Trp53 one in another mouse species
    mica = await mygene.fetch_by_id("ENSG00000204520")
    assert (mica.symbol, mica.ensembl_gene_id, mica.location.chromosome) == ("MICA", "ENSG00000204520", "6")
    mouse = await mygene.fetch_by_id("22059")
    assert (mouse.symbol, mouse.mgi_id, mouse.ensembl_gene_id) == ("Trp53", "MGI:98834", "ENSMUSG00000059552")
    assert (mouse.location.chromosome, mouse.location.assembly) == ("11", "GRCm39")
    # SHOX is on X and Y: neither is more right than the other
    shox = await mygene.fetch_by_id("6473")
    assert (shox.symbol, shox.ensembl_gene_id, shox.location) == ("SHOX", None, None)


@pytest.mark.asyncio
async def test_mygene_search_by_name(adapter, replay):
    mygene = adapter("MyGene.info")
    assert [g.symbol for g in await mygene.search_by_name("tp53")] == ["TP53"]
    shared = await mygene.search_by_name("PSA")
    assert {g.symbol for g in shared} == {"KLK3", "NPEPPS", "PLAG1", "PROS1", "PSAT1"}
    assert all(g.provenance[0].source_id == g.ncbi_gene_id for g in shared)
    assert await mygene.search_by_name("NOTAGENE1") == []
    replay.requests.clear()
    assert await mygene.search_by_name('x" OR symbol:"TP53') == []
    assert replay.requests == []


def test_mygene_ignores_partial_names_and_uncertain_data(adapter):
    mygene = adapter("MyGene.info")
    rat = mygene.normalize({"_id": "24842", "taxid": 10116, "symbol": "Tp53", "alias": "p53", "genomic_pos": {
        "chr": "10", "start": 1, "end": 2, "strand": 1, "ensemblgene": "ENSRNOG00000010756"}})
    # The assembly of the rat coordinates is not certain, so they are left out
    assert (rat.species, rat.synonyms, rat.location) == ("Rattus norvegicus", ["p53"], None)
    assert rat.ensembl_gene_id == "ENSRNOG00000010756"
    unnamed = mygene.normalize({"_id": "ENSG00000294541", "taxid": 9606, "ensembl": {"gene": "ENSG00000294541"}})
    assert (unnamed.symbol, unnamed.ensembl_gene_id) == ("ENSG00000294541", "ENSG00000294541")


@pytest.mark.asyncio
async def test_gene_ontology(adapter):
    go = adapter("GeneOntology")
    term = await go.fetch_term("GO:0006915")
    assert (term["name"], term["aspect"], term["is_obsolete"]) == ("apoptotic process", "biological_process", False)
    assert term["provenance"][0]["source_version"] == "2026-12-16"
    annotations, provenance = await go.fetch_annotations_with_provenance(
        "P04637", aspect="biological_process", limit=4)
    by_id = {a.go_id: a for a in annotations}
    # The annotations come without names, which are looked up separately
    assert by_id["GO:0006974"].name == "DNA damage response"
    assert by_id["GO:0006974"].evidence_code == "IDA"
    assert all(a.name and a.aspect == "biological_process" for a in annotations)
    assert [(p.source_id, p.source_version) for p in provenance] == [("P04637", None)]
    assert await go.fetch_term("GO:9999999") is None
    assert await go.fetch_annotations("Q99ZZ9") == []


@pytest.mark.asyncio
async def test_reactome(adapter):
    reactome = adapter("Reactome")
    pathways, provenance = await reactome.fetch_pathways_with_provenance("P04637", limit=3)
    assert len(pathways) == 3
    assert (pathways[0].st_id, pathways[0].species) == ("R-HSA-111448", "Homo sapiens")
    assert pathways[0].name == "Activation of NOXA and translocation to mitochondria"
    assert provenance[0].source_version == "99"
    details = await reactome.fetch_pathway_details("R-HSA-5357801")
    assert details["name"] == "Programmed Cell Death" and details["summary"]
    assert await reactome.fetch_pathways_by_uniprot("Q99ZZ9") == []
    assert await reactome.fetch_pathway_details("R-HSA-999999999") is None


@pytest.mark.asyncio
async def test_mondo(adapter):
    mondo = adapter("MONDO")
    disease = await mondo.fetch_by_id("MONDO:0018875")
    assert (disease.mondo_id, disease.name) == ("MONDO:0018875", "Li-Fraumeni syndrome")
    assert disease.description and disease.synonyms and disease.cross_references
    assert _origin(disease) == ("MONDO", "MONDO:0018875", "2026-12-01")
    assert "MONDO:0018875" in [d.mondo_id for d in await mondo.search_disease("Li-Fraumeni syndrome", limit=3)]
    assert await mondo.fetch_by_id("MONDO:9999999") is None
    assert await mondo.search_disease("notadisease1") == []


@pytest.mark.asyncio
async def test_open_targets(adapter):
    open_targets = adapter("OpenTargets")
    context = await open_targets.fetch_target_diseases("ENSG00000157764", limit=3)
    assert (context.symbol, len(context.associations)) == ("BRAF", 3)
    best = context.associations[0]
    assert (best.disease_id, best.disease_name) == ("MONDO:0015280", "cardiofaciocutaneous syndrome")
    assert best.score == 0.877 and best.datatype_scores
    assert context.total_associations > 3
    assert _origin(context) == ("OpenTargets", "ENSG00000157764", "26.09")
    unknown = await open_targets.fetch_target_diseases("ENSG00000000000", limit=3)
    assert (unknown.total_associations, unknown.associations) == (0, [])


@pytest.mark.asyncio
async def test_europe_pmc(adapter):
    literature = adapter("EuropePMC")
    publication = await literature.fetch_by_id("30514107")
    assert publication.pmid == "30514107" and publication.title and publication.authors
    assert publication.doi and publication.pub_year
    assert _origin(publication) == ("EuropePMC", "30514107", None)
    context = await literature.search_publications("TP53", limit=2)
    assert len(context.publications) == 2 and context.total_hits > 2
    assert await literature.fetch_by_id("999999999") is None
    assert (await literature.search_publications("notagene1", limit=2)).total_hits == 0


@pytest.mark.asyncio
@pytest.mark.parametrize("source", SOURCES)
async def test_results_are_the_same_from_the_cache(adapter, replay, source):
    subject, call = adapter(source), CALLS[source][1][0]
    first = await call(subject)
    replay.requests.clear()
    assert await call(subject) == first
    assert replay.requests == []


@pytest.mark.asyncio
@pytest.mark.parametrize("status", [503, 429])
@pytest.mark.parametrize("source", SOURCES)
async def test_failures_are_retried_and_then_reported(adapter, replay, source, status):
    subject, call = adapter(source), CALLS[source][1][0]
    replay.status, replay.failures = status, 1000
    with pytest.raises(UpstreamError, match=f"HTTP {status}") as error:
        await call(subject)
    assert error.value.source == subject.name
    assert len(replay.requests) >= 3
    # The failure is not remembered
    replay.failures = 0
    assert await call(subject)


@pytest.mark.asyncio
@pytest.mark.parametrize("source", SOURCES)
async def test_a_rate_limited_request_succeeds_when_repeated(adapter, replay, source):
    expected = await CALLS[source][1][0](adapter(source))
    replay.requests.clear()
    replay.status, replay.failures = 429, 2
    subject = adapter(source)
    subject.cache.clear()
    result = await CALLS[source][1][0](subject)

    def content(item):
        data = item if isinstance(item, dict) else item.model_dump() if hasattr(item, "model_dump") else item
        return {k: v for k, v in data.items() if k != "provenance"} if isinstance(data, dict) else data

    assert content(result) == content(expected)
