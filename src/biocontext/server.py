"""MCPServer stdio server exposing BioContext tools to AI/LLM clients."""

import functools
import json

from mcp.server.mcpserver import MCPServer
from biocontext.adapters.gene_ontology import parse_aspect
from biocontext.base import UpstreamError
from biocontext.resolver import MOUSE_TAXON, EntityResolver, other_species_reason, raise_if_unavailable
from biocontext.schemas import ResolutionResult
from biocontext.status import no_result, upstream_error

# Initialize MCP Server (mcp >= 2.x)
mcp = MCPServer("BioContext")
resolver = EntityResolver()


def report_upstream_errors(func):
    """Return an explicit JSON error when an upstream database does not answer."""

    @functools.wraps(func)
    async def wrapper(*args, **kwargs):
        try:
            return await func(*args, **kwargs)
        except UpstreamError as e:
            return upstream_error(e)

    return wrapper


@mcp.tool()
@report_upstream_errors
async def resolve_gene(
    query: str,
    taxon_id: int = 9606,
    chromosome: str | None = None,
    locus_type: str | None = None
) -> str:
    """Resolve an ambiguous gene symbol, alias, or accession to an authoritative entity.

    Args:
        query: Gene symbol (e.g. TP53), alias (e.g. HER2, p53), or accession. May name the organism (e.g. 'p53 mouse').
        taxon_id: NCBI Taxonomy ID (default: 9606 for human). An organism named in the query takes precedence.
        chromosome: Optional chromosome hint for disambiguation (e.g. '17' or 'chr17').
        locus_type: Optional biotype hint (e.g. 'protein-coding', 'pseudogene').

    Returns:
        JSON string containing the resolved canonical gene entity, cross-references, and match audit trail.
        If match_status is 'ambiguous', several genes share the alias: resolved_entity is only the best guess and
        alternative_matches lists the others, so ask which gene is meant instead of assuming.
    """
    from biocontext.schemas import ResolutionContext
    context = None
    if chromosome or locus_type:
        context = ResolutionContext(chromosome=chromosome, locus_type=locus_type)

    result: ResolutionResult = await resolver.resolve(query=query, taxon_id=taxon_id, context=context)
    return result.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_gene_summary(query: str, taxon_id: int = 9606) -> str:
    """Describe what a gene does in a short text, usually written by RefSeq (via MyGene.info).

    Much shorter than resolve_gene, which also returns all transcripts.

    Args:
        query: Gene symbol (e.g. TP53), alias (e.g. HER2, p53), or accession. May name the organism (e.g. 'p53 mouse').
        taxon_id: NCBI Taxonomy ID (default: 9606 for human). An organism named in the query takes precedence.

    Returns:
        JSON string with the gene, its summary (null if it has none), and how the query was matched.
        If match_status is 'ambiguous', several genes share the alias: the summary describes only the best guess and
        alternative_matches lists the others, so ask which gene is meant instead of assuming.
    """
    result = await resolver.get_gene_summary(query, taxon_id=taxon_id)
    if not result:
        return no_result(query=query, taxon_id=taxon_id)
    return result.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_protein_info(accession: str) -> str:
    """Fetch structured protein details from UniProt by primary accession.

    Args:
        accession: UniProt accession ID (e.g. P04637).

    Returns:
        JSON string containing protein name, gene, length, mass, and organism.
    """
    protein = await resolver.uniprot.fetch_by_accession(accession)
    if not protein:
        return no_result(accession=accession)
    return protein.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def batch_resolve_genes(
    queries: list[str],
    taxon_id: int = 9606,
    concurrency: int = 10
) -> str:
    """Resolve a list of gene identifiers/aliases in batch with concurrency control and performance metrics.

    Args:
        queries: List of gene symbols or aliases (e.g. ["TP53", "HER2", "EGFR", "7157", "P04637"]).
        taxon_id: NCBI Taxonomy ID (default: 9606 for human).
        concurrency: Maximum concurrent requests (default: 10).

    Returns:
        JSON string containing the batch resolution summary, success rate, and resolved entities.
    """
    summary = await resolver.resolve_batch(queries=queries, taxon_id=taxon_id, concurrency=concurrency)
    return summary.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_transcripts(query: str, species: str = "homo_sapiens") -> str:
    """Fetch transcripts, canonical isoform, and exon structures from Ensembl.

    Args:
        query: Ensembl Gene ID (e.g. ENSG00000141510) or gene symbol (e.g. TP53).
        species: Species name (default: 'homo_sapiens' or 'mus_musculus').

    Returns:
        JSON string containing gene coordinates and transcript variants with exon models.
    """
    query_clean = query.strip()
    if query_clean.upper().startswith("ENS"):
        gene = await resolver.ensembl.fetch_by_id(query_clean, expand=True)
    else:
        gene = await resolver.ensembl.fetch_by_symbol(species=species, symbol=query_clean, expand=True)

    if not gene:
        return no_result(query=query_clean, species=species)

    return gene.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def find_orthologs(
    query: str,
    target_species: str = "mus_musculus",
    source_species: str = "homo_sapiens"
) -> str:
    """Identify corresponding orthologous genes across species via Ensembl.

    Args:
        query: Gene symbol (e.g. TP53) or Ensembl Gene ID (e.g. ENSG00000141510).
        target_species: Target species (default: 'mus_musculus', 'danio_rerio', etc.).
        source_species: Source species (default: 'homo_sapiens').

    Returns:
        JSON string containing list of orthologous genes with identity and relation type.
    """
    orthologs = await resolver.ensembl.fetch_orthologs(
        gene_id_or_symbol=query,
        target_species=target_species,
        source_species=source_species
    )
    return "[" + ",\n".join(o.model_dump_json(indent=2) for o in orthologs) + "]"


@mcp.tool()
@report_upstream_errors
async def get_mouse_gene(query: str) -> str:
    """Resolve mouse gene details and MGI identifiers (Mus musculus).

    Args:
        query: Mouse gene symbol (e.g. 'Trp53') or MGI ID (e.g. 'MGI:98834') or Ensembl ID.

    Returns:
        JSON string containing the resolved mouse gene entity with MGI identifier.
        The status is 'inapplicable' if the query identifies a gene of another species.
    """
    clean_q = query.strip()
    if clean_q.upper().startswith("MGI:"):
        gene = await resolver.mgi.fetch_by_mgi_id(clean_q)
        if gene:
            return gene.model_dump_json(indent=2)

    res = await resolver.resolve(query=clean_q, taxon_id=10090)
    raise_if_unavailable(res)
    gene = res.resolved_entity
    if gene and gene.taxon_id == MOUSE_TAXON:
        return gene.model_dump_json(indent=2)

    return no_result(other_species_reason(gene), query=clean_q, taxon_id=MOUSE_TAXON)


@mcp.tool()
@report_upstream_errors
async def annotate_function(
    query: str,
    taxon_id: int = 9606,
    aspect: str | None = None,
    limit: int = 25
) -> str:
    """Fetch Gene Ontology functional annotations (MF, BP, CC) for a gene or protein.

    Args:
        query: Gene symbol (e.g. 'TP53'), alias, or UniProt accession (e.g. 'P04637').
        taxon_id: NCBI Taxonomy ID (default: 9606 for human).
        aspect: Optional filter: 'molecular_function' (or 'MF'), 'biological_process' ('BP'), or
            'cellular_component' ('CC').
        limit: Maximum number of annotations per aspect (default: 25).

    Returns:
        JSON string containing the functional profile structured into MF, BP, and CC with evidence codes.
        The status is 'inapplicable' if the gene exists but has no known protein to look up.
        On an invalid aspect, a JSON object with an 'error' field.
    """
    try:
        aspect = parse_aspect(aspect)
    except ValueError as e:
        return json.dumps({"error": str(e)})

    profile = await resolver.annotate_gene(
        query=query,
        taxon_id=taxon_id,
        max_terms_per_aspect=limit,
        target_aspect=aspect
    )
    if not profile:
        reason = await resolver.inapplicable_reason(query, resolver.go.name, taxon_id=taxon_id)
        return no_result(reason, query=query, taxon_id=taxon_id)

    return profile.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_go_term(go_id: str) -> str:
    """Fetch metadata and functional definition for a Gene Ontology (GO) term ID.

    Args:
        go_id: Gene Ontology identifier (e.g. 'GO:0006915').

    Returns:
        JSON string containing term name, definition, aspect, and synonyms.
    """
    term = await resolver.go.fetch_term(go_id)
    if not term:
        return no_result(go_id=go_id)

    return json.dumps(term, indent=2)


@mcp.tool()
@report_upstream_errors
async def get_pathways(
    query: str,
    taxon_id: int = 9606,
    species: str | None = None,
    limit: int = 20
) -> str:
    """Fetch biological pathways involving a gene or protein from Reactome.

    Args:
        query: Gene symbol (e.g. 'TP53'), alias, or UniProt accession (e.g. 'P04637').
        taxon_id: NCBI Taxonomy ID (default: 9606 for human).
        species: Species name, e.g. 'Mus musculus' (default: the species of the resolved gene).
        limit: Maximum number of pathways to return (default: 20).

    Returns:
        JSON string containing the list of pathways with names, stable IDs, and Reactome links.
        The status is 'inapplicable' if the gene exists but has no known protein to look up.
    """
    context = await resolver.get_pathways(
        query=query,
        taxon_id=taxon_id,
        species=species,
        limit=limit
    )
    if not context:
        reason = await resolver.inapplicable_reason(query, resolver.reactome.name, taxon_id=taxon_id)
        return no_result(reason, query=query, taxon_id=taxon_id)

    return context.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_pathway_details(st_id: str) -> str:
    """Fetch detailed information for a Reactome pathway by its stable identifier.

    Args:
        st_id: Reactome pathway stable ID (e.g. 'R-HSA-5357801' for Programmed Cell Death).

    Returns:
        JSON string containing pathway name, species, summary text, and diagram availability.
    """
    details = await resolver.reactome.fetch_pathway_details(st_id)
    if not details:
        return no_result(st_id=st_id)

    return json.dumps(details, indent=2)


@mcp.tool()
@report_upstream_errors
async def resolve_disease(query: str, limit: int = 5) -> str:
    """Resolve a disease name, synonym, or MONDO identifier against the MONDO Disease Ontology.

    Args:
        query: Disease name (e.g. 'Li-Fraumeni syndrome', 'Breast cancer'), synonym, or ID ('MONDO:0018875').
        limit: Maximum number of matches to return (default: 5).

    Returns:
        JSON string containing the list of resolved disease entities with MONDO IDs, definitions, and cross-references.
    """
    diseases = await resolver.resolve_disease(query=query, limit=limit)
    return json.dumps([d.model_dump() for d in diseases], indent=2)


@mcp.tool()
@report_upstream_errors
async def get_target_diseases(gene: str, limit: int = 10) -> str:
    """Fetch evidence-backed therapeutic target-disease associations from Open Targets Platform.

    Args:
        gene: Gene symbol (e.g. 'TP53', 'BRAF', 'EGFR') or Ensembl Gene ID ('ENSG00000141510').
        limit: Maximum number of top disease associations to return (default: 10).

    Returns:
        JSON string containing associated diseases, evidence scores (0.0-1.0), and datatype evidence breakdowns.
        The status is 'inapplicable' for genes that Open Targets does not cover, such as mouse genes.
    """
    context = await resolver.get_target_diseases(gene_query=gene, limit=limit)
    if not context or not context.associations:
        reason = await resolver.inapplicable_reason(gene, resolver.opentargets.name)
        if reason or not context:
            return no_result(reason, gene=gene)

    return context.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_supporting_publications(query: str, limit: int = 5) -> str:
    """Fetch authoritative supporting scientific literature from Europe PMC / PubMed.

    Args:
        query: Gene symbol (e.g. 'TP53'), disease name, or scientific query string.
        limit: Maximum number of peer-reviewed publications to return (default: 5).

    Returns:
        JSON string containing publication titles, journal, year, authors, abstract, and citation counts.
    """
    context = await resolver.get_supporting_publications(query=query, limit=limit)
    return context.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def get_publication_details(identifier: str) -> str:
    """Fetch detailed metadata for a specific scientific paper by PMID, PMCID, or DOI.

    Args:
        identifier: Publication identifier (e.g. PMID '30514107', PMCID 'PMC6280721', or DOI '10.1038/s41586-018-0774-4').

    Returns:
        JSON string containing full paper metadata, abstract, and direct web links.
    """
    pub = await resolver.get_publication_details(identifier=identifier)
    if not pub:
        return no_result(identifier=identifier)

    return pub.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def build_entity_subgraph(
    query: str,
    taxon_id: int = 9606,
    include_pathways: bool = True,
    include_go: bool = True,
    include_diseases: bool = True,
    include_literature: bool = True,
) -> str:
    """Construct an ontological Knowledge Subgraph centered on a biological entity (PRD-21).

    Connects the seed gene across multiple biological layers:
    - Encoded proteins (UniProt)
    - Transcripts (Ensembl)
    - Reactome pathways
    - Gene Ontology terms (processes & molecular functions)
    - Disease associations with evidence scores (Open Targets)
    - Key supporting peer-reviewed publications (Europe PMC)

    Args:
        query: Gene symbol (e.g. 'TP53', 'BRCA1', 'EGFR') or alias.
        taxon_id: NCBI Taxonomy ID (default: 9606 for human).
        include_pathways: Include Reactome pathway nodes and edges (default: True).
        include_go: Include Gene Ontology nodes and edges (default: True).
        include_diseases: Include Open Targets disease association nodes and edges (default: True).
        include_literature: Include Europe PMC publication nodes and edges (default: True).

    Returns:
        JSON string representing the connected subgraph nodes, edges, weights, and provenance.
    """
    from biocontext.graph.builder import KnowledgeGraphBuilder
    builder = KnowledgeGraphBuilder(resolver=resolver)
    subgraph = await builder.build_gene_subgraph(
        query=query,
        taxon_id=taxon_id,
        include_pathways=include_pathways,
        include_go=include_go,
        include_diseases=include_diseases,
        include_literature=include_literature,
    )
    return subgraph.model_dump_json(indent=2)


@mcp.tool()
@report_upstream_errors
async def traverse_biological_graph(
    source_query: str,
    target_query: str,
    max_hops: int = 3,
    min_score: float = 0.0,
    target_type: str | None = None,
) -> str:
    """Enumerate graph paths from a source gene to a target entity (PRD-22).

    Paths follow edges drawn from curated databases; each hop reports its source
    database and score if the source provides one. Scores are products of
    source-provided weights, not probabilities. Literature edges are keyword hits
    and are only used when target_type is 'publication'.

    Args:
        source_query: Origin gene symbol or alias (e.g. 'TP53').
        target_query: Target identifier (e.g. 'MONDO:0005575', 'R-HSA-69563') or a whole-phrase name (e.g. 'colorectal cancer').
        max_hops: Maximum edges to traverse, 1 to 6 (default: 3).
        min_score: Minimum product of source-provided scores, 0.0 to 1.0 (default: 0.0).
        target_type: Optional node type filter: gene, protein, transcript, pathway, disease, publication, go_term.

    Returns:
        JSON string with paths, matched targets, and warnings. On invalid input, a JSON object with an 'error' field.
    """
    from biocontext.graph.models import NodeType
    from biocontext.graph.traversal import TraversalEngine

    node_type = None
    if target_type:
        try:
            node_type = NodeType(target_type.strip().lower())
        except ValueError:
            valid = ", ".join(t.value for t in NodeType)
            return json.dumps({"error": f"Invalid target_type '{target_type}'. Valid values: {valid}"})

    engine = TraversalEngine(resolver=resolver)
    try:
        result = await engine.traverse(
            source_query=source_query,
            target_query=target_query,
            max_hops=max_hops,
            min_score=min_score,
            target_type=node_type,
        )
    except ValueError as e:
        return json.dumps({"error": str(e)})
    return result.model_dump_json(indent=2)



def main():
    """Run MCP server over stdio."""
    mcp.run(transport="stdio")



if __name__ == "__main__":
    main()

