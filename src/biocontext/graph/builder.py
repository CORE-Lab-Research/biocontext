"""Knowledge Graph Builder pipeline integrating BioContext adapters into structured subgraphs.

Every optional layer reports a status in SubGraphContext.layer_status so that a
failed or empty layer is visible to the caller instead of silently producing a
smaller graph.
"""

from typing import Any, Dict, List, Optional, Sequence, Tuple

from biocontext.graph.models import (
    EdgeType,
    GraphEdge,
    GraphNode,
    NodeType,
    Provenance,
    SubGraphContext,
)
from biocontext.graph.store import InMemoryGraphStore
from biocontext.logging import get_logger
from biocontext.provenance import SourceProvenance
from biocontext.resolver import EntityResolver, outage_reasons
from biocontext.schemas import GeneEntity, ResolutionResult

logger = get_logger("graph.builder")

LAYER_PATHWAYS = "pathways"
LAYER_GO = "go"
LAYER_DISEASES = "diseases"
LAYER_LITERATURE = "literature"


HUMAN_TAXON = 9606


def _gene_authority(gene: GeneEntity) -> Tuple[str, Optional[str]]:
    """Return the database, and its ID, that is the authority for this gene."""
    for database, identifier in (
        ("HGNC", gene.hgnc_id),
        ("MGI", gene.mgi_id),
        ("NCBI", gene.ncbi_gene_id),
        ("Ensembl", gene.ensembl_gene_id),
    ):
        if identifier:
            return database, identifier
    return "UniProt", gene.uniprot_ids[0] if gene.uniprot_ids else None


def _provenance(
    database: str, source_id: Optional[str], sources: Sequence[SourceProvenance], **scores: Any
) -> Provenance:
    """Describe the origin of a node or edge, taking time, release and licence from the matching source.

    These stay None if the database was not queried itself, e.g. a UniProt accession listed by HGNC.
    """
    origin = next((s for s in sources if s.source_database == database), None)
    known = origin.model_dump(include={"retrieved_at", "source_version", "licence"}) if origin else {}
    return Provenance(source_database=database, source_id=source_id, **known, **scores)


class KnowledgeGraphBuilder:
    """Orchestrates entity resolution and builds connected biological subgraphs."""

    def __init__(self, resolver: Optional[EntityResolver] = None):
        self.resolver = resolver or EntityResolver()

    def _finish(
        self,
        store: InMemoryGraphStore,
        root_id: str,
        layer_status: Dict[str, str],
        warnings: List[str],
        max_depth: int,
    ) -> SubGraphContext:
        subgraph = store.get_subgraph(root_id, max_depth=max_depth)
        subgraph.layer_status = layer_status
        subgraph.warnings = warnings
        logger.info(
            "Subgraph built | root=%s nodes=%d edges=%d layers=%s",
            root_id, subgraph.total_nodes, subgraph.total_edges, layer_status,
        )
        return subgraph

    async def build_gene_subgraph(
        self,
        query: str,
        taxon_id: int = 9606,
        include_pathways: bool = True,
        include_go: bool = True,
        include_diseases: bool = True,
        include_literature: bool = True,
        limit_diseases: int = 5,
        limit_pathways: int = 5,
        limit_literature: int = 5,
    ) -> SubGraphContext:
        """Resolve a gene and construct an interconnected biological subgraph across databases."""
        store = InMemoryGraphStore()
        layer_status: Dict[str, str] = {}
        warnings: List[str] = []

        res: ResolutionResult = await self.resolver.resolve(query=query, taxon_id=taxon_id)
        outages = outage_reasons(res)
        warnings.extend(f"{r.source} did not answer while resolving the seed: {r.details}" for r in outages)
        if not res.resolved_entity:
            unresolved_node = GraphNode(
                id=f"unresolved:{query}",
                name=query,
                node_type=NodeType.GENE,
                properties={"status": "unresolved", "query": query},
            )
            store.add_node(unresolved_node)
            warnings.append(f"Seed query '{query}' could not be resolved to a gene; no layers were built.")
            return self._finish(store, unresolved_node.id, layer_status, warnings, max_depth=0)

        gene = res.resolved_entity
        if res.match_status == "ambiguous":
            others = ", ".join(g.symbol for g in res.alternative_matches)
            warnings.append(f"Seed query '{query}' is ambiguous; the graph is built for {gene.symbol}, but it may also mean: {others}.")
        gene_node_id = f"gene:{gene.symbol}"
        authority, authority_id = _gene_authority(gene)
        store.add_node(
            GraphNode(
                id=gene_node_id,
                name=gene.symbol,
                node_type=NodeType.GENE,
                properties={
                    "hgnc_id": gene.hgnc_id,
                    "ncbi_gene_id": gene.ncbi_gene_id,
                    "ensembl_gene_id": gene.ensembl_gene_id,
                    "description": gene.name,
                    "species": gene.species,
                    "synonyms": gene.synonyms,
                    "match_status": res.match_status,
                },
                provenance=_provenance(
                    authority, authority_id, gene.provenance, confidence=res.confidence_score
                ),
            )
        )

        # Proteins (UniProt accessions attached to the resolved gene)
        primary_accession = gene.uniprot_ids[0] if gene.uniprot_ids else None
        for acc in gene.uniprot_ids[:2]:
            protein_node_id = f"protein:{acc}"
            # Accessions listed by HGNC or MGI were not looked up in UniProt
            protein_sources = [p for p in gene.provenance if p.source_id == acc]
            store.add_node(
                GraphNode(
                    id=protein_node_id,
                    name=f"{gene.symbol} ({acc})",
                    node_type=NodeType.PROTEIN,
                    properties={"accession": acc, "gene_symbol": gene.symbol},
                    provenance=_provenance("UniProt", acc, protein_sources),
                )
            )
            store.add_edge(
                GraphEdge(
                    source_id=gene_node_id,
                    target_id=protein_node_id,
                    edge_type=EdgeType.ENCODES,
                    provenance=_provenance("UniProt", acc, protein_sources),
                )
            )

        # Transcripts (only present when the resolver populated them from Ensembl)
        for transcript in gene.transcripts[:3]:
            t_node_id = f"transcript:{transcript.transcript_id}"
            store.add_node(
                GraphNode(
                    id=t_node_id,
                    name=transcript.name or transcript.transcript_id,
                    node_type=NodeType.TRANSCRIPT,
                    properties={
                        "transcript_id": transcript.transcript_id,
                        "is_canonical": transcript.is_canonical,
                        "biotype": transcript.biotype,
                    },
                    provenance=_provenance("Ensembl", transcript.transcript_id, gene.provenance),
                )
            )
            store.add_edge(
                GraphEdge(
                    source_id=gene_node_id,
                    target_id=t_node_id,
                    edge_type=EdgeType.TRANSCRIBES,
                    provenance=_provenance("Ensembl", transcript.transcript_id, gene.provenance),
                )
            )

        protein_anchor_id = f"protein:{primary_accession}" if primary_accession else None
        anchor_id = protein_anchor_id if protein_anchor_id and store.get_node(protein_anchor_id) else gene_node_id

        # A missing ID after an outage is a failure, not a property of the gene
        missing_id_status = "failed" if outages else "skipped"

        # Pathways (Reactome)
        if not include_pathways:
            layer_status[LAYER_PATHWAYS] = "skipped"
        elif not primary_accession:
            layer_status[LAYER_PATHWAYS] = f"{missing_id_status}: no UniProt accession for gene"
        else:
            try:
                p_ctx = await self.resolver.get_pathways(primary_accession)
                pathways = p_ctx.pathways[:limit_pathways] if p_ctx else []
                for pathway in pathways:
                    p_node_id = f"pathway:{pathway.st_id}"
                    store.add_node(
                        GraphNode(
                            id=p_node_id,
                            name=pathway.name,
                            node_type=NodeType.PATHWAY,
                            properties={
                                "st_id": pathway.st_id,
                                "url": pathway.url,
                                "is_in_disease": pathway.is_in_disease,
                            },
                            provenance=_provenance("Reactome", pathway.st_id, p_ctx.provenance),
                        )
                    )
                    store.add_edge(
                        GraphEdge(
                            source_id=anchor_id,
                            target_id=p_node_id,
                            edge_type=EdgeType.PARTICIPATES_IN,
                            provenance=_provenance("Reactome", pathway.st_id, p_ctx.provenance),
                        )
                    )
                layer_status[LAYER_PATHWAYS] = "ok" if pathways else "empty"
            except Exception as e:
                logger.warning("Pathway layer failed | gene=%s error=%s", gene.symbol, e)
                layer_status[LAYER_PATHWAYS] = f"failed: {e}"
                warnings.append(f"Pathway layer failed: {e}")

        # Gene Ontology (QuickGO)
        if not include_go:
            layer_status[LAYER_GO] = "skipped"
        elif not primary_accession:
            layer_status[LAYER_GO] = f"{missing_id_status}: no UniProt accession for gene"
        else:
            try:
                go_ctx = await self.resolver.annotate_gene(primary_accession, max_terms_per_aspect=2)
                sampled_go = (
                    go_ctx.biological_processes[:2] + go_ctx.molecular_functions[:2] if go_ctx else []
                )
                for go in sampled_go:
                    go_node_id = f"go:{go.go_id}"
                    store.add_node(
                        GraphNode(
                            id=go_node_id,
                            name=go.name or go.go_id,
                            node_type=NodeType.GO_TERM,
                            properties={"go_id": go.go_id, "aspect": go.aspect},
                            provenance=_provenance(
                                "GeneOntology", go.go_id, go_ctx.provenance, evidence_code=go.evidence_code
                            ),
                        )
                    )
                    edge_type = (
                        EdgeType.INVOLVED_IN if go.aspect == "biological_process" else EdgeType.HAS_FUNCTION
                    )
                    store.add_edge(
                        GraphEdge(
                            source_id=anchor_id,
                            target_id=go_node_id,
                            edge_type=edge_type,
                            provenance=_provenance(
                                "GeneOntology", go.go_id, go_ctx.provenance, evidence_code=go.evidence_code
                            ),
                        )
                    )
                layer_status[LAYER_GO] = "ok" if sampled_go else "empty"
            except Exception as e:
                logger.warning("GO layer failed | gene=%s error=%s", gene.symbol, e)
                layer_status[LAYER_GO] = f"failed: {e}"
                warnings.append(f"GO layer failed: {e}")

        # Target-disease associations (Open Targets). These carry real scores.
        if not include_diseases:
            layer_status[LAYER_DISEASES] = "skipped"
        elif gene.taxon_id != HUMAN_TAXON:
            layer_status[LAYER_DISEASES] = "skipped: Open Targets covers human genes only"
        elif not gene.ensembl_gene_id:
            layer_status[LAYER_DISEASES] = f"{missing_id_status}: no Ensembl gene ID for gene"
        else:
            try:
                target_diseases = await self.resolver.get_target_diseases(gene.ensembl_gene_id)
                associations = target_diseases.associations[:limit_diseases] if target_diseases else []
                for assoc in associations:
                    disease_node_id = f"disease:{assoc.disease_id}"
                    store.add_node(
                        GraphNode(
                            id=disease_node_id,
                            name=assoc.disease_name,
                            node_type=NodeType.DISEASE,
                            properties={"disease_id": assoc.disease_id},
                            provenance=_provenance("OpenTargets", assoc.disease_id, target_diseases.provenance),
                        )
                    )
                    store.add_edge(
                        GraphEdge(
                            source_id=gene_node_id,
                            target_id=disease_node_id,
                            edge_type=EdgeType.ASSOCIATED_WITH,
                            weight=assoc.score,
                            provenance=_provenance(
                                "OpenTargets", assoc.disease_id, target_diseases.provenance, confidence=assoc.score
                            ),
                            properties={"datatype_scores": assoc.datatype_scores or {}},
                        )
                    )
                layer_status[LAYER_DISEASES] = "ok" if associations else "empty"
            except Exception as e:
                logger.warning("Disease layer failed | gene=%s error=%s", gene.symbol, e)
                layer_status[LAYER_DISEASES] = f"failed: {e}"
                warnings.append(f"Disease layer failed: {e}")

        # Literature (Europe PMC keyword search). Unscored: ranking is not evidence strength.
        if not include_literature:
            layer_status[LAYER_LITERATURE] = "skipped"
        else:
            try:
                lit_ctx = await self.resolver.get_supporting_publications(gene.symbol, limit=limit_literature)
                publications = lit_ctx.publications[:limit_literature] if lit_ctx else []
                for pub in publications:
                    pub_key = pub.pmid or pub.doi
                    if not pub_key:
                        logger.warning("Skipping publication without PMID/DOI | title=%s", pub.title[:60])
                        continue
                    pub_node_id = f"pub:{pub_key}"
                    store.add_node(
                        GraphNode(
                            id=pub_node_id,
                            name=pub.title,
                            node_type=NodeType.PUBLICATION,
                            properties={
                                "pmid": pub.pmid,
                                "doi": pub.doi,
                                "year": pub.pub_year,
                                "journal": pub.journal,
                            },
                            provenance=_provenance("EuropePMC", pub.pmid, pub.provenance),
                        )
                    )
                    store.add_edge(
                        GraphEdge(
                            source_id=gene_node_id,
                            target_id=pub_node_id,
                            edge_type=EdgeType.CITED_IN,
                            provenance=_provenance("EuropePMC", pub.pmid, pub.provenance),
                            properties={
                                "relation_basis": "keyword_search_hit",
                                "search_term": gene.symbol,
                                "note": "Hit for the gene symbol; topical relevance is not verified.",
                            },
                        )
                    )
                layer_status[LAYER_LITERATURE] = "ok" if publications else "empty"
            except Exception as e:
                logger.warning("Literature layer failed | gene=%s error=%s", gene.symbol, e)
                layer_status[LAYER_LITERATURE] = f"failed: {e}"
                warnings.append(f"Literature layer failed: {e}")

        return self._finish(store, gene_node_id, layer_status, warnings, max_depth=2)
