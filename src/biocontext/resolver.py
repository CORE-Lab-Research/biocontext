import asyncio
import re
import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

from biocontext.adapters import (
    EnsemblAdapter,
    GeneOntologyAdapter,
    HGNCAdapter,
    LiteratureAdapter,
    MGIAdapter,
    MondoAdapter,
    MyGeneAdapter,
    NCBIAdapter,
    OpenTargetsAdapter,
    ReactomeAdapter,
    UniProtAdapter,
)
from biocontext.adapters.gene_ontology import parse_aspect
from biocontext.base import SQLiteCache, UpstreamError
from biocontext.config import ScoringConfig
from biocontext.logging import get_logger
from biocontext.provenance import SourceProvenance, merge_provenance
from biocontext.schemas import (
    BatchResolutionSummary,
    DiseaseEntity,
    FunctionalAnnotation,
    GOAnnotation,
    GeneEntity,
    GeneReference,
    GeneSummary,
    LiteratureContext,
    MatchReason,
    PathwayContext,
    ProteinEntity,
    PublicationEntity,
    ResolutionContext,
    ResolutionResult,
    TargetAssociationContext,
)

logger = get_logger("resolver")

HUMAN_TAXON = 9606
MOUSE_TAXON = 10090

SPECIES_NAMES = {HUMAN_TAXON: "Homo sapiens", MOUSE_TAXON: "Mus musculus"}

# Words that qualify a name in a query, with the taxon they stand for
QUALIFIERS = {
    ("homo", "sapiens"): HUMAN_TAXON,
    ("human",): HUMAN_TAXON,
    ("mus", "musculus"): MOUSE_TAXON,
    ("mouse",): MOUSE_TAXON,
    ("gene",): None,
    ("protein",): None,
}

# MatchReason rules that report an upstream outage instead of a match
RULE_UPSTREAM_UNAVAILABLE = "upstream_unavailable"
RULE_ENRICHMENT_INCOMPLETE = "enrichment_incomplete"

# https://www.uniprot.org/help/accession_numbers, plus an optional isoform suffix
UNIPROT_ACCESSION = re.compile(
    r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?", re.IGNORECASE
)


CHROMOSOME = re.compile(r"(?:chr)?(\d{1,2}|[XYWZ]|MT?)(?=$|[pq\s-]|cen)", re.IGNORECASE)


def chromosome_name(location: str) -> str:
    """Reduce a chromosome or cytoband to the chromosome, e.g. 'chr17' or '17p13.1' to '17'."""
    text = location.strip()
    match = CHROMOSOME.match(text)
    if match:
        name = match.group(1).upper()
        return "MT" if name == "M" else name
    return "MT" if text.lower().startswith("mitochondri") else text.upper()


def interpret_query(query: str) -> Optional[Tuple[str, Optional[int]]]:
    """Split organism and entity-type words off either end of a query.

    Returns the remaining text and the taxon named, e.g. ("p53", 10090) for "p53 mouse gene",
    or None if the query should be looked up as it is.
    """
    words = query.split()
    lowered = [w.lower() for w in words]
    removed = set()
    searching = True
    while searching:
        searching = False
        for phrase in QUALIFIERS:
            n = len(phrase)
            for end in (slice(None, n), slice(-n, None)):
                if tuple(lowered[end]) == phrase:
                    del words[end], lowered[end]
                    removed.add(phrase)
                    searching = True

    text = " ".join(words)
    taxa = {QUALIFIERS[phrase] for phrase in removed} - {None}
    if not removed or not text or len(taxa) > 1:
        return None
    # "protein C" and "protein 14" are names: the gene alias "C" or Entrez ID 14 would be a guess
    if (len(text) == 1 and removed & {("gene",), ("protein",)}) or (text.isdigit() and ("protein",) in removed):
        return None
    return text, taxa.pop() if taxa else None


def outage_reasons(result: ResolutionResult) -> List[MatchReason]:
    """Return the audit entries describing sources that did not answer."""
    return [r for r in result.match_reasons if r.rule in (RULE_UPSTREAM_UNAVAILABLE, RULE_ENRICHMENT_INCOMPLETE)]


def raise_if_unavailable(result: ResolutionResult) -> None:
    """Raise UpstreamError if a query is unresolved because a source did not answer."""
    if result.resolved_entity is None:
        for reason in outage_reasons(result):
            raise UpstreamError(reason.source, reason.details or "no details")


def other_species_reason(gene: Optional[GeneEntity]) -> Optional[str]:
    """Explain that a query for a mouse gene matched a gene of another species."""
    if gene is None or gene.taxon_id == MOUSE_TAXON:
        return None
    return f"The query matches {gene.symbol} ({gene.species}), which is not a mouse gene"


class EntityResolver:
    """Multi-source biological entity resolution engine."""

    def __init__(
        self,
        cache: Optional[SQLiteCache] = None,
        ncbi_api_key: Optional[str] = None,
        email: Optional[str] = None,
        tool: Optional[str] = None
    ):
        self.cache = cache or SQLiteCache()
        self.hgnc = HGNCAdapter(cache=self.cache, email=email)
        self.ncbi = NCBIAdapter(cache=self.cache, api_key=ncbi_api_key, email=email, tool=tool)
        self.uniprot = UniProtAdapter(cache=self.cache, email=email)
        self.ensembl = EnsemblAdapter(cache=self.cache, email=email)
        self.mgi = MGIAdapter(cache=self.cache, email=email)
        self.mygene = MyGeneAdapter(cache=self.cache, email=email)
        self.go = GeneOntologyAdapter(cache=self.cache, email=email)
        self.reactome = ReactomeAdapter(cache=self.cache, email=email)
        self.mondo = MondoAdapter(cache=self.cache, email=email)
        self.opentargets = OpenTargetsAdapter(cache=self.cache, email=email)
        self.literature = LiteratureAdapter(cache=self.cache, email=email)





    def _apply_context_clues(
        self, gene, context: Optional[ResolutionContext], base_confidence: float, reasons: List[MatchReason]
    ) -> float:
        if not context or not gene:
            return base_confidence

        confidence = base_confidence

        # Chromosome disambiguation
        if context.chromosome and gene.location and gene.location.chromosome:
            if chromosome_name(gene.location.chromosome) == chromosome_name(context.chromosome):
                confidence = min(1.0, confidence + ScoringConfig.CHROMOSOME_MATCH_BONUS)
                reasons.append(
                    MatchReason(
                        source="ContextClue",
                        rule="chromosome_match",
                        confidence=confidence,
                        details=f"Candidate chromosome '{gene.location.chromosome}' matches context hint '{context.chromosome}'"
                    )
                )
            else:
                confidence = max(0.1, confidence - ScoringConfig.CHROMOSOME_MISMATCH_PENALTY)
                reasons.append(
                    MatchReason(
                        source="ContextClue",
                        rule="chromosome_mismatch",
                        confidence=confidence,
                        details=f"Candidate chromosome '{gene.location.chromosome}' differs from context hint '{context.chromosome}'"
                    )
                )

        # Locus type / biotype disambiguation
        if context.locus_type and gene.locus_type:
            if context.locus_type.lower() not in gene.locus_type.lower():
                confidence = max(0.1, confidence - ScoringConfig.LOCUS_TYPE_MISMATCH_PENALTY)
                reasons.append(
                    MatchReason(
                        source="ContextClue",
                        rule="locus_type_mismatch",
                        confidence=confidence,
                        details=f"Locus type '{gene.locus_type}' does not match hint '{context.locus_type}'"
                    )
                )

        return round(confidence, 2)

    @staticmethod
    def _add_protein_source(gene: GeneEntity, found: Dict[str, Any]) -> None:
        """Credit UniProt for an accession taken from UniProtAdapter.resolve_gene."""
        gene.provenance = merge_provenance(gene.provenance, ProteinEntity(**found["protein"]).provenance)

    async def _enrich_entity(self, gene: GeneEntity) -> List[UpstreamError]:
        """Fill in missing cross-database IDs, transcripts and coordinates in place.

        Returns the outages that left the entity incomplete, so that the caller can
        report them and avoid caching a degraded result.
        """
        outages: List[UpstreamError] = []

        if gene.taxon_id == HUMAN_TAXON:
            if not (gene.hgnc_id and gene.ncbi_gene_id and gene.ensembl_gene_id and gene.synonyms):
                try:
                    match = await self.hgnc.fetch_by_symbol(gene.symbol)
                    # A conflicting Entrez ID means a different gene that shares the symbol
                    if match and gene.ncbi_gene_id in (None, match.ncbi_gene_id):
                        gene.hgnc_id = gene.hgnc_id or match.hgnc_id
                        gene.ncbi_gene_id = gene.ncbi_gene_id or match.ncbi_gene_id
                        gene.ensembl_gene_id = gene.ensembl_gene_id or match.ensembl_gene_id
                        gene.name = gene.name or match.name
                        gene.synonyms = list(dict.fromkeys(gene.synonyms + match.synonyms))
                        gene.provenance = merge_provenance(gene.provenance, match.provenance)
                except UpstreamError as e:
                    outages.append(e)

            if not gene.uniprot_ids:
                try:
                    found = await self.uniprot.resolve_gene(gene.symbol, taxon_id=HUMAN_TAXON)
                    # The UniProt gene field also matches synonyms: accept only the same symbol
                    if found and (found["protein"].get("gene_symbol") or "").upper() == gene.symbol.upper():
                        gene.uniprot_ids.append(found["accession"])
                        self._add_protein_source(gene, found)
                except UpstreamError as e:
                    outages.append(e)

            if gene.ensembl_gene_id and not (gene.transcripts and gene.location and gene.location.start):
                try:
                    model = await self.ensembl.fetch_by_id(gene.ensembl_gene_id)
                    if model:
                        gene.transcripts = gene.transcripts or model.transcripts
                        if not gene.location or not gene.location.start:
                            gene.location = model.location
                        gene.provenance = merge_provenance(gene.provenance, model.provenance)
                        if not gene.transcripts:
                            # Every Ensembl gene has a transcript; none means the compact fallback was used
                            outages.append(UpstreamError(self.ensembl.name, "transcripts could not be retrieved"))
                except UpstreamError as e:
                    outages.append(e)

        elif gene.taxon_id == MOUSE_TAXON:
            try:
                if not gene.ensembl_gene_id:
                    model = await self.ensembl.fetch_by_symbol(species="mus_musculus", symbol=gene.symbol)
                    if model:
                        gene.ensembl_gene_id = model.ensembl_gene_id
                        gene.transcripts = gene.transcripts or model.transcripts
                        gene.location = gene.location or model.location
                        gene.provenance = merge_provenance(gene.provenance, model.provenance)
                if not gene.mgi_id and gene.ensembl_gene_id:
                    gene.mgi_id = await self.ensembl.fetch_mgi_id(gene.ensembl_gene_id)
            except UpstreamError as e:
                outages.append(e)
            try:
                record = await self.mgi.fetch_by_mgi_id(gene.mgi_id) if gene.mgi_id else None
                if record:
                    gene.ncbi_gene_id = gene.ncbi_gene_id or record.ncbi_gene_id
                    gene.name = gene.name or record.name
                    gene.synonyms = list(dict.fromkeys(gene.synonyms + record.synonyms))
                    gene.uniprot_ids = list(dict.fromkeys(gene.uniprot_ids + record.uniprot_ids))
                    gene.provenance = merge_provenance(gene.provenance, record.provenance)
            except UpstreamError as e:
                outages.append(e)
            try:
                found = await self.uniprot.resolve_gene(gene.symbol, taxon_id=MOUSE_TAXON)
                if found:
                    # MGI lists accessions alphabetically, unreviewed ones included: put the reviewed entry
                    # first. UniProt may name the gene by a synonym (Tp53 for Trp53), so trust MGI's list.
                    accession = found["accession"]
                    same_symbol = (found["protein"].get("gene_symbol") or "").upper() == gene.symbol.upper()
                    if accession in gene.uniprot_ids or same_symbol:
                        gene.uniprot_ids = list(dict.fromkeys([accession, *gene.uniprot_ids]))
                        self._add_protein_source(gene, found)
            except UpstreamError as e:
                outages.append(e)

        return outages

    async def _complete(
        self,
        query: str,
        taxon_id: int,
        match_status: str,
        confidence: float,
        gene: GeneEntity,
        reasons: List[MatchReason],
        context: Optional[ResolutionContext],
        outages: List[UpstreamError],
        cache_key: str,
        alternatives: List[GeneEntity],
    ) -> ResolutionResult:
        """Enrich a matched gene, score it, and cache the result if nothing was missing."""
        missing = await self._enrich_entity(gene)
        final_confidence = self._apply_context_clues(gene, context, confidence, reasons)

        if gene.taxon_id != taxon_id:
            reasons.append(
                MatchReason(
                    source="BioContext",
                    rule="taxon_mismatch",
                    confidence=final_confidence,
                    details=f"Identifier '{query}' belongs to taxon {gene.taxon_id} ({gene.species}), not the requested taxon {taxon_id}"
                )
            )
        for rule, errors in ((RULE_UPSTREAM_UNAVAILABLE, outages), (RULE_ENRICHMENT_INCOMPLETE, missing)):
            reasons.extend(MatchReason(source=e.source, rule=rule, confidence=0.0, details=e.detail) for e in errors)

        result = ResolutionResult(
            query=query,
            match_status=match_status,
            confidence_score=final_confidence,
            resolved_entity=gene,
            alternative_matches=alternatives,
            match_reasons=reasons
        )
        # A result produced while a source was down must not outlive the outage
        if not context and not outages and not missing:
            self.cache.set("resolver", cache_key, result.model_dump())
        return result

    @staticmethod
    def _cache_key(query: str, taxon_id: int) -> str:
        # Bump the version when stored entities would be wrong or less complete than new ones
        return f"res:v5:{query}:{taxon_id}"

    async def _gene_from_protein(self, protein: ProteinEntity) -> GeneEntity:
        """Map a UniProt entry to its gene within the protein's own species."""
        symbol = protein.gene_symbol
        gene = None
        if protein.taxon_id == HUMAN_TAXON:
            gene = await self.hgnc.fetch_by_symbol(symbol)
        else:
            found = await self.ncbi.resolve_gene(symbol, taxon_id=protein.taxon_id)
            if found and found["entity"].taxon_id == protein.taxon_id:
                # UniProt may use a synonym of the official symbol (mouse Tp53 vs Trp53)
                names = {n.upper() for n in (found["entity"].symbol, *found["entity"].synonyms)}
                if symbol.upper() in names:
                    gene = found["entity"]
        if gene is None:
            gene = GeneEntity(symbol=symbol, taxon_id=protein.taxon_id, species=protein.species)
        if protein.accession not in gene.uniprot_ids:
            gene.uniprot_ids.append(protein.accession)
        gene.provenance = merge_provenance(gene.provenance, protein.provenance)
        return gene

    async def resolve(
        self, query: str, taxon_id: int = 9606, context: Optional[ResolutionContext] = None
    ) -> ResolutionResult:
        """Resolve a gene query to one canonical entity.

        Organism words and the words "gene" and "protein" around the name are interpreted
        ("p53 mouse"); an organism named in the query takes precedence over taxon_id.

        If several genes share an alias, the others are listed in alternative_matches, and the
        status is 'ambiguous' unless the evidence favours one of them.

        Sources that do not answer are listed in match_reasons with the rule
        'upstream_unavailable' or 'enrichment_incomplete'. An 'unresolved' result
        carrying such an entry means "could not check", not "does not exist".
        """
        raw_query = query.strip()
        query_clean = raw_query
        cache_key = self._cache_key(raw_query, taxon_id)
        reasons: List[MatchReason] = []
        outages: List[UpstreamError] = []

        # Top-level resolution cache (if no context clues supplied)
        if not context:
            cached_res = self.cache.get("resolver", cache_key)
            if cached_res:
                return ResolutionResult(**cached_res)

        interpreted = interpret_query(raw_query)
        if interpreted:
            query_clean, named_taxon = interpreted
            details = f"Query '{raw_query}' was interpreted as '{query_clean}'"
            if named_taxon:
                details += f" in {SPECIES_NAMES[named_taxon]} (taxon {named_taxon})"
                if named_taxon != taxon_id:
                    details += f", which overrides the requested taxon {taxon_id}"
                taxon_id = named_taxon
            reasons.append(MatchReason(source="BioContext", rule="query_interpreted", confidence=1.0, details=details))

        async def complete(
            match_status: str, confidence: float, gene: GeneEntity, alternatives: Sequence[GeneEntity] = ()
        ) -> ResolutionResult:
            return await self._complete(
                raw_query, taxon_id, match_status, confidence, gene, reasons, context, outages,
                cache_key, list(alternatives)
            )

        # 1. Primary Authority for Human: HGNC
        if taxon_id == HUMAN_TAXON and not query_clean.isdigit():
            try:
                hgnc_res = await self.hgnc.resolve_gene(query_clean, taxon_id=taxon_id)
            except UpstreamError as e:
                outages.append(e)
                hgnc_res = None
            if hgnc_res:
                gene = hgnc_res["entity"]
                rule = hgnc_res["rule"]
                confidence = hgnc_res["confidence"]
                reasons.append(
                    MatchReason(
                        source="HGNC",
                        rule=rule,
                        confidence=confidence,
                        details=f"Matched {rule} via HGNC REST API for symbol '{gene.symbol}'"
                    )
                )
                alternatives = hgnc_res.get("alternatives", [])
                if alternatives:
                    others = ", ".join(g.symbol for g in alternatives)
                    if hgnc_res["shared_with"] > len(alternatives):
                        others += ", ..."
                    reasons.append(
                        MatchReason(
                            source="HGNC",
                            rule="shared_alias",
                            confidence=confidence,
                            details=f"'{query_clean}' is also an alias or previous symbol of {hgnc_res['shared_with']} other gene(s): {others}"
                        )
                    )
                status = "exact" if rule == "exact_symbol" else "alias"
                if confidence < 0.60:
                    status = "ambiguous"
                    logger.warning("Ambiguous alias '%s' | best=%s others=%s", query_clean, gene.symbol, others)
                result = await complete(status, confidence, gene, alternatives)
                if result.confidence_score < 0.60:
                    result.match_status = "ambiguous"
                return result

        # 2. Check direct MGI ID (e.g. MGI:98834 or MGI:xxxx)
        if query_clean.upper().startswith("MGI:"):
            try:
                mgi_gene = await self.mgi.fetch_by_mgi_id(query_clean)
            except UpstreamError as e:
                outages.append(e)
                mgi_gene = None
            if mgi_gene:
                reasons.append(
                    MatchReason(
                        source="MGI",
                        rule="mgi_id_lookup",
                        confidence=1.0,
                        details=f"Direct MGI ID lookup matched '{query_clean}' to mouse symbol '{mgi_gene.symbol}'"
                    )
                )
                return await complete("exact", 1.0, mgi_gene)

        # 3. Check Ensembl Gene ID (e.g. ENSG... or ENSMUSG...)
        if query_clean.upper().startswith("ENS"):
            try:
                ens_gene = await self.ensembl.fetch_by_id(query_clean)
            except UpstreamError as e:
                outages.append(e)
                ens_gene = None
            if ens_gene:
                reasons.append(
                    MatchReason(
                        source="Ensembl",
                        rule="ensembl_id_lookup",
                        confidence=1.0,
                        details=f"Direct Ensembl Gene ID lookup matched '{query_clean}' to symbol '{ens_gene.symbol}'"
                    )
                )
                return await complete("exact", 1.0, ens_gene)

        # 4. If query is numeric (Entrez ID) and human (9606), check HGNC first (authoritative and no strict 3 req/s throttle)
        if query_clean.isdigit() and taxon_id == HUMAN_TAXON:
            try:
                hgnc_entrez_gene = await self.hgnc.fetch_by_entrez_id(query_clean)
            except UpstreamError as e:
                outages.append(e)
                hgnc_entrez_gene = None
            if hgnc_entrez_gene:
                reasons.append(
                    MatchReason(
                        source="HGNC",
                        rule="entrez_id_lookup",
                        confidence=1.0,
                        details=f"Matched Entrez Gene ID {query_clean} via HGNC to symbol '{hgnc_entrez_gene.symbol}'"
                    )
                )
                return await complete("exact", 1.0, hgnc_entrez_gene)

        # 5. Check Entrez Gene ID lookup or cross-species / fallback via NCBI
        try:
            ncbi_res = await self.ncbi.resolve_gene(query_clean, taxon_id=taxon_id)
        except UpstreamError as e:
            outages.append(e)
            ncbi_res = None
        if ncbi_res:
            ncbi_gene = ncbi_res["entity"]
            confidence = ncbi_res["confidence"]
            reasons.append(
                MatchReason(
                    source="NCBI",
                    rule=ncbi_res["rule"],
                    confidence=confidence,
                    details=f"Resolved via NCBI Entrez Gene (ID: {ncbi_gene.ncbi_gene_id})"
                )
            )

            # Prefer the HGNC record for human genes. Entrez IDs are unique across species while
            # symbols are not (mouse Brca1 vs human BRCA1), so the taxon and the ID must agree.
            if ncbi_gene.taxon_id == HUMAN_TAXON and ncbi_gene.symbol:
                try:
                    hgnc_gene = await self.hgnc.fetch_by_symbol(ncbi_gene.symbol)
                except UpstreamError as e:
                    outages.append(e)
                    hgnc_gene = None
                if hgnc_gene and hgnc_gene.ncbi_gene_id in (None, ncbi_gene.ncbi_gene_id):
                    hgnc_gene.ncbi_gene_id = ncbi_gene.ncbi_gene_id
                    hgnc_gene.provenance = merge_provenance(hgnc_gene.provenance, ncbi_gene.provenance)
                    ncbi_gene = hgnc_gene

            return await complete("exact" if query_clean.isdigit() else "ncbi_matched", confidence, ncbi_gene)

        # 6. Check UniProt directly (accession lookup e.g. P04637)
        if UNIPROT_ACCESSION.fullmatch(query_clean):
            try:
                protein = await self.uniprot.fetch_by_accession(query_clean)
                gene = await self._gene_from_protein(protein) if protein and protein.gene_symbol else None
            except UpstreamError as e:
                outages.append(e)
                gene = None
            if gene:
                reasons.append(
                    MatchReason(
                        source="UniProt",
                        rule="accession_lookup",
                        confidence=ScoringConfig.ACCESSION_LOOKUP_CONFIDENCE,
                        details=f"UniProt accession {protein.accession} maps to gene {gene.symbol}"
                    )
                )
                return await complete("exact", ScoringConfig.ACCESSION_LOOKUP_CONFIDENCE, gene)

        # 7. Fuzzy Match Engine: Check for common typos (e.g. TP54 -> TP53, BRCA -> BRCA1).
        # Skipped during an outage: the exact match may exist in the source that did not answer.
        # Skipped for multi-word text and bare qualifiers, where a near miss is a guess
        # ("milk protein" is not MILR1, "gene" is not GEN1).
        fuzzy_allowed = len(raw_query.split()) == 1 and (raw_query.lower(),) not in QUALIFIERS
        if fuzzy_allowed and taxon_id == HUMAN_TAXON and len(query_clean) >= 3 and not query_clean.isdigit() and not outages:
            try:
                fuzzy_matches = await self.hgnc.search_fuzzy(
                    query_clean, max_distance=ScoringConfig.FUZZY_MAX_DISTANCE
                )
            except UpstreamError as e:
                outages.append(e)
                fuzzy_matches = []
            if fuzzy_matches:
                best_match = fuzzy_matches[0]
                reasons.append(
                    MatchReason(
                        source="HGNC",
                        rule="fuzzy_levenshtein_match",
                        confidence=ScoringConfig.FUZZY_MATCH_CONFIDENCE,
                        details=f"Approximate typo match resolved query '{query_clean}' to candidate '{best_match.symbol}'"
                    )
                )
                missing = await self._enrich_entity(best_match)
                final_confidence = self._apply_context_clues(
                    best_match, context, ScoringConfig.FUZZY_MATCH_CONFIDENCE, reasons
                )
                reasons.extend(
                    MatchReason(source=e.source, rule=RULE_ENRICHMENT_INCOMPLETE, confidence=0.0, details=e.detail)
                    for e in missing
                )
                return ResolutionResult(
                    query=query_clean,
                    match_status="fuzzy",
                    confidence_score=final_confidence,
                    resolved_entity=best_match,
                    alternative_matches=fuzzy_matches[1:],
                    match_reasons=reasons
                )

        details = f"No matching authoritative entity found for query '{query_clean}'"
        if outages:
            details += "; at least one source did not answer, so the entity may still exist"
        return ResolutionResult(
            query=raw_query,
            match_status="unresolved",
            confidence_score=0.0,
            resolved_entity=None,
            match_reasons=[
                *reasons,
                MatchReason(source="BioContext", rule="no_match", confidence=0.0, details=details),
                *(
                    MatchReason(source=e.source, rule=RULE_UPSTREAM_UNAVAILABLE, confidence=0.0, details=e.detail)
                    for e in outages
                ),
            ]
        )

    async def _protein_target(self, query: str, taxon_id: int) -> Optional[Tuple[str, int, str, List[SourceProvenance]]]:
        """Map a gene query or UniProt accession to (accession, taxon ID, species name, provenance).

        The taxon and species are those of the entity found, which can differ from taxon_id
        when the query is a species-specific identifier.

        Raises UpstreamError if the mapping is unknown because a source did not answer.
        """
        if UNIPROT_ACCESSION.fullmatch(query):
            protein = await self.uniprot.fetch_by_accession(query)
            if protein:
                return protein.accession, protein.taxon_id, protein.species, protein.provenance

        res = await self.resolve(query, taxon_id=taxon_id)
        raise_if_unavailable(res)
        gene = res.resolved_entity
        if gene and gene.uniprot_ids:
            return gene.uniprot_ids[0], gene.taxon_id, gene.species, gene.provenance
        for reason in outage_reasons(res):
            if reason.source in (self.hgnc.name, self.mgi.name, self.uniprot.name):
                raise UpstreamError(reason.source, reason.details or "no details")
        return None

    async def get_gene_summary(self, query: str, taxon_id: int = 9606) -> Optional[GeneSummary]:
        """Describe what a gene does, in the words of MyGene.info (usually RefSeq).

        The query is resolved as in resolve(), which decides the gene and its identifiers;
        MyGene.info only adds the description. summary is None if the gene has none.

        Returns None if the query matches no gene. Raises UpstreamError if that, or the
        description, is unknown because a source did not answer.
        """
        res = await self.resolve(query, taxon_id=taxon_id)
        raise_if_unavailable(res)
        gene = res.resolved_entity
        if not gene:
            return None

        gene_id = gene.ncbi_gene_id or gene.ensembl_gene_id
        if not gene_id:
            for reason in outage_reasons(res):
                raise UpstreamError(reason.source, reason.details or "no details")
        record = await self.mygene.fetch_by_id(gene_id) if gene_id else None

        def reference(entity: GeneEntity) -> GeneReference:
            return GeneReference(**entity.model_dump(include=set(GeneReference.model_fields)))

        return GeneSummary(
            query=res.query,
            match_status=res.match_status,
            confidence_score=res.confidence_score,
            gene=reference(gene),
            summary=record.summary if record else None,
            alternative_matches=[reference(g) for g in res.alternative_matches],
            match_reasons=res.match_reasons,
            provenance=merge_provenance(gene.provenance, record.provenance if record else []),
        )

    async def inapplicable_reason(self, query: str, source: str, taxon_id: int = 9606) -> Optional[str]:
        """Explain why a source cannot be searched for a gene that exists, or return None.

        source is the name of the Gene Ontology, Reactome or Open Targets adapter. Use this after
        an empty result to tell "no data" from "the question does not apply to this gene".

        Raises UpstreamError if an identifier is missing because a source did not answer.
        """
        res = await self.resolve(query, taxon_id=taxon_id)
        gene = res.resolved_entity
        if not gene:
            return None

        label = f"{gene.symbol} ({gene.species})"
        if source == self.opentargets.name:
            if gene.taxon_id != HUMAN_TAXON:
                return f"Open Targets covers human genes only, and the query matches {label}"
            identifier, known = "Ensembl gene ID", gene.ensembl_gene_id
        else:
            identifier, known = "UniProt accession", gene.uniprot_ids
        if known:
            return None
        for reason in outage_reasons(res):
            raise UpstreamError(reason.source, reason.details or "no details")
        if gene.taxon_id not in SPECIES_NAMES:
            return (
                f"{source} is searched by {identifier}, which BioContext looks up for human and mouse genes only. "
                f"The query matches {label}; use its {identifier} as the query instead"
            )
        return f"{source} is searched by {identifier}, and none is known for {label}"

    async def annotate_gene(
        self,
        query: str,
        taxon_id: int = 9606,
        max_terms_per_aspect: int = 25,
        target_aspect: Optional[str] = None
    ) -> Optional[FunctionalAnnotation]:
        """Fetch functional annotations (GO terms) for a gene query across MF, BP, and CC.

        Resolves the gene to an authoritative UniProt accession first, then queries QuickGO.
        Raises ValueError if target_aspect is not one of the three GO aspects.
        """
        target_aspect = parse_aspect(target_aspect)
        clean_q = query.strip()
        target = await self._protein_target(clean_q, taxon_id)
        if not target:
            logger.warning("Could not map gene query '%s' to a UniProt accession for GO annotations", clean_q)
            return None
        uniprot_acc, taxon_id, _, sources = target

        # Fetch annotations from QuickGO
        aspects_to_fetch = [target_aspect] if target_aspect else ["molecular_function", "biological_process", "cellular_component"]
        all_annots: List[GOAnnotation] = []

        for asp in aspects_to_fetch:
            annots, origin = await self.go.fetch_annotations_with_provenance(
                gene_product_id=uniprot_acc,
                taxon_id=taxon_id,
                aspect=asp,
                limit=max_terms_per_aspect
            )
            all_annots.extend(annots)
            sources = merge_provenance(sources, origin)

        # Categorize by aspect
        mf_list: List[GOAnnotation] = []
        bp_list: List[GOAnnotation] = []
        cc_list: List[GOAnnotation] = []

        for a in all_annots:
            aspect_norm = a.aspect.lower()
            if "molecular_function" in aspect_norm or aspect_norm == "mf":
                mf_list.append(a)
            elif "biological_process" in aspect_norm or aspect_norm == "bp":
                bp_list.append(a)
            elif "cellular_component" in aspect_norm or aspect_norm == "cc":
                cc_list.append(a)

        return FunctionalAnnotation(
            query=clean_q,
            taxon_id=taxon_id,
            uniprot_accession=uniprot_acc,
            molecular_functions=mf_list[:max_terms_per_aspect],
            biological_processes=bp_list[:max_terms_per_aspect],
            cellular_components=cc_list[:max_terms_per_aspect],
            total_annotations=len(mf_list) + len(bp_list) + len(cc_list),
            provenance=sources
        )

    async def get_pathways(
        self,
        query: str,
        taxon_id: int = 9606,
        species: Optional[str] = None,
        limit: int = 25
    ) -> Optional[PathwayContext]:
        """Fetch biological pathways associated with a gene or protein query from Reactome.

        Resolves gene to a UniProt accession first, then queries Reactome Content Service.
        species defaults to the species of the resolved gene or protein.
        """
        clean_q = query.strip()
        target = await self._protein_target(clean_q, taxon_id)
        if not target:
            logger.warning("Could not map gene query '%s' to a UniProt accession for pathway mapping", clean_q)
            return None
        uniprot_acc, taxon_id, own_species, sources = target

        # Fetch pathways from Reactome
        pathways, origin = await self.reactome.fetch_pathways_with_provenance(
            uniprot_accession=uniprot_acc,
            species=species or own_species.split(" (")[0],
            limit=limit
        )

        return PathwayContext(
            query=clean_q,
            taxon_id=taxon_id,
            uniprot_accession=uniprot_acc,
            source="Reactome",
            pathways=pathways,
            total_pathways=len(pathways),
            provenance=merge_provenance(sources, origin)
        )

    async def resolve_batch(
        self,
        queries: List[str],
        taxon_id: int = 9606,
        concurrency: int = 10
    ) -> BatchResolutionSummary:
        """Resolve a batch of gene queries concurrently with semaphore rate limiting.

        Designed to process high-throughput gene lists (e.g. differential expression results).
        """
        clean_queries = [q.strip() for q in queries if q and q.strip()]
        if not clean_queries:
            return BatchResolutionSummary(
                total_queries=0,
                resolved_count=0,
                unresolved_count=0,
                success_rate=0.0,
                execution_time_seconds=0.0,
                results=[]
            )

        semaphore = asyncio.Semaphore(max(1, concurrency))
        start_time = time.perf_counter()

        async def _bounded_resolve(query: str) -> ResolutionResult:
            async with semaphore:
                try:
                    return await self.resolve(query=query, taxon_id=taxon_id)
                except Exception as e:
                    logger.error("Error during batch resolution of '%s' | error=%s", query, str(e))
                    return ResolutionResult(
                        query=query,
                        match_status="unresolved",
                        confidence_score=0.0,
                        resolved_entity=None,
                        match_reasons=[
                            MatchReason(
                                source="BioContextBatch",
                                rule="exception_error",
                                confidence=0.0,
                                details=f"Batch resolution raised exception: {str(e)}"
                            )
                        ]
                    )

        tasks = [_bounded_resolve(q) for q in clean_queries]
        results = await asyncio.gather(*tasks)

        elapsed = time.perf_counter() - start_time
        unresolved = sum(1 for r in results if r.match_status == "unresolved" or r.resolved_entity is None)
        ambiguous = sum(1 for r in results if r.match_status == "ambiguous" and r.resolved_entity is not None)
        resolved = len(results) - unresolved - ambiguous
        success_rate = round(resolved / len(results), 4) if results else 0.0

        return BatchResolutionSummary(
            total_queries=len(results),
            resolved_count=resolved,
            ambiguous_count=ambiguous,
            unresolved_count=unresolved,
            success_rate=success_rate,
            execution_time_seconds=round(elapsed, 3),
            results=results
        )

    async def resolve_disease(self, query: str, limit: int = 5) -> List[DiseaseEntity]:
        """Resolve a disease name, synonym, or keyword against MONDO Disease Ontology."""
        clean_q = query.strip()
        if not clean_q:
            return []

        # If query is direct MONDO identifier e.g. MONDO:0018875
        if clean_q.upper().startswith("MONDO:") or clean_q.upper().startswith("MONDO_"):
            entity = await self.mondo.fetch_by_id(clean_q)
            return [entity] if entity else []

        return await self.mondo.search_disease(clean_q, limit=limit)

    async def get_target_diseases(self, gene_query: str, limit: int = 10) -> Optional[TargetAssociationContext]:
        """Retrieve evidence-backed disease associations for a target gene from Open Targets."""
        clean_q = gene_query.strip()
        if not clean_q:
            return None

        ensembl_id = None
        symbol = None
        sources: List[SourceProvenance] = []

        if clean_q.upper().startswith("ENSG"):
            ensembl_id = clean_q.upper()
        else:
            # Resolve gene entity to acquire authoritative Ensembl Gene ID
            res = await self.resolve(clean_q)
            raise_if_unavailable(res)
            if res.resolved_entity:
                ensembl_id = res.resolved_entity.ensembl_gene_id
                symbol = res.resolved_entity.symbol
                sources = res.resolved_entity.provenance
                if not ensembl_id:
                    for reason in outage_reasons(res):
                        raise UpstreamError(reason.source, reason.details or "no details")

        if not ensembl_id:
            logger.warning("Could not map gene query '%s' to an Ensembl Gene ID for Open Targets", clean_q)
            return None

        associations = await self.opentargets.fetch_target_diseases(
            ensembl_gene_id=ensembl_id,
            symbol=symbol,
            limit=limit
        )
        associations.provenance = merge_provenance(sources, associations.provenance)
        return associations

    async def get_supporting_publications(self, query: str, limit: int = 5) -> LiteratureContext:
        """Fetch authoritative supporting scientific publications for a gene, disease, or biomedical query."""
        clean_q = query.strip()
        if not clean_q:
            return LiteratureContext(query=query, total_hits=0, publications=[])

        # If query is a gene, try resolving to approved symbol to enrich query
        resolved_sym = None
        sources: List[SourceProvenance] = []
        if not clean_q.isdigit() and not clean_q.upper().startswith("PMC") and not clean_q.startswith("10."):
            res = await self.resolve(clean_q)
            if res and res.resolved_entity and res.match_status != "ambiguous":
                resolved_sym = res.resolved_entity.symbol
                sources = res.resolved_entity.provenance

        search_term = resolved_sym or clean_q
        literature = await self.literature.search_publications(query=search_term, limit=limit)
        literature.provenance = merge_provenance(sources, literature.provenance)
        return literature

    async def get_publication_details(self, identifier: str) -> Optional[PublicationEntity]:
        """Fetch detailed publication metadata by PMID, PMCID, or DOI."""
        return await self.literature.fetch_by_id(identifier)



