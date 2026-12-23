"""Adapter for Ensembl."""

import re
from typing import Any, Dict, List, Optional

from biocontext.adapters._url import quote_path
from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SourceResponse, SQLiteCache, UpstreamError
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.logging import get_logger
from biocontext.schemas import ExonEntity, GeneEntity, GenomicLocation, OrthologEntity, TranscriptEntity

logger = get_logger("adapters")


class EnsemblAdapter(BaseBioAdapter):
    """Adapter for Ensembl REST API (v15+).
    Primary authority for genomic coordinates, gene models, canonical transcripts, and isoforms.

    Note on Protocol Architecture:
        Full migration to Ensembl Beta GraphQL (beta.ensembl.org/graphql) was evaluated for v0.5.1
        (Issue #4). However, Ensembl's beta GraphQL schema currently lacks cross-species homology/ortholog
        resolvers and remains experimental. BioContext therefore maintains the production REST interface
        with an adaptive multi-tier fallback pipeline (intraservice fallback from /homology/id to
        /homology/symbol and from expand=1 to expand=0) combined with increasing retry delays on HTTP 500/503.
    """

    CACHE_NAMESPACE = "ensembl"
    # https://www.ensembl.org/info/about/legal/disclaimer.html
    LICENCE = "No restrictions placed by Ensembl; third-party constraints may apply"
    BASE_URL = "https://rest.ensembl.org"
    VERSION_URL = "https://rest.ensembl.org/info/data?content-type=application/json"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="Ensembl", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.ENSEMBL_RPS)

    def _parse_version(self, data: Any) -> Optional[str]:
        return str(max(data["releases"]))

    async def _get(self, endpoint: str, params: Optional[Dict[str, Any]] = None) -> Optional[SourceResponse]:
        """GET an Ensembl REST endpoint. Returns None if the entity does not exist."""
        response = await self.fetch(
            f"{self.BASE_URL}{endpoint}",
            params=params,
            timeout=RateLimitConfig.ENSEMBL_TIMEOUT_SEC,
        )
        return response if response and response.data else None

    def normalize(self, record: Dict[str, Any]) -> Optional[GeneEntity]:
        """Convert an Ensembl gene lookup to a gene."""
        data = record
        ensembl_id = data.get("id")
        if not ensembl_id:
            return None
        symbol = data.get("display_name") or ensembl_id
        description = data.get("description")
        biotype = data.get("biotype")
        species = data.get("species", "homo_sapiens").replace("_", " ").capitalize()

        # Coordinates
        seq_region = data.get("seq_region_name", "")
        start = data.get("start")
        end = data.get("end")
        strand_num = data.get("strand")
        strand = "+" if strand_num == 1 else ("-" if strand_num == -1 else None)
        assembly = data.get("assembly_name", "GRCh38")

        location = GenomicLocation(
            chromosome=seq_region,
            start=start,
            end=end,
            strand=strand,
            assembly=assembly
        )

        # Transcripts parsing
        transcripts: List[TranscriptEntity] = []
        raw_transcripts = data.get("Transcript", [])
        for t in raw_transcripts:
            t_id = t.get("id")
            t_name = t.get("display_name")
            is_canon = bool(t.get("is_canonical", 0))
            t_biotype = t.get("biotype")
            t_len = t.get("length")
            t_start = t.get("start")
            t_end = t.get("end")
            
            # Translation / protein ID
            trans_obj = t.get("Translation")
            prot_id = trans_obj.get("id") if trans_obj else None

            # Exons
            exons: List[ExonEntity] = []
            for e in t.get("Exon", []):
                e_id = e.get("id")
                e_start = e.get("start")
                e_end = e.get("end")
                e_strand = "+" if e.get("strand") == 1 else ("-" if e.get("strand") == -1 else None)
                if e_id and e_start and e_end:
                    exons.append(ExonEntity(exon_id=e_id, start=e_start, end=e_end, strand=e_strand))

            transcripts.append(
                TranscriptEntity(
                    transcript_id=t_id,
                    name=t_name,
                    is_canonical=is_canon,
                    biotype=t_biotype,
                    length=t_len,
                    protein_id=prot_id,
                    start=t_start,
                    end=t_end,
                    exons=exons
                )
            )

        # Default taxon_id heuristic
        species_lower = species.lower()
        taxon_id = 9606 if species_lower.startswith("homo sapiens") else (
            10090 if species_lower.startswith("mus musculus") else 0
        )

        # Sanitize description and extract HGNC ID if embedded e.g. [Source:HGNC Symbol;Acc:HGNC:11998]
        hgnc_id = None
        clean_name = description
        if description:
            m = re.search(r"Acc:(HGNC:\d+)", description)
            if m:
                hgnc_id = m.group(1)
            clean_name = re.sub(r"\s*\[Source:[^\]]+\]", "", description).strip() or description

        return GeneEntity(
            symbol=symbol,
            name=clean_name,
            taxon_id=taxon_id,
            species=species,
            hgnc_id=hgnc_id,
            ensembl_gene_id=ensembl_id,
            locus_type=biotype,
            location=location,
            transcripts=transcripts
        )

    def _gene(self, response: Optional[SourceResponse]) -> Optional[GeneEntity]:
        gene = self.normalize(response.data) if response else None
        return self.attach_provenance(gene, response, gene.ensembl_gene_id) if gene else None

    async def fetch_by_id(self, ensembl_id: str, expand: bool = True) -> Optional[GeneEntity]:
        """Fetch gene model and transcript annotations by Ensembl Gene ID (e.g. ENSG00000141510)."""
        cache_key = f"id:{ensembl_id.upper()}:expand={expand}"
        cached = self._cache_get(cache_key)
        if cached:
            return GeneEntity(**cached)

        endpoint = f"/lookup/id/{quote_path(ensembl_id.upper())}"
        params = {"expand": "1" if expand else "0"}
        try:
            response = await self._get(endpoint, params=params)
        except UpstreamError:
            if not expand:
                raise
            # expand=1 can fail server-side for large genes: use the compact model and
            # take the transcripts from the symbol endpoint
            logger.info(f"Ensembl expand=1 lookup failed for {ensembl_id}; attempting compact lookup with symbol fallback")
            response = await self._get(endpoint, params={"expand": "0"})
            gene = self._gene(response)
            if not gene:
                return None
            if gene.symbol != gene.ensembl_gene_id:
                try:
                    symbol_gene = await self.fetch_by_symbol(species=response.data.get("species", "homo_sapiens"), symbol=gene.symbol)
                except UpstreamError:
                    symbol_gene = None
                if symbol_gene and symbol_gene.ensembl_gene_id == gene.ensembl_gene_id:
                    gene.transcripts = symbol_gene.transcripts
            # Without transcripts the model is incomplete: return it but do not cache it
            if gene.transcripts:
                self._cache_set(cache_key, gene.model_dump())
            return gene

        gene = self._gene(response)
        if gene:
            self._cache_set(cache_key, gene.model_dump())
        return gene

    async def fetch_by_symbol(self, species: str, symbol: str, expand: bool = True) -> Optional[GeneEntity]:
        """Fetch gene model and coordinates by species and approved symbol (e.g. 'homo_sapiens', 'TP53')."""
        species_slug = species.lower().replace(" ", "_")
        cache_key = f"symbol:{species_slug}:{symbol.upper()}:expand={expand}"
        cached = self._cache_get(cache_key)
        if cached:
            return GeneEntity(**cached)

        endpoint = f"/lookup/symbol/{quote_path(species_slug)}/{quote_path(symbol.upper())}"
        params = {"expand": "1" if expand else "0"}
        gene = self._gene(await self._get(endpoint, params=params))
        if gene:
            self._cache_set(cache_key, gene.model_dump())
        return gene

    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        """Resolve a gene query string via Ensembl lookup by ID or symbol."""
        query_clean = query.strip()
        # 1. Direct Ensembl Gene ID lookup (e.g. ENSG... or ENSMUSG...)
        if query_clean.upper().startswith("ENS"):
            gene = await self.fetch_by_id(query_clean)
            if gene:
                return {"entity": gene, "rule": "ensembl_id_lookup", "confidence": 1.0}

        # 2. Symbol lookup
        species = "homo_sapiens" if taxon_id == 9606 else ("mus_musculus" if taxon_id == 10090 else "homo_sapiens")
        gene = await self.fetch_by_symbol(species=species, symbol=query_clean)
        if gene:
            return {"entity": gene, "rule": "ensembl_symbol_lookup", "confidence": 0.95}

        return None

    async def fetch_orthologs(
        self,
        gene_id_or_symbol: str,
        target_species: str = "mus_musculus",
        source_species: str = "homo_sapiens"
    ) -> List[OrthologEntity]:
        """Fetch orthologous genes across species via Ensembl Homology REST API."""
        source_slug = source_species.lower().replace(" ", "_")
        target_slug = target_species.lower().replace(" ", "_")
        query_clean = gene_id_or_symbol.strip()

        # If symbol provided instead of Ensembl Gene ID, resolve symbol first
        gene_id = query_clean
        if not query_clean.upper().startswith("ENS"):
            gene = await self.fetch_by_symbol(species=source_slug, symbol=query_clean, expand=False)
            if not gene or not gene.ensembl_gene_id:
                return []
            gene_id = gene.ensembl_gene_id

        cache_key = f"orthologs:{source_slug}:{gene_id.upper()}:{target_slug}"
        cached = self._cache_get(cache_key)
        if cached and "items" in cached:
            return [OrthologEntity(**item) for item in cached["items"]]

        endpoint = f"/homology/id/{source_slug}/{gene_id.upper()}"
        params = {"target_species": target_slug, "type": "orthologues"}
        outage: Optional[UpstreamError] = None
        try:
            response = await self._get(endpoint, params=params)
        except UpstreamError as e:
            response, outage = None, e

        # Fallback: if /homology/id fails due to Ensembl server 500/503, try /homology/symbol
        if not response:
            # If original query was a symbol or if gene symbol can be fetched
            symbol = query_clean if not query_clean.upper().startswith("ENS") else None
            if not symbol:
                gene_obj = await self.fetch_by_id(gene_id, expand=False)
                if gene_obj and gene_obj.symbol and gene_obj.symbol != gene_id:
                    symbol = gene_obj.symbol
            if symbol:
                logger.info(f"Ensembl homology/id failed; attempting fallback via homology/symbol/{source_slug}/{symbol}")
                symbol_ep = f"/homology/symbol/{source_slug}/{symbol.upper()}"
                response = await self._get(symbol_ep, params=params)
                outage = None

        if outage:
            raise outage
        if not response:
            return []

        homologies = response.data.get("data", [{}])[0].get("homologies", [])
        orthologs: List[OrthologEntity] = []

        for h in homologies:
            target = h.get("target", {})
            target_id = target.get("id")
            if not target_id:
                continue

            ortholog = OrthologEntity(
                source_gene_id=gene_id,
                source_species=source_slug,
                target_gene_id=target_id,
                target_species=target.get("species", target_slug),
                orthology_type=h.get("type", "ortholog"),
                percent_identity=target.get("perc_id"),
                target_protein_id=target.get("protein_id")
            )
            orthologs.append(self.attach_provenance(ortholog, response, target_id))

        self._cache_set(cache_key, {"items": [o.model_dump() for o in orthologs]})
        return orthologs

    async def fetch_mgi_id(self, ensembl_gene_id: str) -> Optional[str]:
        """Fetch MGI ID for a mouse Ensembl gene via Ensembl xrefs."""
        gene_id = ensembl_gene_id.strip().upper()
        cache_key = f"xref:mgi:{gene_id}"
        cached = self._cache_get(cache_key)
        if cached and "mgi_id" in cached:
            return cached["mgi_id"]

        endpoint = f"/xrefs/id/{gene_id}"
        params = {"external_db": "MGI"}
        response = await self._get(endpoint, params=params)
        if response:
            for item in response.data:
                prim_id = item.get("primary_id")
                if prim_id and "MGI:" in prim_id:
                    self._cache_set(cache_key, {"mgi_id": prim_id})
                    return prim_id

        return None
