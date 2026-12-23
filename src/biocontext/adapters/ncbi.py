"""Adapter for NCBI Gene (E-utilities)."""

import os
from typing import Any, Dict, Optional

from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, ScoringConfig
from biocontext.logging import get_logger
from biocontext.schemas import GeneEntity

logger = get_logger("adapters")


class NCBIAdapter(BaseBioAdapter):
    """Adapter for NCBI E-utilities (Entrez Gene).
    Authority for cross-species genes and Entrez Gene IDs.
    """

    CACHE_NAMESPACE = "ncbi"
    # https://www.ncbi.nlm.nih.gov/home/about/policies/ (Molecular Data Usage)
    LICENCE = "No restrictions placed by NCBI; submitters may claim rights"
    ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

    def __init__(
        self,
        cache: Optional[SQLiteCache] = None,
        api_key: Optional[str] = None,
        email: Optional[str] = None,
        tool: Optional[str] = None
    ):
        super().__init__(name="NCBI", cache=cache)
        # Dynamically read from parameter or environment variable
        self.api_key = api_key or os.environ.get("NCBI_API_KEY")
        self.email = ClientConfig.get_email(email)
        self.tool = ClientConfig.get_tool(tool)
        self.headers = ClientConfig.get_headers(self.email)

        # Rate limit: 10 req/s with API key, 3 req/s without key (with safety margin: 2.8 req/s)
        rate = 9.5 if self.api_key else 2.8
        self.rate_limiter = AsyncRateLimiter(requests_per_second=rate)
        if self.api_key:
            logger.info("NCBIAdapter initialized with API key | rate_limit=10_req_sec")
        else:
            logger.info("NCBIAdapter initialized without API key | rate_limit=3_req_sec")

    def _params(self, extra: Dict[str, Any]) -> Dict[str, Any]:
        p = {"retmode": "json", "tool": self.tool}
        if self.email:
            p["email"] = self.email
        if self.api_key:
            p["api_key"] = self.api_key
        p.update(extra)
        return p

    def normalize(self, record: Dict[str, Any]) -> Optional[GeneEntity]:
        """Convert a gene ESummary document to a gene."""
        gene_id, symbol = record.get("uid"), record.get("name")
        if not gene_id or not symbol:
            return None

        description = record.get("description")
        # ESummary nests the taxon inside "organism"; 0 means unknown, never assume human
        organism_doc = record.get("organism", {})
        taxon_id = int(organism_doc.get("taxid") or 0)
        organism = organism_doc.get("scientificname") or "unknown"
        aliases_str = record.get("otheraliases", "")
        aliases = [a.strip() for a in aliases_str.split(",") if a.strip()] if aliases_str else []

        return GeneEntity(
            symbol=symbol,
            name=description,
            taxon_id=taxon_id,
            species=organism,
            ncbi_gene_id=str(gene_id),
            synonyms=aliases,
        )

    async def fetch_by_id(self, gene_id: str) -> Optional[GeneEntity]:
        cache_key = f"gene_id:{gene_id}"
        cached = self._cache_get(cache_key)
        if cached:
            return GeneEntity(**cached)

        params = self._params({"db": "gene", "id": gene_id})
        response = await self.fetch(self.ESUMMARY_URL, params=params)
        result = ((response.data if response else None) or {}).get("result", {})
        uids = result.get("uids", [])
        if not uids or gene_id not in result:
            return None

        gene = self.normalize({**result[gene_id], "uid": gene_id})
        if not gene:
            return None
        self.attach_provenance(gene, response, gene_id)
        self._cache_set(cache_key, gene.model_dump())
        return gene

    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        # If query is purely digits, treat directly as Entrez Gene ID
        if query.isdigit():
            gene = await self.fetch_by_id(query)
            if gene:
                return {"entity": gene, "rule": "ncbi_id_lookup", "confidence": ScoringConfig.ENTREZ_ID_CONFIDENCE}

        # Otherwise search by gene symbol & taxid
        cache_key = f"search:{query.upper()}:{taxon_id}"
        cached = self._cache_get(cache_key)
        if cached:
            return {"entity": GeneEntity(**cached), "rule": "ncbi_search", "confidence": ScoringConfig.NCBI_SEARCH_CONFIDENCE}

        term = f"({query}[Gene Name]) AND {taxon_id}[Taxonomy ID]"
        params = self._params({"db": "gene", "term": term, "retmax": 1})
        data = await self._request_json(self.ESEARCH_URL, params=params) or {}
        id_list = data.get("esearchresult", {}).get("idlist", [])
        if not id_list:
            return None

        gene = await self.fetch_by_id(id_list[0])
        if gene and len(query.split()) > 1:
            # Entrez parses operators in free text ("TP53 OR BRCA1" finds EGFR)
            if query.upper() not in (n.upper() for n in (gene.symbol, *gene.synonyms)):
                return None
        if gene:
            self._cache_set(cache_key, gene.model_dump())
            return {"entity": gene, "rule": "ncbi_search", "confidence": ScoringConfig.NCBI_SEARCH_CONFIDENCE}
        return None
