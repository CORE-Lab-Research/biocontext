"""Adapter for Europe PMC."""

from typing import Any, Dict, Optional

from biocontext.base import LITERATURE_TTL_SEC, AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.schemas import LiteratureContext, PublicationEntity


class LiteratureAdapter(BaseBioAdapter):
    """Adapter for scientific publications via Europe PMC REST API.
    Provides authoritative citation metadata, PMID/PMCID/DOI cross-mapping,
    and open-access abstracts for biological and clinical research.
    """

    CACHE_NAMESPACE = "europepmc"
    # https://www.ebi.ac.uk/about/terms-of-use
    LICENCE = "No additional restrictions placed by EMBL-EBI; publishers and authors may hold rights"
    BASE_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="EuropePMC", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.EUROPEPMC_RPS)

    def normalize(self, record: Dict[str, Any]) -> Optional[PublicationEntity]:
        """Convert a Europe PMC search result to a publication."""
        item = record
        pmid = item.get("pmid") or item.get("id")
        pmcid = item.get("pmcid")
        doi = item.get("doi")
        title = item.get("title", "").strip().rstrip(".")
        
        # Author parsing
        author_string = item.get("authorString", "")
        authors = [a.strip() for a in author_string.split(",") if a.strip()] if author_string else []

        journal_title = item.get("journalTitle")
        pub_year = None
        if "pubYear" in item and item["pubYear"]:
            try:
                pub_year = int(item["pubYear"])
            except (ValueError, TypeError):
                pass

        abstract = item.get("abstractText")
        cited_by = None
        if "citedByCount" in item and item["citedByCount"] is not None:
            try:
                cited_by = int(item["citedByCount"])
            except (ValueError, TypeError):
                pass

        url = f"https://europepmc.org/article/MED/{pmid}" if pmid else (
            f"https://doi.org/{doi}" if doi else None
        )

        return PublicationEntity(
            pmid=str(pmid) if pmid else None,
            pmcid=str(pmcid) if pmcid else None,
            doi=str(doi) if doi else None,
            title=title or "Untitled Publication",
            authors=authors,
            journal=journal_title,
            pub_year=pub_year,
            abstract_text=abstract,
            cited_by_count=cited_by,
            url=url
        )

    async def fetch_by_id(self, identifier: str) -> Optional[PublicationEntity]:
        """Fetch publication metadata by PMID, PMCID, or DOI."""
        clean_id = identifier.strip()
        if not clean_id:
            return None

        cache_key = f"europepmc:id:{clean_id.lower()}"
        cached = self._cache_get(cache_key)
        if cached:
            return PublicationEntity(**cached)

        # Formulate query based on identifier pattern
        if clean_id.upper().startswith("PMC"):
            query_str = clean_id.upper()
        elif clean_id.startswith("10."):
            query_str = f"DOI:{clean_id}"
        elif clean_id.isdigit():
            query_str = f"EXT_ID:{clean_id} AND SRC:MED"
        else:
            query_str = f"EXT_ID:{clean_id}"


        url = f"{self.BASE_URL}/search"
        params = {
            "query": query_str,
            "format": "json",
            "pageSize": 1,
            "resultType": "core"
        }

        response = await self.fetch(
            url, params=params, timeout=RateLimitConfig.EUROPEPMC_TIMEOUT_SEC, not_found=()
        )

        results = response.data.get("resultList", {}).get("result", [])
        if not results:
            return None

        pub = self.normalize(results[0])
        self.attach_provenance(pub, response, pub.pmid or pub.pmcid or pub.doi)
        self._cache_set(cache_key, pub.model_dump(), ttl_sec=LITERATURE_TTL_SEC)
        return pub

    async def search_publications(self, query: str, limit: int = 5) -> LiteratureContext:
        """Search Europe PMC publications supporting an entity query."""
        clean_query = query.strip()
        if not clean_query:
            return LiteratureContext(query=query, total_hits=0, publications=[])

        cache_key = f"europepmc:search:{clean_query.lower()}:{limit}"
        cached = self._cache_get(cache_key)
        if cached:
            return LiteratureContext(**cached)

        # Enrich biological search query (prefer peer-reviewed MEDLINE citations)
        if clean_query.isdigit():
            formatted_query = f"EXT_ID:{clean_query} AND SRC:MED"
        else:
            formatted_query = f"({clean_query}) AND (SRC:MED OR SRC:PMC)"

        url = f"{self.BASE_URL}/search"
        params = {
            "query": formatted_query,
            "format": "json",
            "pageSize": limit,
            "resultType": "core",
            "sort": "CITED desc"
        }

        response = await self.fetch(
            url, params=params, timeout=RateLimitConfig.EUROPEPMC_TIMEOUT_SEC, not_found=()
        )

        total_count = int(response.data.get("hitCount", 0))
        raw_items = response.data.get("resultList", {}).get("result", [])
        publications = [self.normalize(item) for item in raw_items]
        for pub in publications:
            self.attach_provenance(pub, response, pub.pmid or pub.pmcid or pub.doi)

        context = LiteratureContext(
            query=clean_query,
            source="Europe PMC",
            total_hits=total_count,
            publications=publications
        )
        self.attach_provenance(context, response)

        self._cache_set(cache_key, context.model_dump(), ttl_sec=LITERATURE_TTL_SEC)
        return context
