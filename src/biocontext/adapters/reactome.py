"""Adapter for Reactome."""

from typing import Any, Dict, List, Optional, Tuple

from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.provenance import SourceProvenance
from biocontext.schemas import PathwayEntity


class ReactomeAdapter(BaseBioAdapter):
    """Adapter for Reactome Content Service REST API.
    Authoritative knowledge base for biological pathways, molecular reactions, and processes.
    """

    CACHE_NAMESPACE = "reactome"
    LICENCE = "CC0-1.0"  # stated in the dataset metadata of reactome.org pages; terms: https://reactome.org/about/license
    BASE_URL = "https://reactome.org/ContentService"
    VERSION_URL = "https://reactome.org/ContentService/data/database/version"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="Reactome", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.REACTOME_RPS)

    def _parse_version(self, data: Any) -> Optional[str]:
        return str(data) if data else None

    def normalize(self, record: Dict[str, Any]) -> Optional[PathwayEntity]:
        """Convert a Reactome pathway record to a pathway."""
        st_id = record.get("stId")
        if not st_id:
            return None
        return PathwayEntity(
            st_id=st_id,
            name=record.get("displayName") or (record.get("name", [""])[0] if record.get("name") else st_id),
            species=record.get("speciesName") or "Homo sapiens",
            is_in_disease=record.get("isInDisease", False),
            url=f"https://reactome.org/PathwayBrowser/#/{st_id}",
            summary=None
        )

    async def fetch_pathways_by_uniprot(
        self,
        uniprot_accession: str,
        species: str = "Homo sapiens",
        limit: int = 25
    ) -> List[PathwayEntity]:
        """Fetch biological pathways containing the given UniProt accession."""
        pathways, _ = await self.fetch_pathways_with_provenance(uniprot_accession, species, limit)
        return pathways

    async def fetch_pathways_with_provenance(
        self,
        uniprot_accession: str,
        species: str = "Homo sapiens",
        limit: int = 25
    ) -> Tuple[List[PathwayEntity], List[SourceProvenance]]:
        """Like fetch_pathways_by_uniprot, but also return where the pathways come from."""
        clean_acc = uniprot_accession.strip().upper()
        cache_key = f"uniprot:{clean_acc}:sp:{species}:lim:{limit}"
        cached = self._cache_get(cache_key)
        if cached and cached["items"]:
            return (
                [PathwayEntity(**item) for item in cached["items"]],
                [SourceProvenance(**p) for p in cached["provenance"]],
            )

        url = f"{self.BASE_URL}/data/mapping/UniProt/{clean_acc}/pathways"
        response = await self.fetch(url, timeout=RateLimitConfig.REACTOME_TIMEOUT_SEC)
        if not response or not isinstance(response.data, list):
            return [], []

        provenance = [self.provenance(response, clean_acc)]
        pathways: List[PathwayEntity] = []
        seen_st_ids = set()

        for item in response.data:
            if not isinstance(item, dict):
                continue
            pathway = self.normalize(item)
            if not pathway or pathway.st_id in seen_st_ids:
                continue

            # Species filter if provided
            if species and species.lower() not in pathway.species.lower():
                continue

            seen_st_ids.add(pathway.st_id)
            pathways.append(pathway)
            if len(pathways) >= limit:
                break

        self._cache_set(cache_key, {
            "items": [p.model_dump() for p in pathways],
            "provenance": [p.model_dump() for p in provenance],
        })
        return pathways, provenance

    async def fetch_pathway_details(self, st_id: str) -> Optional[Dict[str, Any]]:
        """Fetch detailed information for a pathway by its Reactome stable ID."""
        clean_id = st_id.strip().upper()
        cache_key = f"pathway:{clean_id}"
        cached = self._cache_get(cache_key)
        if cached and isinstance(cached, dict):
            return cached

        url = f"{self.BASE_URL}/data/query/{clean_id}"
        response = await self.fetch(url, timeout=RateLimitConfig.REACTOME_TIMEOUT_SEC)
        if not response or not isinstance(response.data, dict):
            return None
        data = response.data

        summation_text = None
        summations = data.get("summation", [])
        if summations and isinstance(summations, list):
            first_sum = summations[0]
            if isinstance(first_sum, dict):
                summation_text = first_sum.get("text")

        details = {
            "st_id": data.get("stId", clean_id),
            "name": data.get("displayName") or clean_id,
            "species": data.get("speciesName", "Homo sapiens"),
            "is_in_disease": data.get("isInDisease", False),
            "release_date": data.get("releaseDate"),
            "url": f"https://reactome.org/PathwayBrowser/#/{clean_id}",
            "summary": summation_text,
            "has_diagram": data.get("hasDiagram", False),
            "has_ehld": data.get("hasEHLD", False),
            "provenance": [self.provenance(response, clean_id).model_dump()]
        }

        self._cache_set(cache_key, details)
        return details
