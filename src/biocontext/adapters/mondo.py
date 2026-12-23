"""Adapter for MONDO (EBI OLS4)."""

from typing import Any, Dict, List, Optional

from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.schemas import DiseaseEntity


class MondoAdapter(BaseBioAdapter):
    """Adapter for MONDO Disease Ontology via EBI OLS4 API.
    Primary authority for canonical disease identifiers (MONDO:xxxxxxx), preferred names,
    synonyms, and cross-references (OMIM, Orphanet, DOID, UMLS).
    """

    CACHE_NAMESPACE = "mondo"
    LICENCE = "CC-BY-4.0"  # https://mondo.monarchinitiative.org/
    BASE_URL = "https://www.ebi.ac.uk/ols4/api"
    VERSION_URL = "https://www.ebi.ac.uk/ols4/api/ontologies/mondo"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="MONDO", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.MONDO_RPS)

    def _parse_version(self, data: Any) -> Optional[str]:
        return data.get("version")

    def normalize(self, record: Dict[str, Any]) -> Optional[DiseaseEntity]:
        """Convert an OLS term or search result to a disease. Only terms have cross-references."""
        short_form = record.get("short_form") or ""
        if not short_form.startswith(("MONDO_", "MONDO:")):
            return None
        mondo_id = short_form.replace("_", ":")
        descriptions = record.get("description") or []
        xrefs = (record.get("annotation") or {}).get("database_cross_reference", [])
        return DiseaseEntity(
            mondo_id=mondo_id,
            name=record.get("label") or mondo_id,
            description=descriptions[0] if descriptions else None,
            synonyms=record.get("synonyms") or record.get("synonym") or [],
            cross_references=[str(x) for x in xrefs] if isinstance(xrefs, list) else []
        )

    async def fetch_by_id(self, mondo_id: str) -> Optional[DiseaseEntity]:
        """Fetch canonical disease entity by MONDO ID (e.g. 'MONDO:0018875' or 'MONDO_0018875')."""
        clean_id = mondo_id.strip()
        if clean_id.startswith("MONDO:"):
            iri_id = clean_id.replace(":", "_")
        elif clean_id.startswith("MONDO_"):
            iri_id = clean_id
            clean_id = clean_id.replace("_", ":")
        else:
            return None

        cache_key = f"mondo:id:{clean_id.upper()}"
        cached = self._cache_get(cache_key)
        if cached:
            return DiseaseEntity(**cached)

        iri = f"http://purl.obolibrary.org/obo/{iri_id}"
        url = f"{self.BASE_URL}/ontologies/mondo/terms"
        params = {"iri": iri}

        response = await self.fetch(url, params=params, timeout=RateLimitConfig.MONDO_TIMEOUT_SEC)
        data = (response.data if response else None) or {}

        terms = data.get("_embedded", {}).get("terms", [])
        if not terms:
            return None

        disease = self.normalize({**terms[0], "short_form": iri_id})
        self.attach_provenance(disease, response, clean_id)
        self._cache_set(cache_key, disease.model_dump())
        return disease

    async def search_disease(self, query: str, limit: int = 5) -> List[DiseaseEntity]:
        """Search diseases by name, synonym, or keyword within MONDO."""
        clean_query = query.strip()
        if not clean_query:
            return []

        cache_key = f"mondo:search:{clean_query.lower()}:{limit}"
        cached = self._cache_get(cache_key)
        if cached and "items" in cached:
            return [DiseaseEntity(**item) for item in cached["items"]]

        url = f"{self.BASE_URL}/search"
        params = {
            "q": clean_query,
            "ontology": "mondo",
            "rows": limit,
            "queryFields": "label,synonym"
        }

        response = await self.fetch(url, params=params, timeout=RateLimitConfig.MONDO_TIMEOUT_SEC)
        data = (response.data if response else None) or {}

        docs = data.get("response", {}).get("docs", [])
        results: List[DiseaseEntity] = []
        for doc in docs:
            disease = self.normalize(doc)
            if disease:
                results.append(self.attach_provenance(disease, response, disease.mondo_id))

        self._cache_set(cache_key, {"items": [r.model_dump() for r in results]})
        return results
