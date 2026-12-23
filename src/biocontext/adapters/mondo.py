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

    BASE_URL = "https://www.ebi.ac.uk/ols4/api"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="MONDO", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.MONDO_RPS)

    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        """MONDO resolves disease entities rather than genes."""
        return None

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
        cached = self.cache.get("mondo", cache_key)
        if cached:
            return DiseaseEntity(**cached)

        iri = f"http://purl.obolibrary.org/obo/{iri_id}"
        url = f"{self.BASE_URL}/ontologies/mondo/terms"
        params = {"iri": iri}

        data = await self._request_json(url, params=params, timeout=RateLimitConfig.MONDO_TIMEOUT_SEC) or {}

        terms = data.get("_embedded", {}).get("terms", [])
        if not terms:
            return None

        term = terms[0]
        name = term.get("label") or clean_id
        descriptions = term.get("description", [])
        desc = descriptions[0] if descriptions else None
        synonyms = term.get("synonyms") or []
        
        # Cross references / dbxrefs
        xrefs = []
        annotation = term.get("annotation", {})
        dbxrefs = annotation.get("database_cross_reference", [])
        if isinstance(dbxrefs, list):
            xrefs = [str(x) for x in dbxrefs]

        disease = DiseaseEntity(
            mondo_id=clean_id,
            name=name,
            description=desc,
            synonyms=synonyms,
            cross_references=xrefs
        )
        self.cache.set("mondo", cache_key, disease.model_dump())
        return disease

    async def search_disease(self, query: str, limit: int = 5) -> List[DiseaseEntity]:
        """Search diseases by name, synonym, or keyword within MONDO."""
        clean_query = query.strip()
        if not clean_query:
            return []

        cache_key = f"mondo:search:{clean_query.lower()}:{limit}"
        cached = self.cache.get("mondo", cache_key)
        if cached and "items" in cached:
            return [DiseaseEntity(**item) for item in cached["items"]]

        url = f"{self.BASE_URL}/search"
        params = {
            "q": clean_query,
            "ontology": "mondo",
            "rows": limit,
            "queryFields": "label,synonym"
        }

        data = await self._request_json(url, params=params, timeout=RateLimitConfig.MONDO_TIMEOUT_SEC) or {}

        docs = data.get("response", {}).get("docs", [])
        results: List[DiseaseEntity] = []
        for doc in docs:
            short_form = doc.get("short_form", "")
            if not short_form.startswith("MONDO_") and not short_form.startswith("MONDO:"):
                continue
            mondo_id = short_form.replace("_", ":")
            name = doc.get("label") or mondo_id
            descriptions = doc.get("description", [])
            desc = descriptions[0] if descriptions else None
            synonyms = doc.get("synonym", []) or []

            results.append(DiseaseEntity(
                mondo_id=mondo_id,
                name=name,
                description=desc,
                synonyms=synonyms,
                cross_references=[]
            ))

        self.cache.set("mondo", cache_key, {"items": [r.model_dump() for r in results]})
        return results
