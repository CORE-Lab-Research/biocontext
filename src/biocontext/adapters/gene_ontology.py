"""Adapter for Gene Ontology (QuickGO)."""

from typing import Any, Dict, List, Optional, Tuple

from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache, UpstreamError
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.logging import get_logger
from biocontext.provenance import SourceProvenance
from biocontext.schemas import GOAnnotation

logger = get_logger("adapters")

GO_ASPECTS = {"mf": "molecular_function", "bp": "biological_process", "cc": "cellular_component"}


def parse_aspect(aspect: Optional[str]) -> Optional[str]:
    """Return the QuickGO name of an aspect, given by name or as MF, BP or CC in any case.

    None or blank means all aspects. Raises ValueError for anything else: QuickGO answers an
    unknown aspect with HTTP 400, which would look like a protein without annotations.
    """
    name = "_".join((aspect or "").lower().split())
    if not name:
        return None
    name = GO_ASPECTS.get(name, name)
    if name not in GO_ASPECTS.values():
        raise ValueError(f"Invalid aspect '{aspect}'. Valid values: {', '.join(GO_ASPECTS.values())}")
    return name


class GeneOntologyAdapter(BaseBioAdapter):
    """Adapter for EMBL-EBI QuickGO REST API.
    Authoritative resource for Gene Ontology (GO) terms and functional annotations.
    """

    CACHE_NAMESPACE = "go"
    LICENCE = "CC-BY-4.0"  # https://geneontology.org/docs/go-citation-policy/
    BASE_URL = "https://www.ebi.ac.uk/QuickGO/services"
    VERSION_URL = "https://www.ebi.ac.uk/QuickGO/services/ontology/go/about"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="GeneOntology", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.QUICKGO_RPS)

    def _parse_version(self, data: Any) -> Optional[str]:
        # The date of the ontology release, e.g. 2026-12-16
        return data["go"]["timestamp"]

    def normalize(self, record: Dict[str, Any]) -> Optional[GOAnnotation]:
        """Convert a QuickGO annotation. The term name may be missing."""
        go_id = record.get("goId")
        if not go_id:
            return None
        return GOAnnotation(
            go_id=go_id,
            name=record.get("goName"),
            aspect=record.get("goAspect") or "unknown",
            evidence_code=record.get("goEvidence"),
            eco_id=record.get("evidenceCode"),
            assigned_by=record.get("assignedBy"),
            definition=None
        )

    async def fetch_term(self, go_id: str) -> Optional[Dict[str, Any]]:
        """Fetch metadata, name, definition, and aspect for a specific GO ID."""
        clean_id = go_id.strip().upper()
        if not clean_id.startswith("GO:"):
            clean_id = f"GO:{clean_id}"

        cache_key = f"term:{clean_id}"
        cached = self._cache_get(cache_key)
        if cached:
            return cached

        url = f"{self.BASE_URL}/ontology/go/terms/{clean_id}"
        response = await self.fetch(url, timeout=RateLimitConfig.QUICKGO_TIMEOUT_SEC)
        results = ((response.data if response else None) or {}).get("results", [])
        if not results:
            return None

        item = results[0]
        term_data = {
            "go_id": item.get("id"),
            "name": item.get("name"),
            "aspect": item.get("aspect"),
            "is_obsolete": item.get("isObsolete", False),
            "definition": item.get("definition", {}).get("text") if isinstance(item.get("definition"), dict) else None,
            "synonyms": [s.get("name") for s in item.get("synonyms", []) if isinstance(s, dict) and s.get("name")],
            "provenance": [self.provenance(response, item.get("id")).model_dump()]
        }

        self._cache_set(cache_key, term_data)
        return term_data

    async def fetch_annotations(
        self,
        gene_product_id: str,
        taxon_id: int = 9606,
        aspect: Optional[str] = None,
        limit: int = 50
    ) -> List[GOAnnotation]:
        """Fetch GO annotations associated with a UniProt accession or gene product ID.

        Raises ValueError if the aspect is not one of the three GO aspects.
        """
        annotations, _ = await self.fetch_annotations_with_provenance(gene_product_id, taxon_id, aspect, limit)
        return annotations

    async def fetch_annotations_with_provenance(
        self,
        gene_product_id: str,
        taxon_id: int = 9606,
        aspect: Optional[str] = None,
        limit: int = 50
    ) -> Tuple[List[GOAnnotation], List[SourceProvenance]]:
        """Like fetch_annotations, but also return where the annotations come from."""
        aspect = parse_aspect(aspect)
        clean_id = gene_product_id.strip()
        # Ensure ID format for QuickGO (e.g. UniProtKB:P04637 or just P04637)
        if clean_id.upper().startswith("UNIPROTKB:"):
            clean_id = clean_id.split(":", 1)[1]

        cache_key = f"annot:{clean_id}:tax{taxon_id}:asp{aspect}:lim{limit}"
        cached = self._cache_get(cache_key)
        if cached and cached["items"]:
            return (
                [GOAnnotation(**item) for item in cached["items"]],
                [SourceProvenance(**p) for p in cached["provenance"]],
            )

        params: Dict[str, Any] = {
            "geneProductId": clean_id,
            "limit": min(limit, 100),
        }
        if taxon_id:
            params["taxonId"] = taxon_id
        if aspect:
            params["aspect"] = aspect

        url = f"{self.BASE_URL}/annotation/search"
        # VERSION_URL states the release of the ontology, not that of the annotations
        response = await self.fetch(url, versioned=False, params=params, timeout=RateLimitConfig.QUICKGO_TIMEOUT_SEC)
        if not response or not response.data:
            return [], []

        provenance = [self.provenance(response, clean_id)]
        annotations: List[GOAnnotation] = []
        raw_results = response.data.get("results", [])

        # Deduplicate annotations by (go_id, aspect, evidence_code)
        seen_keys = set()
        for res in raw_results:
            annotation = self.normalize({**res, "goAspect": res.get("goAspect") or aspect})
            if not annotation:
                continue

            dedup_key = (annotation.go_id, annotation.aspect, annotation.evidence_code)
            if dedup_key in seen_keys:
                continue
            seen_keys.add(dedup_key)

            annotations.append(annotation)

        # Batch resolve term names if missing from annotation payload
        missing_names_ids = list(dict.fromkeys(a.go_id for a in annotations if not a.name))
        names_complete = True
        # Query in batches of up to 50 terms
        term_names_map: Dict[str, str] = {}
        for i in range(0, len(missing_names_ids), 50):
            terms_url = f"{self.BASE_URL}/ontology/go/terms/{','.join(missing_names_ids[i:i + 50])}"
            try:
                t_data = await self._request_json(terms_url, timeout=RateLimitConfig.QUICKGO_TIMEOUT_SEC)
            except UpstreamError as e:
                logger.warning("QuickGO term names unavailable | gene_product=%s error=%s", clean_id, e)
                names_complete = False
                break
            for t_item in (t_data or {}).get("results", []):
                if t_item.get("id") and t_item.get("name"):
                    term_names_map[t_item["id"]] = t_item["name"]
        for a in annotations:
            a.name = a.name or term_names_map.get(a.go_id)

        # Cache results as list of dicts, unless term names are missing because of an outage
        if names_complete:
            self._cache_set(cache_key, {
                "items": [a.model_dump() for a in annotations],
                "provenance": [p.model_dump() for p in provenance],
            })
        return annotations, provenance
