"""Adapter for Open Targets."""

from typing import Any, Dict, List, Optional

from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache, UpstreamError
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.schemas import TargetAssociationContext, TargetDiseaseAssociation


class OpenTargetsAdapter(BaseBioAdapter):
    """Adapter for Open Targets Platform GraphQL API.
    Primary authority for target-disease association scores, clinical pipeline evidence,
    and genetic target tractability.
    """

    GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="OpenTargets", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.headers["Content-Type"] = "application/json"
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.OPENTARGETS_RPS)

    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        """OpenTargets is queried via resolved Ensembl ID rather than as a primary gene symbol resolver."""
        return None

    async def fetch_target_diseases(
        self,
        ensembl_gene_id: str,
        symbol: Optional[str] = None,
        limit: int = 10
    ) -> TargetAssociationContext:
        """Fetch top disease associations for a target gene by Ensembl Gene ID."""
        clean_id = ensembl_gene_id.strip().upper()
        cache_key = f"opentargets:target:{clean_id}:{limit}"
        cached = self.cache.get("opentargets", cache_key)
        if cached:
            return TargetAssociationContext(**cached)

        query = """
        query TargetDiseases($ensemblId: String!, $size: Int!) {
          target(ensemblId: $ensemblId) {
            id
            approvedSymbol
            approvedName
            associatedDiseases(page: {size: $size, index: 0}) {
              count
              rows {
                score
                datatypeScores {
                  id
                  score
                }
                disease {
                  id
                  name
                }
              }
            }
          }
        }
        """

        payload = {
            "query": query,
            "variables": {
                "ensemblId": clean_id,
                "size": limit
            }
        }

        res_data = await self._request_json(
            self.GRAPHQL_URL, json_body=payload, timeout=RateLimitConfig.OPENTARGETS_TIMEOUT_SEC, not_found=()
        )
        # GraphQL reports failures in the body with HTTP 200
        if res_data.get("errors"):
            raise UpstreamError(self.name, f"GraphQL error: {str(res_data['errors'])[:200]}")

        target_data = (res_data.get("data") or {}).get("target")
        if not target_data:
            return TargetAssociationContext(query=clean_id, ensembl_gene_id=clean_id, symbol=symbol)

        approved_symbol = target_data.get("approvedSymbol") or symbol
        assoc_block = target_data.get("associatedDiseases", {})
        total_count = assoc_block.get("count", 0)
        rows = assoc_block.get("rows", [])

        associations: List[TargetDiseaseAssociation] = []
        for r in rows:
            disease_info = r.get("disease", {})
            d_id = disease_info.get("id", "")
            d_name = disease_info.get("name", d_id)
            score = float(r.get("score", 0.0))

            dt_scores_dict: Dict[str, float] = {}
            for dt in r.get("datatypeScores", []):
                dt_id = dt.get("id")
                dt_val = dt.get("score")
                if dt_id and dt_val is not None:
                    dt_scores_dict[dt_id] = float(dt_val)

            associations.append(TargetDiseaseAssociation(
                disease_id=d_id.replace("_", ":") if d_id.startswith("MONDO_") else d_id,
                disease_name=d_name,
                score=round(score, 4),
                datatype_scores=dt_scores_dict if dt_scores_dict else None
            ))

        context = TargetAssociationContext(
            query=clean_id,
            ensembl_gene_id=clean_id,
            symbol=approved_symbol,
            total_associations=total_count,
            associations=associations
        )

        self.cache.set("opentargets", cache_key, context.model_dump())
        return context
