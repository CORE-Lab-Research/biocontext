"""Adapter for MGI (Alliance of Genome Resources)."""

from typing import Any, Dict, List, Optional

from biocontext.adapters._url import quote_path
from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.schemas import GeneEntity, GenomicLocation


class MGIAdapter(BaseBioAdapter):
    """Adapter for Mouse Genome Informatics (MGI) model organism data.
    Authoritative resource for laboratory mouse genetics, markers, and nomenclature.
    Integrates via Alliance of Genome Resources (AGR) API and Ensembl / UniProt cross-references.
    """

    CACHE_NAMESPACE = "mgi"
    # https://www.informatics.jax.org/mgihome/other/copyright.shtml; the Alliance states the same licence for its gene pages
    LICENCE = "CC-BY-4.0"
    VERSION_URL = "https://www.alliancegenome.org/api/releaseInfo"
    ALLIANCE_API_URL = "https://www.alliancegenome.org/api/gene"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="MGI", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.MGI_RPS)

    def _parse_version(self, data: Any) -> Optional[str]:
        release = data.get("releaseVersion")
        return f"Alliance {release}" if release else None

    def normalize(self, record: Dict[str, Any]) -> Optional[GeneEntity]:
        """Convert an Alliance gene record with a primaryExternalId to a gene."""
        gene_obj, mgi_id = record, record.get("primaryExternalId")
        if not mgi_id:
            return None

        # Symbol & Name
        symbol = gene_obj.get("geneSymbol", {}).get("displayText") or mgi_id
        full_name = gene_obj.get("geneFullName", {}).get("displayText")

        # Synonyms
        synonyms: List[str] = []
        for syn_item in gene_obj.get("geneSynonyms", []):
            syn_txt = syn_item.get("displayText")
            if syn_txt and syn_txt not in synonyms:
                synonyms.append(syn_txt)

        # Cross-references
        uniprot_ids: List[str] = []
        ncbi_gene_id = None
        for xref in gene_obj.get("crossReferences", []):
            ref_name = xref.get("name") or xref.get("displayName") or ""
            if ref_name.startswith("UniProtKB:"):
                acc = ref_name.replace("UniProtKB:", "").strip()
                if acc and acc not in uniprot_ids:
                    uniprot_ids.append(acc)
            elif ref_name.startswith("NCBI_Gene:") or ref_name.startswith("GeneID:"):
                ncbi_gene_id = ref_name.split(":")[-1].strip()

        # Genomic location
        location = None
        loc_assocs = gene_obj.get("geneGenomicLocationAssociations", [])
        if loc_assocs:
            first_loc = loc_assocs[0]
            start = first_loc.get("start")
            end = first_loc.get("end")
            strand = first_loc.get("strand")
            chr_name = first_loc.get("geneGenomicLocationAssociationObject", {}).get("name", "")
            location = GenomicLocation(
                chromosome=str(chr_name) if chr_name else "unknown",
                start=start,
                end=end,
                strand=strand,
                assembly="GRCm39"
            )

        return GeneEntity(
            symbol=symbol,
            name=full_name,
            taxon_id=10090,
            species="Mus musculus",
            mgi_id=mgi_id,
            ncbi_gene_id=ncbi_gene_id,
            uniprot_ids=uniprot_ids,
            synonyms=synonyms,
            location=location
        )

    async def fetch_by_mgi_id(self, mgi_id: str) -> Optional[GeneEntity]:
        """Fetch mouse gene details by primary MGI ID (e.g. 'MGI:98834')."""
        clean_id = mgi_id.strip()
        if not clean_id.upper().startswith("MGI:"):
            clean_id = f"MGI:{clean_id}"

        cache_key = f"mgi:{clean_id.upper()}"
        cached = self._cache_get(cache_key)
        if cached:
            return GeneEntity(**cached)

        url = f"{self.ALLIANCE_API_URL}/{quote_path(clean_id)}"
        response = await self.fetch(url, timeout=RateLimitConfig.MGI_TIMEOUT_SEC)
        record = ((response.data if response else None) or {}).get("gene")
        if not record:
            return None

        gene_entity = self.normalize({**record, "primaryExternalId": clean_id})
        self.attach_provenance(gene_entity, response, clean_id)
        self._cache_set(cache_key, gene_entity.model_dump())
        return gene_entity

    async def resolve_gene(self, query: str, taxon_id: int = 10090) -> Optional[Dict[str, Any]]:
        """Resolve a mouse gene query via MGI ID."""
        clean_q = query.strip()
        if clean_q.upper().startswith("MGI:"):
            gene = await self.fetch_by_mgi_id(clean_q)
            if gene:
                return {"entity": gene, "rule": "mgi_id_lookup", "confidence": 1.0}

        return None
