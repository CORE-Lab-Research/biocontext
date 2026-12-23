"""Adapter for UniProt."""

from typing import Any, Dict, Optional

from biocontext.adapters._url import quote_path
from biocontext.base import BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.schemas import ProteinEntity


class UniProtAdapter(BaseBioAdapter):
    """Adapter for UniProt REST API."""

    BASE_URL = "https://rest.uniprot.org/uniprotkb"

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="UniProt", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)

    async def fetch_by_accession(self, accession: str) -> Optional[ProteinEntity]:
        cache_key = f"acc:{accession.upper()}"
        cached = self.cache.get("uniprot", cache_key)
        if cached:
            return ProteinEntity(**cached)

        url = f"{self.BASE_URL}/{quote_path(accession.upper())}.json"
        data = await self._request_json(url, timeout=RateLimitConfig.UNIPROT_TIMEOUT_SEC)
        if not data:
            return None

        primary_acc = data.get("primaryAccession", accession)
        entry_name = data.get("uniProtkbId")
        taxon_id = data.get("organism", {}).get("taxonId", 9606)
        species = data.get("organism", {}).get("scientificName", "Homo sapiens")

        # Protein names
        protein_desc = data.get("proteinDescription", {})
        rec_name = protein_desc.get("recommendedName", {}).get("fullName", {}).get("value")

        # Gene symbol
        genes = data.get("genes", [])
        gene_symbol = None
        if genes:
            gene_symbol = genes[0].get("geneName", {}).get("value")

        # Sequence details
        seq = data.get("sequence", {})
        seq_len = seq.get("length")
        mol_weight = seq.get("molWeight")

        protein = ProteinEntity(
            accession=primary_acc,
            entry_name=entry_name,
            name=rec_name,
            taxon_id=taxon_id,
            species=species,
            gene_symbol=gene_symbol,
            sequence_length=seq_len,
            molecular_weight=mol_weight,
        )

        self.cache.set("uniprot", cache_key, protein.model_dump())
        return protein

    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        # UniProt query search for human reviewed entries
        cache_key = f"query:{query.upper()}:{taxon_id}"
        cached = self.cache.get("uniprot", cache_key)
        if cached:
            return cached

        search_url = f"{self.BASE_URL}/search"
        params = {
            "query": f"(gene:{query}) AND (taxonomy_id:{taxon_id}) AND (reviewed:true)",
            "format": "json",
            "size": 1
        }
        data = await self._request_json(search_url, params=params, timeout=RateLimitConfig.UNIPROT_TIMEOUT_SEC)
        results = (data or {}).get("results", [])
        accession = results[0].get("primaryAccession") if results else None
        if not accession:
            return None
        protein = await self.fetch_by_accession(accession)
        if not protein:
            return None
        res = {"protein": protein.model_dump(), "accession": accession}
        self.cache.set("uniprot", cache_key, res)
        return res
