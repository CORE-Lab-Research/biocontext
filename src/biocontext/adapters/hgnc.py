"""Adapter for HGNC."""

import re
from typing import Any, Dict, List, Optional, Tuple

from biocontext.adapters._url import quote_path
from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SourceResponse, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig, ScoringConfig
from biocontext.schemas import GeneEntity, GenomicLocation


class HGNCAdapter(BaseBioAdapter):
    """Adapter for HGNC (HUGO Gene Nomenclature Committee) REST API.
    Primary authority for human gene nomenclature.
    """

    CACHE_NAMESPACE = "hgnc"
    LICENCE = "CC0-1.0"  # https://www.genenames.org/about/license/
    BASE_URL = "https://rest.genenames.org"
    MAX_ALTERNATIVES = 10
    # HGNC answers these with a non-JSON error page, which would look like an outage
    INVALID_CHARS = re.compile(r'[*?"\\]')

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="HGNC", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.HGNC_RPS)

    def normalize(self, record: Dict[str, Any]) -> Optional[GeneEntity]:
        """Convert an HGNC record to a gene."""
        doc = record
        if not doc.get("symbol"):
            return None
        location = None
        if "location" in doc:
            location = GenomicLocation(
                chromosome=doc.get("location", ""),
                assembly="GRCh38"
            )
        entrez_id = doc.get("entrez_id")
        return GeneEntity(
            symbol=doc.get("symbol"),
            name=doc.get("name"),
            taxon_id=9606,
            species="Homo sapiens",
            hgnc_id=doc.get("hgnc_id"),
            ncbi_gene_id=str(entrez_id) if entrez_id else None,
            ensembl_gene_id=doc.get("ensembl_gene_id"),
            uniprot_ids=doc.get("uniprot_ids", []),
            synonyms=list(dict.fromkeys(doc.get("alias_symbol", []) + doc.get("prev_symbol", []))),
            locus_type=doc.get("locus_type"),
            location=location,
        )

    async def _fetch_docs(self, path: str) -> Tuple[List[Dict[str, Any]], Optional[SourceResponse]]:
        response = await self.fetch(f"{self.BASE_URL}/{path}", timeout=RateLimitConfig.HGNC_TIMEOUT_SEC)
        docs = (response.data or {}).get("response", {}).get("docs", []) if response else []
        return docs, response

    def _gene(self, doc: Dict[str, Any], response: SourceResponse) -> Optional[GeneEntity]:
        gene = self.normalize(doc)
        return self.attach_provenance(gene, response, gene.hgnc_id) if gene else None

    async def _fetch_gene(self, cache_key: str, path: str) -> Optional[GeneEntity]:
        cached = self._cache_get(cache_key)
        if cached:
            return GeneEntity(**cached)
        docs, response = await self._fetch_docs(path)
        gene = self._gene(docs[0], response) if docs else None
        if gene:
            self._cache_set(cache_key, gene.model_dump())
        return gene

    async def fetch_by_symbol(self, symbol: str) -> Optional[GeneEntity]:
        return await self._fetch_gene(f"symbol:{symbol.upper()}", f"fetch/symbol/{quote_path(symbol.upper())}")

    async def fetch_by_entrez_id(self, entrez_id: str) -> Optional[GeneEntity]:
        return await self._fetch_gene(f"entrez:{entrez_id}", f"fetch/entrez_id/{entrez_id}")

    async def search_alias(self, alias: str) -> Optional[Dict[str, Any]]:
        """Find the genes that have alias as a previous or alias symbol.

        Returns the genes with the best candidate first (at most MAX_ALTERNATIVES others), the
        total number found, and whether the evidence singles out the first one.
        """
        # The case is part of the key because it affects the ranking
        cache_key = f"alias:v2:{alias}"
        cached = self._cache_get(cache_key)
        if cached:
            return {**cached, "genes": [GeneEntity(**g) for g in cached["genes"]]}

        def name_mention(d: Dict[str, Any]) -> bool:
            # e.g. the previous name of CDKN1A is "cyclin-dependent kinase inhibitor 1A (p21, Cip1)"
            text = " ".join(d.get("prev_name", []) + d.get("alias_name", []) + [d.get("name", "")])
            return re.search(rf"(?<![a-z0-9]){re.escape(alias)}(?![a-z0-9])", text, re.IGNORECASE) is not None

        # Prioritize:
        # 1. Mention in name / prev_name / alias_name
        # 2. Exact case match in the matched field (e.g. "p21" vs "P21")
        # 3. Protein-coding genes over pseudogenes
        # 4. Authority cross-references and citation prominence
        def rank_key(d: Dict[str, Any], field: str) -> tuple:
            is_protein_coding = d.get("locus_group") == "protein-coding gene" or d.get("locus_type") == "gene with protein product"
            has_omim = 1 if d.get("omim_id") else 0
            has_mane = 1 if d.get("mane_select") else 0
            return (
                name_mention(d), alias in d.get(field, []), is_protein_coding,
                has_omim + has_mane, len(d.get("pubmed_id", [])),
            )

        # Former official symbols are more specific than aliases, so their genes come first
        ranked: Dict[str, Tuple[Dict[str, Any], SourceResponse]] = {}
        decisive = False
        for field in ("prev_symbol", "alias_symbol"):
            found_docs, response = await self._fetch_docs(f"fetch/{field}/{quote_path(alias.upper())}")
            docs = [
                d for d in found_docs
                if d.get("symbol") and alias.upper() in (s.upper() for s in d.get(field, []))
            ]
            docs.sort(key=lambda d: rank_key(d, field), reverse=True)
            if docs and not ranked:
                decisive = len(docs) == 1 or (name_mention(docs[0]) and not name_mention(docs[1]))
            for d in docs:
                ranked.setdefault(d["symbol"], (d, response))
        if not ranked:
            return None

        genes = [self._gene(d, response) for d, response in list(ranked.values())[:self.MAX_ALTERNATIVES + 1]]
        found = {"total": len(ranked), "decisive": decisive}
        self._cache_set(cache_key, {**found, "genes": [g.model_dump() for g in genes]})
        return {**found, "genes": genes}

    async def search_fuzzy(self, query: str, max_distance: int = 2) -> List[GeneEntity]:
        """Search HGNC for approximate matches using prefix/wildcard search and Levenshtein distance."""
        query_upper = query.upper().strip()
        if len(query_upper) < 3 or self.INVALID_CHARS.search(query_upper):
            return []

        # Prefix wildcard search on HGNC (e.g. TP5* or BRC*)
        prefix = query_upper[:max(3, len(query_upper) - 1)]
        docs, _ = await self._fetch_docs(f"search/symbol/{quote_path(prefix)}*")
        candidates: List[str] = [d["symbol"] for d in docs if d.get("symbol")]

        # Levenshtein distance calculation
        def levenshtein(s1: str, s2: str) -> int:
            if len(s1) < len(s2):
                return levenshtein(s2, s1)
            if len(s2) == 0:
                return len(s1)
            previous_row = range(len(s2) + 1)
            for i, c1 in enumerate(s1):
                current_row = [i + 1]
                for j, c2 in enumerate(s2):
                    insertions = previous_row[j + 1] + 1
                    deletions = current_row[j] + 1
                    substitutions = previous_row[j] + (c1 != c2)
                    current_row.append(min(insertions, deletions, substitutions))
                previous_row = current_row
            return previous_row[-1]

        matched_symbols = []
        for cand in candidates:
            dist = levenshtein(query_upper, cand.upper())
            if 0 < dist <= max_distance:
                matched_symbols.append((dist, cand))

        matched_symbols.sort(key=lambda x: x[0])
        results: List[GeneEntity] = []
        for _, sym in matched_symbols[:5]:
            gene = await self.fetch_by_symbol(sym)
            if gene:
                results.append(gene)

        return results


    async def resolve_gene(self, query: str, taxon_id: int = 9606) -> Optional[Dict[str, Any]]:
        if taxon_id != 9606 or self.INVALID_CHARS.search(query):
            return None
        gene = await self.fetch_by_symbol(query)
        if gene:
            return {"entity": gene, "rule": "exact_symbol", "confidence": ScoringConfig.EXACT_SYMBOL_CONFIDENCE}
        found = await self.search_alias(query)
        if not found:
            return None
        gene, *alternatives = found["genes"]
        return {
            "entity": gene,
            "rule": "alias_match",
            "confidence": (
                ScoringConfig.ALIAS_MATCH_CONFIDENCE if found["decisive"] else ScoringConfig.AMBIGUOUS_ALIAS_CONFIDENCE
            ),
            "alternatives": alternatives,
            "shared_with": found["total"] - 1,
        }
