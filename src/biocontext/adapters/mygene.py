"""Adapter for MyGene.info."""

import re
from typing import Any, Dict, List, Optional

from biocontext.adapters._url import quote_path
from biocontext.base import AsyncRateLimiter, BaseBioAdapter, SQLiteCache
from biocontext.config import ClientConfig, RateLimitConfig
from biocontext.schemas import AnnotatedGene, GenomicLocation


def _as_list(value: Any) -> List[Any]:
    """MyGene.info returns a bare value instead of a list when there is only one."""
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


class MyGeneAdapter(BaseBioAdapter):
    """Adapter for the MyGene.info gene annotation and query services.

    MyGene.info combines NCBI Gene, Ensembl, UniProt and others. It is not an authority for
    gene names, so the resolver does not use it to decide which gene a query means.
    """

    CACHE_NAMESPACE = "mygene"
    LICENCE = "MyGene.info terms of use; rights of the original sources apply"  # https://mygene.info/terms
    BASE_URL = "https://mygene.info/v3"
    VERSION_URL = "https://mygene.info/v3/metadata"
    FIELDS = (
        "symbol,name,taxid,entrezgene,ensembl.gene,uniprot,HGNC,MGI,alias,type_of_gene,summary,genomic_pos"
    )

    # Species with their own name in the MyGene.info query service
    SPECIES = {
        9606: "Homo sapiens", 10090: "Mus musculus", 10116: "Rattus norvegicus", 7227: "Drosophila melanogaster",
        6239: "Caenorhabditis elegans", 7955: "Danio rerio", 3702: "Arabidopsis thaliana",
        8364: "Xenopus tropicalis", 9823: "Sus scrofa",
    }
    # Coordinates are only reported where the assembly is certain
    ASSEMBLIES = {9606: "GRCh38", 10090: "GRCm39"}
    # Excludes alternative haplotypes, patches and unplaced scaffolds, e.g. HSCHR6_MHC_COX_CTG1
    CHROMOSOME = re.compile(r"\d{1,2}[LR]?|[XYZW]|MT|[IV]{1,3}")

    def __init__(self, cache: Optional[SQLiteCache] = None, email: Optional[str] = None):
        super().__init__(name="MyGene.info", cache=cache)
        self.email = ClientConfig.get_email(email)
        self.headers = ClientConfig.get_headers(self.email)
        self.rate_limiter = AsyncRateLimiter(requests_per_second=RateLimitConfig.MYGENE_RPS)

    def _parse_version(self, data: Any) -> Optional[str]:
        return data.get("build_version")

    def normalize(self, record: Dict[str, Any]) -> Optional[AnnotatedGene]:
        """Convert a MyGene.info record to a gene.

        A record may list several Ensembl genes: copies on alternative haplotypes, in other
        mouse species, or on both X and Y. The one on a chromosome is used; if that leaves more
        than one, the Ensembl ID and the location stay empty.
        """
        record_id, taxon_id = record.get("_id"), record.get("taxid")
        if not record_id or not taxon_id:
            return None

        placed = [p for p in _as_list(record.get("genomic_pos")) if self.CHROMOSOME.fullmatch(str(p.get("chr")))]
        position = placed[0] if len(placed) == 1 else None
        ensembl_ids = [e["gene"] for e in _as_list(record.get("ensembl")) if e.get("gene")]
        if position and position.get("ensemblgene"):
            ensembl_id = position["ensemblgene"]
        else:
            ensembl_id = ensembl_ids[0] if len(ensembl_ids) == 1 else None

        location = None
        if position and taxon_id in self.ASSEMBLIES:
            location = GenomicLocation(
                chromosome=str(position["chr"]),
                start=position.get("start"),
                end=position.get("end"),
                strand={1: "+", -1: "-"}.get(position.get("strand")),
                assembly=self.ASSEMBLIES[taxon_id],
            )

        uniprot = record.get("uniprot") or {}
        hgnc, entrez_id = record.get("HGNC"), record.get("entrezgene")
        return AnnotatedGene(
            symbol=record.get("symbol") or record_id,
            name=record.get("name"),
            taxon_id=taxon_id,
            species=self.SPECIES.get(taxon_id, "unknown"),
            hgnc_id=f"HGNC:{hgnc}" if hgnc else None,
            ncbi_gene_id=str(entrez_id) if entrez_id else None,
            ensembl_gene_id=ensembl_id,
            mgi_id=record.get("MGI"),
            # Reviewed entries first
            uniprot_ids=_as_list(uniprot.get("Swiss-Prot")) + _as_list(uniprot.get("TrEMBL")),
            synonyms=_as_list(record.get("alias")),
            locus_type=record.get("type_of_gene"),
            location=location,
            summary=record.get("summary"),
        )

    async def fetch_by_id(self, gene_id: str) -> Optional[AnnotatedGene]:
        """Fetch a gene by NCBI Gene ID (e.g. '7157') or Ensembl gene ID (e.g. 'ENSG00000141510')."""
        clean_id = gene_id.strip()
        if not clean_id:
            return None
        cache_key = f"id:{clean_id.upper()}"
        cached = self._cache_get(cache_key)
        if cached:
            return AnnotatedGene(**cached)

        response = await self.fetch(
            f"{self.BASE_URL}/gene/{quote_path(clean_id)}",
            params={"fields": self.FIELDS},
            timeout=RateLimitConfig.MYGENE_TIMEOUT_SEC,
        )
        # An Ensembl ID shared by several NCBI genes gives a list, which names no single gene
        records = _as_list(response.data) if response else []
        gene = self.normalize(records[0]) if len(records) == 1 else None
        if not gene:
            return None
        self.attach_provenance(gene, response, records[0]["_id"])
        self._cache_set(cache_key, gene.model_dump())
        return gene

    async def search_by_name(self, name: str, taxon_id: int = 9606, limit: int = 10) -> List[AnnotatedGene]:
        """Find the genes of a species that have name as symbol or alias, ignoring case.

        Genes with the name as their symbol come first. Several genes can share an alias, so more
        than one result means that the name is ambiguous.
        """
        clean_name = name.strip()
        if not clean_name or re.search(r'["\\]', clean_name):
            return []
        cache_key = f"name:{clean_name.upper()}:{taxon_id}:{limit}"
        cached = self._cache_get(cache_key)
        if cached:
            return [AnnotatedGene(**item) for item in cached["items"]]

        response = await self.fetch(
            f"{self.BASE_URL}/query",
            params={
                "q": f'symbol:"{clean_name}" OR alias:"{clean_name}"',
                "species": taxon_id,
                "fields": self.FIELDS,
                "size": limit,
            },
            timeout=RateLimitConfig.MYGENE_TIMEOUT_SEC,
        )
        if not response:
            return []

        genes: List[AnnotatedGene] = []
        for record in response.data.get("hits", []):
            gene = self.normalize(record)
            # The index matches parts of names as well ("HLA" in "HLA-A")
            if gene and clean_name.upper() in (n.upper() for n in (gene.symbol, *gene.synonyms)):
                genes.append(self.attach_provenance(gene, response, record["_id"]))
        genes.sort(key=lambda g: g.symbol.upper() != clean_name.upper())
        self._cache_set(cache_key, {"items": [g.model_dump() for g in genes]})
        return genes
