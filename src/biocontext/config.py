"""Centralized configuration for BioContext scoring weights, rate limits, and CLI commands registry.
Allows easy inspection, auditing, and addition of new CLI commands and rules from a single source.
"""

import os
from typing import Any, Dict, List, Optional

from biocontext._version import __version__


class ScoringConfig:
    """Confidence scoring weights and penalties for entity resolution."""
    EXACT_SYMBOL_CONFIDENCE: float = 1.0
    ACCESSION_LOOKUP_CONFIDENCE: float = 0.95
    ENTREZ_ID_CONFIDENCE: float = 1.0
    ALIAS_MATCH_CONFIDENCE: float = 0.85  # aliases and previous symbols
    AMBIGUOUS_ALIAS_CONFIDENCE: float = 0.50  # stays below 0.60 even with the chromosome bonus
    NCBI_SEARCH_CONFIDENCE: float = 0.90
    FUZZY_MATCH_CONFIDENCE: float = 0.75
    FUZZY_MAX_DISTANCE: int = 2

    # Contextual disambiguation adjustments
    CHROMOSOME_MATCH_BONUS: float = 0.05
    CHROMOSOME_MISMATCH_PENALTY: float = 0.40
    LOCUS_TYPE_MISMATCH_PENALTY: float = 0.30



class RateLimitConfig:
    """Outbound API request rate limits (requests per second)."""
    NCBI_WITHOUT_KEY_RPS: float = 2.8
    NCBI_WITH_KEY_RPS: float = 9.5
    HGNC_RPS: float = 9.5  # HGNC asks for at most 10 req/sec
    HGNC_TIMEOUT_SEC: float = 10.0
    UNIPROT_RPS: float = 10.0  # UniProt states no figure
    UNIPROT_TIMEOUT_SEC: float = 10.0
    ENSEMBL_RPS: float = 14.0  # Ensembl allows up to 15 req/sec
    ENSEMBL_TIMEOUT_SEC: float = 25.0
    MGI_RPS: float = 5.0
    MGI_TIMEOUT_SEC: float = 15.0
    MYGENE_RPS: float = 5.0  # MyGene.info states no figure
    MYGENE_TIMEOUT_SEC: float = 15.0
    QUICKGO_RPS: float = 10.0
    QUICKGO_TIMEOUT_SEC: float = 15.0
    REACTOME_RPS: float = 5.0
    REACTOME_TIMEOUT_SEC: float = 15.0
    MONDO_RPS: float = 10.0
    MONDO_TIMEOUT_SEC: float = 15.0
    OPENTARGETS_RPS: float = 10.0
    OPENTARGETS_TIMEOUT_SEC: float = 15.0
    EUROPEPMC_RPS: float = 10.0
    EUROPEPMC_TIMEOUT_SEC: float = 15.0





class ClientConfig:
    """Outbound client identity and contact information for external APIs."""
    DEFAULT_TOOL: str = "biocontext"
    DEFAULT_USER_AGENT: str = f"BioContext/{__version__} (https://github.com/CORE-Lab-Research/biocontext)"

    @classmethod
    def get_email(cls, email: Optional[str] = None) -> Optional[str]:
        return email or os.environ.get("NCBI_EMAIL") or os.environ.get("BIOCONTEXT_EMAIL")

    @classmethod
    def get_tool(cls, tool: Optional[str] = None) -> str:
        return tool or os.environ.get("NCBI_TOOL") or cls.DEFAULT_TOOL

    @classmethod
    def get_headers(cls, email: Optional[str] = None) -> Dict[str, str]:
        contact = cls.get_email(email)
        ua = f"{cls.DEFAULT_USER_AGENT}; contact: {contact}" if contact else cls.DEFAULT_USER_AGENT
        return {
            "User-Agent": ua,
            "Accept": "application/json",
        }



# Single Source of Truth for Exclusive CLI Commands
# Allows auditing and extending CLI commands without modifying parsing loops
CLI_COMMANDS_REGISTRY: List[Dict[str, Any]] = [
    {
        "name": "serve",
        "aliases": ["server"],
        "help": "Run the Model Context Protocol (MCP) stdio server for AI agents",
        "arguments": []
    },
    {
        "name": "resolve",
        "help": "Resolve a single gene/protein query to canonical entity",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol, alias, or identifier (e.g. TP53, HER2, 7157)"},
            {"flags": ["--taxon"], "type": int, "default": 9606, "help": "NCBI Taxonomy ID (default: 9606 for human)"},
            {"flags": ["--chrom", "--chromosome"], "type": str, "default": None, "help": "Chromosome hint for disambiguation (e.g. 17 or chr17)"},
            {"flags": ["--locus-type"], "type": str, "default": None, "help": "Expected biotype (e.g. protein-coding, pseudogene)"},
        ]
    },
    {
        "name": "batch",
        "help": "Resolve multiple gene queries concurrently in batch from arguments or input file (CSV/TXT)",
        "arguments": [
            {"flags": ["queries"], "nargs": "*", "default": [], "help": "Space-separated list of symbols or IDs"},
            {"flags": ["--file", "-f"], "type": str, "default": None, "help": "Path to input file containing genes (CSV, TSV, or TXT one per line)"},
            {"flags": ["--output", "-o"], "type": str, "default": None, "help": "Path to output file (JSON or CSV)"},
            {"flags": ["--taxon"], "type": int, "default": 9606, "help": "NCBI Taxonomy ID (default: 9606 for human)"},
            {"flags": ["--concurrency", "-c"], "type": int, "default": 10, "help": "Max concurrent resolution tasks (default: 10)"}
        ]
    },
    {
        "name": "gene-info",
        "help": "Describe what a gene does in a short text (RefSeq via MyGene.info)",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol, alias, or identifier (e.g. TP53, HER2, 7157)"},
            {"flags": ["--taxon"], "type": int, "default": 9606, "help": "NCBI Taxonomy ID (default: 9606 for human)"}
        ]
    },
    {
        "name": "protein",
        "help": "Fetch UniProt protein metadata by accession",
        "arguments": [
            {"flags": ["accession"], "help": "UniProt accession ID (e.g. P04637)"}
        ]
    },
    {
        "name": "transcripts",
        "help": "Fetch gene coordinates and transcript variants from Ensembl",
        "arguments": [
            {"flags": ["query"], "help": "Ensembl Gene ID (e.g. ENSG00000141510) or gene symbol (e.g. TP53)"},
            {"flags": ["--species"], "type": str, "default": "homo_sapiens", "help": "Species name (default: homo_sapiens)"}
        ]
    },
    {
        "name": "ortholog",
        "help": "Identify orthologous genes across species via Ensembl",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol (e.g. TP53) or Ensembl Gene ID"},
            {"flags": ["--target"], "type": str, "default": "mus_musculus", "help": "Target species (default: mus_musculus)"},
            {"flags": ["--source"], "type": str, "default": "homo_sapiens", "help": "Source species (default: homo_sapiens)"}
        ]
    },
    {
        "name": "mouse",
        "help": "Resolve mouse gene details and MGI identifiers (Mus musculus)",
        "arguments": [
            {"flags": ["query"], "help": "Mouse gene symbol (e.g. Trp53) or MGI identifier (e.g. MGI:98834)"}
        ]
    },
    {
        "name": "annotate",
        "help": "Fetch Gene Ontology functional annotations (MF, BP, CC) for a gene",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol or identifier (e.g. TP53, BRCA1)"},
            {"flags": ["--taxon"], "type": int, "default": 9606, "help": "NCBI Taxonomy ID (default: 9606 for human)"},
            {"flags": ["--aspect"], "type": str, "default": None, "help": "Filter by aspect: molecular_function (MF), biological_process (BP) or cellular_component (CC)"},
            {"flags": ["--limit"], "type": int, "default": 25, "help": "Max annotations per aspect (default: 25)"}
        ]
    },
    {
        "name": "go",
        "help": "Fetch Gene Ontology term definition and metadata by GO ID",
        "arguments": [
            {"flags": ["go_id"], "help": "Gene Ontology identifier (e.g. GO:0006915)"}
        ]
    },
    {
        "name": "pathway",
        "help": "Fetch biological pathways associated with a gene or protein (Reactome)",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol or identifier (e.g. TP53, BRCA1)"},
            {"flags": ["--taxon"], "type": int, "default": 9606, "help": "NCBI Taxonomy ID (default: 9606 for human)"},
            {"flags": ["--limit"], "type": int, "default": 20, "help": "Max pathways to return (default: 20)"}
        ]
    },
    {
        "name": "pathway-info",
        "help": "Fetch detailed pathway information by Reactome stable ID",
        "arguments": [
            {"flags": ["st_id"], "help": "Reactome stable ID (e.g. R-HSA-5357801)"}
        ]
    },
    {
        "name": "disease",
        "help": "Resolve disease name, synonym, or ID against MONDO Disease Ontology",
        "arguments": [
            {"flags": ["query"], "help": "Disease name (e.g. 'Li-Fraumeni syndrome') or MONDO ID ('MONDO:0018875')"},
            {"flags": ["--limit"], "type": int, "default": 5, "help": "Maximum matches to return (default: 5)"}
        ]
    },
    {
        "name": "targets",
        "help": "Fetch evidence-backed target-disease associations from Open Targets Platform",
        "arguments": [
            {"flags": ["gene"], "help": "Gene symbol (e.g. TP53) or Ensembl Gene ID"},
            {"flags": ["--limit"], "type": int, "default": 10, "help": "Maximum associations to return (default: 10)"}
        ]
    },
    {
        "name": "literature",
        "help": "Search supporting scientific publications from Europe PMC / PubMed",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol, disease name, or scientific query (e.g. TP53)"},
            {"flags": ["--limit"], "type": int, "default": 5, "help": "Maximum publications to return (default: 5)"}
        ]
    },
    {
        "name": "paper",
        "help": "Fetch detailed scientific paper metadata by PMID, PMCID, or DOI",
        "arguments": [
            {"flags": ["identifier"], "help": "Publication ID (e.g. 30514107, PMC6280721, or 10.1038/...)"}
        ]
    },
    {
        "name": "graph",
        "help": "Construct connected biological Knowledge Subgraph (PRD-21)",
        "arguments": [
            {"flags": ["query"], "help": "Gene symbol (e.g. TP53, BRCA1) or alias"},
            {"flags": ["--taxon"], "type": int, "default": 9606, "help": "NCBI Taxonomy ID (default: 9606)"},
            {"flags": ["--no-pathways"], "dest": "include_pathways", "action": "store_false", "help": "Exclude Reactome pathways"},
            {"flags": ["--no-go"], "dest": "include_go", "action": "store_false", "help": "Exclude Gene Ontology terms"},
            {"flags": ["--no-diseases"], "dest": "include_diseases", "action": "store_false", "help": "Exclude disease associations"},
            {"flags": ["--no-literature"], "dest": "include_literature", "action": "store_false", "help": "Exclude literature citations"}
        ]
    },
    {
        "name": "traverse",
        "help": "Find and explain deterministic multi-hop reasoning paths (PRD-22)",
        "arguments": [
            {"flags": ["source"], "help": "Source entity (e.g. TP53, BRCA1)"},
            {"flags": ["target"], "help": "Target entity or keyword (e.g. cancer, apoptosis)"},
            {"flags": ["--max-hops"], "type": int, "default": 3, "help": "Max hops (default: 3)"},
            {"flags": ["--min-score"], "type": float, "default": 0.0, "help": "Minimum product of source-provided scores, 0.0-1.0 (default: 0.0)"},
            {"flags": ["--target-type"], "default": None, "choices": ["gene", "protein", "transcript", "pathway", "disease", "publication", "go_term"], "help": "Restrict target matches to one node type"}
        ]
    },
    {
        "name": "api",
        "help": "Start standalone BioContext REST API v1 HTTP server (PRD-18)",
        "arguments": [
            {"flags": ["--host"], "default": "127.0.0.1", "help": "Host address (default: 127.0.0.1)"},
            {"flags": ["--port"], "type": int, "default": 8000, "help": "Port number (default: 8000)"},
            {"flags": ["--cors-origin"], "default": None, "help": "Value for Access-Control-Allow-Origin (default: header not sent)"}
        ]
    },




    {
        "name": "cache",
        "help": "Inspect or clear persistent local SQLite cache",
        "subcommands": [
            {"name": "stats", "help": "Show cache item counts and namespace distribution"},
            {"name": "clear", "help": "Purge all cached responses"}
        ]
    },
    {
        "name": "bench",
        "help": "Run empirical 100-case resolution accuracy benchmark (KPI validation)",
        "arguments": []
    },
    {
        "name": "test",
        "help": "Run complete automated test suite",
        "arguments": []
    }
]
