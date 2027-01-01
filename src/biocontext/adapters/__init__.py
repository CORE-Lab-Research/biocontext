"""Adapters for the biological databases, one module per source."""

from biocontext.adapters.ensembl import EnsemblAdapter
from biocontext.adapters.gene_ontology import GeneOntologyAdapter
from biocontext.adapters.hgnc import HGNCAdapter
from biocontext.adapters.literature import LiteratureAdapter
from biocontext.adapters.mgi import MGIAdapter
from biocontext.adapters.mondo import MondoAdapter
from biocontext.adapters.mygene import MyGeneAdapter
from biocontext.adapters.ncbi import NCBIAdapter
from biocontext.adapters.open_targets import OpenTargetsAdapter
from biocontext.adapters.reactome import ReactomeAdapter
from biocontext.adapters.uniprot import UniProtAdapter

__all__ = [
    "EnsemblAdapter",
    "GeneOntologyAdapter",
    "HGNCAdapter",
    "LiteratureAdapter",
    "MGIAdapter",
    "MondoAdapter",
    "MyGeneAdapter",
    "NCBIAdapter",
    "OpenTargetsAdapter",
    "ReactomeAdapter",
    "UniProtAdapter",
]
