"""Service adapters: one module per web service (or local tool) with its fetch
functions and its ``ServiceAdapter``."""

from .base import ModeDrivenAdapter, ServiceAdapter, ServiceSearchResult
from .cas_registry import CASRegistryServiceAdapter
from .chebi import ChEBIServiceAdapter
from .chembl import ChEMBLServiceAdapter
from .chemeo import ChemeoServiceAdapter
from .cir import CIRServiceAdapter
from .comptox import CompToxServiceAdapter
from .cts import CTSServiceAdapter
from .nist import NISTServiceAdapter
from .opsin import OPSINServiceAdapter
from .pubchem import PubChemServiceAdapter
from .registry import ServiceAdapterRegistry
from .srs import SRSServiceAdapter

__all__ = [
    "CASRegistryServiceAdapter",
    "CIRServiceAdapter",
    "ChEBIServiceAdapter",
    "ChEMBLServiceAdapter",
    "ChemeoServiceAdapter",
    "CTSServiceAdapter",
    "CompToxServiceAdapter",
    "ModeDrivenAdapter",
    "NISTServiceAdapter",
    "OPSINServiceAdapter",
    "PubChemServiceAdapter",
    "SRSServiceAdapter",
    "ServiceAdapter",
    "ServiceSearchResult",
    "ServiceAdapterRegistry",
]
