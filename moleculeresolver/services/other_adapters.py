"""Deprecated module kept for backward compatibility; adapters live in their service modules."""

from moleculeresolver.services.base import _ModeDrivenAdapter  # noqa: F401
from moleculeresolver.services.cas_registry import CASRegistryServiceAdapter  # noqa: F401
from moleculeresolver.services.cts import CTSServiceAdapter  # noqa: F401
from moleculeresolver.services.chebi import ChEBIServiceAdapter  # noqa: F401
from moleculeresolver.services.chembl import ChEMBLServiceAdapter  # noqa: F401
from moleculeresolver.services.chemeo import ChemeoServiceAdapter  # noqa: F401
from moleculeresolver.services.comptox import CompToxServiceAdapter  # noqa: F401
from moleculeresolver.services.nist import NISTServiceAdapter  # noqa: F401
from moleculeresolver.services.srs import SRSServiceAdapter  # noqa: F401
