from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Optional, TYPE_CHECKING

if TYPE_CHECKING:
    from moleculeresolver.molecule import Molecule
    from moleculeresolver.moleculeresolver import MoleculeResolver


@dataclass
class ServiceSearchResult:
    """Normalized single-service search result consumed by MoleculeResolver."""

    molecule: "Molecule"
    mode_used: str
    identifier_used: str
    additional_information: Optional[str]
    current_service: str
    synonyms: list[str]
    cas: set[str]


class ServiceAdapter(ABC):
    """Contract for a resolver service adapter."""

    name: str

    def resolve(
        self,
        resolver: "MoleculeResolver",
        flattened_identifiers: list[str],
        flattened_modes: list[str],
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> Optional[ServiceSearchResult]:
        """Resolve by trying each identifier/mode pair in order."""
        for identifier, mode in zip(flattened_identifiers, flattened_modes, strict=True):
            result = self.resolve_one(
                resolver,
                identifier,
                mode,
                required_formula,
                required_charge,
                required_structure_type,
            )
            if result is not None:
                return result
        return None

    @abstractmethod
    def resolve_one(
        self,
        resolver: "MoleculeResolver",
        identifier: str,
        mode: str,
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> Optional[ServiceSearchResult]:
        """Resolve one identifier/mode pair for this adapter or return None."""
        raise NotImplementedError


class ModeDrivenAdapter(ServiceAdapter):
    """Adapter that calls ``resolver.<fetch_method_name>(identifier, mode, ...)``."""

    fetch_method_name: str

    def _build_result(self, cmp, mode: str) -> ServiceSearchResult:
        raise NotImplementedError

    def resolve_one(
        self,
        resolver,
        identifier: str,
        mode: str,
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> Optional[ServiceSearchResult]:
        if mode not in resolver.supported_modes_by_services[self.name]:
            return None
        fetch_method = getattr(resolver, self.fetch_method_name)
        cmp = fetch_method(
            identifier,
            mode,
            required_formula,
            required_charge,
            required_structure_type,
        )
        if cmp is not None:
            return self._build_result(cmp, mode)
        return None


# backward compatible name
_ModeDrivenAdapter = ModeDrivenAdapter
