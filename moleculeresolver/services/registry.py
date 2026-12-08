from __future__ import annotations

from typing import Optional

from moleculeresolver.services.base import ServiceAdapter


class ServiceAdapterRegistry:
    """Simple runtime registry for all service adapters."""

    def __init__(self):
        self._adapters: dict[str, ServiceAdapter] = {}

    def register(self, adapter: ServiceAdapter) -> None:
        self._adapters[adapter.name] = adapter

    def get(self, service_name: str) -> Optional[ServiceAdapter]:
        return self._adapters.get(service_name)

    def names(self) -> list[str]:
        return sorted(self._adapters)

    def supported_modes_by_service(self) -> dict[str, list[str]]:
        """Supported identifier modes of every registered service, sorted by service name."""
        return {name: list(self._adapters[name].supported_modes) for name in self.names()}

    def batch_capable(self, resolver) -> list[str]:
        """Names of the registered services that can currently run in batch mode."""
        return [
            name for name in self.names() if self._adapters[name].supports_batch(resolver)
        ]
