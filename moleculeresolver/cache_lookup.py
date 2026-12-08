"""Reading from and writing to the molecule cache."""

from contextlib import contextmanager
from typing import Generator, Optional
import warnings

from moleculeresolver.errors import TransientServiceError  # noqa: F401 - re-exported
from moleculeresolver.molecule import Molecule


def _fold_ascii_case(text: str) -> str:
    """Lower-case ASCII letters only, as SQLite's NOCASE collation does."""
    return "".join(c.lower() if c.isascii() else c for c in text)


class MoleculeCacheMixin:
    """Mixin for MoleculeResolver: reading from and writing to the molecule cache."""

    @contextmanager
    def query_molecule_cache(
        self, service: str, identifier_mode: str, identifier: str
    ) -> Generator[tuple[bool, list[Molecule]], None, None]:
        """
        Query the molecule cache for a given identifier and yield the results.

        Searches the molecule cache for a specific identifier using the provided service and identifier mode.
        Yields whether an entry is available and the list of molecules found. After the context is exited,
        it handles saving new molecules to the cache if necessary.

        Args:
            service (str): The service used for querying (e.g., "cts", "cir").

            identifier_mode (str): The mode of identification used.

            identifier (str): The specific identifier to search for.

        Returns:
            tuple[bool, list[Molecule]]: A tuple containing:

            - bool: True if an entry is available in the cache, False otherwise.
            - list[Molecule]: The list of molecules found in the cache (empty if not found).

        Raises:
            Exception: Any exceptions raised by the underlying cache operations or the
                body, except TransientServiceError.

        Notes:
            - New molecules are saved to the cache after the context is exited. An
              empty list is saved as "not found", so the service is not asked again.
            - If the body raises TransientServiceError (e.g. ServiceRequestError from a
              failed request), nothing is saved, a warning is issued and the exception
              is swallowed: the molecules list is empty and the query is repeated next
              time instead of being cached as "not found".
            - Nothing is saved for CTS and CIR once they were found to be down.
            - Names are matched case-insensitively (ASCII letters, as SQLite NOCASE).
        """
        molecules = self.molecule_cache.search(service, identifier_mode, identifier)
        entry_available = molecules is not None

        if entry_available:
            yield entry_available, molecules
        else:
            molecules = []
            try:
                yield entry_available, molecules
            except TransientServiceError as error:
                warnings.warn(
                    f"{service} could not answer the {identifier_mode} query "
                    f"{identifier!r}, it is tried again next time: {error}"
                )
                molecules.clear()
                return
            for molecule in molecules:
                molecule.identifier = identifier

            should_save = True
            if service == "cts" and "CTS_is_down" in self._message_slugs_shown:
                should_save = False
            elif service == "cir" and "CIR_is_down" in self._message_slugs_shown:
                should_save = False

            # another thread may have saved the same query in the meantime
            if should_save and not self.molecule_cache.exists(
                service, identifier_mode, identifier
            ):
                self.molecule_cache.save(
                    service,
                    identifier_mode,
                    identifier,
                    molecules if molecules else None,
                )

        return


    @contextmanager
    def query_molecule_cache_batchmode(
        self,
        service: str,
        identifier_mode: str,
        identifiers: list[str],
        save_not_found: Optional[bool] = True,
    ) -> Generator[
        tuple[list[str], list[int], Optional[list[Optional[list[Molecule]]]]],
        None,
        None,
    ]:
        """
        Query the molecule cache for multiple identifiers in batch mode.

        Searches the cache for molecules matching the given service, identifier mode, and list of identifiers.
        Yields information about identifiers to search, their indices, and the results. After the context is exited,
        it saves new molecules to the cache.

        Args:
            service (str): The service used for querying (e.g., "cts", "cir").

            identifier_mode (str): The mode of identification used.

            identifiers (list[str]): The list of identifiers to search for.

            save_not_found (Optional[bool]): Whether to save entries for identifiers not found. Defaults to True.

        Notes:
            - An identifier asked for several times is saved once; in name mode this
              includes spellings that differ only in case.
            - If the body raises, nothing is saved and the exception propagates
              (``get_molecules_using_batchmode_from`` turns a TransientServiceError into
              None results for the batch).

        Returns:
            tuple[list[str], list[int], Optional[list[Optional[list[Molecule]]]]]: A tuple containing:
                - list[str]: Identifiers that need to be searched (not found in cache).
                - list[int]: Indices of the identifiers to be searched.
                - Optional[list[Optional[list[Molecule]]]]: Results from the cache search.
        """
        results = self.molecule_cache.search(
            [service] * len(identifiers),
            [identifier_mode] * len(identifiers),
            identifiers,
        )

        identifiers_to_search = []
        indices_of_identifiers_to_search = []
        for (molecule_index, molecule), identifier in zip(
            enumerate(results), identifiers, strict=True
        ):
            if molecule is None:
                identifiers_to_search.append(identifier)
                indices_of_identifiers_to_search.append(molecule_index)

        yield identifiers_to_search, indices_of_identifiers_to_search, results
        identifiers_to_save = []
        molecules_to_save = []
        identifiers_saved = set()
        for molecule_index, identifier in zip(
            indices_of_identifiers_to_search, identifiers_to_search, strict=True
        ):
            # an identifier asked for several times is saved once; names are
            # matched case-insensitively, so "water" and "Water" are one entry
            key = _fold_ascii_case(identifier) if identifier_mode == "name" else identifier
            if key in identifiers_saved:
                continue
            identifiers_saved.add(key)
            molecules = results[molecule_index]
            if molecules:
                for molecule in molecules:
                    identifiers_to_save.append(identifier)
                    molecules_to_save.append(molecule)
            else:
                if save_not_found:
                    identifiers_to_save.append(identifier)
                    molecules_to_save.append(None)

        self.molecule_cache.save(
            [service] * len(identifiers_to_save),
            [identifier_mode] * len(identifiers_to_save),
            identifiers_to_save,
            molecules_to_save,
        )
        return
