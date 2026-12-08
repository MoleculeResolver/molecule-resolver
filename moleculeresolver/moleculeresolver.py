import collections
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing, contextmanager
from contextvars import ContextVar
import copy
from datetime import datetime
from functools import cache
import gzip
import html
import json
import os
from PIL import ImageFont, ImageDraw
import platform
import requests
import subprocess
import tempfile
import time
from types import SimpleNamespace
from typing import Any, Generator, Literal, Optional, Union
import traceback
import unicodedata
import urllib.parse
import uuid
import warnings
import ssl

import openpyxl
from prompt_toolkit import PromptSession
from prompt_toolkit.shortcuts import yes_no_dialog
import regex
from rdkit import Chem
from rdkit import rdBase
from rdkit.Chem import Descriptors
from rdkit.Chem import Draw
from rdkit.Chem import rdmolops
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.rdchem import ResonanceMolSupplierCallback
from tqdm import tqdm
import urllib3
import xmltodict
from moleculeresolver.molecule import Molecule
from moleculeresolver.resolution import (
    CandidateEvidence,
    ResolutionResult,
    build_structure_group_candidates,
    score_structure_groups,
    select_best_scored_structure,
)
from moleculeresolver.SqliteMoleculeCache import SqliteMoleculeCache
from moleculeresolver.services import (
    CASRegistryServiceAdapter,
    CIRServiceAdapter,
    CTSServiceAdapter,
    ChEBIServiceAdapter,
    ChEMBLServiceAdapter,
    ChemeoServiceAdapter,
    CompToxServiceAdapter,
    NISTServiceAdapter,
    OPSINServiceAdapter,
    PubChemServiceAdapter,
    SRSServiceAdapter,
    ServiceAdapterRegistry,
    ServiceSearchResult,
)
from moleculeresolver.options import SearchStrategy, _SEARCH_STRATEGIES, _MATCH_COLLECTOR, ResolutionMode
from moleculeresolver.http import CustomHttpAdapter
from moleculeresolver.chem.standardize import EmptyResonanceMolSupplierCallback
from moleculeresolver.http import HttpMixin
from moleculeresolver.cache_lookup import MoleculeCacheMixin
from moleculeresolver.validation import ValidationMixin
from moleculeresolver.chem.identifiers import IdentifierMixin
from moleculeresolver.chem.formula import FormulaMixin
from moleculeresolver.chem.standardize import StandardizationMixin
from moleculeresolver.chem.convert import ConversionMixin
from moleculeresolver.chem.compare import ComparisonMixin
from moleculeresolver.names import NamesMixin

class MoleculeResolver(HttpMixin, MoleculeCacheMixin, ValidationMixin, IdentifierMixin, FormulaMixin, StandardizationMixin, ConversionMixin, ComparisonMixin, NamesMixin):

    def chunker(self, seq: list, size: int) -> set:
        """
        Split a sequence into chunks of a specified size.

        Args:
            seq (list): The sequence to be chunked.

            size (int): The size of each chunk.

        Returns:
            set: A set containing subsequences (chunks) from the input sequence.

        Example:
            >>> list(self.chunker([1, 2, 3, 4, 5, 6], 2))
            [(1, 2), (3, 4), (5, 6)]
        """
        return (seq[pos : pos + size] for pos in range(0, len(seq), size))

    def take_most_common(
        self, container: list, number_to_take: Optional[int] = None
    ) -> list:
        """
        Select the most common elements from a container.

        Identifies and returns the most frequently occurring elements in the given container.
        Handles both case-sensitive and case-insensitive comparisons for string elements.

        Args:
            container (list): The input list of elements to process.

            number_to_take (Optional[int]): The number of most common elements to return.
            If None, returns all elements sorted by frequency. Defaults to None.

        Returns:
            list: A list of the most common elements, preserving the original case for strings.

        Notes:
            - If the container has fewer than 2 elements, it returns the container as is.
            - For string elements, comparisons are case-insensitive, but the original case is preserved in the output.
            - The method maintains the order of elements based on their frequency,
              with ties broken by the order of appearance in the original container.
            - Whitespace is stripped from string elements before comparison.
        """
        if not number_to_take:
            number_to_take = len(container)

        if len(container) < 2:
            return container

        original_container = container

        is_str = isinstance(container[0], str)
        if is_str:
            original_container = [item.strip() for item in container]
            container = [item.strip().lower() for item in container]

        index_container = []
        items_seen = []
        for item_index, item in enumerate(container):
            if item in items_seen:
                continue
            n = container.count(item)
            for i in range(n):
                index_container.append(item_index)
            items_seen.append(item)

        counter = collections.Counter(index_container)
        sorted_item_indices_to_take = [
            item_index for item_index, _ in counter.most_common(number_to_take)
        ]

        final_container = []
        for item_index in sorted_item_indices_to_take:
            final_container.append(original_container[item_index])

        return final_container

    def __init__(
        self,
        available_service_API_keys: Optional[dict[str, Optional[str]]] = None,
        molecule_cache_db_path: Optional[str] = None,
        molecule_cache_expiration: Optional[datetime] = None,
        standardization_options: Optional[dict] = None,
        differentiate_isomers: Optional[bool] = True,
        differentiate_tautomers: Optional[bool] = True,
        differentiate_isotopes: Optional[bool] = True,
        check_for_resonance_structures: Optional[bool] = None,
        show_warning_if_non_unique_structure_was_found: Optional[bool] = False,
    ) -> None:
        """
        Initialize a MoleculeResolver instance.

        Args:
            available_service_API_keys (Optional[dict[str, Optional[str]]]): A dictionary of API keys for various services. Defaults to None.

            molecule_cache_db_path (Optional[str]): Path to the molecule cache database. Defaults to using the same cache for all MoleculeResolver instances
            on a specific environment.

            molecule_cache_expiration (Optional[datetime]): Expiration time for cached molecules. Defaults to None.

            standardization_options (Optional[dict]): Options for molecule standardization. Defaults to None.

            differentiate_isomers (Optional[bool]): Whether to differentiate between isomers. Defaults to True.

            differentiate_tautomers (Optional[bool]): Whether to differentiate between tautomers. Defaults to True.

            differentiate_isotopes (Optional[bool]): Whether to differentiate between isotopes. Defaults to True.

            check_for_resonance_structures (Optional[bool]): Whether to check for resonance structures. Defaults to None.

            show_warning_if_non_unique_structure_was_found (Optional[bool]): Whether to show a warning if a non-unique structure was found. Defaults to False.

        Notes:
            - Sets up the MoleculeResolver with the provided configuration options.
            - Initializes various attributes and sets up the molecule cache if a database path is provided.
        """

        if not available_service_API_keys:
            available_service_API_keys = {}

        if "cas_registry" not in available_service_API_keys:
            available_service_API_keys["cas_registry"] = None

        if "chemeo" not in available_service_API_keys:
            available_service_API_keys["chemeo"] = None

        # currently not used
        # if "comptox" not in available_service_API_keys:
        #     available_service_API_keys["comptox"] = None

        self._module_path = os.path.dirname(__file__)
        if not molecule_cache_db_path:
            molecule_cache_db_path = os.path.join(
                self._module_path, "molecule_cache.db"
            )

        self.molecule_cache_db_path = molecule_cache_db_path
        self.molecule_cache_expiration = molecule_cache_expiration

        self.molecule_cache = SqliteMoleculeCache(
            self.molecule_cache_db_path, self.molecule_cache_expiration
        )

        self._OPSIN_executable_path = None

        self.available_service_API_keys = available_service_API_keys

        default_standardization_options = {
            "disconnect_metals": False,
            "disconnect_more_metals_for_salts": True,
            "normalize": True,
            "reionize": True,
            "uncharge": False,
            "try_assign_sterochemistry": True,
            "remove_atom_mapping_number": True,
        }
        if standardization_options:
            missing_entries = set(default_standardization_options) - set(
                standardization_options
            )
        else:
            standardization_options = {}
            missing_entries = set(default_standardization_options)

        for missing_entry in missing_entries:
            standardization_options[missing_entry] = default_standardization_options[
                missing_entry
            ]

        self._standardization_options = SimpleNamespace(**standardization_options)
        self._differentiate_isomers = differentiate_isomers
        self._differentiate_tautomers = differentiate_tautomers
        self._differentiate_isotopes = differentiate_isotopes
        self._check_for_resonance_structures = check_for_resonance_structures
        self._show_warning_if_non_unique_structure_was_found = (
            show_warning_if_non_unique_structure_was_found
        )

        self._available_services_with_batch_capabilities = [
            "srs",
            "comptox",
            "pubchem",
            "cts",
        ]
        self._message_slugs_shown = []
        self._session = None
        self._session_CompTox = None
        self._java_path = self.get_java_path()
        if self._java_path:
            self._available_services_with_batch_capabilities.insert(0, "opsin")
        self._OPSIN_tempfolder = None
        self.supported_modes_by_services = {
            "cas_registry": ["name", "smiles", "inchi", "cas"],
            "chebi": ["name", "cas", "formula", "smiles", "inchi", "inchikey"],
            "chembl": ["name", "smiles", "inchikey"],
            "chemeo": ["name", "cas", "smiles", "inchi", "inchikey"],
            "cir": ["formula", "name", "cas", "smiles", "inchi", "inchikey"],
            "comptox": ["name", "cas", "inchikey"],
            # CTS-Lite receives the identifier type explicitly; see docs/cts.md.
            "cts": ["smiles", "inchi", "inchikey", "formula", "cid", "name", "cas"],
            "nist": ["formula", "name", "cas", "smiles"],
            "opsin": ["name"],
            "pubchem": ["name", "cas", "smiles", "formula", "inchi", "inchikey", "cid"],
            "srs": ["name", "cas"],
        }
        self._available_services = sorted(list(self.supported_modes_by_services.keys()))
        self.supported_modes = []
        self.supported_services_by_mode = {}
        for service, service_modes in self.supported_modes_by_services.items():
            self.supported_modes.extend(service_modes)
            for mode in service_modes:
                if mode not in self.supported_services_by_mode:
                    self.supported_services_by_mode[mode] = []
                self.supported_services_by_mode[mode].append(service)

        self.supported_services_by_mode = {
            k: sorted(self.supported_services_by_mode[k])
            for k in sorted(self.supported_services_by_mode)
        }
        self.supported_modes = sorted(list(set(self.supported_modes)))
        self._service_adapters = ServiceAdapterRegistry()
        self._register_default_service_adapters()

        self.CAS_regex_with_groups = regex.compile(r"^(\d{2,7})-(\d{2})-(\d)$")
        self.CAS_regex = r"(\d{2,7}-\d{2}-\d)"
        self.empirical_formula_regex_compiled = regex.compile(
            r"([A-IK-Z][a-ik-z]*)([0-9]+(?:[.][0-9]+)?)?"
        )
        self.formula_bracket_group_regex_compiled = regex.compile(
            r"(\((?:[^()]|(?R))*\))(\d+(?:\.\d+)?)"
        )
        self.non_generic_SMILES_regex_compiled = regex.compile(
            r"^[a-ik-zA-IK-Z0-9%=#$@+\-\[\]\(\)\\\/\:\.]*$"
        )  # non-generic SMILES, no wildcards or unspecified bonds
        self.InChI_regex_compiled = regex.compile(
            r"^InChI=\dS?\/[0-9a-ik-zA-IK-Z]+\/[0-9a-ik-zA-IK-Z+\-\(\)\\\/,\?]*$"
        )
        self.InChIKey_regex_compiled = regex.compile(
            r"^[A-Z]{14}\-[A-Z]{8}[SN][A-Z]\-[A-Z]$"
        )

        self.chemeo_API_token_regex_compiled = regex.compile(r"^[a-zA-Z0-9_]+$")
        self.cas_registry_API_token_regex_compiled = regex.compile(r"^[a-zA-Z0-9]+$")
        self.comptox_API_token_regex_compiled = regex.compile(r"^[a-z0-9\-]+$")
        self.html_tag_regex_compiled = regex.compile(r"<.*?>")

        self.tighten_commas_on_N_regex_compiled = regex.compile(
            r"\b(?:N'*,? ?)+\-|\b(?:N\d*,? ?)+\-|\b(?:\d'*,? ?)+\-"
        )
        tighten_commas_on_enclosed_numbers_patterns = [
            r"\((?:\d[A-Za-z0-9']{0,3},? ?)*\)",
            r"\-(?:\d[A-Za-z0-9']{0,3},? ?)*\-",
            r"\((?:\d[A-Za-z0-9']{0,3},? ?)*\-",
            r"\-(?:\d[A-Za-z0-9']{0,3},? ?)*\)",
            r"\-(?:\d[A-Za-z0-9']{0,3},? ?)*\(",
            r"\[(?:\d[A-Za-z0-9'\-:]{0,4},? ?)*\]",
        ]

        self.tighten_commas_on_enclosed_numbers_regex_compiled_list = [
            regex.compile(p) for p in tighten_commas_on_enclosed_numbers_patterns
        ]
        self.tighten_commas_at_the_beginning_of_the_name_regex_compiled = regex.compile(
            r"\b[A-za-z]+, ((?:(?:\d)[A-Za-z0-9']{0,3},? ?)+)|^((?:\d[A-Za-z0-9']{0,3},? ?)+)\-"
        )

        self._init_session()

    def __enter__(self) -> "MoleculeResolver":
        """
        Enter the runtime context for the MoleculeResolver.

        This method is called when entering a 'with' statement. It sets up the
        necessary resources for the MoleculeResolver to function.

        Returns:
            MoleculeResolver: The instance of the class (self).

        Raises:
            Exception: Any exceptions raised during the setup process.

        Notes:
            - Performs the following actions:
                1. Disables the RDKit logger.
                2. Initializes the molecule cache.
                3. Sets up a temporary folder for OPSIN if it's available.
        """
        self._enter_rdkit_log_context()
        self._enter_molecule_cache_context()
        self._create_opsin_tempfolder()
        return self

    def _enter_rdkit_log_context(self) -> None:
        """Start suppressing RDKit logs for the resolver runtime."""
        self._disabling_rdkit_logger = rdBase.BlockLogs()
        self._disabling_rdkit_logger.__enter__()

    def _enter_molecule_cache_context(self) -> None:
        """Create and enter the molecule cache context when needed."""
        if not self.molecule_cache:
            self.molecule_cache = SqliteMoleculeCache(
                self.molecule_cache_db_path, self.molecule_cache_expiration
            )
        self.molecule_cache.__enter__()

    def _create_opsin_tempfolder(self) -> None:
        """Create the OPSIN temp folder when OPSIN batch mode is enabled."""
        if "opsin" in self._available_services_with_batch_capabilities:
            self._OPSIN_tempfolder = tempfile.TemporaryDirectory(
                prefix="OPSIN_tempfolder_", ignore_cleanup_errors=True
            )

    def _cleanup_opsin_tempfolder(self, *, error_ocurred: bool) -> None:
        """Cleanup OPSIN temp folder unless an exception is currently bubbling up."""
        if self._OPSIN_tempfolder and not error_ocurred:
            self._OPSIN_tempfolder.cleanup()

    def _teardown_runtime_contexts(self, *, error_ocurred: bool) -> None:
        """Teardown all runtime contexts in a single lifecycle helper."""
        self.molecule_cache.__exit__(None, None, None)
        self._disabling_rdkit_logger.__exit__(None, None, None)
        self._cleanup_opsin_tempfolder(error_ocurred=error_ocurred)

    def __exit__(self, exception_type, exception_value, exception_traceback) -> None:
        """
        Exit the runtime context for the MoleculeResolver.

        This method is called when exiting a 'with' statement. It cleans up
        resources used by the MoleculeResolver.

        Args:
            exception_type (Type[BaseException] or None): The type of the exception that caused the context to be exited.

            exception_value (BaseException or None): The instance of the exception that caused the context to be exited.

            exception_traceback (TracebackType or None): A traceback object encoding the stack trace.

        Returns:
            None

        Notes:
            - Performs the following cleanup actions:
                1. Determines if an error occurred during execution.
                2. Exits the RDKit logger disabling context.
                3. Exits the molecule cache context.
                4. Cleans up the OPSIN temporary folder if no error occurred.
        """
        error_ocurred = (
            exception_type is not None
            or exception_value is not None
            or exception_traceback is not None
        )

        self._teardown_runtime_contexts(error_ocurred=error_ocurred)

    def _register_default_service_adapters(self) -> None:
        """Register built-in adapters used by find_single_molecule."""
        adapters = [
            CASRegistryServiceAdapter(),
            ChEBIServiceAdapter(),
            ChEMBLServiceAdapter(),
            ChemeoServiceAdapter(),
            CIRServiceAdapter(),
            CompToxServiceAdapter(),
            CTSServiceAdapter(),
            NISTServiceAdapter(),
            OPSINServiceAdapter(),
            PubChemServiceAdapter(),
            SRSServiceAdapter(),
        ]
        for adapter in adapters:
            self._service_adapters.register(adapter)

    def _resolve_service_with_adapter(
        self,
        service: str,
        flattened_identifiers: list[str],
        flattened_modes: list[str],
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> Optional[ServiceSearchResult]:
        """Resolve one service by delegating to its configured adapter."""
        adapter = self._service_adapters.get(service)
        if adapter is None:
            return None
        return adapter.resolve(
            self,
            flattened_identifiers,
            flattened_modes,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def _resolve_identifier_with_adapter(
        self,
        service: str,
        identifier: str,
        mode: str,
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> Optional[ServiceSearchResult]:
        """Resolve one identifier/mode pair via the configured service adapter."""
        adapter = self._service_adapters.get(service)
        if adapter is None:
            return None
        return adapter.resolve_one(
            self,
            identifier,
            mode,
            required_formula,
            required_charge,
            required_structure_type,
        )

    @staticmethod
    def _service_result_to_exhaustive_candidate(
        service: str, result: ServiceSearchResult
    ) -> dict[str, Any]:
        """Normalize a service adapter result into the exhaustive candidate payload."""
        return {
            "SMILES": result.molecule.SMILES,
            "synonyms": list(result.synonyms),
            "CAS": set(result.cas),
            "additional_information": result.additional_information,
            "mode_used": result.mode_used,
            "identifier_used": result.identifier_used,
            "service": service,
            "cas_is_authoritative": service == "cas_registry",
        }

    def _collect_all_matches(
        self,
        service: str,
        identifier_mode_pairs: list[tuple[str, str]],
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> list[dict[str, Any]]:
        """
        Collect every match one service returns, not only its best one.

        Runs the service adapter for each identifier/mode pair and records all
        molecules that passed the formula/charge/structure filters. Matches of the
        same structure are merged per service (synonyms and CAS are united), so
        each service contributes at most one candidate per structure.

        Returns:
            list[dict[str, Any]]: Candidates in the payload of
            `_service_result_to_exhaustive_candidate`, plus "provider_rank" (0 is the
            service's first match for the identifier that ranked it best).
        """
        adapter = self._service_adapters.get(service)
        if adapter is None:
            return []

        candidates: dict[str, dict[str, Any]] = {}
        for identifier, mode in identifier_mode_pairs:
            matches: list[Molecule] = []
            token = _MATCH_COLLECTOR.set(matches)
            try:
                adapter.resolve_one(
                    self,
                    identifier,
                    mode,
                    required_formula,
                    required_charge,
                    required_structure_type,
                )
            finally:
                _MATCH_COLLECTOR.reset(token)

            rank = 0
            ranked_here = set()
            for molecule in matches:
                if not molecule.SMILES:
                    continue
                key = self.standardize_SMILES(molecule.SMILES)
                if not key or key in ranked_here:
                    continue
                ranked_here.add(key)

                synonyms = list(molecule.synonyms or [])
                cas = set(molecule.CAS or [])
                if key in candidates:
                    candidate = candidates[key]
                    candidate["synonyms"] = list(
                        dict.fromkeys(candidate["synonyms"] + synonyms)
                    )
                    candidate["CAS"] |= cas
                    candidate["provider_rank"] = min(candidate["provider_rank"], rank)
                else:
                    candidates[key] = {
                        "SMILES": key,
                        "synonyms": synonyms,
                        "CAS": cas,
                        "additional_information": f"{service} id: {molecule.additional_information}",
                        "mode_used": molecule.mode or mode,
                        "identifier_used": identifier,
                        "service": service,
                        "cas_is_authoritative": service == "cas_registry",
                        "provider_rank": rank,
                    }
                rank += 1
        return list(candidates.values())

    @staticmethod
    def _collapse_molecules_by_service(molecules: list[Molecule]) -> list[Molecule]:
        """Keep one molecule per service, uniting synonyms and CAS numbers."""
        by_service: dict[str, Molecule] = {}
        for molecule in molecules:
            kept = by_service.get(molecule.service)
            if kept is None:
                by_service[molecule.service] = molecule
                continue
            kept.synonyms = list(dict.fromkeys(kept.synonyms + molecule.synonyms))
            kept.CAS = list(dict.fromkeys(kept.CAS + molecule.CAS))
        return list(by_service.values())

    def _resolve_single_service_candidate(
        self,
        service: str,
        identifier: str,
        mode: str,
        required_formula: Optional[str],
        required_charge: Optional[int],
        required_structure_type: Optional[str],
    ) -> Optional[dict[str, Any]]:
        """Backwards-compatible wrapper for single-pair adapter resolution."""
        result = self._resolve_identifier_with_adapter(
            service,
            identifier,
            mode,
            required_formula,
            required_charge,
            required_structure_type,
        )
        if result is None:
            return None
        return self._service_result_to_exhaustive_candidate(service, result)

    def combine_molecules(
        self,
        grouped_SMILES: str,
        molecules: list[Molecule],
    ) -> Optional[Molecule]:
        """
        Combine multiple Molecule objects into a single Molecule.

        Merges information from multiple Molecule objects that represent
        the same chemical structure.

        Args:
            grouped_SMILES (str): The SMILES representation of the combined molecule.

            molecules (list[Molecule]): A list of Molecule objects to combine.

        Returns:
            Optional[Molecule]: A new Molecule object combining information from all input molecules,
            or None if combination fails.

        Raises:
            ValueError: If molecules have different structures or identifiers when from the same service.

        Notes:
            - Combines synonyms, CAS numbers, and other information from all input molecules.
            - Prioritizes CAS numbers from official registry if available.
            - Handles cases where molecules are from the same or different services.
        """
        if not molecules:
            return None

        if len(molecules) == 1:
            return molecules[0]

        all_SMILES_are_equal = all(
            [
                self.are_equal(
                    self.get_from_SMILES(cmp.SMILES),
                    self.get_from_SMILES(molecules[0].SMILES),
                )
                for cmp in molecules
            ]
        )
        all_identifiers_are_equal = all(
            [cmp.identifier == molecules[0].identifier for cmp in molecules]
        )
        all_services_are_equal = all(
            [cmp.service == molecules[0].service for cmp in molecules]
        )

        if not all_SMILES_are_equal or (
            all_services_are_equal and not all_identifiers_are_equal
        ):
            raise ValueError(
                "Combining molecules is only allowed if the structures are the same and found by the same identifier in the case of the same service."
            )

        all_molecules_used_same_service = all(
            [cmp.service == molecules[0].service for cmp in molecules]
        )

        merged_synonyms = []
        merged_CAS = []
        merged_modes = []
        merged_services = []
        merged_additional_information = []

        for molecule in molecules:
            merged_additional_information.append(molecule.additional_information)
            merged_CAS.extend(molecule.CAS)
            merged_synonyms.extend(molecule.synonyms)
            merged_modes.append(molecule.mode)
            merged_services.append(molecule.service)

        merged_synonyms = self.filter_and_sort_synonyms(merged_synonyms)

        # prefer CAS from official registry
        if "cas_registry" in merged_services:
            index_cas_registry = merged_services.index("cas_registry")
            merged_CAS = molecules[index_cas_registry].CAS
        else:
            merged_CAS = self.filter_and_sort_CAS(merged_CAS)

        if all_molecules_used_same_service:
            merged_additional_information = [
                v for v in merged_additional_information if v is not None
            ]
            if merged_additional_information:
                merged_additional_information = str(
                    sorted(merged_additional_information)
                )
            else:
                merged_additional_information = ""
            merged_modes = str(sorted(merged_modes))
            merged_services = merged_services[0]
            number_of_crosschecks = 1
        else:
            merged_modes = "; ".join(merged_modes)
            merged_additional_information = "; ".join(merged_additional_information)
            number_of_crosschecks = len(merged_services)
            merged_services = "; ".join(merged_services)

        return Molecule(
            grouped_SMILES,
            merged_synonyms,
            merged_CAS,
            merged_additional_information,
            merged_modes,
            merged_services,
            number_of_crosschecks,
            molecules[0].identifier,
        )

    def group_molecules_by_structure(
        self,
        molecules: list[Molecule],
        group_also_by_services: Optional[bool] = True,
        differentiate_isomers: Optional[bool] = None,
        differentiate_tautomers: Optional[bool] = None,
        differentiate_isotopes: Optional[bool] = None,
        check_for_resonance_structures: Optional[bool] = None,
    ) -> dict[str, list[Molecule]]:
        """
        Group a list of Molecule objects by their structural similarity.

        Organizes molecules into groups based on their structural equivalence,
        optionally considering the services they come from.

        Args:
            molecules (list[Molecule]): A list of Molecule objects to group.

            group_also_by_services (Optional[bool]): If True, groups molecules by both
            structure and service. Defaults to True.

        Returns:
            dict[str, list[Molecule]]: A dictionary where keys are SMILES strings and
            values are lists of structurally equivalent Molecule objects.

        Raises:
            ValueError: If input contains molecules from different sources that were
            previously combined.

        Notes:
            - Uses structural comparison to group molecules.
            - Can handle molecules from primary sources (not previously combined).
            - When all molecules are from the same service and mode, it may select
              the most common structure as the representative.
        """
        if len(molecules) == 1:
            return {molecules[0].SMILES: molecules}

        # if all molecules given are from a primary service, combine them for each service if needed
        all_molecules_from_primary_source = all(
            [
                cmp.service in self._available_services
                and cmp.number_of_crosschecks == 1
                for cmp in molecules
            ]
        )
        if all_molecules_from_primary_source:
            grouped_molecules = {}
            grouped_molecules_SMILES = {}
            grouped_molecules_molecules = {}
            all_keys = []
            for cmp in molecules:
                cmp_mol = self.get_from_SMILES(cmp.SMILES)
                equal_SMILES = None
                old_key = None
                for key, grouped_molecule_mol in grouped_molecules_molecules.items():
                    if self.are_equal(
                        cmp_mol,
                        grouped_molecule_mol,
                        differentiate_isomers,
                        differentiate_tautomers,
                        differentiate_isotopes,
                        check_for_resonance_structures,
                    ):
                        if equal_SMILES is None:
                            equal_SMILES = grouped_molecules_SMILES[key]
                        equal_SMILES = sorted(
                            [equal_SMILES, grouped_molecules_SMILES[key]]
                        )[0]
                        old_key = key
                        break

                if equal_SMILES is None:
                    equal_SMILES = cmp.SMILES

                if group_also_by_services:
                    key = f"{cmp.service}_{equal_SMILES}"
                else:
                    key = equal_SMILES

                if old_key:
                    if key != old_key:
                        grouped_molecules[key] = grouped_molecules[old_key]
                        del grouped_molecules[old_key]

                if key not in grouped_molecules:
                    grouped_molecules[key] = []
                    grouped_molecules_SMILES[key] = equal_SMILES
                    grouped_molecules_molecules[key] = self.get_from_SMILES(
                        equal_SMILES
                    )

                grouped_molecules[key].append(cmp)
                all_keys.append(key)

            # if all where searched with same service, mode and are a primary source
            # take the most common structure
            if len(grouped_molecules) > 1:
                all_molecules_used_same_service_and_mode = all(
                    [
                        cmp.mode == molecules[0].mode
                        and cmp.service == molecules[0].service
                        for cmp in molecules
                    ]
                )
                if all_molecules_used_same_service_and_mode:
                    smiles_count = collections.Counter(all_keys).most_common()
                    if smiles_count[0][1] > smiles_count[1][1]:
                        key = smiles_count[0][0]
                        return {grouped_molecules_SMILES[key]: grouped_molecules[key]}

            grouped_molecules = {
                grouped_molecules_SMILES[key]: grouped_molecules[key]
                for key in all_keys
            }
        else:
            raise ValueError(
                "This function only takes molecules that were not previously combined from different sources."
            )

        return grouped_molecules

    def filter_molecules(
        self,
        molecules: list[Molecule],
        required_formula: Optional[str] = None,
        required_charge: Optional[Union[int, str]] = None,
        required_structure_type: Optional[str] = None,
    ) -> list[Molecule]:
        """
        Filter a list of Molecule objects based on specified criteria.

        Filters molecules based on their chemical formula, charge,
        and structure type.

        Args:
            molecules (list[Molecule]): A list of Molecule objects to filter.

            required_formula (Optional[str]): The required chemical formula.

            required_charge (Optional[Union[int, str]]): The required molecular charge.

            required_structure_type (Optional[str]): The required structure type.

        Returns:
            list[Molecule]: A list of Molecule objects that meet the specified criteria.

        Notes:
            - Filters out molecules with invalid or None SMILES.
            - Applies standardization to SMILES strings of valid molecules.
            - For 'salt' structure type, attempts to disconnect more metals if initial check fails.
            - Uses the `check_SMILES` method to validate molecules against criteria.
        """
        filtered_molecules = []

        if not isinstance(molecules, list):
            molecules = [molecules]
        if len(molecules) == 0:
            return None

        for cmp in molecules:
            if cmp is None:
                continue
            if cmp.SMILES is None:
                continue

            mol = self.get_from_SMILES(cmp.SMILES)
            if mol is None:
                continue

            if self.check_SMILES(
                cmp.SMILES, required_formula, required_charge, required_structure_type
            ):
                cmp.SMILES = self.standardize_SMILES(cmp.SMILES)
                filtered_molecules.append(cmp)
            elif required_structure_type == "salt":
                if self._standardization_options.disconnect_more_metals_for_salts:
                    new_SMILES = self.try_disconnect_more_metals(cmp.SMILES)
                    if self.check_SMILES(
                        new_SMILES,
                        required_formula,
                        required_charge,
                        required_structure_type,
                    ):
                        cmp.SMILES = new_SMILES
                        filtered_molecules.append(cmp)

        return filtered_molecules

    def filter_and_combine_molecules(
        self,
        molecules: Union[list[Optional[Molecule]], Optional[Molecule]],
        required_formula: Optional[str] = None,
        required_charge: Optional[Union[int, str]] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Filter and combine a list of molecules based on specified criteria.

        Processes a list of molecules (or a single molecule) by applying
        filters and then combining the filtered results into a single molecule.

        Args:
            molecules (Union[list[Molecule], Molecule]): A list of Molecule objects or a single Molecule object to process.

            required_formula (Optional[str]): The required chemical formula to filter by. Defaults to None.

            required_charge (Optional[Union[int, str]]): The required molecular charge to filter by. Defaults to None.

            required_structure_type (Optional[str]): The required structure type to filter by. Defaults to None.

        Returns:
            Optional[Molecule]: A single Molecule object that results from filtering and combining the input molecules.
            Returns None if no molecules pass the filtering process or if the combination process fails.

        Notes:
            - If a single Molecule is provided, it's converted to a list for processing.
            - First filters the molecules using `filter_molecules`.
            - Filtered molecules are then grouped by structure using `group_molecules_by_structure`.
            - For each group of structurally similar molecules, `combine_molecules` is called.
            - If only one final molecule remains after combining, it is returned.
            - If no molecules pass the filters or if multiple distinct molecules remain after combining,
              the method returns None.
        """
        filtered_molecules = self.filter_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

        if not filtered_molecules:
            return None

        collector = _MATCH_COLLECTOR.get()
        if collector is not None:
            collector.extend(filtered_molecules)

        grouped_molecules = self.group_molecules_by_structure(filtered_molecules)

        final_molecules = []
        for grouped_SMILES, cmps_to_combine in grouped_molecules.items():
            final_molecules.append(
                self.combine_molecules(grouped_SMILES, cmps_to_combine)
            )

        # until I have a better algorithm, take first molecule whenever
        # one service returns more than one molecules
        all_molecules_from_same_service = all(
            [m.service == filtered_molecules[0].service for m in filtered_molecules]
        )

        if len(final_molecules) == 1 or all_molecules_from_same_service:
            return final_molecules[0]
        else:
            return None

        # https://github.com/rdkit/rdkit/discussions/4719
        # return rdMolHash.MolHash(standardized_molecule1, rdMolHash.HashFunction.HetAtomTautomer) == rdMolHash.MolHash(standardized_molecule1, rdMolHash.HashFunction.HetAtomTautomer)

        # if method == 2:  # using the RDKit RegistrationHash

        #     def get_mol_hash(mol, hashscheme):
        #         return RegistrationHash.GetMolHash(
        #             RegistrationHash.GetMolLayers(mol), hash_scheme=hashscheme
        #         )

        #     if differentiate_isomers:
        #         hashscheme = RegistrationHash.HashScheme.ALL_LAYERS
        #     else:
        #         hashscheme = RegistrationHash.HashScheme.STEREO_INSENSITIVE_LAYERS

        #     mol1_hash = get_mol_hash(mol1, hashscheme)
        #     mol2_hash = get_mol_hash(mol2, hashscheme)

        #     if mol1_hash != mol2_hash and check_for_resonance_structures:
        #         return do_resonance_structures_overlap(SMILES1, SMILES2)

        #     return mol1_hash == mol2_hash

    def get_java_path(self) -> Optional[str]:
        """
        Get the full path of the Java executable.

        Determines the full path of the Java executable on the system, supporting Windows, Linux, and macOS platforms.

        Returns:
            Optional[str]: The full path to the Java executable if found, `None` otherwise.

        Raises:
            NotImplementedError: If the method is called on an unsupported operating system.

        Notes:
            - On Windows, uses the `'where'` command to locate Java.
            - On Linux and macOS, uses the `'which'` command.
            - Checks if the found Java paths actually exist on the file system.
            - If multiple Java installations are found, the first valid path is returned.
            - Returns `None` if Java is not found or if the `'where'`/`'which'` command fails.
        """
        if platform.system().lower() == "windows":
            search_command = "where"
        elif platform.system().lower() in ["linux", "darwin"]:
            search_command = "which"
        else:
            raise NotImplementedError(
                f"For the following OS, getting the full path of the java executable needs to be programmed: {platform.system()}"
            )

        output = subprocess.run([search_command, "java"], capture_output=True)
        java_paths = output.stdout.decode("utf-8").strip().split(os.linesep)
        java_paths = [
            java_path for java_path in java_paths if os.path.exists(java_path)
        ]

        valid_java_paths = []

        for java_path in java_paths:
            if not os.path.exists(java_path):
                continue

            try:
                subprocess.run(
                    [java_path, "-version"],
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                    check=True,
                )
                valid_java_paths.append(java_path)
                break
            except (subprocess.CalledProcessError, FileNotFoundError):
                continue

        if output.returncode != 0 or len(valid_java_paths) == 0:
            return None
        else:
            return valid_java_paths[0]

    @cache
    def _get_and_run_OPSIN_executable(
        self, names: tuple[str], allow_uninterpretable_stereo: Optional[bool] = False
    ) -> list[Optional[str]]:

        if not self._java_path:
            raise FileNotFoundError(
                "The java installation could not be found. Either it is not installed or its location has not been added to the path environment variable."
            )

        if not self._OPSIN_executable_path or not os.path.exists(
            self._OPSIN_executable_path
        ):

            # get bundled version
            possible_OPSIN_executables = sorted(
                [
                    f
                    for f in os.listdir(self._module_path)
                    if f.startswith("opsin") and f.endswith(".jar")
                ]
            )
            if possible_OPSIN_executables:
                self._OPSIN_executable_path = os.path.join(
                    self._module_path, possible_OPSIN_executables[-1]
                )

            # update_OPSIN_executable
            response_text = self._resilient_request(
                "https://api.github.com/repos/dan2097/opsin/releases/latest",
                rejected_status_codes=[403, 404],
            )

            if response_text:
                temp = json.loads(response_text)

                for asset in temp["assets"]:
                    new_filename = asset["name"]
                    if new_filename.startswith("opsin-cli") and new_filename.endswith(
                        ".jar"
                    ):

                        download_url = asset["browser_download_url"]
                        new_filename = download_url.split("/")[-1]
                        if self._OPSIN_executable_path:
                            if not self._OPSIN_executable_path.endswith(new_filename):
                                os.remove(self._OPSIN_executable_path)
                                self._OPSIN_executable_path = None

                        if not self._OPSIN_executable_path:
                            self._OPSIN_executable_path = os.path.join(
                                self._module_path, new_filename
                            )
                            with closing(urllib.request.urlopen(download_url)) as r:
                                with open(self._OPSIN_executable_path, "wb") as f:
                                    for chunk in r:
                                        f.write(chunk)
                        break
            else:
                if "OPSIN_executable_not_available" not in self._message_slugs_shown:
                    self._message_slugs_shown.append("OPSIN_executable_not_available")
                    warnings.warn(
                        "The newest version of the OPSIN executable could not be downloaded, "
                        "the version shipped with MoleculeResolver will be used instead."
                    )

        # execute opsin
        if self._OPSIN_tempfolder is None or not os.path.exists(
            self._OPSIN_tempfolder.name
        ):
            self._OPSIN_tempfolder = tempfile.TemporaryDirectory(
                prefix="OPSIN_tempfolder_", ignore_cleanup_errors=True
            )

        unique_id = str(uuid.uuid4())  # needed for multiple runs in parallel
        input_file = os.path.join(self._OPSIN_tempfolder.name, f"input_{unique_id}.txt")
        with open(input_file, "w", encoding="utf8") as f:
            f.write("\n".join(names))

        # in the future adding the parameter -s would allow getting more structures if the stereo information opsin cannot interpret can be ignored
        cmd = [
            self._java_path,
            "-jar",
            self._OPSIN_executable_path,
            "-osmi",
            f"input_{unique_id}.txt",
            f"output_{unique_id}.txt",
        ]

        if allow_uninterpretable_stereo:
            cmd.insert(4, "--allowUninterpretableStereo")

        _ = subprocess.run(
            cmd,
            capture_output=True,
            cwd=self._OPSIN_tempfolder.name,
        )

        with open(
            os.path.join(self._OPSIN_tempfolder.name, f"output_{unique_id}.txt"), "r"
        ) as f:
            output = f.read()

        output_values = output.split("\n")
        # I don't know in what situations, but in some OPSIN adds an empty line at the end of the output file.
        if len(output_values) == len(names) + 1 and output_values[-1] == "":
            output_values = output_values[:-1]

        SMILES = [value.strip() for value in output_values]
        if len(SMILES) != len(names):
            raise RuntimeError(
                "There was a problem parsing the OPSIN offline output file."
            )

        return SMILES

    def get_molecule_from_OPSIN(
        self,
        name: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
        allow_warnings: Optional[bool] = False,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from OPSIN based on its name.

        Queries the OPSIN (Open Parser for Systematic IUPAC Nomenclature) service
        to convert a chemical name into a molecular structure, with optional constraints.

        Args:
            name (str): The chemical name to be converted to a molecular structure.
            required_formula (Optional[str]): The expected molecular formula.
            required_charge (Optional[int]): The expected molecular charge.
            required_structure_type (Optional[str]): The expected structure type.
            allow_warnings (Optional[bool]): If True, accept results with warnings.

        Returns:
            Optional[Molecule]: A Molecule object if successful, None otherwise.

        Notes:
            - Checks the molecule cache before querying OPSIN.
            - Uses a resilient request method to handle potential network issues.
            - The SMILES string returned by OPSIN is checked against the required parameters.
            - If the SMILES check fails, it attempts to convert the InChI to SMILES.
            - Standardizes the SMILES string before creating the Molecule object.
            - Any warnings from OPSIN are included in the Molecule's additional_information.
            - The result is filtered and combined with other results before being returned.
            - If no valid molecule is found, the method returns None.
        """
        SMILES = None
        additional_information = ""
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="opsin",
        )

        with self.query_molecule_cache("opsin", "name", name) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                response_text = self._resilient_request(
                    f"https://www.ebi.ac.uk/opsin/ws/{urllib.parse.quote(name)}.json"
                )

                if response_text is not None:
                    temp = json.loads(response_text)
                    if temp["status"] == "SUCCESS" or (
                        allow_warnings and temp["status"] == "WARNING"
                    ):
                        if self.check_SMILES(
                            temp["smiles"],
                            required_formula,
                            required_charge,
                            required_structure_type,
                        ):
                            SMILES = temp["smiles"]
                        else:
                            SMILES_from_InChI = self.InChI_to_SMILES(temp["inchi"])
                            if self.check_SMILES(
                                SMILES_from_InChI,
                                required_formula,
                                required_charge,
                                required_structure_type,
                            ):
                                SMILES = SMILES_from_InChI

                        if "warnings" in temp:
                            additional_information = "WARNINGS: " + ", ".join(
                                temp["warnings"]
                            )

                else:
                    # fall back to offline OPSIN
                    SMILES = self._get_and_run_OPSIN_executable(
                        (name,), allow_uninterpretable_stereo=allow_warnings
                    )
                    additional_information = (
                        ("allow_uninterpretable_stereo" if allow_warnings else ""),
                    )
                    if SMILES:
                        SMILES = SMILES[0]

                if SMILES:
                    molecules.append(
                        Molecule(
                            SMILES,
                            synonyms=[name],
                            service="opsin",
                            mode="name",
                            additional_information=additional_information,
                        )
                    )

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def get_molecule_from_OPSIN_batchmode(
        self, names: list[str], allow_uninterpretable_stereo: Optional[bool] = False
    ) -> list[Optional[list[Molecule]]]:
        """
        Convert a batch of chemical names to molecules using OPSIN in offline mode.

        Uses OPSIN to convert a list of chemical names to molecular structures in batch mode.

        Args:
            names (list[str]): A list of chemical names to be converted.
            allow_uninterpretable_stereo (Optional[bool]): Allows OPSIN to ignore uninterpretable stereochemistry.

        Returns:
            list[Optional[list[Molecule]]]: A list where each element corresponds to an input
            identifier. Each element is either a list of Molecule objects (if found) or
            None (if not found or invalid).

        Raises:
            FileNotFoundError: If the Java installation could not be found.
            RuntimeError: If there was a problem parsing the OPSIN offline output file.

        Notes:
            - Checks a cache for previously processed molecules.
            - Downloads the latest version of OPSIN if not already present.
            - Runs OPSIN in offline mode using Java, processing all names in a single batch.
            - Standardizes the SMILES strings returned by OPSIN.
            - Uses a temporary directory for OPSIN operations, cleaned up after use.
        """
        self._check_parameters(
            identifiers=names,
            modes="name",
            services="opsin",
            context="get_molecules_batch",
        )

        if not self._java_path:
            raise FileNotFoundError(
                "The java installation could not be found. Either it is not installed or its location has not been added to the path environment variable."
            )

        with self.query_molecule_cache_batchmode("opsin", "name", names) as (
            identifiers_to_search,
            indices_of_identifiers_to_search,
            results,
        ):
            if len(identifiers_to_search) == 0:
                return results

            SMILES = self._get_and_run_OPSIN_executable(
                tuple(identifiers_to_search), allow_uninterpretable_stereo
            )

            for molecule_index, name, smi in zip(
                indices_of_identifiers_to_search,
                identifiers_to_search,
                SMILES,
                strict=True,
            ):
                if smi:
                    results[molecule_index] = [
                        Molecule(
                            SMILES=smi,
                            synonyms=[name],
                            mode="name",
                            service="opsin",
                            identifier=name,
                            additional_information=(
                                "allow_uninterpretable_stereo"
                                if allow_uninterpretable_stereo
                                else ""
                            ),
                        )
                    ]

            return results

    @cache
    def get_molecule_for_ion_from_partial_pubchem_search(
        self,
        identifier: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
    ) -> Optional[list[tuple[Molecule, int]]]:
        """
        Search PubChem for an ion molecule based on a partial identifier.

        Performs a partial search on PubChem using the given identifier and returns matching ion molecules
        that satisfy the specified formula and charge requirements.

        Args:
            identifier (str): The partial identifier to search for.
            required_formula (Optional[str]): The expected molecular formula.
            required_charge (Optional[int]): The expected molecular charge.

        Returns:
            Optional[list[tuple[Molecule, int]]]: A list of tuples with Molecule objects and their occurrence counts.

        Raises:
            ValueError: If the parameters fail validation in the _check_parameters method.

        Notes:
            - Cached to improve performance for repeated calls.
            - Uses a resilient request method to handle potential network issues.
            - The search is performed on the PubChem Compound database.
            - For each compound found, checks if it's a salt or mixture.
            - Each component is checked against the required formula and charge.
            - Standardizes the SMILES strings of matching molecules.
            - Results are sorted by frequency.
            - Returns None if no matching molecules are found.
        """
        required_structure_type = "ion"
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
        )

        search_response_text = self._resilient_request(
            f'https://www.ncbi.nlm.nih.gov/pccompound/?term={urllib.parse.quote(identifier, safe="")}'
        )
        found_SMILES = []
        if search_response_text is not None:
            items = self.parse_items_from_html(
                search_response_text,
                '<div class="rprt">',
                [("text", "CID: (\d+)", [1])],
                [0],
            )
            for (cid,) in items:
                molecule = self.get_molecule_from_pubchem(cid, "cid")
                is_salt_or_mixture = molecule.SMILES.count(".") > 0

                if is_salt_or_mixture:
                    SMILES_list = molecule.SMILES.split(".")
                    for temptative_SMILES in SMILES_list:
                        temp_mol = self.get_from_SMILES(temptative_SMILES)
                        if self.check_formula(
                            temp_mol, required_formula
                        ) and self.check_charge(temp_mol, required_charge):
                            SMILES = Chem.MolToSmiles(temp_mol)
                            SMILES = self.standardize_SMILES(SMILES)
                            found_SMILES.append(SMILES)

        if len(found_SMILES) == 0:
            return None

        # sort to most likely candidate
        counts = collections.Counter(found_SMILES)

        return [
            (Molecule(smi, service="pubchem"), y) for smi, y in counts.most_common()
        ]

    def get_molecule_from_ChEBI(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from ChEBI based on the provided identifier and mode.

        Queries the ChEBI database to retrieve molecule information based on various identifiers.

        Args:
            identifier (str): The identifier to search for.
            mode (str): The type of identifier (e.g., 'name', 'cas', 'formula', 'smiles', 'inchi', 'inchikey').
            required_formula (Optional[str]): The expected molecular formula.
            required_charge (Optional[int]): The expected molecular charge.
            required_structure_type (Optional[str]): The expected structure type.

        Returns:
            Optional[Molecule]: A Molecule object if found and meets all requirements, None otherwise.

        Raises:
            ValueError: If the input parameters fail validation.

        Notes:
            - Checks a cache for previously retrieved molecules.
            - Uses the ChEBI web services API to query the database.
            - Extracts SMILES, synonyms, CAS numbers, and ChEBI ID.
            - Filters results based on required formula, charge, and structure type.
            - Combines multiple matching molecules into a single result if necessary.
            - Uses resilient network requests to handle potential connection issues.
        """
        if required_formula is None:
            if mode == "formula":
                required_formula = identifier

        self._check_parameters(
            services="chebi",
            modes=mode,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            required_formulas=required_formula,
        )

        with self.query_molecule_cache("chebi", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                ChEBI_ENDPOINT = "https://www.ebi.ac.uk/chebi/backend/api/public"

                mode_mapping_advanced_search = {
                    "name": "name",
                    "cas": "database_references",
                    "inchi": "inchi",
                    "inchikey": "inchikey",
                    "formula": "formula",
                }

                if mode in mode_mapping_advanced_search:

                    data = {
                        "text_search_specification": {
                            "and_specification": [
                                {
                                    "text": identifier,
                                    "category": mode_mapping_advanced_search[mode],
                                }
                            ]
                        }
                    }
                    if mode == "formula":
                        {
                            "formula_specification": {
                                "and_specification": [{"term": identifier}]
                            }
                        }
                    search_response_text = self._resilient_request(
                        f"{ChEBI_ENDPOINT}/advanced_search/?three_star_only=false&has_structure=true&page=1&size=1&download=false",
                        request_type="post",
                        json=data,
                    )
                else:
                    search_response_text = self._resilient_request(
                        f"{ChEBI_ENDPOINT}/structure_search/?smiles=CCO&search_type=similarity&similarity=1&three_star_only=false&page=1&size=3&download=false"
                    )

                if not search_response_text:
                    return None
                else:
                    temp_results = json.loads(search_response_text)

                    if not temp_results["results"]:
                        return None

                    ChEBI_ID = temp_results["results"][0]["_id"]
                    entity_response_text = self._resilient_request(
                        f"{ChEBI_ENDPOINT}/compound/{ChEBI_ID}/?format=json"
                    )
                    entity = json.loads(entity_response_text)
                    SMILES = entity["default_structure"]["smiles"]
                    synonyms = []
                    if "IUPAC NAME" in entity["names"]:
                        synonyms.extend(
                            [v["name"] for v in entity["names"]["IUPAC NAME"]]
                        )
                    if "SYNONYM" in entity["names"]:
                        synonyms.extend([v["name"] for v in entity["names"]["SYNONYM"]])
                    if "BRAND NAME" in entity["names"]:
                        synonyms.extend(
                            [v["name"] for v in entity["names"]["BRAND NAME"]]
                        )

                    synonyms = self.filter_and_sort_synonyms(synonyms)

                    CAS = []
                    if "database_accessions" in entity:
                        if "CAS" in entity["database_accessions"]:
                            CAS = self.filter_and_sort_CAS(
                                [
                                    v["accession_number"]
                                    for v in entity["database_accessions"]["CAS"]
                                ]
                            )

                    molecule = Molecule(
                        SMILES,
                        synonyms,
                        CAS,
                        str(entity["id"]),
                        mode,
                        service="chebi",
                    )
                    molecules.append(molecule)

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def get_molecule_from_ChEMBL(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from ChEMBL based on the provided identifier and mode.

        Uses the public ChEMBL REST API (no API key needed). Names are matched
        exactly (case-insensitive) against ChEMBL's preferred names and synonyms,
        so no fuzzy full-text hits are returned.

        Args:
            identifier (str): The chemical identifier to search for.
            mode (str): The identifier type: name, smiles or inchikey.
            required_formula (Optional[str]): The expected molecular formula.
            required_charge (Optional[int]): The expected molecular charge.
            required_structure_type (Optional[str]): The expected structure type.

        Returns:
            Optional[Molecule]: A Molecule object if found and meets all requirements, None otherwise.

        Raises:
            ValueError: If the input parameters fail validation.

        Notes:
            - Checks a cache for previously retrieved molecules.
            - Molecules without a structure (e.g. some biologics) are skipped.
            - CAS numbers are taken from the synonyms ChEMBL lists for the molecule.
        """
        self._check_parameters(
            identifiers=identifier,
            modes=mode,
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="chembl",
        )

        with self.query_molecule_cache("chembl", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                endpoint = "https://www.ebi.ac.uk/chembl/api/data/molecule"
                quoted = urllib.parse.quote(identifier.strip(), safe="")

                # Only the first molecule with a structure is used, so ask for exactly
                # that and only for the fields that are read. ChEMBL ignores nested
                # selections such as molecule_structures.canonical_smiles, so the
                # molfile and InChI inside molecule_structures are still sent.
                only = (
                    "only=molecule_chembl_id,pref_name,molecule_structures,"
                    "molecule_synonyms"
                )
                first_with_structure = f"molecule_structures__isnull=false&limit=1&{only}"

                if mode == "inchikey":
                    urls = [f"{endpoint}/{quoted}.json?{only}"]
                elif mode == "smiles":
                    urls = [
                        f"{endpoint}.json?molecule_structures__canonical_smiles__flexmatch={quoted}&{first_with_structure}"
                    ]
                else:
                    urls = [
                        f"{endpoint}.json?molecule_synonyms__molecule_synonym__iexact={quoted}&{first_with_structure}",
                        f"{endpoint}.json?pref_name__iexact={quoted}&{first_with_structure}",
                    ]

                entities = []
                for url in urls:
                    response_text = self._resilient_request(
                        url, max_retries=3, kwargs={"timeout": 60}
                    )
                    if not response_text:
                        continue
                    data = json.loads(response_text)
                    entities = data["molecules"] if "molecules" in data else [data]
                    if entities:
                        break

                for entity in entities:
                    structures = entity.get("molecule_structures") or {}
                    SMILES = structures.get("canonical_smiles")
                    if not SMILES or not self.is_valid_SMILES(SMILES):
                        continue

                    synonyms = [
                        s["molecule_synonym"]
                        for s in (entity.get("molecule_synonyms") or [])
                        if s.get("molecule_synonym")
                    ]
                    if entity.get("pref_name"):
                        synonyms.append(entity["pref_name"])
                    # the cache does not allow pipe symbols in synonyms
                    synonyms = [s for s in synonyms if "|" not in s]

                    molecules.append(
                        Molecule(
                            SMILES,
                            self.filter_and_sort_synonyms(synonyms),
                            self.filter_and_sort_CAS(synonyms),
                            entity["molecule_chembl_id"],
                            mode,
                            service="chembl",
                            identifier=identifier,
                        )
                    )
                    break

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def get_molecules_using_batchmode_from(
        self,
        identifiers: list[list[str]],
        modes: list[list[str]],
        service: str,
        batch_size: Optional[int] = 1000,
        progressbar: Optional[bool] = False,
    ) -> tuple[dict[str, list[Optional[Molecule]]], list[str]]:
        """
        Retrieve molecules in batch mode from a specified service.

        Performs batch retrieval of molecules from a supported service using provided identifiers and modes.

        Args:
            identifiers (list[list[str]]): A list of lists containing identifiers for molecules.
            modes (list[list[str]]): A list of lists containing modes corresponding to the identifiers.
            service (str): The name of the service to use for retrieval.
            batch_size (Optional[int]): Number of identifiers to process in each batch.
            progressbar (Optional[bool]): Display a progress bar during processing.

        Returns:
            tuple[dict[str, list[Optional[Molecule]]], list[str]]: A dictionary of results and a list of supported modes.

        Raises:
            ValueError: If the specified service does not have batch capabilities or is not supported.
            ValueError: If the list of identifiers and modes for a molecule are not of the same length.
            NotImplementedError: If batch functionality for the specified service is not implemented.
            RuntimeError: If the number of returned values doesn't match the number of unique values requested.

        Notes:
            - Checks if the service supports batch capabilities.
            - Groups identifiers by mode for efficient batch processing.
            - Uses different batch retrieval functions based on the service.
            - Supports services like PubChem, SRS, CompTox, CTS and OPSIN.
            - Organizes results by mode.
        """
        if service not in self._available_services_with_batch_capabilities:
            raise ValueError(
                f"The service {service} does not have batch capabilities or is not supported."
            )

        all_supported_modes = []
        new_modes = []
        for _modes in modes:
            _modes = [mode.lower() for mode in _modes]
            new_modes.append(_modes)
            [
                all_supported_modes.append(mode)
                for mode in _modes
                if mode not in all_supported_modes
                and mode in self.supported_modes_by_services[service]
            ]

        modes = new_modes

        self._check_parameters(identifiers=identifiers, modes=modes, context="batch")

        identifier_sets = {}
        identifier_indices_sets = {}
        for mode in all_supported_modes:
            identifier_sets[mode] = []
            identifier_indices_sets[mode] = []

        for i_molecule, (i_molecule_identifiers, i_molecule_modes) in enumerate(
            zip(identifiers, modes, strict=True)
        ):
            if len(i_molecule_identifiers) != len(i_molecule_modes):
                raise ValueError(
                    "The list of identifiers and modes of a molecule must be of the same length."
                )
            (
                flattened_i_molecule_identifiers,
                flattened_i_molecule_modes,
                _,
                _,
                _,
            ) = self._check_and_flatten_identifiers_and_modes(
                i_molecule_identifiers, i_molecule_modes
            )
            for identifier, mode in zip(
                flattened_i_molecule_identifiers,
                flattened_i_molecule_modes,
                strict=True,
            ):
                if mode in all_supported_modes:
                    identifier_sets[mode].append(identifier)
                    identifier_indices_sets[mode].append(i_molecule)

        results = {}
        for mode in all_supported_modes:
            this_mode_results = {}

            _identifiers = identifier_sets[mode]
            _identifier_indices = identifier_indices_sets[mode]

            chunks = list(
                self.chunker(
                    list(zip(_identifiers, _identifier_indices, strict=True)),
                    batch_size,
                )
            )

            if chunks:
                for chunk in tqdm(chunks, disable=not progressbar):
                    identifier_indices_chunk = [val[1] for val in chunk]
                    identifier_chunk = [val[0] for val in chunk]

                    if service == "pubchem":
                        results_for_this_chunk = (
                            self.get_molecules_from_pubchem_batchmode(
                                identifier_chunk, mode
                            )
                        )
                    elif service == "srs":
                        results_for_this_chunk = self.get_molecules_from_SRS_batchmode(
                            identifier_chunk, mode
                        )
                    elif service == "comptox":
                        results_for_this_chunk = (
                            self.get_molecules_from_CompTox_batchmode(
                                identifier_chunk, mode
                            )
                        )
                    elif service == "cts":
                        results_for_this_chunk = self.get_molecules_from_CTS_batchmode(
                            identifier_chunk, mode
                        )
                    elif service == "opsin":
                        results_for_this_chunk = self.get_molecule_from_OPSIN_batchmode(
                            identifier_chunk, True
                        )
                    else:
                        raise NotImplementedError(
                            "The batch functionality for this service is either not implemented or the service does not support batch searches."
                        )

                    for index, result in zip(
                        identifier_indices_chunk, results_for_this_chunk, strict=True
                    ):
                        if index not in this_mode_results:
                            this_mode_results[index] = None

                        if result and this_mode_results[index] is None:
                            this_mode_results[index] = result

                    if (
                        len(
                            set(identifier_indices_chunk)
                            - set(this_mode_results.keys())
                        )
                        != 0
                    ):
                        raise RuntimeError(
                            "The number of returned values should be equal to the unique values asked for."
                        )

            results[mode] = []
            for index in range(len(identifiers)):
                if index in _identifier_indices:
                    if index in this_mode_results:
                        results[mode].append(this_mode_results[index])
                    else:
                        results[mode].append(None)

        return results, all_supported_modes

    def get_molecule_from_CompTox(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from CompTox based on the provided identifier and mode.

        Queries the CompTox database to retrieve molecule information based on various identifiers.

        Args:
            identifier (str): The identifier to search for.
            mode (str): The type of identifier.
            required_formula (Optional[str]): The expected molecular formula.
            required_charge (Optional[int]): The expected molecular charge.
            required_structure_type (Optional[str]): The expected structure type.

        Returns:
            Optional[Molecule]: A Molecule object if found and meets all requirements, None otherwise.

        Raises:
            ValueError: If the input parameters fail validation.

        Notes:
            - Checks a cache for previously retrieved molecules.
            - Uses the CompTox API to query the database.
            - Extracts SMILES, synonyms, CAS numbers, and DTXSID.
            - Filters results based on required formula, charge, and structure type.
            - Includes CompTox QC level in the additional information.
            - # new API, at some point we need to change to https://api-ccte.epa.gov/docs/chemical.html#/

        """

        self._check_parameters(
            modes=mode,
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="comptox",
        )

        with self.query_molecule_cache("comptox", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                COMPTOX_URL = "https://comptox.epa.gov/dashboard-api/"

                response_text = self._resilient_request(
                    f'{COMPTOX_URL}ccdapp1/search/chemical/equal/{urllib.parse.quote(identifier, safe="")}',
                    rejected_status_codes=[400, 404],
                )

                if response_text is not None:
                    results = json.loads(response_text)
                    # sort and filter best results
                    results = sorted(results, key=lambda x: x["rank"])
                    results = list(
                        filter(
                            lambda x: x["rank"] == results[0]["rank"],
                            results,
                        )
                    )

                    def process_dtxsid(temp_dtxsid):
                        details_result = self._resilient_request(
                            f"https://comptox.epa.gov/dashboard/chemical/details/{urllib.parse.quote(temp_dtxsid)}"
                        )
                        synonyms_result = self._resilient_request(
                            f"https://comptox.epa.gov/dashboard-api/ccdapp2/chemical-synonym/search/by-dtxsid?id={urllib.parse.quote(temp_dtxsid)}"
                        )

                        temp_SMILES = regex.findall(
                            r'smiles\s*:\s*"(.*?)"', details_result
                        )
                        temp_empty_SMILES = regex.findall(
                            r'smiles\s*:\s*(h)', details_result
                        )
                        if len(temp_SMILES) + len(temp_empty_SMILES) != 1:
                            raise ValueError(
                                "Comptox changed their layout. We need to do something about it."
                            )
                        if temp_empty_SMILES:
                            return None

                        temp_SMILES = temp_SMILES[0]
                        temp_synonyms_all = json.loads(synonyms_result)
                        temp_synonyms = [
                            v["synonym"]
                            for v in temp_synonyms_all["data"]
                            if v["quality"] != "Deleted"
                        ]
                        temp_CAS = self.filter_and_sort_CAS(temp_synonyms)
                        for name_quality in ["Valid", "Good", "Other"]:
                            temp_synonyms = [
                                v["synonym"]
                                for v in temp_synonyms_all["data"]
                                if v["quality"] == name_quality
                            ]
                            temp_synonyms = [
                                v for v in temp_synonyms if v not in temp_CAS
                            ]
                            if temp_synonyms:
                                break

                        if mode == "name":
                            temp_synonyms.append(identifier)

                        QC_LEVEL_str = ""
                        qc_level_info = regex.findall(
                            r'qcLevelDesc\s*:\s*"\s*Level\s*(\d):', details_result
                        )
                        if qc_level_info:
                            QC_LEVEL_str = f"|QC_LEVEL:{qc_level_info[0]}"
                        temp_synonyms = self.filter_and_sort_synonyms(temp_synonyms)
                        molecules.append(
                            Molecule(
                                temp_SMILES,
                                temp_synonyms,
                                temp_CAS,
                                temp_dtxsid + QC_LEVEL_str,
                                mode,
                                service="comptox",
                            )
                        )

                    if isinstance(results, list):
                        for i in range(len(results)):
                            temp = results[i]
                            temp_dtxsid = temp["dtxsid"]
                            process_dtxsid(temp_dtxsid)

                    else:
                        temp_dtxsid = results["dtxsid"]
                        process_dtxsid(temp_dtxsid)

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def _get_molecules_from_CTS_lite(
        self, identifiers: list[str], mode: str
    ) -> list[Optional[list[Molecule]]]:
        """
        Send one request to CTS-Lite and parse the results.

        Specify the identifier type and send queries as a JSON array so that
        names with spaces and ambiguous formulas are interpreted correctly.

        Args:
            identifiers (list[str]): The identifiers to search for, all of the same mode.

            mode (str): The type of the identifiers.

        Returns:
            list[Optional[list[Molecule]]]: One entry per identifier, None if not found.

        Raises:
            requests.exceptions.ConnectionError: If CTS-Lite cannot be reached.
        """
        results = [None] * len(identifiers)

        indices_to_search = [
            i for i, identifier in enumerate(identifiers) if identifier.strip()
        ]
        if not indices_to_search:
            return results

        accepted_query_types = {
            "smiles": ["smiles", "converted_smiles"],
            "inchi": ["inchi", "converted_inchi"],
            "inchikey": ["inchikey"],
            "formula": ["formula"],
            "cid": ["pubchem_id"],
            "name": ["name"],
            "cas": ["cas"],
        }
        query_type = "pubchem_id" if mode == "cid" else mode

        # first block InChIKey matches ignore stereochemistry and isotopes
        response_text = self._resilient_request(
            "https://cts-lite.metabolomics.us/match"
            f"?first_block_matches=false&top_hit_only=true&query_type={query_type}",
            json={"queries": [identifiers[i] for i in indices_to_search]},
            request_type="post",
            kwargs={"timeout": 120},
            rejected_status_codes=[400, 404, 500],
            max_retries=3,
        )
        if response_text is None:
            return results

        response = json.loads(response_text)
        if len(response) != len(indices_to_search):
            raise RuntimeError(
                "CTS-Lite returned a different number of results than queries sent."
            )

        for identifier_index, result in zip(indices_to_search, response, strict=True):
            if result["query"] != identifiers[identifier_index]:
                raise RuntimeError("CTS-Lite returned results in a different order.")

            if not result["found_match"] or not result["matches"]:
                continue

            if result["query_type"] not in accepted_query_types[mode]:
                continue

            # the cache requires the molecule mode to equal the queried mode
            match_info = ""
            if result["query_type"] == "converted_smiles":
                match_info = " (matched by inchikey calculated from smiles)"

            molecules = []
            for match in result["matches"][:1]:
                SMILES = match["smiles"]
                if not SMILES or not self.is_valid_SMILES(SMILES):
                    continue

                synonyms = []
                # the cache does not allow pipe symbols in synonyms
                if match["compound_name"] and "|" not in match["compound_name"]:
                    synonyms = self.filter_and_sort_synonyms([match["compound_name"]])

                molecules.append(
                    Molecule(
                        SMILES,
                        synonyms,
                        [],
                        f"pubchem cid: {match['identifier']}{match_info}",
                        mode,
                        "cts",
                        identifier=identifiers[identifier_index],
                    )
                )

            if molecules:
                results[identifier_index] = molecules

        return results

    def _set_CTS_is_down(self) -> None:
        """Warn once that CTS is unreachable and skip it for the rest of this instance."""
        if "CTS_is_down" not in self._message_slugs_shown:
            self._message_slugs_shown.append("CTS_is_down")
            warnings.warn(
                "CTS seems to be down, to continue working this instance of MoleculeResolver will skip CTS."
            )

    def get_molecule_from_CTS(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from CTS-Lite (Chemical Translation Service) based on the provided identifier and mode.

        CTS-Lite matches identifiers against a curated subset of PubChem with about 13 million compounds.

        Args:
            identifier (str): The chemical identifier to search for.
            mode (str): The identifier type: smiles, inchi, inchikey, formula, cid, name or cas.
            required_formula (Optional[str]): The expected molecular formula.
            required_charge (Optional[int]): The expected molecular charge.
            required_structure_type (Optional[str]): The expected structure type.

        Returns:
            Optional[Molecule]: A Molecule object if found and meets all requirements, None otherwise.

        Raises:
            ValueError: If the input parameters fail validation.

        Notes:
            - Checks a cache for previously retrieved molecules.
            - CTS-Lite receives the identifier type explicitly and returns only the top hit.
            - Issues a warning and returns None if CTS is down.
        """
        self._check_parameters(
            identifiers=identifier,
            modes=mode,
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="cts",
        )

        with self.query_molecule_cache("cts", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                if "CTS_is_down" in self._message_slugs_shown:
                    return None

                try:
                    found_molecules = self._get_molecules_from_CTS_lite(
                        [identifier], mode
                    )[0]
                except requests.exceptions.ConnectionError:
                    self._set_CTS_is_down()
                    return None

                if found_molecules:
                    molecules.extend(found_molecules)

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def get_molecules_from_CTS_batchmode(
        self, identifiers: list[str], mode: str
    ) -> list[Optional[list[Molecule]]]:
        """
        Retrieve molecules from CTS-Lite in batch mode.

        All identifiers are sent in one request. ``get_molecules_using_batchmode_from``
        splits larger lists into batches of 1000 identifiers by default
        (CTS-Lite accepts up to 100,000 per request).

        Args:
            identifiers (list[str]): A list of chemical identifiers to search for.
            mode (str): The identifier type: smiles, inchi, inchikey, formula, cid, name or cas.

        Returns:
            list[Optional[list[Molecule]]]: One entry per identifier. Each element is either
            a list of Molecule objects if found, or None if not found or invalid.

        Raises:
            TypeError: If any of the identifiers is not a string.
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Example:
            >>> resolver = MoleculeResolver()
            >>> identifiers = ["CCO", "c1ccccc1", "CC(=O)O"]
            >>> molecules = resolver.get_molecules_from_CTS_batchmode(identifiers, mode="smiles")
        """
        self._check_parameters(
            identifiers=identifiers,
            modes=mode,
            services="cts",
            context="get_molecules_batch",
        )
        if not all([isinstance(identifier, str) for identifier in identifiers]):
            raise TypeError("All identifiers must be strings.")

        with self.query_molecule_cache_batchmode(
            "cts", mode, identifiers, save_not_found=False
        ) as (identifiers_to_search, indices_of_identifiers_to_search, results):
            if len(identifiers_to_search) == 0:
                return results

            if "CTS_is_down" in self._message_slugs_shown:
                return results

            try:
                found_molecules = self._get_molecules_from_CTS_lite(
                    identifiers_to_search, mode
                )
            except requests.exceptions.ConnectionError:
                self._set_CTS_is_down()
                return results

            for molecule_index, molecules in zip(
                indices_of_identifiers_to_search, found_molecules, strict=True
            ):
                results[molecule_index] = molecules

            return results

    def get_CompTox_request_unique_id(self) -> str:
        """
        Generate a unique identifier for CompTox requests based on the current timestamp.

        Returns:
            str: A unique base36-encoded string derived from the current timestamp.

        Notes:
            - Uses the current time in milliseconds for increased uniqueness.
            - Base36 encoding results in a shorter string compared to decimal representation.
            - Useful for generating unique, short, and time-based request IDs.
        """

        def base36encode(
            number: int,
            alphabet: Optional[str] = "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ".lower(),
        ):
            """Converts an integer to a base36 string.

            Args:
                number (int): The integer to convert.
                alphabet (Optional[str]): The alphabet to use for base36 encoding.
                Defaults to lowercase alphanumeric characters.

            Returns:
                str: The base36 encoded string.

            Raises:
                TypeError: If the input is not an integer.
            """
            """Converts an integer to a base36 string."""
            if not isinstance(number, (int)):
                raise TypeError("number must be an integer")

            base36 = ""
            sign = ""

            if number < 0:
                sign = "-"
                number = -number

            if 0 <= number < len(alphabet):
                return sign + alphabet[number]

            while number != 0:
                number, i = divmod(number, len(alphabet))
                base36 = alphabet[i] + base36

            return sign + base36

        return base36encode(int(time.time() * 1000))

    def get_molecules_from_CompTox_batchmode(
        self, identifiers: list[str], mode: str
    ) -> list[Optional[Molecule]]:
        """
        Retrieve molecules from CompTox in batch mode.

        This method queries the CompTox (Computational Toxicology) database to retrieve
        molecule information for multiple identifiers in a single batch request.

        Args:
            identifiers (list[str]): A list of chemical identifiers to search for in CompTox.
            mode (str): The type of identifier. Supported modes are 'name', 'cas', and 'inchikey'.

        Returns:
            list[Optional[Molecule]]: A list of Molecule objects corresponding to the input identifiers.
            Each element is either a Molecule object if found, or None if not found or invalid.

        Raises:
            TypeError: If any of the identifiers is not a string.
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks a cache for previously retrieved molecules.
            - It uses the CompTox batch search API to query the database.
            - The search is performed based on the specified mode for all identifiers.
            - The method retrieves SMILES, synonyms, CAS numbers, IUPAC names, and QC levels.
            - It creates Molecule objects for valid results, including metadata.
            - The results are filtered based on the quality of the match and data.
            - The method uses resilient network requests to handle potential connection issues.
            - It includes a polling mechanism to wait for the CompTox job to complete.
            - The results are processed from an Excel file returned by the CompTox API.
            - Synonyms are extracted from a separate sheet in the Excel file.

        Example:
            >>> resolver = MoleculeResolver()
            >>> identifiers = ["50-00-0", "64-17-5", "71-43-2"]
            >>> molecules = resolver.get_molecules_from_CompTox_batchmode(identifiers, mode="cas")
            >>> for identifier, molecule in zip(identifiers, molecules):
            ...     if molecule:
            ...         print(f"Found molecule for {identifier}: {molecule.get_SMILES()}")
            ...     else:
            ...         print(f"No molecule found for {identifier}")
        """
        self._check_parameters(
            identifiers=identifiers,
            modes=mode,
            services="comptox",
            context="get_molecules_batch",
        )
        if not all([isinstance(identifier, str) for identifier in identifiers]):
            raise TypeError("All identifiers must be strings.")

        with self.query_molecule_cache_batchmode(
            "comptox", mode, identifiers, save_not_found=False
        ) as (identifiers_to_search, indices_of_identifiers_to_search, results):
            if len(identifiers_to_search) == 0:
                return results

            COMPTOX_URL = "https://comptox.epa.gov/dashboard-api/batchsearch/export/"
            comptox_modes = {
                "name": "chemical_name",
                "cas": "CASRN",
                "inchikey": "INCHIKEY",
            }

            postdata = {
                "downloadItems": [
                    "SYNONYM_IDENTIFIER",
                    "QC_LEVEL",
                    "CASRN",
                    "IUPAC_NAME",
                    "SMILES",
                ],
                "downloadType": "EXCEL",
                "identifierTypes": [comptox_modes[mode]],
                "inputType": "IDENTIFIER",
                "massError": 0,
                "searchItems": "\n".join(identifiers_to_search),
                # 'qc_level', 'expocast', 'data_sources', 'toxvaldata', 'assays', 'number_of_pubmed_articles',
                # 'number_of_pubchem_data_sources', 'number_of_cpdat_sources', 'in_iris_list', 'in_pprtv_list',
                # 'in_wikipedia_list', 'qsar_ready_smiles', 'ms_ready_smiles', 'synonym_identifier'
            }

            def poll_request(job_id):
                download_url = None
                n_try = 0
                while True:
                    poll_response_text = self._resilient_request(
                        f"{COMPTOX_URL}status/{job_id}?{self.get_CompTox_request_unique_id()}"
                    )

                    if poll_response_text.strip().lower() == "true":
                        download_url = f"{COMPTOX_URL}content/{job_id}"
                        break

                    if n_try > 15:
                        break

                    n_try += 1

                    time.sleep(2)

                return download_url

            post_request_text = self._resilient_request(
                f"{COMPTOX_URL}?{self.get_CompTox_request_unique_id()}",
                json=postdata,
                request_type="post",
                accepted_status_codes=[202],
            )  # allow_redirects=True)

            download_url = poll_request(post_request_text.strip())

            # QC_Level : https://jcheminf.biomedcentral.com/articles/10.1186/s13321-017-0247-6/tables/1
            # 1 Expert curated: highest confidence in accuracy and consistency of unique chemical identifiers
            # 2 Expert curated: unique chemical identifiers confirmed using multiple public sources
            # 3 Programmatically curated from high quality EPA source(s) and unique chemical identifiers have no conflicts in ChemIDPlus and PubChem
            # 4 Programmatically curated from ChemIDPlus. Unique chemical identifiers have no conflicts in PubChem
            # 5 Programmatically curated from ACToR or PubChem. Unique chemical identifiers have low confidence and have a single public source

            # in some rare occasions, this times out and returns None
            if download_url:
                request_response = self._resilient_request(
                    download_url, return_response=True
                )
                with (
                    tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as temp_dir,
                    warnings.catch_warnings(),
                ):
                    warnings.simplefilter("ignore")

                    temp_path = os.path.join(
                        temp_dir, "moleculeresolver_comptox_postdata.xlsx"
                    )
                    with open(temp_path, "wb") as f:
                        f.write(request_response.content)

                    wb = openpyxl.load_workbook(temp_path)

                    synonym_sheet = wb.worksheets[2]
                    synonyms_by_identifier_lower = {}
                    for i_row, row in enumerate(synonym_sheet.iter_rows()):
                        if i_row == 0:
                            continue

                        row_values = [cell.value for cell in row]
                        synonyms = []
                        if row_values[0]:
                            identifier = row_values[0].strip()
                            if row_values[1]:
                                synonyms = [v.strip() for v in row_values[1].split("|")]

                            synonyms_by_identifier_lower[identifier.lower()] = synonyms

                    temp_results_by_identifier = {}

                    def parse_CompTox_result(row):
                        identifier = str(row[0]).strip()
                        found_by = row[1].lower().strip()

                        SMILES = None
                        CAS = []
                        synonyms = []

                        if found_by.count("found 0 results") == 0:
                            SMILES = row[7].strip()
                            if not SMILES:
                                return
                            dtxsid = row[2].strip()
                            preferred_name = row[3].strip()
                            qc_level = row[4]
                            CAS = str(row[5]).strip()
                            iupac_name = row[6].strip()

                            if iupac_name and iupac_name != "N/A":
                                if iupac_name not in synonyms:
                                    synonyms.insert(0, iupac_name)

                            if preferred_name and preferred_name != "N/A":
                                if preferred_name not in synonyms:
                                    synonyms.insert(0, preferred_name)

                            if not self.is_valid_CAS(CAS):
                                CAS = []
                            else:
                                CAS = [CAS]

                            if "N/A" in SMILES or not self.is_valid_SMILES(SMILES):
                                return

                            # the rating is needed because for some substances it
                            # returns more than one row. It is used to get the best result later.
                            if "expert" in found_by:
                                own_rating = 10
                            elif "approved" in found_by:
                                own_rating = 8
                            elif "valid source" in found_by:
                                own_rating = 6
                            elif "systematic name" in found_by:
                                own_rating = 4
                            else:
                                own_rating = 2

                            if CAS:
                                own_rating += 1

                            if identifier not in temp_results_by_identifier:
                                temp_results_by_identifier[identifier] = []

                            if SMILES:
                                temp_results_by_identifier[identifier].append(
                                    (
                                        qc_level,
                                        own_rating,
                                        SMILES,
                                        synonyms,
                                        CAS,
                                        dtxsid + "|QC_LEVEL:" + str(qc_level),
                                    )
                                )

                        else:
                            temp_results_by_identifier[identifier] = None

                    results_sheet = wb.worksheets[1]
                    for i_row, row in enumerate(results_sheet.iter_rows()):
                        if i_row == 0:
                            continue

                        row_values = [cell.value for cell in row]
                        parse_CompTox_result(row_values)

                    for molecule_index, identifier in zip(
                        indices_of_identifiers_to_search,
                        identifiers_to_search,
                        strict=True,
                    ):
                        if identifier in temp_results_by_identifier:
                            temp_result = temp_results_by_identifier[identifier]
                            if temp_result:
                                if len(temp_result) > 1:
                                    best_results = temp_result
                                    try:
                                        best_qc_level = min(
                                            temp_result, key=lambda x: x[0]
                                        )[0]
                                        best_results = list(
                                            filter(
                                                lambda x: x[0] == best_qc_level,
                                                temp_result,
                                            )
                                        )
                                    except Exception:
                                        pass

                                    if len(best_results) > 1:
                                        best_own_rating = max(
                                            best_results, key=lambda x: x[1]
                                        )[1]
                                        best_results = list(
                                            filter(
                                                lambda x: x[1] == best_own_rating,
                                                best_results,
                                            )
                                        )

                                    temp_results_by_identifier[identifier] = (
                                        best_results
                                    )
                                results[molecule_index] = []

                                for (
                                    _,
                                    _,
                                    SMILES,
                                    synonyms,
                                    CAS,
                                    additional_information,
                                ) in temp_results_by_identifier[identifier]:
                                    this_synonyms = synonyms.copy()
                                    for synonym in synonyms:
                                        if (
                                            synonym.lower()
                                            in synonyms_by_identifier_lower
                                        ):
                                            for (
                                                new_synonym
                                            ) in synonyms_by_identifier_lower[
                                                synonym.lower()
                                            ]:
                                                if new_synonym not in this_synonyms:
                                                    this_synonyms.append(new_synonym)
                                    synonyms = self.filter_and_sort_synonyms(
                                        this_synonyms
                                    )
                                    results[molecule_index].append(
                                        Molecule(
                                            SMILES,
                                            synonyms,
                                            CAS,
                                            additional_information,
                                            mode,
                                            "comptox",
                                            identifier=identifier,
                                        )
                                    )

            return results

    def get_molecule_from_Chemeo(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from Chemeo based on the provided identifier and mode.

        This method queries the Chemeo database to retrieve molecule information using
        various types of chemical identifiers.

        Args:
            identifier (str): The chemical identifier to search for in Chemeo.
            mode (str): The type of identifier. Supported modes include 'name', 'cas', and 'smiles'.
            required_formula (Optional[str]): The expected molecular formula. Defaults to None.
            required_charge (Optional[int]): The expected molecular charge. Defaults to None.
            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and meets all requirements,
            None otherwise.

        Raises:
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks a cache for previously retrieved molecules.
            - It requires a valid Chemeo API token to perform the search.
            - The search is performed in two steps: first converting the identifier to a Chemeo CID,
              then searching for the compound details using the CID.
            - It extracts SMILES, synonyms, CAS numbers, and other relevant information from the API response.
            - The method prioritizes 3D mol block over 2D mol block, then InChI, and finally SMILES for structure representation.
            - It filters results to ensure the returned molecule matches the input SMILES (if mode is 'smiles').
            - The results are further filtered based on the required formula, charge, and structure type.
            - The method uses resilient network requests to handle potential connection issues.

        Example:
            >>> resolver = MoleculeResolver()
            >>> molecule = resolver.get_molecule_from_Chemeo("ethanol", mode="name")
            >>> if molecule:
            ...     print(f"Found molecule: {molecule.get_SMILES()}")
            ... else:
            ...     print("No matching molecule found")
        """
        self._check_parameters(
            identifiers=identifier,
            modes=mode,
            required_charges=required_charge,
            required_formulas=required_formula,
            required_structure_types=required_structure_type,
            services="chemeo",
        )

        with self.query_molecule_cache("chemeo", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                valid_token_found = isinstance(
                    self.available_service_API_keys["chemeo"], str
                ) and self.chemeo_API_token_regex_compiled.match(
                    self.available_service_API_keys["chemeo"]
                )

                if not valid_token_found:
                    if "chemeo_API_token_missing" not in self._message_slugs_shown:
                        self._message_slugs_shown.append("chemeo_API_token_missing")
                        warnings.warn(
                            "chemeo requires a valid API token to allow search. After registering please insert the token in the corresponding variable when initializing the class instance."
                        )

                    return None

                CHEMEO_URL = "https://www.chemeo.com/api/v1/"
                API_bearer_headers = {}
                API_bearer_headers["Accept"] = "application/json"
                API_bearer_headers["Authorization"] = (
                    f'Bearer {self.available_service_API_keys["chemeo"]}'
                )
                temp_mode = mode if mode != "cas" else "name"
                request_text = self._resilient_request(
                    f'{CHEMEO_URL}convert/{temp_mode}/{urllib.parse.quote(identifier, safe="")}',
                    kwargs={"headers": API_bearer_headers},
                    accepted_status_codes=[200, 403],
                    rejected_status_codes=[404],
                )

                if "Forbidden" in request_text:
                    raise ValueError("The API token given for chemeo is not valid.")

                if (
                    request_text is not None
                    and request_text != '{"message":"Compound not found."}'
                ):
                    temp = json.loads(request_text)
                    request_text = self._resilient_request(
                        f'{CHEMEO_URL}search?q={temp["cid"]}',
                        kwargs={"headers": API_bearer_headers},
                        rejected_status_codes=[403, 404],
                    )

                    temp = json.loads(request_text)

                    for i in range(temp["total"]):
                        result = temp["comps"][i]

                        temp_synonyms = []
                        temp_SMILES = None

                        if "other_names" in result:
                            temp_synonyms.extend(result["other_names"])
                        temp_synonyms = self.filter_and_sort_synonyms(temp_synonyms)

                        temp_CAS = []
                        if "cas" in result:
                            temp_CAS = result["cas"]
                            if not self.is_valid_CAS(temp_CAS):
                                temp_CAS = []
                            else:
                                temp_CAS = [temp_CAS]

                        # using the mol block first instead of the readily available SMILES,
                        # because the later one is not an isomeric SMILES
                        if "mol3d" in result:
                            temp_SMILES = self.get_SMILES_from_Mol_format(
                                molblock=result["mol3d"]
                            )

                        if temp_SMILES is None and "mol2d" in result:
                            temp_SMILES = self.get_SMILES_from_Mol_format(
                                molblock=result["mol2d"]
                            )

                        if temp_SMILES is None and "inchi" in result:
                            temp_SMILES = self.InChI_to_SMILES(result["inchi"])

                        if temp_SMILES is None and "smiles" in result:
                            temp_SMILES = result["smiles"]

                        if temp_SMILES is None:
                            raise ValueError("Structure could not be found.")

                        # sometimes chemeo gives back substructure results when searching by SMILES,
                        # this is to filter out most of them ensuring that at least
                        # non-isomeric SMILES are the same:
                        if mode == "smiles":
                            if not self.are_SMILES_equal(
                                temp_SMILES, identifier, differentiate_isomers=False
                            ):
                                continue

                        molecules.append(
                            Molecule(
                                temp_SMILES,
                                temp_synonyms,
                                temp_CAS,
                                result["id"],
                                mode,
                                "chemeo",
                            )
                        )

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def get_molecules_from_pubchem_batchmode(
        self, original_identifiers: list[str], mode: str
    ) -> list[Optional[list[Molecule]]]:
        """
        Retrieve molecules from PubChem in batch mode.

        This method queries the PubChem database to retrieve molecule information for multiple
        identifiers in a single batch request using the PubChem Power User Gateway (PUG).

        Args:
            original_identifiers (list[str]): A list of chemical identifiers to search for in PubChem.

            mode (str): The type of identifier. Supported modes include 'name', 'cas', 'formula',
            'smiles', 'inchi', and 'inchikey'.

        Returns:
            list[Optional[list[Molecule]]]: A list where each element corresponds to an input identifier.
            Each element is either a list of Molecule objects (if found) or None (if not found or invalid).
            Multiple Molecule objects may be returned for a single identifier if multiple matches are found.

        Raises:
            TypeError: If any of the identifiers is not a string.
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks parameters using the _check_parameters method.
            - It cleans identifiers, especially for 'name' mode, removing certain prefixes and suffixes.
            - The method uses PubChem's PUG XML API for batch requests.
            - It performs two main steps: CID search and information retrieval for found CIDs.
            - The search and retrieval are done in batches to handle large numbers of identifiers efficiently.
            - It extracts SMILES, synonyms, CAS numbers, and other relevant information from the API response.
            - The method uses resilient network requests to handle potential connection issues.
            - It includes a polling mechanism to wait for PubChem jobs to complete.
            - Results are processed from gzipped files returned by the PubChem API.
            - The method standardizes SMILES strings and creates Molecule objects with metadata.
            - API: https://pubchem.ncbi.nlm.nih.gov/docs/power-user-gateway
            - API: https://pubchem.ncbi.nlm.nih.gov/docs/identifier-exchange-service

        Example:
            >>> resolver = MoleculeResolver()
            >>> identifiers = ["ethanol", "acetone", "benzene"]
            >>> results = resolver.get_molecules_from_pubchem_batchmode(identifiers, mode="name")
            >>> for identifier, molecules in zip(identifiers, results):
            ...     if molecules:
            ...         print(f"Found {len(molecules)} molecule(s) for {identifier}")
            ...     else:
            ...         print(f"No molecules found for {identifier}")
        """

        self._check_parameters(
            identifiers=original_identifiers,
            modes=mode,
            services="pubchem",
            context="get_molecules_batch",
        )
        if not all([type(identifier) is str for identifier in original_identifiers]):
            raise TypeError("All identifiers must be strings.")

        def clean_identifier(identifier):
            if mode == "name":
                identifier = self.clean_chemical_name(
                    identifier, spell_out_greek_characters=True
                )

                if identifier.endswith(", (+-)-"):
                    identifier = "".join(identifier.split(", (+-)-")[:-1])
                if identifier.startswith("(+-)-"):
                    identifier = "".join(identifier.split("(+-)-")[1:])

                return identifier
            else:
                return identifier

        PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/pug/pug.cgi"
        pubchem_xml_mode = {
            "name": "synonyms",
            "cas": "synonyms",
            "formula": "synonyms",
            "smiles": "smiles",
            "inchi": "inchis",
            "inchikey": "inchi-keys",
        }

        def parse_request_id(request_text):
            matches = regex.findall(
                "PCT-Waiting_reqid>(.*)</PCT-Waiting_reqid", request_text
            )
            if len(matches) != 1:
                return None
            request_id = matches[0]
            return request_id

        def cid_search_request():
            query_Uids = []
            for cleaned_unique_identifier in cleaned_unique_identifiers:
                query_Uids.append(
                    f"<PCT-QueryUids_{pubchem_xml_mode[mode]}_E>{cleaned_unique_identifier}</PCT-QueryUids_{pubchem_xml_mode[mode]}_E>"
                )
            temp = "".join(query_Uids)
            root_query_Uids = f"<PCT-QueryUids_{pubchem_xml_mode[mode]}>{temp}</PCT-QueryUids_{pubchem_xml_mode[mode]}>"

            xml_template = f"""<?xml version="1.0"?>
                                <!DOCTYPE PCT-Data PUBLIC "-//NCBI//NCBI PCTools/EN" "NCBI_PCTools.dtd">
                                <PCT-Data>
                                <PCT-Data_input>
                                    <PCT-InputData>
                                    <PCT-InputData_query>
                                        <PCT-Query>
                                        <PCT-Query_type>
                                            <PCT-QueryType>
                                            <PCT-QueryType_id-exchange>
                                                <PCT-QueryIDExchange>
                                                <PCT-QueryIDExchange_input>
                                                    <PCT-QueryUids>
                                                    {root_query_Uids}
                                                    </PCT-QueryUids>
                                                </PCT-QueryIDExchange_input>
                                                <PCT-QueryIDExchange_operation-type value="same"/>
                                                <PCT-QueryIDExchange_output-type value="cid"/>
                                                <PCT-QueryIDExchange_output-method value="file-pair"/>
                                                <PCT-QueryIDExchange_compression value="gzip"/>
                                                </PCT-QueryIDExchange>
                                            </PCT-QueryType_id-exchange>
                                            </PCT-QueryType>
                                        </PCT-Query_type>
                                        </PCT-Query>
                                    </PCT-InputData_query>
                                    </PCT-InputData>
                                </PCT-Data_input>
                                </PCT-Data>"""

            request_id = None
            n_try = 0
            while request_id is None and n_try < 5:
                request_text = self._resilient_request(
                    PUBCHEM_URL,
                    {
                        "data": xml_template.encode("utf-8"),
                        "headers": {"Content-type": "application/xml; charset=utf-8"},
                    },
                    request_type="post",
                )

                if (
                    request_text is not None
                    and request_text.count("Result set is empty.") == 0
                    and request_text.count("server-error") == 0
                ):
                    request_id = parse_request_id(request_text)

                n_try += 1
                time.sleep(3)

            return request_id

        def info_request(cids_to_request, info_name):
            xml_for_cids_to_request = [
                f"<PCT-ID-List_uids_E>{cid}</PCT-ID-List_uids_E>"
                for cid in cids_to_request
            ]
            xml_template = f"""<?xml version="1.0"?>
                            <!DOCTYPE PCT-Data PUBLIC "-//NCBI//NCBI PCTools/EN" "NCBI_PCTools.dtd">
                            <PCT-Data>
                            <PCT-Data_input>
                                <PCT-InputData>
                                <PCT-InputData_query>
                                    <PCT-Query>
                                    <PCT-Query_type>
                                        <PCT-QueryType>
                                        <PCT-QueryType_id-exchange>
                                            <PCT-QueryIDExchange>
                                            <PCT-QueryIDExchange_input>
                                                <PCT-QueryUids>
                                                <PCT-QueryUids_ids>
                                                    <PCT-ID-List>
                                                    <PCT-ID-List_db>pccompound</PCT-ID-List_db>
                                                    <PCT-ID-List_uids>
                                                        {''.join(xml_for_cids_to_request)}
                                                    </PCT-ID-List_uids>
                                                    </PCT-ID-List>
                                                </PCT-QueryUids_ids>
                                                </PCT-QueryUids>
                                            </PCT-QueryIDExchange_input>
                                            <PCT-QueryIDExchange_operation-type value="same"/>
                                            <PCT-QueryIDExchange_output-type value="{info_name}"/>
                                            <PCT-QueryIDExchange_output-method value="file-pair"/>
                                            <PCT-QueryIDExchange_compression value="gzip"/>
                                            </PCT-QueryIDExchange>
                                        </PCT-QueryType_id-exchange>
                                        </PCT-QueryType>
                                    </PCT-Query_type>
                                    </PCT-Query>
                                </PCT-InputData_query>
                                </PCT-InputData>
                            </PCT-Data_input>
                            </PCT-Data>"""

            request_id = None
            n_try = 0
            while request_id is None or n_try < 5:
                request_text = self._resilient_request(
                    PUBCHEM_URL,
                    {
                        "data": xml_template.encode("utf-8"),
                        "headers": {"Content-type": "application/xml; charset=utf-8"},
                    },
                    request_type="post",
                )

                if (
                    request_text is not None
                    and request_text.count("Result set is empty.") == 0
                    and request_text.count("server-error") == 0
                ):
                    request_id = parse_request_id(request_text)

                n_try += 1
                time.sleep(3)

            return request_id

        def poll_request(_request_id):
            download_url = None
            poll_request_xml = f"""<?xml version="1.0"?>
                        <!DOCTYPE PCT-Data PUBLIC "-//NCBI//NCBI PCTools/EN" "http://pubchem.ncbi.nlm.nih.gov/pug/pug.dtd">
                        <PCT-Data>
                        <PCT-Data_input>
                            <PCT-InputData>
                            <PCT-InputData_request>
                                <PCT-Request>
                                <PCT-Request_reqid>{_request_id}</PCT-Request_reqid>
                                <PCT-Request_type value="status"/>
                                </PCT-Request>
                            </PCT-InputData_request>
                            </PCT-InputData>
                        </PCT-Data_input>
                        </PCT-Data>"""

            n_try = 0
            while True:
                poll_response = self._resilient_request(
                    PUBCHEM_URL,
                    {
                        "data": poll_request_xml.encode("utf-8"),
                        "headers": {
                            "Content-type": "application/xml; charset=utf-8",
                            "timeout": str(30),
                        },
                    },
                    request_type="post",
                )
                if poll_response:
                    matches = regex.findall(
                        "PCT-Download-URL_url>(.*)</PCT-Download-URL_url", poll_response
                    )

                    if matches:
                        if len(matches) != 1:
                            raise ValueError(f"Expected exactly 1 PubChem download URL, found {len(matches)}.")
                        download_url = matches[0]
                        if download_url.startswith("ftp://"):
                            download_url = "https" + download_url[3:]
                            break

                if n_try > 15:
                    break

                time.sleep(2)

            return download_url

        def get_results(download_url):
            found_results = {}
            n_try = 0
            while True:
                try:
                    with closing(urllib.request.urlopen(download_url)) as r:
                        zipped_content = gzip.GzipFile(fileobj=r)
                        content = zipped_content.read()
                        content_str = content.decode("utf-8")
                        results = content_str.split("\n")
                        found_results = [
                            result
                            for result in results
                            if result != "" and result != "Result set is empty."
                        ]
                        break
                except Exception as e:
                    if n_try > 5:
                        raise e
                    n_try += 1
                    time.sleep(5)

            return found_results

        with self.query_molecule_cache_batchmode(
            "pubchem", mode, original_identifiers, save_not_found=False
        ) as (
            original_identifiers_to_search,
            indices_of_identifiers_to_search,
            results,
        ):
            if len(original_identifiers_to_search) == 0:
                return results

            cleaned_identifiers = [
                clean_identifier(identifier)
                for identifier in original_identifiers_to_search
            ]  # cleaned identifiers
            cleaned_unique_identifiers = set(cleaned_identifiers)

            request_id = cid_search_request()

            if request_id is not None:
                download_url = poll_request(request_id)

                found_results_by_identifier = {}
                found_results_by_cid_identifier = {}
                found_results_by_cid = {}
                SMILES = {}
                CAS = {}

                results_with_name_errors = []
                for result in get_results(download_url):
                    cleaned_unique_identifier, cid = result.split("\t")

                    if cleaned_unique_identifier not in found_results_by_cid_identifier:
                        found_results_by_cid_identifier[cleaned_unique_identifier] = []

                    if cid != "":
                        found_results_by_cid_identifier[
                            cleaned_unique_identifier
                        ].append(int(cid))
                    else:
                        found_results_by_cid_identifier[
                            cleaned_unique_identifier
                        ].append(None)

                    if mode == "name":
                        if "#" in cleaned_unique_identifier:
                            results_with_name_errors.append(cleaned_unique_identifier)

                if results_with_name_errors:
                    temp = {}
                    for name_with_error in results_with_name_errors:
                        parts = name_with_error.split("#")
                        longest_part = max(parts, key=len)
                        candidates = [
                            v for v in cleaned_identifiers if longest_part in v
                        ]
                        temp[name_with_error] = candidates
                    print(
                        "The following identifiers have errors: {}".format(
                            ", ".join(temp)
                        )
                    )

                if len(found_results_by_cid_identifier) > 0:
                    for original_identifier, cleaned_identifier in zip(
                        original_identifiers_to_search, cleaned_identifiers, strict=True
                    ):
                        if cleaned_identifier in found_results_by_cid_identifier:
                            cids = found_results_by_cid_identifier[cleaned_identifier]
                            cids = [cid for cid in cids if cid is not None]
                            if len(cids) == 0:
                                found_results_by_identifier[original_identifier] = None
                            else:
                                cid = cids[
                                    0
                                ]  # first cid seems always to be the best match
                                found_results_by_identifier[original_identifier] = cid
                                found_results_by_cid[cid] = original_identifier

                    cids_to_request = found_results_by_cid.keys()

                    synonyms = {}
                    for cid in cids_to_request:
                        if cid not in synonyms:
                            synonyms[cid] = []
                            CAS[cid] = []

                        if mode == "name":
                            this_cid_requested_name = found_results_by_cid[cid]
                            synonyms[cid].append(this_cid_requested_name)

                    request_id = info_request(cids_to_request, "iupac")
                    download_url = poll_request(request_id)
                    iupac_results = get_results(download_url)
                    if not len(cids_to_request) <= len(iupac_results):
                        raise ValueError(f"PubChem returned {len(iupac_results)} IUPAC names for {len(cids_to_request)} requested CIDs.")

                    for result in iupac_results:
                        cid, iupac_name = result.split("\t")

                        if len(iupac_name) > 1:
                            synonyms[int(cid)].append(iupac_name)

                    request_id = info_request(cids_to_request, "synonyms")
                    download_url = poll_request(request_id)
                    synonym_results = get_results(download_url)

                    for result in synonym_results:
                        cid, synonym = result.split("\t")
                        synonyms[int(cid)].append(synonym)

                    request_id = info_request(cids_to_request, "smiles")
                    download_url = poll_request(request_id)
                    SMILES_results = get_results(download_url)
                    if not len(cids_to_request) <= len(SMILES_results):
                        raise ValueError(f"PubChem returned {len(SMILES_results)} SMILES for {len(cids_to_request)} requested CIDs.")

                    for result in SMILES_results:
                        cid, this_SMILES = result.split("\t")
                        SMILES[int(cid)] = this_SMILES

                for molecule_index, original_identifier in zip(
                    indices_of_identifiers_to_search,
                    original_identifiers_to_search,
                    strict=True,
                ):
                    cid = (
                        found_results_by_identifier[original_identifier]
                        if original_identifier in found_results_by_identifier
                        else None
                    )
                    if cid is not None:
                        results[molecule_index] = [
                            Molecule(
                                SMILES[cid],
                                self.filter_and_sort_synonyms(synonyms[cid]),
                                self.filter_and_sort_CAS(synonyms[cid]),
                                cid,
                                mode,
                                "pubchem",
                                identifier=original_identifier,
                            )
                        ]

            return results

    def get_molecule_from_pubchem(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from PubChem based on the provided identifier and mode.

        This method queries the PubChem database to retrieve molecule information using
        various types of chemical identifiers.

        Args:
            identifier (str): The chemical identifier to search for in PubChem.

            mode (str): The type of identifier. Supported modes include 'name', 'cas', 'formula',
            'smiles', 'inchi', and 'inchikey'.

            required_formula (Optional[str]): The expected molecular formula. Defaults to None.

            required_charge (Optional[int]): The expected molecular charge. Defaults to None.

            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and meets all requirements,
                                None otherwise.

        Raises:
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks a cache for previously retrieved molecules.
            - It uses the PubChem REST API to query the database.
            - For 'formula' mode, it retrieves multiple results and processes them individually.
            - The method extracts SMILES, synonyms, CAS numbers, and PubChem CID from the API response.
            - It standardizes SMILES strings and creates Molecule objects with metadata.
            - The results are filtered based on the required formula, charge, and structure type.
            - For 'formula' mode, if no results are found, it tries searching with the Hill formula.
            - The method uses resilient network requests to handle potential connection issues.
            - It includes special handling for different PubChem response formats and data structures.

        Example:
            >>> resolver = MoleculeResolver()
            >>> molecule = resolver.get_molecule_from_pubchem("ethanol", mode="name")
            >>> if molecule:
            ...     print(f"Found molecule: {molecule.get_SMILES()}")
            ... else:
            ...     print("No matching molecule found")
        """
        if required_formula is None:
            if mode == "formula":
                required_formula = identifier

        self._check_parameters(
            identifiers=identifier,
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            modes=mode,
            services="pubchem",
        )

        with self.query_molecule_cache("pubchem", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                SMILES = None
                synonyms = []
                CAS = []
                cid = None

                PUBCHEM_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
                pubchem_mode = mode
                if mode == "cas":
                    pubchem_mode = "name"

                # here we use rejected_status_codes = [400, 404] 400 means the request was not correctly formatted, but
                # we can rule this out and it is probably to the identifier causing some URL issues. Because of this it is rejected.
                accepted_status_codes = (
                    [200, 202] if pubchem_mode == "formula" else [200]
                )
                request_text = self._resilient_request(
                    f'{PUBCHEM_URL}{pubchem_mode}/json?{pubchem_mode}={urllib.parse.quote(identifier, safe="")}',
                    rejected_status_codes=[400, 404],
                    accepted_status_codes=accepted_status_codes,
                )

                accepted_results = []

                if request_text is not None:
                    temp = json.loads(request_text)

                    if pubchem_mode == "formula":
                        listkey = temp["Waiting"]["ListKey"]
                        cids_response_text = self._resilient_request(
                            f"{PUBCHEM_URL}listkey/{listkey}/cids/json",
                            rejected_status_codes=[400, 404],
                            accepted_status_codes=[200],
                            sleep_time=7,
                        )

                        if cids_response_text is not None:
                            cid_list = json.loads(cids_response_text)["IdentifierList"][
                                "CID"
                            ]

                            for cid_temp in cid_list:
                                cmp_temp = self.get_molecule_from_pubchem(
                                    str(cid_temp),
                                    "cid",
                                    required_formula,
                                    required_charge,
                                    required_structure_type,
                                )
                                if cmp_temp:
                                    cmp_temp.mode = mode
                                    accepted_results.append(cmp_temp)

                        if not accepted_results:
                            # if nothing was foung, try with the hill formula, as pubchem sometimes finds results using it
                            hill_formula = self.to_hill_formula(
                                self.formula_to_dictionary(identifier)
                            )
                            if identifier != hill_formula:
                                return self.get_molecule_from_pubchem(
                                    hill_formula,
                                    mode,
                                    required_formula,
                                    required_charge,
                                    required_structure_type,
                                )

                    else:

                        def get_prop_value(
                            _compound,
                            label,
                            name,
                            conversion_funtion,
                            all_names=False,
                            raise_error_if_not_found=True,
                        ):
                            props_found = [
                                prop["value"]
                                for prop in _compound["props"]
                                if prop["urn"]["label"] == label
                                and prop["urn"]["name"] == name
                            ]

                            if all_names:
                                return {
                                    prop["urn"]["name"]: conversion_funtion(
                                        prop["value"]["sval"]
                                    )
                                    for prop in _compound["props"]
                                    if prop["urn"]["label"] == label
                                }
                            else:
                                if len(props_found) == 0:
                                    if raise_error_if_not_found:
                                        raise ValueError(
                                            'No value found for property "'
                                            + label
                                            + '"'
                                        )
                                    else:
                                        return None
                                elif len(props_found) > 1:
                                    raise ValueError(
                                        'Too many values found for property "'
                                        + label
                                        + '"'
                                    )

                                prop_vals = list(props_found[0].values())

                                return conversion_funtion(prop_vals[0])

                        # for i in range(len(temp['PC_Compounds'])):
                        # first cid seems always to be the best match
                        compound = temp["PC_Compounds"][0]

                        if len(compound["id"]) == 0:
                            molecules.clear()
                            return

                        cid = compound["id"]["id"]["cid"]
                        SMILES = get_prop_value(
                            compound,
                            "SMILES",
                            "Isomeric",
                            str,
                            raise_error_if_not_found=False,
                        )
                        if not SMILES:
                            SMILES = get_prop_value(
                                compound,
                                "SMILES",
                                "Absolute",
                                str,
                                raise_error_if_not_found=False,
                            )
                        SMILES_from_InChI = self.InChI_to_SMILES(
                            get_prop_value(compound, "InChI", "Standard", str)
                        )

                        if self.check_SMILES(
                            SMILES,
                            required_formula,
                            required_charge,
                            required_structure_type,
                        ):
                            pass
                        elif self.check_SMILES(
                            SMILES_from_InChI,
                            required_formula,
                            required_charge,
                            required_structure_type,
                        ):
                            SMILES = SMILES_from_InChI
                        else:
                            molecules.clear()
                            return

                        synonym_response_text = self._resilient_request(
                            f"{PUBCHEM_URL}cid/{cid}/synonyms/TXT"
                        )
                        if synonym_response_text is None:
                            temp_synonyms = []
                        else:
                            temp_synonyms = synonym_response_text.split("\n")
                        IUPAC_names = get_prop_value(
                            compound, "IUPAC Name", "Preferred", str, all_names=True
                        )

                        if "Preferred" in IUPAC_names:
                            temp_synonyms.insert(0, IUPAC_names["Preferred"])
                        elif "CAS-like Style" in IUPAC_names:
                            temp_synonyms.insert(0, IUPAC_names["CAS-like Style"])
                        elif "Systematic" in IUPAC_names:
                            temp_synonyms.insert(0, IUPAC_names["Systematic"])
                        elif "Traditional" in IUPAC_names:
                            temp_synonyms.insert(0, IUPAC_names["Traditional"])

                        CAS = self.filter_and_sort_CAS(temp_synonyms)
                        synonyms = self.filter_and_sort_synonyms(temp_synonyms)

                        molecules.append(
                            Molecule(SMILES, synonyms, CAS, cid, mode, "pubchem")
                        )

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def get_molecule_from_CAS_registry(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from CAS Registry based on the provided identifier and mode.

        This method queries the CAS (Chemical Abstracts Service) Registry to retrieve
        molecule information using various types of chemical identifiers.

        Args:
            identifier (str): The chemical identifier to search for in CAS Registry.

            mode (str): The type of identifier. Supported modes include 'name', 'cas', 'formula',
            'smiles', 'inchi', and 'inchikey'.

            required_formula (Optional[str]): The expected molecular formula. Defaults to None.
            required_charge (Optional[int]): The expected molecular charge. Defaults to None.

            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and meets all requirements,
            None otherwise.

        Raises:
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks a cache for previously retrieved molecules.
            - It uses the CAS Common Chemistry API to query the database.
            - The search is performed in two steps: first a general search, then a detailed lookup.
            - It extracts SMILES, synonyms, CAS numbers, and InChI from the API response.
            - The method standardizes SMILES strings and creates Molecule objects with metadata.
            - Results are filtered based on the required formula, charge, and structure type.
            - For 'smiles' mode, it performs additional checks to ensure the returned structure matches the input.
            - If no results are found for 'smiles' mode, it attempts to search using the InChI representation.
            - The method uses resilient network requests to handle potential connection issues.
            - Rejected status codes (403, 404) are handled gracefully.

        Example:
            >>> resolver = MoleculeResolver()
            >>> molecule = resolver.get_molecule_from_CAS_registry("64-17-5", mode="cas")
            >>> if molecule:
            ...     print(f"Found molecule: {molecule.get_SMILES()}")
            ... else:
            ...     print("No matching molecule found")

        """
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            modes=mode,
            services="cas_registry",
        )

        with self.query_molecule_cache("cas_registry", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                valid_token_found = isinstance(
                    self.available_service_API_keys["cas_registry"], str
                ) and self.cas_registry_API_token_regex_compiled.match(
                    self.available_service_API_keys["cas_registry"]
                )

                if not valid_token_found:
                    if (
                        "cas_registry_API_token_missing"
                        not in self._message_slugs_shown
                    ):
                        self._message_slugs_shown.append(
                            "cas_registry_API_token_missing"
                        )
                        warnings.warn(
                            "cas_registry requires a valid API token to allow search. After registering please insert the token in the corresponding variable when initializing the class instance."
                        )

                    return None

                # API keys are only accepted on the direct-api endpoint and only
                # together with the x-origin header.
                CAS_URL = "https://commonchemistry.cas.org/direct-api/"
                CAS_headers = {
                    "X-API-KEY": self.available_service_API_keys["cas_registry"],
                    "x-origin": "https://commonchemistry.cas.org/api-overview",
                    "accept": "application/json",
                }
                SMILES = None
                synonyms = []
                CAS = []
                mode_used = mode

                search_response_text = self._resilient_request(
                    f'{CAS_URL}search?q={urllib.parse.quote(identifier, safe="")}',
                    {"headers": CAS_headers},
                    accepted_status_codes=[200, 401, 403],
                    rejected_status_codes=[],
                )

                if search_response_text is not None:
                    results = json.loads(search_response_text)
                    if "message" in results:
                        raise ValueError(
                            f'The API token given for cas_registry is not valid: {results["message"]}'
                        )

                    results = results["results"]

                    for result in results:
                        CAS = result["rn"]
                        detail_response_text = self._resilient_request(
                            f"{CAS_URL}detail?cas_rn={urllib.parse.quote(CAS)}",
                            {"headers": CAS_headers},
                            rejected_status_codes=[],
                        )
                        if detail_response_text is not None:
                            details = json.loads(detail_response_text)

                            synonyms = []
                            if "name" in details:
                                synonyms.append(details["name"])
                            synonyms.extend(details["synonyms"])

                            # "smile" is empty for many molecules without stereo
                            # information, "canonicalSmile" is then still given
                            SMILES = details["smile"] or details.get("canonicalSmile", "")

                            # sometimes the cas registry gives back wrong aromaticity results
                            # when searching by SMILES, this is to filter out most of them
                            # ensuring that at least non-isomeric SMILES are the same:
                            if mode == "smiles":
                                if not self.are_SMILES_equal(
                                    SMILES, identifier, differentiate_isomers=False
                                ):
                                    continue

                            inchi = details["inchi"]

                            if self.check_SMILES(
                                SMILES,
                                required_formula,
                                required_charge,
                                required_structure_type,
                            ):
                                molecules.append(
                                    Molecule(
                                        SMILES,
                                        self.filter_and_sort_synonyms(synonyms),
                                        [CAS],
                                        None,
                                        mode_used,
                                        "cas_registry",
                                    )
                                )
                            elif inchi != "":
                                SMILES_from_InChI = self.InChI_to_SMILES(inchi)
                                if self.check_SMILES(
                                    SMILES_from_InChI,
                                    required_formula,
                                    required_charge,
                                    required_structure_type,
                                ):
                                    molecules.append(
                                        Molecule(
                                            SMILES_from_InChI,
                                            self.filter_and_sort_synonyms(synonyms),
                                            [CAS],
                                            None,
                                            mode_used,
                                            "cas_registry",
                                        )
                                    )

                # the search by SMILES on the CAS common chemistry service is not doing any kind of canonicalization
                # prior to searching, so in a lot of cases it does not deliver a result even though the molecule is
                # in the database, the service however does not suffer from this issue when searching by InChI
                if mode == "smiles" and len(molecules) == 0:
                    inchi = self.SMILES_to_InChI(self.standardize_SMILES(identifier))
                    cmp = self.get_molecule_from_CAS_registry(
                        inchi,
                        "inchi",
                        required_formula,
                        required_charge,
                        required_structure_type,
                    )
                    if cmp is not None:
                        if self.are_SMILES_equal(
                            cmp.SMILES, identifier, differentiate_isomers=False
                        ):
                            cmp.mode = mode
                            molecules.append(cmp)

        return self.filter_and_combine_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

    def _match_SRS_results_to_identifiers(
        self, identifiers: list[str], mode: str, results: list[dict]
    ) -> dict[str, list[tuple]]:
        """
        Match SRS (Substance Registry Services) results to input identifiers.

        This method processes the results from an SRS query and matches them to the
        original input identifiers, organizing the data for easy retrieval.

        Args:
            identifiers (list[str]): A list of chemical identifiers used in the original query.
            mode (str): The type of identifier used. Supported modes are 'cas' and 'name'.
            results (list[dict]): A list of dictionaries containing the SRS query results.

        Returns:
            dict[str, list[tuple]]: A dictionary where keys are the original identifiers and values
            are lists of tuples. Each tuple contains information about a matched molecule:
            (SMILES, primary_names, synonyms, CAS numbers, ITN, all_synonyms_lower).

        Raises:
            RuntimeError: If an ITN (Internal Tracking Number) is encountered more than once in the results.

        Notes:
            - The method processes each result, extracting relevant information such as names, CAS numbers, and SMILES.
            - It organizes the data into several dictionaries for efficient lookup:

                - infos_by_ITN: Stores all information for each ITN.
                - ITNs_by_primary_name: Maps primary names to their corresponding ITNs.
                - ITNs_by_synonym: Maps synonyms to their corresponding ITNs.
                - ITNs_by_all_names: Maps all names (primary and synonyms) to their corresponding ITNs.
                - ITNs_by_CAS: Maps CAS numbers to their corresponding ITNs.
            - The method attempts to standardize SMILES notations and convert InChI to SMILES if necessary.
            - It implements a matching algorithm that tries to find the best match for each input identifier.
            - The matching process is iterative and attempts to resolve ambiguities when multiple matches are found.
            - It uses various strategies to determine the best match, including checking for unique matches,
              comparing SMILES, and counting synonym occurrences.

        Example:
            >>> resolver = MoleculeResolver()
            >>> identifiers = ["50-00-0", "ethanol"]
            >>> mode = "name"
            >>> results = [...]  # SRS query results
            >>> matched = resolver._match_SRS_results_to_identifiers(identifiers, mode, results)
            >>> for identifier, matches in matched.items():
            ...     print(f"Matches for {identifier}: {len(matches)}")
        """
        infos_by_ITN = {}
        ITNs_by_primary_name = {}
        ITNs_by_synonym = {}
        ITNs_by_all_names = {}
        ITNs_by_CAS = {}
        for result in results:
            primary_names = []
            epaName = result["epaName"]
            if epaName:
                primary_names.append(epaName.strip())
            iupacName = result["iupacName"]
            if iupacName:
                primary_names.append(iupacName.strip())
            systematicName = result["systematicName"]
            if systematicName:
                primary_names.append(systematicName.strip())

            CAS = []
            if "currentCasNumber" in result:
                if result["currentCasNumber"]:
                    CAS.append(result["currentCasNumber"].strip())

            synonyms = []
            if "synonyms" in result:
                synonyms.extend(
                    [
                        synonym["synonymName"].strip()
                        for synonym in result["synonyms"]
                        if synonym["synonymName"]
                    ]
                )

            ITN = result["internalTrackingNumber"]
            SMILES = result["smilesNotation"]

            if SMILES is None:
                if isinstance(result["inchiNotation"], str):
                    inchi = result["inchiNotation"]
                    if not inchi.lower().startswith("inchi="):
                        inchi = "InChI=" + inchi
                    SMILES = self.InChI_to_SMILES(inchi)

            if not SMILES:
                continue

            if ITN in infos_by_ITN:
                raise RuntimeError(
                    "ITN already exists in infos_by_ITN, ITNs are expected to be returned only once."
                )

            all_synonyms_lower = []
            for name in primary_names:
                nl = name.lower()
                all_synonyms_lower.append(nl)
                if nl not in ITNs_by_primary_name:
                    ITNs_by_primary_name[nl] = []

                if ITN not in ITNs_by_primary_name[nl]:
                    ITNs_by_primary_name[nl].append(ITN)

                if nl not in ITNs_by_all_names:
                    ITNs_by_all_names[nl] = []

                if ITN not in ITNs_by_all_names[nl]:
                    ITNs_by_all_names[nl].append(ITN)

            for name in synonyms:
                nl = name.lower()
                all_synonyms_lower.append(nl)
                if nl not in ITNs_by_synonym:
                    ITNs_by_synonym[nl] = []

                if ITN not in ITNs_by_synonym[nl]:
                    ITNs_by_synonym[nl].append(ITN)

                if nl not in ITNs_by_all_names:
                    ITNs_by_all_names[nl] = []

                if ITN not in ITNs_by_all_names[nl]:
                    ITNs_by_all_names[nl].append(ITN)

            for CAS_ in CAS:
                if CAS_:
                    if CAS_ not in ITNs_by_CAS:
                        ITNs_by_CAS[CAS_] = []

                    if ITN not in ITNs_by_CAS[CAS_]:
                        ITNs_by_CAS[CAS_].append(ITN)

            infos_by_ITN[ITN] = (
                SMILES,
                primary_names,
                synonyms,
                CAS,
                ITN,
                all_synonyms_lower,
            )

        SRS_results_by_identifier = {}
        uniquely_matched_ITNs = {}

        last_SRS_results_by_identifier_length = -1
        i_iteration = 0
        max_iterations = len(results) * 2
        while len(SRS_results_by_identifier) != last_SRS_results_by_identifier_length:
            i_iteration += 1
            if i_iteration > max_iterations:
                break
            last_SRS_results_by_identifier_length = len(SRS_results_by_identifier)
            for identifier in identifiers:
                il = identifier.lower()
                if identifier not in SRS_results_by_identifier:
                    ITNs_for_this_identifier = []
                    if mode == "cas":
                        if identifier in ITNs_by_CAS:
                            ITNs_for_this_identifier = ITNs_by_CAS[identifier]

                    elif mode == "name":
                        if il in ITNs_by_primary_name:
                            ITNs_for_this_identifier = ITNs_by_primary_name[il]
                        elif il in ITNs_by_synonym:
                            ITNs_for_this_identifier = ITNs_by_synonym[il]

                    best_ITNs = None

                    if ITNs_for_this_identifier:
                        if len(ITNs_for_this_identifier) == 1:
                            best_ITNs = ITNs_for_this_identifier
                        else:
                            temptative_ITNs = set(ITNs_for_this_identifier) - set(
                                uniquely_matched_ITNs.values()
                            )
                            if len(temptative_ITNs) == 1:
                                best_ITNs = list(temptative_ITNs)
                            else:
                                unique_SMILES = set(
                                    [
                                        self.standardize_SMILES(infos_by_ITN[ITN][0])
                                        for ITN in temptative_ITNs
                                    ]
                                )
                                if len(unique_SMILES) == 1:
                                    # if same structure, use the one with the smallest ITN
                                    best_ITNs = [
                                        str(min([int(ITN) for ITN in temptative_ITNs]))
                                    ]
                                else:
                                    if len(temptative_ITNs) > 1:
                                        number_of_synonyms_found_in_ITN_info = []
                                        for ITN in temptative_ITNs:
                                            number_of_synonyms_found_in_ITN_info.extend(
                                                infos_by_ITN[ITN][5].count(il) * [ITN]
                                            )

                                        most_common = collections.Counter(
                                            number_of_synonyms_found_in_ITN_info
                                        ).most_common(2)
                                        if most_common[0][1] > most_common[1][1]:
                                            best_ITNs = [most_common[0][0]]

                    if best_ITNs:
                        if len(best_ITNs) == 1:
                            uniquely_matched_ITNs[identifier] = best_ITNs[0]

                        SRS_results_by_identifier[identifier] = [
                            infos_by_ITN[ITN] for ITN in best_ITNs
                        ]

        return SRS_results_by_identifier

    def get_molecules_from_SRS_batchmode(
        self, identifiers: list[str], mode: str
    ) -> list[Optional[list[Molecule]]]:
        """
        Retrieve molecules from SRS (Substance Registry Services) in batch mode.

        This method queries the EPA's Substance Registry Services to retrieve molecule
        information for multiple identifiers in a single batch request.

        Args:
            identifiers (list[str]): A list of chemical identifiers to search for in SRS.

            mode (str): The type of identifier. Supported modes are determined by the
            _check_parameters method, typically including 'name' and 'cas'.

        Returns:
            list[Optional[list[Molecule]]]: A list where each element corresponds to an input
            identifier. Each element is either a list of Molecule objects (if found) or
            None (if not found or invalid).

        Raises:
            TypeError: If any of the identifiers is not a string.
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks a cache for previously retrieved molecules.
            - It uses the SRS REST API to query the database.
            - The search is performed in batches to handle large numbers of identifiers efficiently.
            - It extracts SMILES, synonyms, CAS numbers, and other relevant information from the API response.
            - The method uses resilient network requests to handle potential connection issues.
            - Results are processed and matched to the original identifiers using the _match_SRS_results_to_identifiers method.
            - The SRS API has a limit on URL length, so the method splits large batches into smaller chunks.
            - Synonyms are filtered and sorted before being added to the Molecule objects.
            - API: https://www.postman.com/api-evangelist/workspace/environmental-protection-agency-epa/collection/35240-6b84cc71-ce77-48b8-babd-323eb8d670bd
            - new API; https://cdxappstest.epacdx.net/oms-substance-registry-services/swagger-ui/

        Example:
            >>> resolver = MoleculeResolver()
            >>> identifiers = ["50-00-0", "64-17-5", "71-43-2"]
            >>> molecules = resolver.get_molecules_from_SRS_batchmode(identifiers, mode="cas")
            >>> for identifier, molecule in zip(identifiers, molecules):
            ...     if molecule:
            ...         print(f"Found molecule for {identifier}: {molecule[0].get_SMILES()}")
            ...     else:
            ...         print(f"No molecule found for {identifier}")
        """

        self._check_parameters(
            identifiers=identifiers,
            modes=mode,
            services="srs",
            context="get_molecules_batch",
        )
        if not all([type(identifier) is str for identifier in identifiers]):
            raise TypeError("All identifiers must be strings.")

        with self.query_molecule_cache_batchmode(
            "srs", mode, identifiers, save_not_found=False
        ) as (identifiers_to_search, indices_of_identifiers_to_search, results):
            if len(identifiers_to_search) == 0:
                return results

            SRS_URL = "https://cdxappstest.epacdx.net/oms-substance-registry-services/rest-api/substances"
            chunks_identifiers = []
            chunks_identifer_indices = []
            this_chunk_identifiers = []
            this_chunk_identifier_indices = []
            for identifier_index, identifier in zip(
                indices_of_identifiers_to_search, identifiers_to_search, strict=True
            ):
                this_chunk_identifiers.append(identifier)
                this_chunk_identifier_indices.append(identifier_index)
                if (
                    len(
                        f'{SRS_URL}/{mode}?{mode}List={urllib.parse.quote("|".join(this_chunk_identifiers))}&qualifier=exact'
                    )
                    >= 2000
                ):
                    chunks_identifiers.append(this_chunk_identifiers)
                    chunks_identifer_indices.append(this_chunk_identifier_indices)
                    this_chunk_identifiers = []
                    this_chunk_identifier_indices = []

            if this_chunk_identifiers:
                chunks_identifiers.append(this_chunk_identifiers)
                chunks_identifer_indices.append(this_chunk_identifier_indices)

            for chunk_identifier_indices, chunk_identifiers in zip(
                chunks_identifer_indices, chunks_identifiers, strict=True
            ):
                search_response_text = self._resilient_request(
                    f'{SRS_URL}/{mode}?{mode}List={urllib.parse.quote("|".join(chunk_identifiers))}&qualifier=exact',
                    rejected_status_codes=[404, 500],
                    kwargs={"timeout": 60},
                )

                if search_response_text is not None:
                    infos_by_identifier = self._match_SRS_results_to_identifiers(
                        chunk_identifiers,
                        mode,
                        json.loads(search_response_text),
                    )

                    for molecule_index, identifier in zip(
                        chunk_identifier_indices, chunk_identifiers, strict=True
                    ):
                        if identifier in infos_by_identifier:
                            this_molecules = []
                            for (
                                SMILES,
                                primary_names,
                                synonyms,
                                CAS,
                                ITN,
                                _,
                            ) in infos_by_identifier[identifier]:
                                temp_synonyms = self.filter_and_sort_synonyms(
                                    primary_names + synonyms
                                )
                                this_molecules.append(
                                    Molecule(
                                        SMILES,
                                        temp_synonyms,
                                        CAS,
                                        ITN,
                                        mode,
                                        "srs",
                                        identifier=identifier,
                                    )
                                )

                            results[molecule_index] = this_molecules

            return results

    def get_molecule_from_SRS(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from SRS (Substance Registry Services) based on the provided identifier and mode.

        This method queries the EPA's Substance Registry Services to retrieve molecule
        information using various types of chemical identifiers.

        Args:
            identifier (str): The chemical identifier to search for in SRS.

            mode (str): The type of identifier. Supported modes are determined by the
            _check_parameters method, typically including 'name' and 'cas'.

            required_formula (Optional[str]): The expected molecular formula. Defaults to None.

            required_charge (Optional[int]): The expected molecular charge. Defaults to None.

            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and meets all requirements,
            None otherwise.

        Raises:
            ValueError: If the input parameters fail validation in the _check_parameters method.
            RuntimeError: If more than one molecule is found for the given identifier.

        Notes:
            - The method first checks parameters using the _check_parameters method.
            - It then checks a cache for previously retrieved molecules.
            - The method uses the SRS REST API to query the database.
            - It constructs the API URL based on the mode and identifier.
            - The query uses resilient network requests to handle potential connection issues.
            - If a result is found, it processes the JSON response to extract relevant information.
            - The method extracts SMILES, primary names, synonyms, CAS numbers, and ITN (Internal Tracking Number).
            - It filters and sorts synonyms before creating the Molecule object.
            - The SMILES is checked against required formula, charge, and structure type if specified.
            - Only one molecule is returned; if multiple are found, it raises a RuntimeError.

        Example:
            >>> resolver = MoleculeResolver()
            >>> molecule = resolver.get_molecule_from_SRS("50-00-0", mode="cas")
            >>> if molecule:
            ...     print(f"Found molecule: {molecule.get_SMILES()}")
            ... else:
            ...     print("No matching molecule found")
        """
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="srs",
            modes=mode,
        )

        with self.query_molecule_cache("srs", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                SRS_URL = "https://cdxappstest.epacdx.net/oms-substance-registry-services/rest-api/substance"
                search_response_text = self._resilient_request(
                    f'{SRS_URL}/{mode}/{urllib.parse.quote(identifier, safe="")}',
                    rejected_status_codes=[400, 404, 500],
                    kwargs={"timeout": 10},
                )

                if search_response_text is not None:
                    results = json.loads(search_response_text)
                    infos_by_identifier = self._match_SRS_results_to_identifiers(
                        [identifier], mode, results
                    )

                    if identifier in infos_by_identifier:
                        if len(infos_by_identifier[identifier]) != 1:
                            raise RuntimeError(
                                "More than one molecule found for the given identifier."
                            )
                        (
                            SMILES,
                            primary_names,
                            synonyms,
                            CAS,
                            ITN,
                            _,
                        ) = infos_by_identifier[identifier][0]
                        synonyms = self.filter_and_sort_synonyms(
                            primary_names + synonyms
                        )
                        if self.check_SMILES(
                            SMILES,
                            required_formula,
                            required_charge,
                            required_structure_type,
                        ):
                            molecules.append(
                                Molecule(
                                    SMILES,
                                    synonyms,
                                    CAS,
                                    ITN,
                                    mode,
                                    "srs",
                                    identifier=identifier,
                                )
                            )

        return self.filter_and_combine_molecules(
            molecules, required_formula, required_charge, required_structure_type
        )

    @cache
    def _get_info_from_CIR(
        self,
        structure_identifier: str,
        representation: str,
        resolvers_to_use: tuple[str],
        expected_number_of_results: Optional[int] = None,
    ) -> Optional[list[str]]:
        """
        Retrieve chemical information from the Chemical Identifier Resolver (CIR).

        This method queries the CIR API to obtain various representations of a chemical structure.

        Args:
            structure_identifier (str): The chemical identifier to search for.
            representation (str): The desired representation of the chemical (e.g., 'smiles', 'iupac_name').
            resolvers_to_use (tuple[str]): A tuple of resolver names to use in the query.
            expected_number_of_results (Optional[int]): The expected number of results.
            Defaults to None.

        Returns:
            Optional[list[str]]: A list of strings containing the requested chemical information,
            or None if the query fails or no results are found.

        Raises:
            RuntimeError: If the number of results doesn't match the expected number.
            requests.exceptions.ConnectionError: If there's a connection error during the API request.

        Notes:
            - This method is cached to improve performance for repeated queries.
            - It uses a resilient request mechanism to handle potential network issues.
            - If CIR is down, it sets a flag to avoid further attempts in the same session.
            - There's a 1-second delay between requests to avoid overwhelming the CIR server.
            - The method can handle connection reset errors by reinitializing the session.
            - API: https://cactus.nci.nih.gov/chemical/structure_documentation
            - API: https://search.r-project.org/CRAN/refm<ans/webchem/html/cir_query.html
            - API: https://github.com/mcs07/CIRpy

        Example:
            >>> resolver = MoleculeResolver()
            >>> smiles = resolver._get_info_from_CIR("ethanol", "smiles", ("name",))
            >>> print(smiles)
        """

        if "CIR_is_down" in self._message_slugs_shown:
            return None

        CIR_URL = "https://cactus.nci.nih.gov/chemical/structure/"
        # info can be e.g. smiles, iupac_name
        try:
            resolvers_to_use_info = ""
            if resolvers_to_use:
                resolvers_to_use_info = f'?resolver={",".join(resolvers_to_use)}'
            # unfortunately it is not documented that using a text only response instead of xml
            # leads to an internal server error if the identifier is not found
            # calling it with an xml request  gets rid of almost all problems with CIR
            # also leading to less banning due to not causing these issues
            response_text = self._resilient_request(
                f"{CIR_URL}{urllib.parse.quote(structure_identifier)}/{representation}/xml{resolvers_to_use_info}",
                rejected_status_codes=[404, 500],
            )
            if not response_text:
                return None

            root = xmltodict.parse(response_text)
            response_values = []
            if "data" in root["request"]:
                if isinstance(root["request"]["data"]["item"], dict):
                    root["request"]["data"]["item"] = [root["request"]["data"]["item"]]

                response_values = [
                    v["#text"].strip() for v in root["request"]["data"]["item"]
                ]

            if response_values:
                if expected_number_of_results is not None:
                    if len(response_values) != expected_number_of_results:
                        raise RuntimeError(
                            "More than one iupac_name was found. This was unexpected."
                        )
                return response_values
        except requests.exceptions.ConnectionError as e:
            # CIR closes the connection sometimes, so we reset the session and continue
            if "ConnectionResetError" in str(e):
                self._init_session()
                time.sleep(5)
                return self._get_info_from_CIR(
                    structure_identifier,
                    representation,
                    resolvers_to_use,
                    expected_number_of_results,
                )

            # I don't know why, but somtimes CIR is offline. This would make the module much slower as
            # it tries to connect multiple times anyway. Instead we give a warning and skip CIR.
            if "CIR_is_down" not in self._message_slugs_shown:
                self._message_slugs_shown.append("CIR_is_down")
                warnings.warn(
                    "CIR seems to be down, to continue working this instance of MoleculeResolver will skip CIR."
                )

        return None

    @cache
    def get_iupac_name_from_CIR(self, SMILES: str) -> Optional[str]:
        """
        Retrieve the IUPAC name for a given SMILES string using the Chemical Identifier Resolver (CIR).

        This method uses the CIR API to convert a SMILES representation of a molecule to its IUPAC name.

        Args:
            SMILES (str): The SMILES string representation of the molecule.

        Returns:
            Optional[str]: The IUPAC name of the molecule if found, or None if not found or in case of an error.

        Notes:
            - This method is cached to improve performance for repeated queries.
            - It internally uses the _get_info_from_CIR method to perform the API request.
            - The method specifically requests the 'iupac_name' representation and uses 'smiles' as the resolver.

        Example:
            >>> resolver = MoleculeResolver()
            >>> iupac_name = resolver.get_iupac_name_from_CIR("CCO")
            >>> print(iupac_name)
        """
        result = self._get_info_from_CIR(SMILES, "iupac_name", ("smiles",))
        return result[0] if result else None

    def get_molecule_from_CIR(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from Chemical Identifier Resolver (CIR) based on the provided identifier and mode.

        This method queries the CIR to retrieve molecule information using various types of chemical identifiers.

        Args:
            identifier (str): The chemical identifier to search for in CIR.
            mode (str): The type of identifier. Supported modes include 'formula', 'name', 'smiles', 'inchi', 'inchikey', and 'cas'.
            required_formula (Optional[str]): The expected molecular formula. Defaults to None.
            required_charge (Optional[int]): The expected molecular charge. Defaults to None.
            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and meets all requirements,
            None otherwise.

        Raises:
            ValueError: If the input parameters fail validation in the _check_parameters method.

        Notes:
            - The method first checks parameters using the _check_parameters method.
            - It then checks a cache for previously retrieved molecules.
            - The method uses different resolvers based on the input mode.
            - It retrieves SMILES representation from CIR using the _get_info_from_CIR method.
            - If a SMILES is found, it retrieves additional information like names and CAS numbers.
            - Synonyms and CAS numbers are filtered and sorted before being added to the Molecule object.
            - The resulting molecule is filtered based on the required formula, charge, and structure type if specified.

        Example:
            >>> resolver = MoleculeResolver()
            >>> molecule = resolver.get_molecule_from_CIR("ethanol", mode="name")
            >>> if molecule:
            ...     print(f"Found molecule: {molecule.get_SMILES()}")
            ... else:
            ...     print("No matching molecule found")
        """
        if required_formula is None:
            if mode == "formula":
                required_formula = identifier

        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="cir",
            modes=mode,
        )

        with self.query_molecule_cache("cir", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                resolvers_by_mode = {
                    "formula": None,
                    "name": ("name_by_cir",),
                    "smiles": ("smiles",),
                    "inchi": ("stdinchi",),
                    "inchikey": ("stdinchikey",),
                    "cas": ("cas_number", "name_by_cir"),
                }

                if mode == "smiles":
                    SMILES = [identifier]
                else:
                    SMILES = self._get_info_from_CIR(
                        identifier, "smiles", resolvers_by_mode[mode], 1
                    )

                if not SMILES:
                    return None
                else:
                    SMILES = SMILES[0]

                if SMILES:
                    CIR_names = self._get_info_from_CIR(
                        identifier, "names", resolvers_by_mode[mode]
                    )
                    if not CIR_names and mode == "smiles":
                        return None

                    synonyms = self.filter_and_sort_synonyms(
                        CIR_names if CIR_names else []
                    )
                    CAS = self.filter_and_sort_CAS(CIR_names if CIR_names else [])
                    molecules.append(
                        Molecule(SMILES, synonyms, CAS, mode=mode, service="cir")
                    )

        return self.filter_and_combine_molecules(
            molecules, required_formula, required_charge, required_structure_type
        )

    def get_molecule_from_NIST(
        self,
        identifier: str,
        mode: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Retrieve a molecule from NIST (National Institute of Standards and Technology) based on the provided identifier and mode.

        This method queries the NIST Chemistry WebBook to retrieve molecule information using various types of chemical identifiers.

        Args:
            identifier (str): The chemical identifier to search for in NIST.
            mode (str): The type of identifier. Supported modes include 'formula', 'name', 'cas', 'inchi', and 'smiles'.
            required_formula (Optional[str]): The expected molecular formula. Defaults to None.
            required_charge (Optional[int]): The expected molecular charge. Defaults to None.
            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and meets all requirements,
            None otherwise.

        Raises:
            ValueError: If the input parameters fail validation in the _check_parameters method.
            RuntimeError: If the webpage format has changed and cannot be parsed.

        Notes:
            - The method first checks parameters using the _check_parameters method.
            - It then checks a cache for previously retrieved molecules.
            - For 'smiles' mode, it converts the SMILES to InChI before querying NIST.
            - The method uses web scraping techniques to extract information from the NIST Chemistry WebBook.
            - It handles different response formats, including search results and direct molecule pages.
            - The method extracts InChI, CAS numbers, names, and synonyms from the HTML content.
            - It converts InChI to SMILES using the InChI_to_SMILES method.
            - Synonyms and CAS numbers are filtered and sorted before being added to the Molecule object.
            - The resulting molecule is filtered based on the required formula, charge, and structure type if specified.
            - For search result pages, it recursively queries each result until a matching molecule is found.

        Example:
            >>> resolver = MoleculeResolver()
            >>> molecule = resolver.get_molecule_from_NIST("64-17-5", mode="cas")
            >>> if molecule:
            ...     print(f"Found molecule: {molecule.get_SMILES()}")
            ... else:
            ...     print("No matching molecule found")
        """
        if required_formula is None:
            if mode == "formula":
                required_formula = identifier

        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            services="nist",
            modes=mode,
        )

        with self.query_molecule_cache("nist", mode, identifier) as (
            entry_available,
            molecules,
        ):
            if not entry_available:
                nist_modes = {
                    "formula": "Formula",
                    "name": "Name",
                    "cas": "ID",
                    "inchi": "InChI",
                    "smiles": "InChI",
                }
                NIST_Webbook_ID_regex = (
                    r'<a\s+href\s*=\s*"/cgi/cbook\.cgi\?ID=(.\d+).*">'
                )

                mode_used = mode
                if mode == "smiles":
                    identifier = self.SMILES_to_InChI(
                        self.standardize_SMILES(identifier)
                    )

                response_text = self._resilient_request(
                    f'https://webbook.nist.gov/cgi/cbook.cgi?{urllib.parse.quote(nist_modes[mode])}={urllib.parse.quote(identifier, safe="")}'
                )

                def parse_molecule(temp_content):
                    items = self.parse_items_from_html(
                        temp_content,
                        None,
                        [
                            ("html", '<h1 id="Top">(.*?)</h1>', [1]),
                            ("html", NIST_Webbook_ID_regex, [0, 1]),
                            (
                                "text",
                                rf"InChI: ({self.InChI_regex_compiled.pattern[1:-1]})",
                                [0, 1],
                            ),
                            (
                                "text",
                                f"CAS Registry Number: {self.CAS_regex}",
                                [0, 1],
                            ),
                            (
                                "html",
                                r"<li>\s*<strong>\s*Other\s+names:\s*</strong>(.*?)<\/li>",
                                [0, 1],
                            ),
                        ],
                        [0, 1],
                    )
                    if len(items) == 0:
                        return
                    if len(items) != 1:
                        raise RuntimeError("The webpage probably changed the format.")
                    name, additional_informationm, inchi, CAS, synonyms = items[0]

                    if not inchi:
                        return

                    if not synonyms:
                        synonyms = ""

                    if CAS:
                        CAS = [CAS]
                    else:
                        CAS = []

                    synonyms = [
                        name.strip()
                        for name in html.unescape(synonyms).split(";")
                        if name.strip()
                    ]
                    synonyms.insert(0, name)
                    synonyms = self.filter_and_sort_synonyms(synonyms)
                    CAS = self.filter_and_sort_CAS(CAS)
                    SMILES = self.InChI_to_SMILES(inchi)

                    if self.check_SMILES(
                        SMILES,
                        required_formula,
                        required_charge,
                        required_structure_type,
                    ):
                        molecules.append(
                            Molecule(
                                SMILES,
                                synonyms,
                                CAS,
                                additional_informationm,
                                mode_used,
                                "nist",
                                1,
                                identifier,
                            )
                        )

                if response_text is not None:
                    relevant_response_text = self.normalize_html(response_text)
                    relevant_response_text = regex.findall(
                        r'<main id="main">(.*)</main>', relevant_response_text
                    )
                    if len(relevant_response_text) != 1:
                        raise RuntimeError("The format of the page might have changed.")
                    relevant_response_text = relevant_response_text[0].strip()

                    if (
                        not regex.search(
                            r"<h1>.*(Not Found|no)\s*</h1>", relevant_response_text
                        )
                        and not regex.search(
                            r"<h1>.*No Matching Names Found\s*</h1>",
                            relevant_response_text,
                        )
                        and not regex.search(
                            r"<h1>.*No Matching Species Found\s*</h1>",
                            relevant_response_text,
                        )
                        and "no matching entries" not in relevant_response_text
                    ):
                        if "Search Results" not in relevant_response_text:
                            parse_molecule(relevant_response_text)
                        else:
                            # check all search results using check_SMILES
                            ids = regex.findall(NIST_Webbook_ID_regex, response_text)

                            for id in ids:
                                temp_result = self.get_molecule_from_NIST(
                                    id,
                                    "cas",
                                    required_formula,
                                    required_charge,
                                    required_structure_type,
                                )
                                if temp_result is not None:
                                    temp_result.mode = mode_used
                                    molecules.append(temp_result)

        return self.filter_and_combine_molecules(
            molecules, required_formula, required_charge, required_structure_type
        )

    def find_salt_molecules_and_stoichometric_coefficients(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
        services_to_use: Optional[list[str]] = None,
        search_iupac_name: Optional[bool] = False,
        interactive: Optional[bool] = False,
        minimum_number_of_crosschecks: Optional[int] = 1,
        ignore_exceptions: Optional[bool] = False,
    ) -> tuple[list, list[int]]:
        """Finds salt molecules based on the provided identifiers and criteria.

        This method searches for salt molecules using the specified identifiers and optional parameters.
        It checks the structure type, charge, and other attributes to ensure accurate identification
        of salt compounds. If the search is unsuccessful, it attempts to derive information from
        synonyms or provided SMILES strings.

        Args:
            identifiers (list[str]): A list of identifiers for the salt to search for.

            modes (Optional[list[str]]): The modes of identification for the identifiers.
            Defaults to ['name'].

            required_formula (Optional[str]): A chemical formula that the molecules must match.
            Defaults to None, meaning no specific formula is required.

            required_charge (Optional[int]): The charge that the molecules must possess.
            Defaults to None, which sets the charge to 0.

            required_structure_type (Optional[str]): The required structure type
            (e.g., "salt"). Defaults to None, which defaults to "salt".

            services_to_use (Optional[list[str]]): Specific services to be used for
            retrieving data. Defaults to None, meaning all services are available.

            search_iupac_name (Optional[bool]): If True, attempts to search using the IUPAC name.
            Defaults to False.

            interactive (Optional[bool]): If True, allows for interactive user input if necessary.
            Defaults to False.

            minimum_number_of_crosschecks (Optional[int]): Minimum number of services
            to cross-check for validity. Defaults to 1.

            ignore_exceptions (Optional[bool]): If True, ignores exceptions that may occur during
            the search process. Defaults to False.

        Returns:
            tuple[list, list[int]]: A tuple containing:

                - A list of found molecules, where each molecule is represented as a tuple of
                  relevant information.
                - A list of stoichiometric coefficients corresponding to the found molecules.

        Raises:
            ValueError: If the provided SMILES does not represent a salt.
            NotImplementedError: If the functionality for salts with more than 2 ions is invoked.

        Example:
            >>> find_salt_molecules_and_stoichometric_coefficients(["NaCl", "sodium chloride"], modes=['name', 'name'], required_charge=0)
            ([salt_molecule, cation_molecule, anion_molecule], [...stoichiometric coefficients...])
        """
        (
            flattened_identifiers,
            flattened_modes,
            synonyms,
            CAS,
            given_SMILES,
        ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        CAS = list(CAS)

        if given_SMILES:
            if not self.check_structure_type(given_SMILES, "salt"):
                raise ValueError("The given SMILES is not a salt.")

        if required_charge is None:
            required_charge = 0

        if required_structure_type is None:
            required_structure_type = "salt"

        if minimum_number_of_crosschecks is None:
            minimum_number_of_crosschecks = 1

        salt_molecule = self.find_single_molecule_crosschecked(
            identifiers,
            modes=modes,
            required_formula=required_formula,
            required_charge=required_charge,
            required_structure_type=required_structure_type,
            services_to_use=services_to_use,
            search_iupac_name=search_iupac_name,
            minimum_number_of_crosschecks=minimum_number_of_crosschecks,
            ignore_exceptions=ignore_exceptions,
        )

        if not salt_molecule:
            salt_molecule = Molecule(
                given_SMILES,
                synonyms,
                CAS,
                "given identifiers: " + ", ".join(flattened_identifiers),
                ", ".join(flattened_modes),
                "automatic",
                1,
            )

            if interactive:
                salt_molecule = self.find_single_molecule(
                    identifiers,
                    modes=modes,
                    required_formula=required_formula,
                    required_charge=required_charge,
                    required_structure_type=required_structure_type,
                    services_to_use=[],
                    search_iupac_name=search_iupac_name,
                    interactive=interactive,
                    ignore_exceptions=ignore_exceptions,
                )

        all_molecules = []
        stoichometric_coefficients = []
        if salt_molecule:
            all_molecules.append(salt_molecule)
            stoichometric_coefficients.append(-1)
            SMILES = salt_molecule.SMILES

            ionic_SMILES_list = []
            if self.is_valid_SMILES(SMILES):
                if SMILES.count(".") > 0:
                    ionic_SMILES_list = SMILES.split(".")
                    ionic_SMILES_list = [
                        self.standardize_SMILES(smi) for smi in ionic_SMILES_list
                    ]
                    SMILES = ".".join(ionic_SMILES_list)
                    ionic_SMILES_set = set(ionic_SMILES_list)
                    if not len(ionic_SMILES_set) > 1:
                        raise ValueError("SMILES does not represent a salt")

                charge_sum = 0
                for ionic_SMILES in ionic_SMILES_set:

                    ionic_mol = self.get_from_SMILES(ionic_SMILES)
                    ionic_charge = Chem.rdmolops.GetFormalCharge(ionic_mol)

                    ionic_molecule = self.find_single_molecule_crosschecked(
                        ionic_SMILES,
                        modes="SMILES",
                        required_charge=ionic_charge,
                        required_structure_type="ion",
                        services_to_use=services_to_use,
                        search_iupac_name=search_iupac_name,
                        minimum_number_of_crosschecks=minimum_number_of_crosschecks,
                        ignore_exceptions=ignore_exceptions,
                    )

                    if not ionic_molecule:
                        ionic_molecule = Molecule(
                            ionic_SMILES,
                            [],
                            [],
                            "taken from salt SMILES",
                            "smiles",
                            "manual",
                            1,
                        )
                        if interactive:
                            ionic_molecule = self.find_single_molecule(
                                ionic_SMILES,
                                modes="SMILES",
                                required_charge=ionic_charge,
                                required_structure_type="ion",
                                services_to_use=[],
                                search_iupac_name=search_iupac_name,
                                interactive=interactive,
                                ignore_exceptions=ignore_exceptions,
                            )

                    if ionic_molecule:
                        stoichometric_coefficients.append(SMILES.count(ionic_SMILES))
                        charge_sum += stoichometric_coefficients[-1] * ionic_charge
                        all_molecules.append(ionic_molecule)

                if charge_sum != 0:
                    all_molecules = [salt_molecule]
                    stoichometric_coefficients = [-1]

        # not all molecules have been found
        if len(all_molecules) < 3:
            cation_molecule = None
            anion_molecule = None
            all_molecules = []
            if salt_molecule is not None:
                all_molecules.append(salt_molecule)
                stoichometric_coefficients = [-1]

            for synonym in synonyms:
                synonym_parts = synonym.split(" ")
                possible_cation_name = synonym_parts[0]

                cation_molecule = self.find_single_molecule_crosschecked(
                    possible_cation_name,
                    modes=["name"],
                    required_charge="positive",
                    required_structure_type="ion",
                    services_to_use=services_to_use,
                    search_iupac_name=search_iupac_name,
                    minimum_number_of_crosschecks=minimum_number_of_crosschecks,
                    ignore_exceptions=ignore_exceptions,
                )

                if not cation_molecule and interactive:
                    cation_molecule = self.find_single_molecule(
                        possible_cation_name,
                        modes=["name"],
                        required_charge="positive",
                        required_structure_type="ion",
                        services_to_use=[],
                        search_iupac_name=search_iupac_name,
                        interactive=interactive,
                        ignore_exceptions=ignore_exceptions,
                    )

                possible_anion_name = " ".join(synonym_parts[1:])

                anion_molecule = self.find_single_molecule_crosschecked(
                    possible_anion_name,
                    modes=["name"],
                    required_charge="negative",
                    required_structure_type="ion",
                    services_to_use=services_to_use,
                    search_iupac_name=search_iupac_name,
                    minimum_number_of_crosschecks=minimum_number_of_crosschecks,
                    ignore_exceptions=ignore_exceptions,
                )

                if not anion_molecule and interactive:
                    anion_molecule = self.find_single_molecule(
                        possible_anion_name,
                        modes=["name"],
                        required_charge="negative",
                        required_structure_type="ion",
                        services_to_use=[],
                        search_iupac_name=search_iupac_name,
                        interactive=interactive,
                        ignore_exceptions=ignore_exceptions,
                    )

                if cation_molecule and anion_molecule:
                    all_molecules.append(cation_molecule)
                    all_molecules.append(anion_molecule)

                if ionic_SMILES_list:
                    if len(all_molecules) == len(set(ionic_SMILES_list)):
                        break
                else:
                    if len(all_molecules) > 2:
                        break

            if len(all_molecules) > 2:
                if len(all_molecules) != 3:
                    raise NotImplementedError(
                        "Automatic searching for salts with more than 2 ions has not been implemented."
                    )

                cation_charge = Chem.rdmolops.GetFormalCharge(
                    self.get_from_SMILES(cation_molecule.SMILES)
                )
                anion_charge = Chem.rdmolops.GetFormalCharge(
                    self.get_from_SMILES(anion_molecule.SMILES)
                )

                if cation_charge >= abs(anion_charge):
                    if cation_charge % abs(anion_charge) == 0:
                        stoichometric_coefficients.append(1)
                        stoichometric_coefficients.append(
                            abs(int(cation_charge / anion_charge))
                        )
                    else:
                        stoichometric_coefficients.append(abs(anion_charge))
                        stoichometric_coefficients.append(abs(cation_charge))
                else:
                    if abs(anion_charge) % cation_charge == 0:
                        stoichometric_coefficients.append(
                            abs(int(anion_charge / cation_charge))
                        )
                        stoichometric_coefficients.append(1)
                    else:
                        stoichometric_coefficients.append(abs(anion_charge))
                        stoichometric_coefficients.append(abs(cation_charge))

                if stoichometric_coefficients[0] != -1:
                    temp_smiles = stoichometric_coefficients[1] * [cation_molecule[0]]
                    temp_smiles.extend(
                        stoichometric_coefficients[2] * [anion_molecule[0]]
                    )
                    salt_molecule = (
                        self.standardize_SMILES(".".join(temp_smiles)),
                        synonyms,
                        list(CAS),
                        "from consisting ions",
                        "smiles",
                        "automatic",
                        1,
                    )
                    all_molecules.insert(0, salt_molecule)
                    stoichometric_coefficients.insert(0, -1)

                if not salt_molecule.SMILES:
                    salt_SMILES_parts = []
                    for stoichometric_coefficient, molecule in zip(
                        stoichometric_coefficients, all_molecules
                    ):
                        if stoichometric_coefficient > 0:
                            salt_SMILES_parts.extend(
                                [molecule.SMILES] * stoichometric_coefficient
                            )

                    salt_molecule.SMILES = self.standardize_SMILES(
                        ".".join(salt_SMILES_parts)
                    )

        if len(all_molecules) < 3:
            stoichometric_coefficients = []

        return all_molecules, stoichometric_coefficients

    @staticmethod
    def _validate_resolution_mode(resolution_mode: ResolutionMode) -> None:
        """Validate the chosen resolution mode."""
        valid_modes = {"legacy", "consensus", "strict_isomer"}
        if resolution_mode not in valid_modes:
            raise ValueError(
                "resolution_mode can only be one of: 'legacy', 'consensus', 'strict_isomer'."
            )

    def _collect_opsin_isomer_matches(
        self,
        grouped_molecules: dict[str, list[Molecule]],
        candidate_smiles: list[str],
    ) -> dict[str, bool]:
        """Check whether candidate groups have at least one OPSIN-confirmed isomeric match."""
        matches = {smiles: False for smiles in candidate_smiles}
        for smiles in candidate_smiles:
            target_smiles = self.standardize_SMILES(smiles)
            names = set()
            for molecule in grouped_molecules[smiles]:
                names.update(molecule.synonyms)

            for name in names:
                opsin_candidate = self.get_molecule_from_OPSIN(name)
                if opsin_candidate is None:
                    continue
                opsin_smiles = self.standardize_SMILES(opsin_candidate.SMILES)
                if opsin_smiles == target_smiles:
                    matches[smiles] = True
                    break
        return matches

    def find_single_molecule(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
        services_to_use: Optional[list[str]] = None,
        search_iupac_name: Optional[bool] = False,
        interactive: Optional[bool] = False,
        ignore_exceptions: Optional[bool] = False,
        search_strategy: SearchStrategy = "first_hit",
        resolution_mode: ResolutionMode = "legacy",
    ) -> Optional[Molecule]:
        """Searches for a single molecule across multiple chemical databases and services.

        This method attempts to find a molecule based on the provided identifiers and modes,
        using various chemical databases and services. It returns the first matching molecule
        that satisfies all the specified requirements.

        Args:
            identifiers (list[str]): A list of identifiers for the molecule (e.g., names, formulas, CAS numbers).

            modes (Optional[list[str]]): A list of modes corresponding to each identifier. Defaults to ['name']

            required_formula (Optional[str]): The required molecular formula. Defaults to None.

            required_charge (Optional[int]): The required molecular charge. Defaults to None.

            required_structure_type (Optional[str]): The required structure type. Defaults to None.

            services_to_use (Optional[list[str]]): A list of services to use for the search.
            If None, all available services will be used. Defaults to None.

            search_iupac_name (Optional[bool]): Whether to search for IUPAC names. Defaults to False.

            interactive (Optional[bool]): Whether to run in interactive mode. Defaults to False.

            ignore_exceptions (Optional[bool]): Whether to ignore exceptions during the search. Defaults to False.

            search_strategy (str): Search strategy. "first_hit" keeps legacy behavior;
            "exhaustive" evaluates all identifier/service combinations;
            "all_matches" also keeps every match of each service (not only its best
            one), groups all of them by structure once and picks the structure
            supported by the most services.
            resolution_mode (str): Resolution mode. Included for API consistency and
            future expansion. Accepted values are "legacy", "consensus", "strict_isomer".

        Returns:
            Optional[Molecule]: A Molecule object if found, None otherwise.

        Raises:
            Various exceptions depending on the services used and error conditions encountered.

        Notes:
            This method searches through multiple chemical databases and services in a specific order.
            It stops and returns the first matching molecule that satisfies all the specified requirements.
            The search order and the exact behavior may depend on the available services and the provided parameters.
        """
        if services_to_use is None:
            services_to_use = self._available_services
        self._validate_resolution_mode(resolution_mode)

        (
            flattened_identifiers,
            flattened_modes,
            synonyms,
            CAS,
            given_SMILES,
        ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        flattened_identifier_mode_pairs = self._expand_identifier_mode_pairs(
            flattened_identifiers, flattened_modes, search_strategy
        )
        self._check_parameters(
            services=services_to_use,
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            context="find_single",
        )

        if required_formula is None and modes.count("formula") == 1:
            required_formula = identifiers[modes.index("formula")]

        SMILES = None
        additional_information = None
        mode_used = None
        identifier_used = None
        current_service = None
        exhaustive_candidates = []
        try:
            for service in services_to_use:
                current_service = service
                if search_strategy == "all_matches":
                    exhaustive_candidates.extend(
                        self._collect_all_matches(
                            service,
                            flattened_identifier_mode_pairs,
                            required_formula,
                            required_charge,
                            required_structure_type,
                        )
                    )
                elif search_strategy == "exhaustive":
                    for identifier, mode in flattened_identifier_mode_pairs:
                        adapter_result = self._resolve_identifier_with_adapter(
                            service,
                            identifier,
                            mode,
                            required_formula,
                            required_charge,
                            required_structure_type,
                        )
                        if adapter_result is None:
                            continue
                        resolved_candidate = self._service_result_to_exhaustive_candidate(
                            service, adapter_result
                        )
                        exhaustive_candidates.append(resolved_candidate)
                else:
                    adapter_result = self._resolve_service_with_adapter(
                        service,
                        flattened_identifiers,
                        flattened_modes,
                        required_formula,
                        required_charge,
                        required_structure_type,
                    )
                    if adapter_result is not None:
                        SMILES = adapter_result.molecule.SMILES
                        synonyms.extend(adapter_result.synonyms)
                        additional_information = adapter_result.additional_information
                        mode_used = adapter_result.mode_used
                        identifier_used = adapter_result.identifier_used
                        if service == "cas_registry":
                            CAS = adapter_result.cas
                        else:
                            CAS.update(adapter_result.cas)

                if search_strategy == "first_hit" and SMILES is not None:
                    break

            if search_strategy in ("exhaustive", "all_matches") and exhaustive_candidates:
                grouped_candidates = collections.defaultdict(list)
                first_index_by_group = {}
                for i, candidate in enumerate(exhaustive_candidates):
                    standardized = self.standardize_SMILES(candidate["SMILES"])
                    dedupe_key = (
                        standardized,
                        candidate["service"],
                        candidate["identifier_used"],
                    )
                    if any(dedupe_key == c["dedupe_key"] for c in grouped_candidates[standardized]):
                        continue
                    candidate["dedupe_key"] = dedupe_key
                    grouped_candidates[standardized].append(candidate)
                    if standardized not in first_index_by_group:
                        first_index_by_group[standardized] = i

                def support(smi: str) -> int:
                    group = grouped_candidates[smi]
                    if search_strategy == "all_matches":
                        # services agreeing, so one service listing a structure
                        # under several identifiers does not count twice
                        return len({c["service"] for c in group})
                    return len(group)

                def best_provider_rank(smi: str) -> int:
                    return min(c.get("provider_rank", 0) for c in grouped_candidates[smi])

                best_group_smiles = sorted(
                    grouped_candidates,
                    key=lambda smi: (
                        support(smi),
                        -best_provider_rank(smi),
                        -first_index_by_group[smi],
                        len(smi),
                        smi,
                    ),
                    reverse=True,
                )[0]
                best_group = grouped_candidates[best_group_smiles]
                chosen_candidate = best_group[0]

                SMILES = chosen_candidate["SMILES"]
                additional_information = chosen_candidate["additional_information"]
                mode_used = chosen_candidate["mode_used"]
                identifier_used = chosen_candidate["identifier_used"]
                current_service = chosen_candidate["service"]

                synonyms = []
                CAS = set()
                authoritative_cas = None
                for candidate in best_group:
                    synonyms.extend(candidate["synonyms"])
                    if candidate["cas_is_authoritative"]:
                        authoritative_cas = set(candidate["CAS"])
                    else:
                        CAS.update(candidate["CAS"])
                if authoritative_cas is not None:
                    CAS = authoritative_cas

            if SMILES is None:
                if given_SMILES is not None:
                    if self.check_SMILES(
                        given_SMILES,
                        required_formula,
                        required_charge,
                        required_structure_type,
                    ):
                        SMILES = given_SMILES
                        additional_information = "given SMILES"
                        mode_used = "smiles"
                        if synonyms is None or len(synonyms) == 0:
                            search_iupac_name = True

            if SMILES is None:
                if len(synonyms) > 0 and required_charge is not None:
                    # if searching for an ion
                    # search for salts in pubchem and extract the single ions, take the one found most often
                    if required_charge != "zero" and required_charge != 0:
                        for identifier, mode in flattened_identifier_mode_pairs:
                            molecules = (
                                self.get_molecule_for_ion_from_partial_pubchem_search(
                                    identifier, required_formula, required_charge
                                )
                            )
                            if molecules is not None:
                                if len(molecules) > 0:
                                    mode_used = mode
                                    identifier_used = identifier
                                    current_service = "pubchem"
                                    additional_information = "get_molecule_for_ion_from_partial_pubchem_search"
                                    SMILES = molecules[0][
                                        0
                                    ].SMILES  # get most likely candidate
                                    break

            if interactive and SMILES is None:
                return self.find_single_molecule_interactively(
                    identifiers,
                    modes,
                    required_formula=required_formula,
                    required_charge=required_charge,
                )

            if SMILES is not None:
                # keep first synonym
                kept_synonyms = []
                if len(synonyms) > 0:
                    kept_synonyms = [synonyms.pop(0)]

                if search_iupac_name:
                    # add iupac name if available
                    iupac_name = self.get_iupac_name_from_CIR(SMILES)

                    if iupac_name is not None:
                        if not isinstance(iupac_name, list):
                            iupac_name = [iupac_name]
                        kept_synonyms.extend(iupac_name)

                # add rest of names
                if len(synonyms) > 0:
                    kept_synonyms.extend(synonyms)

                kept_synonyms = self.filter_and_sort_synonyms(kept_synonyms)

                if len(kept_synonyms) == 0:
                    if interactive:
                        manual_name = ""
                        print("Could not infere name for following SMILES: " + SMILES)
                        while len(manual_name) < 3:
                            manual_name = input("please input manually:")
                            manual_name = manual_name.strip()

                        kept_synonyms = [manual_name]

                synonyms = kept_synonyms
        except Exception:
            if ignore_exceptions:
                print()
                print("Error with searching for", identifiers, "on", current_service)
                print(traceback.format_exc())
                print()
                return None
            else:
                raise

        if len(synonyms) == 0 or SMILES is None:
            return None

        SMILES = self.standardize_SMILES(SMILES)

        return Molecule(
            SMILES,
            synonyms,
            list(CAS),
            additional_information,
            mode_used,
            current_service,
            1,
            identifier_used,
        )

    def find_single_molecule_interactively(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """Interactively searches for a single molecule based on user input.

        This method prompts the user to input various identifiers for a molecule and
        attempts to find a matching molecule that satisfies all specified requirements.
        It allows for iterative refinement of the search based on user feedback.

        Args:
            identifiers (list[str]): Initial list of identifiers for the molecule.

            modes (Optional[list[str]]): List of modes corresponding to each identifier.
            Defaults to ['name'].

            required_formula (Optional[str]): The required molecular formula.
            Defaults to None.

            required_charge (Optional[int]): The required molecular charge.
            Defaults to None.

            required_structure_type (Optional[str]): The required structure type.
            Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and
            confirmed by the user, None if the search is aborted or no matching
            molecule is found.

        Raises:
            Various exceptions may be raised during the molecule search process.

        Notes:
            - The method uses a combination of automated searches and user input.
            - It supports various input formats including PubChem CID, name, CAS number,
              SMILES, and InChI.
            - The user can view and confirm the molecular structure before accepting
              the result.
            - If no synonyms are found, the user is prompted to provide a name for
              the molecule.
            - The method allows the user to input or confirm the CAS number.

        """
        (
            flattened_identifiers,
            flattened_modes,
            synonyms,
            CAS,
            given_SMILES,
        ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            context="find_single",
        )

        SMILES = None
        start_geometry_comment = None

        # print header
        print("------------------------------------")
        formula = ""
        if required_formula is not None:
            formula = " | formula: " + required_formula
        charge = ""
        if required_charge is not None:
            charge = " | charge: " + str(required_charge)
        print(f"Searching for molecule {formula} {charge}")
        print("with the following identifiers:")
        for identifier, mode in zip(
            flattened_identifiers, flattened_modes, strict=True
        ):
            print(mode + ":", identifier)
        print("")

        mode = ""
        return_value = ""
        mode_used = "interactive"
        prompt_session = PromptSession()
        # regex for inchi, inchikey, SMILES, etc.
        # https://gist.github.com/lsauer/1312860/264ae813c2bd2c27a769d261c8c6b38da34e22fb
        while SMILES is None:
            if given_SMILES is not None:
                return_value = given_SMILES
            else:
                return_value = prompt_session.prompt(
                    "Please input the pubchem cid, name, CAS, SMILES, InChI or none to skip:",
                    default=str(return_value),
                )

            if return_value.lower() == "none":
                return None

            identifier = return_value
            try:
                return_value = int(return_value)
                mode = "cid"
                identifier = str(return_value)
            except Exception:
                if self.is_valid_SMILES(return_value):
                    mode = "smiles"
                elif self.is_valid_CAS(return_value):
                    mode = "cas"
                elif self.is_valid_InChI(return_value):
                    mode = "inchi"
                else:
                    mode = "name"

            try:
                if mode == "smiles":
                    (
                        temptative_SMILES,
                        temptative_synonyms,
                        temptative_CAS,
                        temptative_start_geometry_comment,
                        mode_used,
                    ) = (identifier, synonyms, CAS, "manual geometry", "interactive")
                else:
                    cmp = self.find_single_molecule(
                        [identifier], [mode], required_formula, required_charge
                    )
                    (
                        temptative_SMILES,
                        temptative_synonyms,
                        temptative_CAS,
                        temptative_start_geometry_comment,
                        mode_used,
                    ) = (
                        (
                            cmp.SMILES,
                            cmp.synonyms,
                            cmp.CAS,
                            cmp.additional_information,
                            cmp.mode,
                        )
                        if cmp is not None
                        else (None, [], [], "", "")
                    )
            except Exception:
                if mode == "cid":
                    print(
                        "There was a problem retreiving the molecule from pubchem. Does it exist?"
                    )

            if self.check_SMILES(
                temptative_SMILES,
                required_formula,
                required_charge,
                required_structure_type,
            ):
                temptative_synonyms = self.filter_and_sort_synonyms(
                    synonyms + temptative_synonyms
                )
                if len(temptative_synonyms) == 0:
                    possible_name = ""
                    while True:
                        possible_name = prompt_session.prompt(
                            "Input one name for the molecule", default=possible_name
                        )
                        if yes_no_dialog("Is this name correct?").run():
                            break
                    temptative_synonyms = [possible_name]

                temp_mol = self.get_from_SMILES(temptative_SMILES)

                if temp_mol is not None:
                    self.show_mol_and_pause(temp_mol, temptative_synonyms[0])
                else:
                    print(
                        "Error: Image could not be gernerated from SMILES, this however does not mean always that the SMILES ist wrong."
                    )

                if yes_no_dialog(
                    title="Confirmation", text="Is the molecule structure correct?"
                ).run():
                    SMILES = temptative_SMILES
                    synonyms = temptative_synonyms
                    CAS.update(temptative_CAS)
                    temptative_CAS = CAS
                    start_geometry_comment = temptative_start_geometry_comment

                    while True:
                        temptative_CAS = prompt_session.prompt(
                            "Input valid CAS or empty:",
                            default=",".join(temptative_CAS),
                        )

                        if len(temptative_CAS) == 0 or all(
                            [
                                self.is_valid_CAS(x.strip())
                                for x in temptative_CAS.split(",")
                            ]
                        ):
                            CAS = temptative_CAS.split(",")
                            break
        SMILES = self.standardize_SMILES(SMILES)

        return Molecule(
            SMILES,
            synonyms,
            list(CAS),
            start_geometry_comment,
            mode_used,
            "interactive",
            1,
        )

    @staticmethod
    def _rank_candidate_evidence(
        candidate_evidence: list[CandidateEvidence],
    ) -> list[CandidateEvidence]:
        """Rank candidate evidence by agreement and concordance."""
        return sorted(
            candidate_evidence,
            key=lambda evidence: (
                -evidence.total_score,
                -evidence.service_agreement_count,
                -evidence.identifier_concordance_count,
                -evidence.synonym_overlap_count,
                evidence.smiles,
            ),
        )

    def _build_candidate_evidence(
        self,
        grouped_molecules: dict[str, list[Molecule]],
    ) -> list[CandidateEvidence]:
        """Create base evidence objects with service and identifier concordance."""
        evidence = []
        for smiles, molecules in grouped_molecules.items():
            service_names = sorted(
                {molecule.service for molecule in molecules if molecule.service}
            )
            identifiers = sorted(
                {molecule.identifier for molecule in molecules if molecule.identifier}
            )
            normalized_synonyms = [
                synonym.strip().casefold()
                for molecule in molecules
                for synonym in molecule.synonyms
                if synonym
            ]
            synonym_overlap_count = len(normalized_synonyms) - len(
                set(normalized_synonyms)
            )
            score_breakdown = {
                "service_agreement": len(service_names) * 100,
                "identifier_concordance": len(identifiers) * 20,
                "synonym_overlap": synonym_overlap_count * 5,
            }
            evidence.append(
                CandidateEvidence(
                    smiles=smiles,
                    service_agreement_count=len(service_names),
                    service_names=service_names,
                    identifiers=identifiers,
                    identifier_concordance_count=len(identifiers),
                    synonym_overlap_count=synonym_overlap_count,
                    score_breakdown=score_breakdown,
                    total_score=sum(score_breakdown.values()),
                )
            )
        return self._rank_candidate_evidence(evidence)

    def _build_resolution_result(
        self,
        best_molecule: Optional[Molecule],
        grouped_molecules: dict[str, list[Molecule]],
        selected_smiles: Optional[str],
        selection_reason: str,
    ) -> ResolutionResult:
        """Build full include_evidence payload from grouped candidate molecules."""
        return ResolutionResult(
            best_molecule=best_molecule,
            ranked_candidates=self._build_candidate_evidence(grouped_molecules),
            grouped_by_structure=grouped_molecules,
            selected_smiles=selected_smiles,
            selection_reason=selection_reason,
        )

    def find_single_molecule_crosschecked(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
        services_to_use: Optional[list[str]] = None,
        search_iupac_name: Optional[bool] = False,
        minimum_number_of_crosschecks: Optional[int] = 1,
        try_to_choose_best_structure: Optional[bool] = True,
        ignore_exceptions: Optional[bool] = False,
        search_strategy: SearchStrategy = "first_hit",
        resolution_mode: ResolutionMode = "legacy",
        include_evidence: bool = False,
    ) -> Union[Optional[Molecule], list[Optional[Molecule]], ResolutionResult]:
        """Finds a single molecule with cross-checking across multiple services.

        This method searches for a molecule using the provided identifiers and modes,
        cross-checking the results across multiple chemical services to ensure accuracy.

        Args:
            identifiers (list[str]): List of identifiers for the molecule.
            modes (Optional[list[str]]): List of search modes. Defaults to ['name'].
            required_formula (Optional[str]): Required molecular formula. Defaults to None.
            required_charge (Optional[int]): Required molecular charge. Defaults to None.
            required_structure_type (Optional[str]): Required structure type. Defaults to None.
            services_to_use (Optional[list[str]]): List of services to use. If None, all available services are used.
            search_iupac_name (Optional[bool]): Whether to search for IUPAC names. Defaults to False.
            minimum_number_of_crosschecks (Optional[int]): Minimum number of services that must agree. Defaults to 1.
            try_to_choose_best_structure (Optional[bool]): Whether to attempt to select the best structure. Defaults to True.
            ignore_exceptions (Optional[bool]): Whether to ignore exceptions during search. Defaults to False.
            search_strategy (str): Search strategy. "first_hit" keeps legacy behavior;
            "exhaustive" evaluates all identifier/service combinations;
            "all_matches" also keeps every match of each service (not only its best
            one), groups all of them by structure once and picks the structure
            supported by the most services.
            resolution_mode (str): Resolution mode. Accepted values are "legacy",
            "consensus", "strict_isomer".
            include_evidence (bool): If True, return ResolutionResult with evidence payload.

        Returns:
            Union[Optional[Molecule], list[Optional[Molecule]]]: A single Molecule object if a best structure is chosen,
            a list of Molecule objects if multiple structures are found and not choosing the best,
            or None if no matching molecule is found.

        Raises:
            ValueError: If minimum_number_of_crosschecks exceeds the number of services used.

        Notes:
            - The method searches across multiple services and cross-checks the results.
            - It filters and groups molecules based on structure similarity.
            - If try_to_choose_best_structure is True, it attempts to select the most reliable structure.
            - The method uses various heuristics to resolve conflicts between different services.
            - OPSIN is given preference for name-based searches when available.
            - ChEBI results are given lower priority in case of conflicts.
        """
        if services_to_use is None:
            services_to_use = self._available_services
        self._validate_resolution_mode(resolution_mode)

        if minimum_number_of_crosschecks is None:
            minimum_number_of_crosschecks = 1
        if not minimum_number_of_crosschecks <= len(services_to_use):
            raise ValueError(
                "The minimum_number_of_crosschecks exceeds the number of services that are used."
            )

        molecules = []

        if search_strategy == "all_matches":
            # take all matches of every service and group them once, instead of
            # reducing each service to one structure first
            (
                flattened_identifiers,
                flattened_modes,
                _,
                _,
                _,
            ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
            identifier_mode_pairs = self._expand_identifier_mode_pairs(
                flattened_identifiers, flattened_modes, search_strategy
            )
            if required_formula is None and modes.count("formula") == 1:
                required_formula = identifiers[modes.index("formula")]

            for service in services_to_use:
                try:
                    candidates = self._collect_all_matches(
                        service,
                        identifier_mode_pairs,
                        required_formula,
                        required_charge,
                        required_structure_type,
                    )
                except Exception:
                    if not ignore_exceptions:
                        raise
                    print()
                    print("Error with searching for", identifiers, "on", service)
                    print(traceback.format_exc())
                    print()
                    continue

                for candidate in candidates:
                    molecules.append(
                        Molecule(
                            candidate["SMILES"],
                            candidate["synonyms"],
                            sorted(candidate["CAS"]),
                            candidate["additional_information"],
                            candidate["mode_used"],
                            candidate["service"],
                            1,
                            candidate["identifier_used"],
                        )
                    )
        else:
            for service in services_to_use:
                molecule = self.find_single_molecule(
                    identifiers=identifiers,
                    modes=modes,
                    required_formula=required_formula,
                    required_charge=required_charge,
                    required_structure_type=required_structure_type,
                    services_to_use=[service],
                    search_iupac_name=search_iupac_name,
                    ignore_exceptions=ignore_exceptions,
                    search_strategy=search_strategy,
                    resolution_mode=resolution_mode,
                )

                molecules.append(molecule)

        filtered_molecules = self.filter_molecules(
            molecules, required_formula, required_charge, required_structure_type
        )

        if not filtered_molecules:
            return None

        grouped_molecules = self.group_molecules_by_structure(filtered_molecules, False)

        if search_strategy == "all_matches":
            # one vote per service and structure, so the group size is the
            # number of services that agree and combine_molecules() accepts it
            grouped_molecules = {
                smiles: self._collapse_molecules_by_service(group)
                for smiles, group in grouped_molecules.items()
            }

        maximum_number_of_crosschecks_found = max(
            [len(v) for v in grouped_molecules.values()]
        )

        if maximum_number_of_crosschecks_found < minimum_number_of_crosschecks:
            return None

        SMILES_with_highest_number_of_crosschecks = []
        for group_SMILES, group_molecules in grouped_molecules.items():
            if len(group_molecules) >= minimum_number_of_crosschecks:
                if len(group_molecules) == maximum_number_of_crosschecks_found:
                    SMILES_with_highest_number_of_crosschecks.append(group_SMILES)

        opsin_isomer_matches = {}
        if resolution_mode == "strict_isomer":
            opsin_isomer_matches = self._collect_opsin_isomer_matches(
                grouped_molecules, SMILES_with_highest_number_of_crosschecks
            )
            SMILES_with_highest_number_of_crosschecks = [
                smiles
                for smiles in SMILES_with_highest_number_of_crosschecks
                if opsin_isomer_matches.get(smiles, False)
            ]
            if not SMILES_with_highest_number_of_crosschecks:
                return None

        if try_to_choose_best_structure:
            candidate_groups = {
                smiles: grouped_molecules[smiles]
                for smiles in SMILES_with_highest_number_of_crosschecks
            }
            candidates = build_structure_group_candidates(self, candidate_groups)
            scored_candidates = score_structure_groups(candidates)
            best_scored_candidate = select_best_scored_structure(scored_candidates)
            SMILES_preferred = best_scored_candidate.smiles

            molec = self.combine_molecules(
                SMILES_preferred, grouped_molecules[SMILES_preferred]
            )
            molec.found_molecules.append(grouped_molecules)
            if include_evidence:
                return self._build_resolution_result(
                    best_molecule=molec,
                    grouped_molecules=grouped_molecules,
                    selected_smiles=SMILES_preferred,
                    selection_reason="best_structure_selected",
                )
            return molec
        else:
            unresolved_molecules = [
                self.combine_molecules(SMILES, grouped_molecules[SMILES])
                for SMILES in SMILES_with_highest_number_of_crosschecks
            ]
            if include_evidence:
                return self._build_resolution_result(
                    best_molecule=None,
                    grouped_molecules=grouped_molecules,
                    selected_smiles=None,
                    selection_reason="multiple_structures_tied",
                )
            return unresolved_molecules

    def find_multiple_molecules_parallelized(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formulas: Optional[list[str]] = None,
        required_charges: Optional[list[int]] = None,
        required_structure_types: Optional[list[str]] = None,
        services_to_use: Optional[list[str]] = None,
        search_iupac_name: Optional[bool] = False,
        minimum_number_of_crosschecks: Optional[int] = 1,
        try_to_choose_best_structure: Optional[bool] = True,
        progressbar: Optional[bool] = True,
        max_workers: Optional[int] = 5,
        ignore_exceptions: bool = True,
        search_strategy: SearchStrategy = "first_hit",
        resolution_mode: ResolutionMode = "legacy",
    ) -> list[Optional[Molecule]]:
        """Finds multiple molecules in parallel based on provided identifiers and criteria.

        This method utilizes multithreading to search for multiple molecules concurrently. It
        checks various attributes such as required formulas, charges, and structure types,
        and fetches data from specified services, with options for progress tracking and
        batch processing.

        Args:
            identifiers (list[str]): A list of identifiers for the molecules to search for.

            modes (Optional[list[str]]): The modes of identification for the identifiers. Defaults to ['name']

            required_formulas (Optional[list[str]]): A list of chemical formulas
            hat the molecules must match. Defaults to None, which means no specific formula
            is required for each identifier.

            required_charges (Optional[list[int]]): A list of charges that the
            molecules must possess. Defaults to None, indicating no specific charge is required.

            required_structure_types (Optional[list[str]]): A list of required
            structure types (e.g., "salt"). Defaults to None, meaning no specific structure
            type is required.

            services_to_use (Optional[list[str]]): Specific services to be used for
            retrieving data. Defaults to None, meaning all available services are considered.

            search_iupac_name (Optional[bool]): If True, attempts to search using the IUPAC name.
            Defaults to False.

            minimum_number_of_crosschecks (Optional[int]): Minimum number of services
            to cross-check for validity. Defaults to 1.

            try_to_choose_best_structure (Optional[bool]): If True, attempts to select the best
            structure among the results. Defaults to True.

            progressbar (Optional[bool]): If True, displays a progress bar during the search.
            Defaults to True.

            max_workers (Optional[int]): Maximum number of threads to use for parallel processing.
            Defaults to 5.

            ignore_exceptions (Optional[bool]): If True, ignores exceptions that may occur during
            the search process. Defaults to True.

            search_strategy (str): Search strategy. "first_hit" keeps legacy behavior;
            "exhaustive" evaluates all identifier/service combinations;
            "all_matches" also keeps every match of each service (not only its best
            one), groups all of them by structure once and picks the structure
            supported by the most services.
            resolution_mode (str): Resolution mode. Accepted values are "legacy",
            "consensus", "strict_isomer".

        Returns:
            list[Optional[Molecule]]: A list of found molecules, where each molecule is represented
            as an instance of the Molecule class, or None if not found.

        Raises:
            ValueError: If any of the identifiers or parameters are invalid.

        Example:
            >>> find_multiple_molecules_parallelized(
            ...     identifiers=["NaCl", "K2SO4"],
            ...     modes=['name'],
            ...     required_charges=[0, -2]
            ... )
            [<Molecule instance for NaCl>, <Molecule instance for K2SO4>]
        """
        # reinitialize session
        self._session = None
        self._init_session(pool_maxsize=max_workers * 2)
        self._validate_resolution_mode(resolution_mode)

        if isinstance(modes, str):
            temp_modes = []
            for identifier in identifiers:
                if not isinstance(identifier, list):
                    identifier = [identifier]
                temp_modes.append([modes] * len(identifier))
            modes = temp_modes

        if services_to_use is None:
            services_to_use = self._available_services

        services_to_use = [service.lower() for service in services_to_use]
        if required_formulas is None:
            required_formulas = [None] * len(identifiers)

        if required_structure_types is not None:
            if isinstance(required_structure_types, str):
                required_structure_types = [required_structure_types] * len(identifiers)
        else:
            required_structure_types = [None] * len(identifiers)
        if required_charges is not None:
            if isinstance(required_charges, int):
                required_charges = [required_charges] * len(identifiers)
        else:
            required_charges = [None] * len(identifiers)
        self._check_parameters(
            modes=modes,
            services=services_to_use,
            required_charges=required_charges,
            required_formulas=required_formulas,
            required_structure_types=required_structure_types,
            context="find_multiple",
        )

        # when lots of molecules, use batch capabilities if possible
        message_getting_from_services = "Getting data from services"
        if len(identifiers) > 100:
            message_getting_from_services = "Getting data from all other services"

            services_asked_for_with_batch_capabilities = set(
                services_to_use
            ).intersection(set(self._available_services_with_batch_capabilities))
            services_asked_for_with_batch_capabilities = sorted(
                list(services_asked_for_with_batch_capabilities)
            )

            # sometimes there are issues with opsin, so always try to get from opsin first
            # in the case of an error you don't loose the rest
            if "opsin" in services_asked_for_with_batch_capabilities:
                services_asked_for_with_batch_capabilities.remove("opsin")
                services_asked_for_with_batch_capabilities.insert(0, "opsin")

            for service in services_asked_for_with_batch_capabilities:
                print("Getting data in batchmode for the following service:", service)

                if not self._is_list_of_list_of_str(
                    identifiers
                ):  # Convert list[str] to list[list[str]] for usage in batchmode
                    identifiers = [[idf] for idf in identifiers]
                if not self._is_list_of_list_of_str(modes):
                    modes = [[md] for md in modes]

                self.get_molecules_using_batchmode_from(
                    identifiers,
                    modes,
                    service,
                    progressbar=progressbar,
                )

        def _find(generator):
            return list(
                tqdm(generator, total=len(identifiers), disable=not progressbar)
            )

        args = []
        for (
            identifier,
            mode,
            required_formula,
            required_charge,
            required_structure_type,
        ) in zip(
            identifiers,
            modes,
            required_formulas,
            required_charges,
            required_structure_types,
            strict=True,
        ):
            if minimum_number_of_crosschecks is None:
                args.append(
                    (
                        identifier,
                        mode,
                        required_formula,
                        required_charge,
                        required_structure_type,
                        services_to_use,
                        search_iupac_name,
                        False,
                        ignore_exceptions,
                        search_strategy,
                        resolution_mode,
                    )
                )
            else:
                args.append(
                    (
                        identifier,
                        mode,
                        required_formula,
                        required_charge,
                        required_structure_type,
                        services_to_use,
                        search_iupac_name,
                        minimum_number_of_crosschecks,
                        try_to_choose_best_structure,
                        ignore_exceptions,
                        search_strategy,
                        resolution_mode,
                    )
                )

        print(message_getting_from_services)
        with ThreadPoolExecutor(max_workers=max_workers) as executor:
            if not minimum_number_of_crosschecks:
                results = _find(executor.map(self.find_single_molecule, *zip(*args)))
            else:
                results = _find(
                    executor.map(self.find_single_molecule_crosschecked, *zip(*args))
                )

        return results
