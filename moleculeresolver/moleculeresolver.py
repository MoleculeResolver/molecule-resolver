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
from moleculeresolver.services import opsin as _opsin_service
from moleculeresolver.services import pubchem as _pubchem_service
from moleculeresolver.services import chebi as _chebi_service
from moleculeresolver.services import chembl as _chembl_service
from moleculeresolver.services import comptox as _comptox_service
from moleculeresolver.services import cts as _cts_service
from moleculeresolver.services import chemeo as _chemeo_service
from moleculeresolver.services import cas_registry as _cas_registry_service
from moleculeresolver.services import srs as _srs_service
from moleculeresolver.services import cir as _cir_service
from moleculeresolver.services import nist as _nist_service

class MoleculeResolver(HttpMixin, MoleculeCacheMixin, ValidationMixin, IdentifierMixin, FormulaMixin, StandardizationMixin, ConversionMixin, ComparisonMixin, NamesMixin):

    # OPSIN (local Java executable).
    _get_and_run_OPSIN_executable = _opsin_service._get_and_run_OPSIN_executable
    get_molecule_from_OPSIN = _opsin_service.get_molecule_from_OPSIN
    get_molecule_from_OPSIN_batchmode = _opsin_service.get_molecule_from_OPSIN_batchmode

    # PubChem PUG REST.
    get_molecule_for_ion_from_partial_pubchem_search = _pubchem_service.get_molecule_for_ion_from_partial_pubchem_search
    get_molecules_from_pubchem_batchmode = _pubchem_service.get_molecules_from_pubchem_batchmode
    get_molecule_from_pubchem = _pubchem_service.get_molecule_from_pubchem

    # ChEBI.
    get_molecule_from_ChEBI = _chebi_service.get_molecule_from_ChEBI

    # ChEMBL REST API.
    get_molecule_from_ChEMBL = _chembl_service.get_molecule_from_ChEMBL

    # EPA CompTox dashboard.
    get_molecule_from_CompTox = _comptox_service.get_molecule_from_CompTox
    get_CompTox_request_unique_id = _comptox_service.get_CompTox_request_unique_id
    get_molecules_from_CompTox_batchmode = _comptox_service.get_molecules_from_CompTox_batchmode

    # Chemical Translation Service (CTS-Lite).
    _get_molecules_from_CTS_lite = _cts_service._get_molecules_from_CTS_lite
    _set_CTS_is_down = _cts_service._set_CTS_is_down
    get_molecule_from_CTS = _cts_service.get_molecule_from_CTS
    get_molecules_from_CTS_batchmode = _cts_service.get_molecules_from_CTS_batchmode

    # Cheméo.
    get_molecule_from_Chemeo = _chemeo_service.get_molecule_from_Chemeo

    # CAS Common Chemistry.
    get_molecule_from_CAS_registry = _cas_registry_service.get_molecule_from_CAS_registry

    # EPA Substance Registry Services.
    _match_SRS_results_to_identifiers = _srs_service._match_SRS_results_to_identifiers
    get_molecules_from_SRS_batchmode = _srs_service.get_molecules_from_SRS_batchmode
    get_molecule_from_SRS = _srs_service.get_molecule_from_SRS

    # NCI Chemical Identifier Resolver.
    _get_info_from_CIR = _cir_service._get_info_from_CIR
    get_iupac_name_from_CIR = _cir_service.get_iupac_name_from_CIR
    get_molecule_from_CIR = _cir_service.get_molecule_from_CIR

    # NIST Chemistry WebBook.
    get_molecule_from_NIST = _nist_service.get_molecule_from_NIST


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
