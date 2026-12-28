import warnings
import collections
from datetime import datetime
import os
import platform
import subprocess
import tempfile
from types import SimpleNamespace
from typing import Any, Optional, Union
import threading
import traceback

import regex
from rdkit import rdBase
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
from moleculeresolver.options import _MATCH_COLLECTOR, ResolutionMode, SearchStrategy

# mixins providing the helper methods of MoleculeResolver
from moleculeresolver.cache_lookup import MoleculeCacheMixin
from moleculeresolver.chem.name_claims import (
    audit_name_against_structure,
    apply_uniform_label,
    claims_label,
    extract_isotope_claims,
    NameParse,
    label_notation_variants,
    label_parent_name,
    name_diagnostics_from_text,
    stereo_descriptor_class,
    structure_carries_claimed_label,
)
from moleculeresolver.chem.compare import ComparisonMixin
from moleculeresolver.chem.convert import ConversionMixin
from moleculeresolver.chem.formula import FormulaMixin
from moleculeresolver.chem.identifiers import IdentifierMixin
from moleculeresolver.chem.standardize import StandardizationMixin
from moleculeresolver.http import HttpMixin
from moleculeresolver.names import NamesMixin
from moleculeresolver.resolution.batch import BatchMixin
from moleculeresolver.resolution.combine import CombineMixin
from moleculeresolver.resolution.interactive import InteractiveMixin
from moleculeresolver.resolution.salts import SaltsMixin
from moleculeresolver.validation import ValidationMixin

# set while a find_single_molecule* call runs inside the label-notation retry, so
# nested calls (crosschecked -> find_single_molecule per service) do not retry again
_LABEL_NOTATION_RETRY = threading.local()

# how well a result honours the label its name claims; lower is better
_LABEL_RANK_FLAGS = (
    ("isotope_label_missing", 2),
    ("isotope_count_mismatch", 2),
    ("isotope_position_ambiguous", 1),
)

# service functions, bound to MoleculeResolver below
from moleculeresolver.services import cas_registry as _cas_registry_service
from moleculeresolver.services import chebi as _chebi_service
from moleculeresolver.services import chembl as _chembl_service
from moleculeresolver.services import chemeo as _chemeo_service
from moleculeresolver.services import cir as _cir_service
from moleculeresolver.services import comptox as _comptox_service
from moleculeresolver.services import cts as _cts_service
from moleculeresolver.services import nist as _nist_service
from moleculeresolver.services import opsin as _opsin_service
from moleculeresolver.services import pubchem as _pubchem_service
from moleculeresolver.services import srs as _srs_service

# re-exported for backward compatibility: these used to be defined in this module
from moleculeresolver.chem.standardize import EmptyResonanceMolSupplierCallback  # noqa: F401
from moleculeresolver.http import CustomHttpAdapter  # noqa: F401
from moleculeresolver.options import _SEARCH_STRATEGIES  # noqa: F401


class MoleculeResolver(
    HttpMixin,
    MoleculeCacheMixin,
    ValidationMixin,
    IdentifierMixin,
    FormulaMixin,
    StandardizationMixin,
    ConversionMixin,
    ComparisonMixin,
    NamesMixin,
    CombineMixin,
    SaltsMixin,
    BatchMixin,
    InteractiveMixin,
):
    """Resolve chemical identifiers to structures by querying and cross-checking services.

    The implementation is split over mixins (helpers) and ``moleculeresolver.services``
    (one module per service); this class wires them together and holds the
    resolution entry points (``find_single_molecule`` and friends).
    """

    # OPSIN (local Java executable).
    _get_and_run_OPSIN_executable = _opsin_service._get_and_run_OPSIN_executable
    get_molecule_from_OPSIN = _opsin_service.get_molecule_from_OPSIN
    get_molecule_from_OPSIN_batchmode = _opsin_service.get_molecule_from_OPSIN_batchmode
    get_OPSIN_name_parses = _opsin_service.get_OPSIN_name_parses

    # How names are read for isotopic labels and stereo descriptors: "opsin" uses
    # OPSIN's parse tree where OPSIN parses the name and regular expressions where it
    # does not; "regex" uses only the regular expressions (no java run).
    name_parser: str = "opsin"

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

        self._message_slugs_shown = []
        self._session = None
        self._session_CompTox = None
        self._java_path = self.get_java_path()
        self._OPSIN_tempfolder = None

        # every service describes its modes and batch capability on its adapter
        self._service_adapters = ServiceAdapterRegistry()
        self._register_default_service_adapters()
        self.supported_modes_by_services = (
            self._service_adapters.supported_modes_by_service()
        )
        self._available_services_with_batch_capabilities = (
            self._service_adapters.batch_capable(self)
        )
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
            r"\b[A-Za-z]+, ((?:(?:\d)[A-Za-z0-9']{0,3},? ?)+)|^((?:\d[A-Za-z0-9']{0,3},? ?)+)\-"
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

    @staticmethod
    def _validate_resolution_mode(resolution_mode: ResolutionMode) -> str:
        """Validate the chosen resolution mode and return it, mapping deprecated names.

        Raises:
            ValueError: If the resolution mode is not known.
        """
        if resolution_mode == "legacy":
            warnings.warn(
                'resolution_mode="legacy" is deprecated and behaves exactly like the '
                'default "consensus"; use resolution_mode="consensus" instead.',
                DeprecationWarning,
                stacklevel=3,
            )
            return "consensus"
        valid_modes = {"consensus", "strict_isomer"}
        if resolution_mode not in valid_modes:
            raise ValueError(
                "resolution_mode can only be one of: 'consensus', 'strict_isomer'."
            )
        return resolution_mode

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

            self._prefetch_name_parses(sorted(names))
            for name in names:
                # a name without a stereo descriptor is resolved by OPSIN through a
                # convention (alanine -> L-alanine), which confirms nothing
                if stereo_descriptor_class(name, self._name_parse(name)) != "explicit":
                    continue
                opsin_candidate = self.get_molecule_from_OPSIN(name)
                if opsin_candidate is None:
                    continue
                opsin_smiles = self.standardize_SMILES(opsin_candidate.SMILES)
                if opsin_smiles == target_smiles:
                    matches[smiles] = True
                    break
        return matches

    def _prefetch_name_parses(self, names: list[str]) -> None:
        """Parse names with OPSIN in one java run, ahead of _name_parse()."""
        if self.name_parser == "opsin":
            self.get_OPSIN_name_parses([n for n in names if isinstance(n, str) and n])

    def _name_parse(self, name: Optional[str]) -> Optional[NameParse]:
        """OPSIN's parse of a name, or None if names are read with regexes only."""
        if self.name_parser != "opsin" or not isinstance(name, str) or not name:
            return None
        return self.get_OPSIN_name_parses([name]).get(name)

    def _name_interpretation(self, name: str) -> dict:
        """How a name was read: by which parser, the label and the stereo case."""
        parse = self._name_parse(name)
        claims = extract_isotope_claims(name, parse)
        return {
            "parsed_by": "opsin" if parse is not None and parse.parsed else "regex",
            "label": ",".join(claim.display() for claim in claims),
            "stereo": stereo_descriptor_class(name, parse),
        }

    def _names_claiming_label(self, identifiers: list[str], modes: list[str]) -> list[str]:
        """The identifiers given as names that claim an isotopic label."""
        return [
            identifier
            for identifier, mode in zip(identifiers, modes)
            if mode == "name"
            and isinstance(identifier, str)
            and claims_label(identifier, self._name_parse(identifier))
        ]

    def _carries_claimed_label(self, names: list[str], SMILES: Optional[str]) -> bool:
        """True if the structure carries the label one of the names claims."""
        return any(
            structure_carries_claimed_label(name, SMILES, self._name_parse(name))
            for name in names
        )

    @staticmethod
    def _prefer_registry_labels(groups: dict, information_of) -> dict:
        """Drop the labelled groups supported only by an OPSIN placement it called ambiguous.

        If some group has support that did not come with APPEARS_AMBIGUOUS, the label
        position there comes from a record rather than from a parser's choice.
        """
        backed = {
            smiles: group
            for smiles, group in groups.items()
            if any(
                "APPEARS_AMBIGUOUS"
                not in name_diagnostics_from_text(information_of(member))
                for member in group
            )
        }
        return backed or groups

    def _label_fallback_priority(self, names: list[str], adapter_result) -> int:
        """0: accept the hit; 1: labelled, but OPSIN placed the label; 2: label missing."""
        if not self._carries_claimed_label(names, adapter_result.molecule.SMILES):
            return 2
        information = adapter_result.additional_information or ""
        if "APPEARS_AMBIGUOUS" in name_diagnostics_from_text(information):
            return 1
        return 0

    @staticmethod
    def _label_rank(result) -> int:
        """3: nothing found; 2: label missing or wrong; 1: OPSIN placed it; 0: fine."""
        molecule = result.best_molecule if isinstance(result, ResolutionResult) else result
        if isinstance(molecule, list):
            return 3 if not molecule else 0
        if molecule is None:
            return 3
        flags = getattr(molecule, "name_flags", None) or []
        return max([rank for flag, rank in _LABEL_RANK_FLAGS if flag in flags], default=0)

    def _with_label_notation_retry(self, search, identifiers, modes, kwargs: dict):
        """Run a search and, if the label a name claims is not honoured, try harder.

        1. Retry with the label rewritten in suffix notation (``d3-atropine`` ->
           ``atropine-d3``) as further names; such results carry ``result_name_rewritten``.
        2. If still no structure carries the label, and the label covers every atom of
           its element (``L-Lysine-13C6,15N2``), resolve the unlabelled parent and
           label it; such results carry ``result_built_from_parent``.

        A later step replaces the result only if it honours the label better.
        """
        (flat_identifiers, flat_modes, _, _, _) = (
            self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        )
        names = [i for i, m in zip(flat_identifiers, flat_modes) if m == "name"]
        # one OPSIN run for the names, their rewritten forms and their parents
        self._prefetch_name_parses(
            names
            + [v for n in names for v in label_notation_variants(n)]
            + [p for p in map(label_parent_name, names) if p]
        )
        _LABEL_NOTATION_RETRY.active = True
        try:
            result = self._label_retry_steps(search, identifiers, modes, kwargs, flat_identifiers, flat_modes)
            interpretation = {name: self._name_interpretation(name) for name in names}
            for molecule in self._result_molecules(result):
                molecule.name_interpretation = interpretation
            return result
        finally:
            _LABEL_NOTATION_RETRY.active = False

    def _label_retry_steps(self, search, identifiers, modes, kwargs, flat_identifiers, flat_modes):
        """Steps 1 and 2 of _with_label_notation_retry."""
        result = search(identifiers, modes, **kwargs)
        rank = self._label_rank(result)
        if rank == 0:
            return result
        variants = []
        for identifier, mode in zip(flat_identifiers, flat_modes):
            if mode != "name":
                continue
            for variant in label_notation_variants(identifier):
                if variant not in flat_identifiers and variant not in variants:
                    variants.append(variant)
        if variants:
            retried = search(
                flat_identifiers + variants,
                flat_modes + ["name"] * len(variants),
                **kwargs,
            )
            if self._label_rank(retried) < rank:
                self._add_name_flag(retried, "result_name_rewritten")
                result, rank = retried, self._label_rank(retried)
        if rank >= 2:
            built, parent_result = self._build_uniformly_labelled(
                search, flat_identifiers, flat_modes, kwargs
            )
            if built is not None:
                # keep the return type of the call (Molecule, list or ResolutionResult)
                # also when the first search found nothing at all
                if result is None:
                    result = parent_result
                result = self._replace_result_molecule(result, built)
        return result

    @staticmethod
    def _result_molecules(result) -> list:
        molecule = result.best_molecule if isinstance(result, ResolutionResult) else result
        molecules = molecule if isinstance(molecule, list) else [molecule]
        return [m for m in molecules if m is not None]

    def _add_name_flag(self, result, flag: str) -> None:
        for molecule in self._result_molecules(result):
            if flag not in molecule.name_flags:
                molecule.name_flags.append(flag)

    @staticmethod
    def _replace_result_molecule(result, molecule: Molecule):
        if isinstance(result, ResolutionResult):
            # the evidence stays that of the search it came from (for a built label,
            # the unlabelled parent's); only the chosen molecule is replaced
            result.best_molecule = molecule
            result.selected_smiles = molecule.SMILES
            result.selection_reason = (
                f"{result.selection_reason}; label built on the unlabelled parent"
            )
            return result
        if isinstance(result, list):
            return [molecule]
        return molecule

    def _build_uniformly_labelled(
        self, search, identifiers: list[str], modes: list[str], kwargs: dict
    ):
        """Resolve a labelled name's unlabelled parent and label it, if the name's label
        covers every atom of its element, so that no position has to be chosen.

        Returns (built molecule, result of the parent search), or (None, None)."""
        if kwargs.get("required_formula"):
            return None, None  # a formula would be the labelled one; the parent cannot meet it
        for identifier, mode in zip(identifiers, modes):
            parse = self._name_parse(identifier)
            if mode != "name" or not claims_label(identifier, parse):
                continue
            parent_name = label_parent_name(identifier)
            if parent_name is None:
                continue
            claims = extract_isotope_claims(identifier, parse)
            parent_result = search([parent_name], ["name"], **kwargs)
            parents = self._result_molecules(parent_result)
            if not parents:
                continue
            parent = parents[0]
            SMILES = apply_uniform_label(parent.SMILES, claims)
            if SMILES is None:
                continue
            label = ",".join(
                f"{c.mass}{c.element}{c.count}" for c in claims
            )
            information = (
                f"label built: {label} on every atom of its element in the parent "
                f"'{parent_name}' ({parent.service})"
            )
            if parent.additional_information:
                information = f"{information}; parent: {parent.additional_information}"
            molecule = Molecule(
                SMILES,
                [identifier],
                [],
                information,
                "name",
                parent.service,
                parent.number_of_crosschecks,
                identifier,
            )
            molecule.name_flags = self._audit_names([identifier], ["name"], molecule)
            molecule.name_flags.append("result_built_from_parent")
            return molecule, parent_result
        return None, None

    def _audit_names(self, identifiers: list[str], modes: list[str], molecule: Molecule) -> list[str]:
        """Flags for the choices the given names did not determine (see name_claims)."""
        flags: list[str] = []
        diagnostics = name_diagnostics_from_text(molecule.additional_information)
        for identifier, mode in zip(identifiers, modes):
            if mode != "name" or not isinstance(identifier, str):
                continue
            for flag in audit_name_against_structure(
                identifier, molecule.SMILES, diagnostics, self._name_parse(identifier)
            ):
                if flag not in flags:
                    flags.append(flag)
        return flags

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
        resolution_mode: ResolutionMode = "consensus",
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
            resolution_mode (str): How the structure is chosen among the candidates.
            "consensus" (default) picks the structure group with the most crosschecks
            and breaks ties with the weighted score (see docs/scoring.md);
            "strict_isomer" additionally requires an OPSIN name match that confirms
            the stereochemistry. "legacy" is deprecated and means "consensus".

        Returns:
            Optional[Molecule]: A Molecule object if found, None otherwise.

        Raises:
            Various exceptions depending on the services used and error conditions encountered.

        Notes:
            This method searches through multiple chemical databases and services in a specific order.
            It stops and returns the first matching molecule that satisfies all the specified requirements.
            The search order and the exact behavior may depend on the available services and the provided parameters.
        """
        if not getattr(_LABEL_NOTATION_RETRY, "active", False):
            kwargs = {
                k: v for k, v in locals().items() if k not in ("self", "identifiers", "modes")
            }
            return self._with_label_notation_retry(
                self.find_single_molecule, identifiers, modes, kwargs
            )
        if services_to_use is None:
            services_to_use = self._available_services
        # a service listed twice would count as two crosschecks
        services_to_use = list(dict.fromkeys(services_to_use))
        resolution_mode = self._validate_resolution_mode(resolution_mode)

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

        # derived from the flattened lists: modes may be given as a string or in any case
        if required_formula is None and flattened_modes.count("formula") == 1:
            required_formula = flattened_identifiers[flattened_modes.index("formula")]

        SMILES = None
        additional_information = None
        mode_used = None
        identifier_used = None
        current_service = None
        # 0 if no service found the structure, see the two fallbacks below
        number_of_crosschecks = 1
        exhaustive_candidates = []
        names_claiming_label = self._names_claiming_label(
            flattened_identifiers, flattened_modes
        )
        # first_hit: while a name claims an isotopic label, a hit without that label
        # (or one OPSIN placed arbitrarily) is kept only as a fallback and the search
        # goes on; (priority, service, adapter_result), lower priority is better
        label_fallback = None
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
                    if adapter_result is not None and names_claiming_label:
                        priority = self._label_fallback_priority(
                            names_claiming_label, adapter_result
                        )
                        if priority > 0:
                            if label_fallback is None or priority < label_fallback[0]:
                                label_fallback = (priority, service, adapter_result)
                            adapter_result = None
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

            if search_strategy == "first_hit" and SMILES is None and label_fallback:
                _, current_service, adapter_result = label_fallback
                SMILES = adapter_result.molecule.SMILES
                synonyms.extend(adapter_result.synonyms)
                additional_information = adapter_result.additional_information
                mode_used = adapter_result.mode_used
                identifier_used = adapter_result.identifier_used
                if current_service == "cas_registry":
                    CAS = adapter_result.cas
                else:
                    CAS.update(adapter_result.cas)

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

                if names_claiming_label:
                    labelled = {
                        smi: group
                        for smi, group in grouped_candidates.items()
                        if self._carries_claimed_label(names_claiming_label, smi)
                    }
                    labelled = self._prefer_registry_labels(
                        labelled, lambda c: c["additional_information"]
                    )
                    if labelled:
                        grouped_candidates = collections.defaultdict(list, labelled)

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

                # like first_hit, keep the names and CAS numbers given by the user
                synonyms = list(synonyms)
                CAS = set(CAS)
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
                        number_of_crosschecks = 0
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
                                    number_of_crosschecks = 0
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

        molecule = Molecule(
            SMILES,
            synonyms,
            list(CAS),
            additional_information,
            mode_used,
            current_service,
            number_of_crosschecks,
            identifier_used,
        )
        molecule.name_flags = self._audit_names(
            flattened_identifiers, flattened_modes, molecule
        )
        return molecule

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
            # fallbacks are kept in the group, but no service supports them
            molecules = [m for m in molecules if m.number_of_crosschecks != 0]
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
        resolution_mode: ResolutionMode = "consensus",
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
            With 1, a given structure that no service found is still returned, with number_of_crosschecks 0.
            try_to_choose_best_structure (Optional[bool]): Whether to attempt to select the best structure. Defaults to True.
            ignore_exceptions (Optional[bool]): Whether to ignore exceptions during search. Defaults to False.
            search_strategy (str): Search strategy. "first_hit" keeps legacy behavior;
            "exhaustive" evaluates all identifier/service combinations;
            "all_matches" also keeps every match of each service (not only its best
            one), groups all of them by structure once and picks the structure
            supported by the most services.
            resolution_mode (str): How the structure is chosen among the candidates.
            "consensus" (default) picks the structure group with the most crosschecks
            and breaks ties with the weighted score (see docs/scoring.md);
            "strict_isomer" additionally requires an OPSIN name match that confirms
            the stereochemistry. "legacy" is deprecated and means "consensus".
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
        if not getattr(_LABEL_NOTATION_RETRY, "active", False):
            kwargs = {
                k: v for k, v in locals().items() if k not in ("self", "identifiers", "modes")
            }
            return self._with_label_notation_retry(
                self.find_single_molecule_crosschecked, identifiers, modes, kwargs
            )
        if services_to_use is None:
            services_to_use = self._available_services
        # a service listed twice would count as two crosschecks
        services_to_use = list(dict.fromkeys(services_to_use))
        resolution_mode = self._validate_resolution_mode(resolution_mode)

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
            if required_formula is None and flattened_modes.count("formula") == 1:
                required_formula = flattened_identifiers[
                    flattened_modes.index("formula")
                ]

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
            # Keep the supplied structure as a fallback even when all services
            # miss or just one service returns a conflicting structure.
            _, _, synonyms, cas, given_smiles = self._check_and_flatten_identifiers_and_modes(
                identifiers, modes
            )
            if given_smiles is not None and self.check_SMILES(
                given_smiles, required_formula, required_charge, required_structure_type
            ):
                molecules.append(
                    Molecule(given_smiles, list(synonyms), list(cas), "given SMILES", "smiles", None, 0, None)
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

        # a service that finds nothing hands back the given structure, or the result of
        # the shared ion search; that is not an answer of the service, so not a crosscheck
        fallbacks = [m for m in filtered_molecules if m.number_of_crosschecks == 0]
        found = [m for m in filtered_molecules if m.number_of_crosschecks != 0]
        grouped_molecules = (
            self.group_molecules_by_structure(found, False) if found else {}
        )

        (
            names_identifiers,
            names_modes,
            _,
            _,
            _,
        ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        names_claiming_label = self._names_claiming_label(names_identifiers, names_modes)

        if search_strategy == "all_matches":
            # one vote per service and structure, so the group size is the
            # number of services that agree and combine_molecules() accepts it
            grouped_molecules = {
                smiles: self._collapse_molecules_by_service(group)
                for smiles, group in grouped_molecules.items()
            }

        # all groups stay in the evidence; the choice is made among the groups
        # carrying the label the name claims, if any does
        selectable_groups = grouped_molecules

        if fallbacks:
            fallback = fallbacks[0]
            agreement = max((len(group) for group in grouped_molecules.values()), default=0)
            is_given = fallback.additional_information == "given SMILES"
            if agreement == 0 or (is_given and agreement == 1):
                # a single service does not overrule the structure given by the user
                selectable_groups = {
                    smiles: group
                    for smiles, group in grouped_molecules.items()
                    if self.are_SMILES_equal(smiles, fallback.SMILES)
                }
                if not selectable_groups:
                    selectable_groups = {fallback.SMILES: [fallback]}
                    grouped_molecules = {**grouped_molecules, **selectable_groups}

        if names_claiming_label:
            labelled = {
                smiles: group
                for smiles, group in selectable_groups.items()
                if self._carries_claimed_label(names_claiming_label, smiles)
            }
            labelled = self._prefer_registry_labels(
                labelled, lambda m: m.additional_information
            )
            if labelled:
                selectable_groups = labelled

        maximum_number_of_crosschecks_found = max(
            [len(v) for v in selectable_groups.values()]
        )

        if maximum_number_of_crosschecks_found < minimum_number_of_crosschecks:
            return None

        SMILES_with_highest_number_of_crosschecks = []
        for group_SMILES, group_molecules in selectable_groups.items():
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
            molec.name_flags = self._audit_names(names_identifiers, names_modes, molec)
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
            for unresolved_molecule in unresolved_molecules:
                unresolved_molecule.name_flags = self._audit_names(
                    names_identifiers, names_modes, unresolved_molecule
                )
            if include_evidence:
                return self._build_resolution_result(
                    best_molecule=None,
                    grouped_molecules=grouped_molecules,
                    selected_smiles=None,
                    selection_reason="multiple_structures_tied",
                )
            return unresolved_molecules

