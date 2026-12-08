"""CAS Common Chemistry.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from functools import cache
import json
import requests
from typing import Optional
import urllib.parse
import warnings
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def get_molecule_from_CAS_registry(
    resolver,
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
    resolver._check_parameters(
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        modes=mode,
        services="cas_registry",
    )

    with resolver.query_molecule_cache("cas_registry", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            valid_token_found = isinstance(
                resolver.available_service_API_keys["cas_registry"], str
            ) and resolver.cas_registry_API_token_regex_compiled.match(
                resolver.available_service_API_keys["cas_registry"]
            )

            if not valid_token_found:
                if (
                    "cas_registry_API_token_missing"
                    not in resolver._message_slugs_shown
                ):
                    resolver._message_slugs_shown.append(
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
                "X-API-KEY": resolver.available_service_API_keys["cas_registry"],
                "x-origin": "https://commonchemistry.cas.org/api-overview",
                "accept": "application/json",
            }
            SMILES = None
            synonyms = []
            CAS = []
            mode_used = mode

            search_response_text = resolver._resilient_request(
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
                    detail_response_text = resolver._resilient_request(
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
                            if not resolver.are_SMILES_equal(
                                SMILES, identifier, differentiate_isomers=False
                            ):
                                continue

                        inchi = details["inchi"]

                        if resolver.check_SMILES(
                            SMILES,
                            required_formula,
                            required_charge,
                            required_structure_type,
                        ):
                            molecules.append(
                                Molecule(
                                    SMILES,
                                    resolver.filter_and_sort_synonyms(synonyms),
                                    [CAS],
                                    None,
                                    mode_used,
                                    "cas_registry",
                                )
                            )
                        elif inchi != "":
                            SMILES_from_InChI = resolver.InChI_to_SMILES(inchi)
                            if resolver.check_SMILES(
                                SMILES_from_InChI,
                                required_formula,
                                required_charge,
                                required_structure_type,
                            ):
                                molecules.append(
                                    Molecule(
                                        SMILES_from_InChI,
                                        resolver.filter_and_sort_synonyms(synonyms),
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
                inchi = resolver.SMILES_to_InChI(resolver.standardize_SMILES(identifier))
                cmp = resolver.get_molecule_from_CAS_registry(
                    inchi,
                    "inchi",
                    required_formula,
                    required_charge,
                    required_structure_type,
                )
                if cmp is not None:
                    if resolver.are_SMILES_equal(
                        cmp.SMILES, identifier, differentiate_isomers=False
                    ):
                        cmp.mode = mode
                        molecules.append(cmp)

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )


class CASRegistryServiceAdapter(ModeDrivenAdapter):
    name = "cas_registry"
    supported_modes = ("name", "smiles", "inchi", "cas")
    fetch_method_name = "get_molecule_from_CAS_registry"

    def _build_result(self, cmp, mode: str) -> ServiceSearchResult:
        return ServiceSearchResult(
            molecule=cmp,
            mode_used=cmp.mode,
            identifier_used=cmp.identifier,
            additional_information=cmp.service,
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(cmp.CAS),
        )
