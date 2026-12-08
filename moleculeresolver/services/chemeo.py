"""Cheméo.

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


def get_molecule_from_Chemeo(
    resolver,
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
    resolver._check_parameters(
        identifiers=identifier,
        modes=mode,
        required_charges=required_charge,
        required_formulas=required_formula,
        required_structure_types=required_structure_type,
        services="chemeo",
    )

    with resolver.query_molecule_cache("chemeo", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            valid_token_found = isinstance(
                resolver.available_service_API_keys["chemeo"], str
            ) and resolver.chemeo_API_token_regex_compiled.match(
                resolver.available_service_API_keys["chemeo"]
            )

            if not valid_token_found:
                if "chemeo_API_token_missing" not in resolver._message_slugs_shown:
                    resolver._message_slugs_shown.append("chemeo_API_token_missing")
                    warnings.warn(
                        "chemeo requires a valid API token to allow search. After registering please insert the token in the corresponding variable when initializing the class instance."
                    )

                return None

            CHEMEO_URL = "https://www.chemeo.com/api/v1/"
            API_bearer_headers = {}
            API_bearer_headers["Accept"] = "application/json"
            API_bearer_headers["Authorization"] = (
                f'Bearer {resolver.available_service_API_keys["chemeo"]}'
            )
            temp_mode = mode if mode != "cas" else "name"
            request_text = resolver._resilient_request(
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
                request_text = resolver._resilient_request(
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
                    temp_synonyms = resolver.filter_and_sort_synonyms(temp_synonyms)

                    temp_CAS = []
                    if "cas" in result:
                        temp_CAS = result["cas"]
                        if not resolver.is_valid_CAS(temp_CAS):
                            temp_CAS = []
                        else:
                            temp_CAS = [temp_CAS]

                    # using the mol block first instead of the readily available SMILES,
                    # because the later one is not an isomeric SMILES
                    if "mol3d" in result:
                        temp_SMILES = resolver.get_SMILES_from_Mol_format(
                            molblock=result["mol3d"]
                        )

                    if temp_SMILES is None and "mol2d" in result:
                        temp_SMILES = resolver.get_SMILES_from_Mol_format(
                            molblock=result["mol2d"]
                        )

                    if temp_SMILES is None and "inchi" in result:
                        temp_SMILES = resolver.InChI_to_SMILES(result["inchi"])

                    if temp_SMILES is None and "smiles" in result:
                        temp_SMILES = result["smiles"]

                    if temp_SMILES is None:
                        raise ValueError("Structure could not be found.")

                    # sometimes chemeo gives back substructure results when searching by SMILES,
                    # this is to filter out most of them ensuring that at least
                    # non-isomeric SMILES are the same:
                    if mode == "smiles":
                        if not resolver.are_SMILES_equal(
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

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )


class ChemeoServiceAdapter(ModeDrivenAdapter):
    name = "chemeo"
    supported_modes = ("name", "cas", "smiles", "inchi", "inchikey")
    fetch_method_name = "get_molecule_from_Chemeo"

    def _build_result(self, cmp, mode: str) -> ServiceSearchResult:
        return ServiceSearchResult(
            molecule=cmp,
            mode_used=cmp.mode,
            identifier_used=cmp.identifier,
            additional_information=f"{cmp.service} id: {cmp.additional_information}",
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(cmp.CAS),
        )
