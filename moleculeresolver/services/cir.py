"""NCI Chemical Identifier Resolver.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from functools import cache
import requests
import time
from typing import Optional
import urllib.parse
import warnings
import xmltodict
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ServiceAdapter, ServiceSearchResult


@cache
def _get_info_from_CIR(
    resolver,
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

    if "CIR_is_down" in resolver._message_slugs_shown:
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
        response_text = resolver._resilient_request(
            f"{CIR_URL}{urllib.parse.quote(structure_identifier)}/{representation}/xml{resolvers_to_use_info}",
            rejected_status_codes=[404, 500],
        )
        if not response_text:
            return None

        root = xmltodict.parse(response_text)
        response_values = []
        # one <data> block per CIR resolver that understood the identifier
        data_blocks = root["request"].get("data") or []
        if isinstance(data_blocks, dict):
            data_blocks = [data_blocks]
        for data_block in data_blocks:
            items = data_block["item"]
            if isinstance(items, dict):
                items = [items]
            for item in items:
                value = item["#text"].strip()
                if value not in response_values:
                    response_values.append(value)

        if response_values:
            if expected_number_of_results is not None:
                if len(response_values) != expected_number_of_results and len(data_blocks) > 1:
                    # e.g. "CO" read as SMILES (methanol) and as a name (cobalt): ambiguous
                    return None
                if len(response_values) != expected_number_of_results:
                    raise RuntimeError(
                        "More than one iupac_name was found. This was unexpected."
                    )
            return response_values
    except requests.exceptions.ConnectionError as e:
        # CIR closes the connection sometimes, so we reset the session and continue
        if "ConnectionResetError" in str(e):
            resolver._init_session()
            time.sleep(5)
            return resolver._get_info_from_CIR(
                structure_identifier,
                representation,
                resolvers_to_use,
                expected_number_of_results,
            )

        # I don't know why, but somtimes CIR is offline. This would make the module much slower as
        # it tries to connect multiple times anyway. Instead we give a warning and skip CIR.
        if "CIR_is_down" not in resolver._message_slugs_shown:
            resolver._message_slugs_shown.append("CIR_is_down")
            warnings.warn(
                "CIR seems to be down, to continue working this instance of MoleculeResolver will skip CIR."
            )

    return None



@cache
def get_iupac_name_from_CIR(resolver, SMILES: str) -> Optional[str]:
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
    result = resolver._get_info_from_CIR(SMILES, "iupac_name", ("smiles",))
    return result[0] if result else None



def get_molecule_from_CIR(
    resolver,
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

    resolver._check_parameters(
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="cir",
        modes=mode,
    )

    with resolver.query_molecule_cache("cir", mode, identifier) as (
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
                SMILES = resolver._get_info_from_CIR(
                    identifier, "smiles", resolvers_by_mode[mode], 1
                )

            if not SMILES:
                return None
            else:
                SMILES = SMILES[0]

            if SMILES:
                CIR_names = resolver._get_info_from_CIR(
                    identifier, "names", resolvers_by_mode[mode]
                )
                if not CIR_names and mode == "smiles":
                    return None

                synonyms = resolver.filter_and_sort_synonyms(
                    CIR_names if CIR_names else []
                )
                CAS = resolver.filter_and_sort_CAS(CIR_names if CIR_names else [])
                molecules.append(
                    Molecule(SMILES, synonyms, CAS, mode=mode, service="cir")
                )

    return resolver.filter_and_combine_molecules(
        molecules, required_formula, required_charge, required_structure_type
    )


class CIRServiceAdapter(ServiceAdapter):
    name = "cir"
    supported_modes = ("formula", "name", "cas", "smiles", "inchi", "inchikey")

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
        cmp = resolver.get_molecule_from_CIR(
            identifier,
            mode,
            required_formula,
            required_charge,
            required_structure_type,
        )
        if cmp is None:
            return None
        return ServiceSearchResult(
            molecule=cmp,
            mode_used=mode,
            identifier_used=cmp.identifier,
            additional_information=cmp.service,
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(),
        )
