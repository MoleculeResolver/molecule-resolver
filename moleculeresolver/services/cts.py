"""Chemical Translation Service (CTS-Lite).

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

import json
import requests
from typing import Optional
import warnings
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def _get_molecules_from_CTS_lite(
    resolver, identifiers: list[str], mode: str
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
    response_text = resolver._resilient_request(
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
        # CTS-Lite echoes the query with surrounding whitespace removed
        if result["query"].strip() != identifiers[identifier_index].strip():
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
            if not SMILES or not resolver.is_valid_SMILES(SMILES):
                continue

            synonyms = []
            # the cache does not allow pipe symbols in synonyms
            if match["compound_name"] and "|" not in match["compound_name"]:
                synonyms = resolver.filter_and_sort_synonyms([match["compound_name"]])

            # a CAS query that matched is the CAS number of the match
            CAS = [identifiers[identifier_index].strip()] if mode == "cas" else []

            molecules.append(
                Molecule(
                    SMILES,
                    synonyms,
                    CAS,
                    f"pubchem cid: {match['identifier']}{match_info}",
                    mode,
                    "cts",
                    identifier=identifiers[identifier_index],
                )
            )

        if molecules:
            results[identifier_index] = molecules

    return results



def _set_CTS_is_down(resolver) -> None:
    """Warn once that CTS is unreachable and skip it for the rest of this instance."""
    if "CTS_is_down" not in resolver._message_slugs_shown:
        resolver._message_slugs_shown.append("CTS_is_down")
        warnings.warn(
            "CTS seems to be down, to continue working this instance of MoleculeResolver will skip CTS."
        )



def get_molecule_from_CTS(
    resolver,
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
    resolver._check_parameters(
        identifiers=identifier,
        modes=mode,
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="cts",
    )

    with resolver.query_molecule_cache("cts", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            if "CTS_is_down" in resolver._message_slugs_shown:
                return None

            try:
                found_molecules = resolver._get_molecules_from_CTS_lite(
                    [identifier], mode
                )[0]
            except requests.exceptions.ConnectionError:
                resolver._set_CTS_is_down()
                return None

            if found_molecules:
                molecules.extend(found_molecules)

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )



def get_molecules_from_CTS_batchmode(
    resolver, identifiers: list[str], mode: str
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
        ServiceRequestError: If a request to the service fails after its retries;
            nothing is cached then.

    Example:
        >>> resolver = MoleculeResolver()
        >>> identifiers = ["CCO", "c1ccccc1", "CC(=O)O"]
        >>> molecules = resolver.get_molecules_from_CTS_batchmode(identifiers, mode="smiles")
    """
    resolver._check_parameters(
        identifiers=identifiers,
        modes=mode,
        services="cts",
        context="get_molecules_batch",
    )
    if not all([isinstance(identifier, str) for identifier in identifiers]):
        raise TypeError("All identifiers must be strings.")

    with resolver.query_molecule_cache_batchmode(
        "cts", mode, identifiers, save_not_found=False
    ) as (identifiers_to_search, indices_of_identifiers_to_search, results):
        if len(identifiers_to_search) == 0:
            return results

        if "CTS_is_down" in resolver._message_slugs_shown:
            return results

        try:
            found_molecules = resolver._get_molecules_from_CTS_lite(
                identifiers_to_search, mode
            )
        except requests.exceptions.ConnectionError:
            resolver._set_CTS_is_down()
            return results

        for molecule_index, molecules in zip(
            indices_of_identifiers_to_search, found_molecules, strict=True
        ):
            results[molecule_index] = molecules

        return results


class CTSServiceAdapter(ModeDrivenAdapter):
    name = "cts"
    # CTS-Lite receives the identifier type explicitly; see docs/cts.md.
    supported_modes = ("smiles", "inchi", "inchikey", "formula", "cid", "name", "cas")
    batch_method_name = "get_molecules_from_CTS_batchmode"
    fetch_method_name = "get_molecule_from_CTS"

    def _build_result(self, cmp, mode: str) -> ServiceSearchResult:
        return ServiceSearchResult(
            molecule=cmp,
            mode_used=cmp.mode,
            identifier_used=cmp.identifier,
            additional_information=f"{cmp.service} {cmp.additional_information}",
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(cmp.CAS),
        )
