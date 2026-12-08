"""EPA Substance Registry Services.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

import collections
import json
from typing import Optional
import urllib.parse
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def _match_SRS_results_to_identifiers(
    resolver, identifiers: list[str], mode: str, results: list[dict]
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
                SMILES = resolver.InChI_to_SMILES(inchi)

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
                                    resolver.standardize_SMILES(infos_by_ITN[ITN][0])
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
                                    if most_common and (
                                        len(most_common) == 1
                                        or most_common[0][1] > most_common[1][1]
                                    ):
                                        best_ITNs = [most_common[0][0]]

                if best_ITNs:
                    if len(best_ITNs) == 1:
                        uniquely_matched_ITNs[identifier] = best_ITNs[0]

                    SRS_results_by_identifier[identifier] = [
                        infos_by_ITN[ITN] for ITN in best_ITNs
                    ]

    return SRS_results_by_identifier



def get_molecules_from_SRS_batchmode(
    resolver, identifiers: list[str], mode: str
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
        ServiceRequestError: If a request to the service fails after its retries;
            nothing is cached then.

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

    resolver._check_parameters(
        identifiers=identifiers,
        modes=mode,
        services="srs",
        context="get_molecules_batch",
    )
    if not all([type(identifier) is str for identifier in identifiers]):
        raise TypeError("All identifiers must be strings.")

    with resolver.query_molecule_cache_batchmode(
        "srs", mode, identifiers, save_not_found=False
    ) as (identifiers_to_search, indices_of_identifiers_to_search, results):
        if len(identifiers_to_search) == 0:
            return results

        SRS_URL = "https://cdxappstest.epacdx.net/oms-substance-registry-services/rest-api/substances"
        chunks_identifiers = []
        chunks_identifer_indices = []
        this_chunk_identifiers = []
        this_chunk_identifier_indices = []
        def url_for(chunk):
            return f'{SRS_URL}/{mode}?{mode}List={urllib.parse.quote("|".join(chunk))}&qualifier=exact'

        # keep every URL below 2000 characters: close the chunk before it gets too long
        for identifier_index, identifier in zip(
            indices_of_identifiers_to_search, identifiers_to_search, strict=True
        ):
            if this_chunk_identifiers and len(
                url_for(this_chunk_identifiers + [identifier])
            ) >= 2000:
                chunks_identifiers.append(this_chunk_identifiers)
                chunks_identifer_indices.append(this_chunk_identifier_indices)
                this_chunk_identifiers = []
                this_chunk_identifier_indices = []
            this_chunk_identifiers.append(identifier)
            this_chunk_identifier_indices.append(identifier_index)

        if this_chunk_identifiers:
            chunks_identifiers.append(this_chunk_identifiers)
            chunks_identifer_indices.append(this_chunk_identifier_indices)

        for chunk_identifier_indices, chunk_identifiers in zip(
            chunks_identifer_indices, chunks_identifiers, strict=True
        ):
            search_response_text = resolver._resilient_request(
                url_for(chunk_identifiers),
                rejected_status_codes=[404, 500],
                kwargs={"timeout": 60},
            )

            if search_response_text is not None:
                infos_by_identifier = resolver._match_SRS_results_to_identifiers(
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
                            temp_synonyms = resolver.filter_and_sort_synonyms(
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
    resolver,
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
    resolver._check_parameters(
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="srs",
        modes=mode,
    )

    with resolver.query_molecule_cache("srs", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            SRS_URL = "https://cdxappstest.epacdx.net/oms-substance-registry-services/rest-api/substance"
            search_response_text = resolver._resilient_request(
                f'{SRS_URL}/{mode}/{urllib.parse.quote(identifier, safe="")}',
                rejected_status_codes=[400, 404, 500],
                kwargs={"timeout": 10},
            )

            if search_response_text is not None:
                results = json.loads(search_response_text)
                infos_by_identifier = resolver._match_SRS_results_to_identifiers(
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
                    synonyms = resolver.filter_and_sort_synonyms(
                        primary_names + synonyms
                    )
                    if resolver.check_SMILES(SMILES, None, None, None):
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

    return resolver.filter_and_combine_molecules(
        molecules, required_formula, required_charge, required_structure_type
    )


class SRSServiceAdapter(ModeDrivenAdapter):
    name = "srs"
    supported_modes = ("name", "cas")
    batch_method_name = "get_molecules_from_SRS_batchmode"
    fetch_method_name = "get_molecule_from_SRS"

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
