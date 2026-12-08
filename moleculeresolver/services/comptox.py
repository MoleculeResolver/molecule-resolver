"""EPA CompTox dashboard.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

import json
import os
import tempfile
import time
from typing import Optional
import urllib.parse
import warnings
import openpyxl
import regex
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def get_molecule_from_CompTox(
    resolver,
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

    resolver._check_parameters(
        modes=mode,
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="comptox",
    )

    with resolver.query_molecule_cache("comptox", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            COMPTOX_URL = "https://comptox.epa.gov/dashboard-api/"

            response_text = resolver._resilient_request(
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
                    details_result = resolver._resilient_request(
                        f"https://comptox.epa.gov/dashboard/chemical/details/{urllib.parse.quote(temp_dtxsid)}"
                    )
                    synonyms_result = resolver._resilient_request(
                        f"https://comptox.epa.gov/dashboard-api/ccdapp2/chemical-synonym/search/by-dtxsid?id={urllib.parse.quote(temp_dtxsid)}"
                    )

                    if details_result is None or synonyms_result is None:
                        return None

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
                    temp_CAS = resolver.filter_and_sort_CAS(temp_synonyms)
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
                    temp_synonyms = resolver.filter_and_sort_synonyms(temp_synonyms)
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

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )



def get_CompTox_request_unique_id(resolver) -> str:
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
    resolver, identifiers: list[str], mode: str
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
        ServiceRequestError: If a request to the service fails after its retries;
            nothing is cached then.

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
    resolver._check_parameters(
        identifiers=identifiers,
        modes=mode,
        services="comptox",
        context="get_molecules_batch",
    )
    if not all([isinstance(identifier, str) for identifier in identifiers]):
        raise TypeError("All identifiers must be strings.")

    with resolver.query_molecule_cache_batchmode(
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
                poll_response_text = resolver._resilient_request(
                    f"{COMPTOX_URL}status/{job_id}?{resolver.get_CompTox_request_unique_id()}"
                )

                if (
                    poll_response_text is not None
                    and poll_response_text.strip().lower() == "true"
                ):
                    download_url = f"{COMPTOX_URL}content/{job_id}"
                    break

                if n_try > 15:
                    break

                n_try += 1

                time.sleep(2)

            return download_url

        post_request_text = resolver._resilient_request(
            f"{COMPTOX_URL}?{resolver.get_CompTox_request_unique_id()}",
            json=postdata,
            request_type="post",
            accepted_status_codes=[202],
        )  # allow_redirects=True)

        download_url = None
        if post_request_text is not None:
            download_url = poll_request(post_request_text.strip())

        # QC_Level : https://jcheminf.biomedcentral.com/articles/10.1186/s13321-017-0247-6/tables/1
        # 1 Expert curated: highest confidence in accuracy and consistency of unique chemical identifiers
        # 2 Expert curated: unique chemical identifiers confirmed using multiple public sources
        # 3 Programmatically curated from high quality EPA source(s) and unique chemical identifiers have no conflicts in ChemIDPlus and PubChem
        # 4 Programmatically curated from ChemIDPlus. Unique chemical identifiers have no conflicts in PubChem
        # 5 Programmatically curated from ACToR or PubChem. Unique chemical identifiers have low confidence and have a single public source

        # in some rare occasions, this times out and returns None
        request_response = None
        if download_url:
            request_response = resolver._resilient_request(
                download_url, return_response=True
            )
        if request_response is not None:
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

                        if not resolver.is_valid_CAS(CAS):
                            CAS = []
                        else:
                            CAS = [CAS]

                        if "N/A" in SMILES or not resolver.is_valid_SMILES(SMILES):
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
                                synonyms = resolver.filter_and_sort_synonyms(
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


class CompToxServiceAdapter(ModeDrivenAdapter):
    name = "comptox"
    supported_modes = ("name", "cas", "inchikey")
    batch_method_name = "get_molecules_from_CompTox_batchmode"
    fetch_method_name = "get_molecule_from_CompTox"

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
