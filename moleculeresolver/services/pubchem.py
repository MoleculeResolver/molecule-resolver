"""PubChem PUG REST.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

import collections
from contextlib import closing
from functools import cache
import gzip
import json
import time
from typing import Optional
import urllib.parse
from xml.sax.saxutils import escape as xml_escape
import regex
from rdkit import Chem
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ServiceAdapter, ServiceSearchResult


@cache
def get_molecule_for_ion_from_partial_pubchem_search(
    resolver,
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
    resolver._check_parameters(
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
    )

    search_response_text = resolver._resilient_request(
        f'https://www.ncbi.nlm.nih.gov/pccompound/?term={urllib.parse.quote(identifier, safe="")}'
    )
    found_SMILES = []
    if search_response_text is not None:
        items = resolver.parse_items_from_html(
            search_response_text,
            '<div class="rprt">',
            [("text", r"CID: (\d+)", [1])],
            [0],
        )
        for (cid,) in items:
            molecule = resolver.get_molecule_from_pubchem(cid, "cid")
            if molecule is None:
                continue
            is_salt_or_mixture = molecule.SMILES.count(".") > 0

            if is_salt_or_mixture:
                SMILES_list = molecule.SMILES.split(".")
                for temptative_SMILES in SMILES_list:
                    temp_mol = resolver.get_from_SMILES(temptative_SMILES)
                    if resolver.check_formula(
                        temp_mol, required_formula
                    ) and resolver.check_charge(temp_mol, required_charge):
                        SMILES = Chem.MolToSmiles(temp_mol)
                        SMILES = resolver.standardize_SMILES(SMILES)
                        found_SMILES.append(SMILES)

    if len(found_SMILES) == 0:
        return None

    # sort to most likely candidate
    counts = collections.Counter(found_SMILES)

    return [
        (Molecule(smi, service="pubchem"), y) for smi, y in counts.most_common()
    ]



def get_molecules_from_pubchem_batchmode(
    resolver, original_identifiers: list[str], mode: str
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
        ServiceRequestError: If a request to the service fails after its retries;
            nothing is cached then.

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

    resolver._check_parameters(
        identifiers=original_identifiers,
        modes=mode,
        services="pubchem",
        context="get_molecules_batch",
    )
    if not all([type(identifier) is str for identifier in original_identifiers]):
        raise TypeError("All identifiers must be strings.")

    def clean_identifier(identifier):
        if mode == "name":
            identifier = resolver.clean_chemical_name(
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
                f"<PCT-QueryUids_{pubchem_xml_mode[mode]}_E>{xml_escape(cleaned_unique_identifier)}</PCT-QueryUids_{pubchem_xml_mode[mode]}_E>"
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
            request_text = resolver._resilient_request(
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
        while request_id is None and n_try < 5:
            request_text = resolver._resilient_request(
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
            poll_response = resolver._resilient_request(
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
            n_try += 1

            time.sleep(2)

        return download_url

    def get_results(download_url):
        found_results = []
        if download_url is None:
            return found_results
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

    def search_cids():
        # lines of "identifier<TAB>cid", or None if PubChem did not answer
        if mode == "cid":
            return [
                f"{identifier}\t{identifier.strip()}"
                for identifier in cleaned_unique_identifiers
                if identifier.strip().isdigit()
            ]
        request_id = cid_search_request()
        if request_id is None:
            return None
        download_url = poll_request(request_id)
        if download_url is None:
            return None
        return get_results(download_url)

    with resolver.query_molecule_cache_batchmode(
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

        cid_lines = search_cids()

        if cid_lines is not None:
            found_results_by_identifier = {}
            found_results_by_cid_identifier = {}
            found_results_by_cid = {}
            SMILES = {}
            CAS = {}

            results_with_name_errors = []
            for result in cid_lines:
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
                            resolver.filter_and_sort_synonyms(synonyms[cid]),
                            resolver.filter_and_sort_CAS(synonyms[cid]),
                            cid,
                            mode,
                            "pubchem",
                            identifier=original_identifier,
                        )
                    ]

        return results



def get_molecule_from_pubchem(
    resolver,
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

    resolver._check_parameters(
        identifiers=identifier,
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        modes=mode,
        services="pubchem",
    )

    with resolver.query_molecule_cache("pubchem", mode, identifier) as (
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
            quoted_identifier = urllib.parse.quote(identifier, safe="")
            if pubchem_mode == "formula":
                # PUG REST only accepts the formula in the path, the query form gives HTTP 400
                url = f"{PUBCHEM_URL}formula/{quoted_identifier}/json"
            else:
                url = f"{PUBCHEM_URL}{pubchem_mode}/json?{pubchem_mode}={quoted_identifier}"
            request_text = resolver._resilient_request(
                url,
                rejected_status_codes=[400, 404],
                accepted_status_codes=accepted_status_codes,
            )

            accepted_results = []

            if request_text is not None:
                temp = json.loads(request_text)

                if pubchem_mode == "formula":
                    listkey = temp["Waiting"]["ListKey"]
                    cids_response_text = resolver._resilient_request(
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
                            # only the searched formula filters what is cached here,
                            # the other requirements are applied after the cache
                            cmp_temp = resolver.get_molecule_from_pubchem(
                                str(cid_temp), "cid", identifier
                            )
                            if cmp_temp:
                                cmp_temp.mode = mode
                                accepted_results.append(cmp_temp)

                    if not accepted_results:
                        # if nothing was found, try with the hill formula, as pubchem sometimes finds results using it
                        hill_formula = resolver.to_hill_formula(
                            resolver.formula_to_dictionary(identifier)
                        )
                        if identifier != hill_formula:
                            hill_result = resolver.get_molecule_from_pubchem(
                                hill_formula, mode
                            )
                            if hill_result:
                                accepted_results.append(hill_result)

                    # cached for this formula and combined below like any other result;
                    # PubChem lists the CIDs by relevance, so the first one wins
                    molecules.extend(accepted_results)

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
                    SMILES_from_InChI = resolver.InChI_to_SMILES(
                        get_prop_value(compound, "InChI", "Standard", str)
                    )

                    # the requirements are applied after the cache, so a lookup
                    # with other requirements later still finds the compound
                    if resolver.check_SMILES(SMILES, None, None, None):
                        pass
                    elif resolver.check_SMILES(SMILES_from_InChI, None, None, None):
                        SMILES = SMILES_from_InChI
                    else:
                        molecules.clear()
                        return

                    synonym_response_text = resolver._resilient_request(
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

                    CAS = resolver.filter_and_sort_CAS(temp_synonyms)
                    synonyms = resolver.filter_and_sort_synonyms(temp_synonyms)

                    molecules.append(
                        Molecule(SMILES, synonyms, CAS, cid, mode, "pubchem")
                    )

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )


class PubChemServiceAdapter(ServiceAdapter):
    name = "pubchem"
    supported_modes = ("name", "cas", "smiles", "formula", "inchi", "inchikey", "cid")
    batch_method_name = "get_molecules_from_pubchem_batchmode"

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
        cmp = resolver.get_molecule_from_pubchem(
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
            mode_used=cmp.mode,
            identifier_used=cmp.identifier,
            additional_information=f"{cmp.service} id: {cmp.additional_information}",
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(cmp.CAS),
        )
