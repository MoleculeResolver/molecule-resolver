"""NIST Chemistry WebBook.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from functools import cache
import html
from typing import Optional
import urllib.parse
import regex
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def get_molecule_from_NIST(
    resolver,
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

    resolver._check_parameters(
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="nist",
        modes=mode,
    )

    with resolver.query_molecule_cache("nist", mode, identifier) as (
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
                identifier = resolver.SMILES_to_InChI(
                    resolver.standardize_SMILES(identifier)
                )

            response_text = resolver._resilient_request(
                f'https://webbook.nist.gov/cgi/cbook.cgi?{urllib.parse.quote(nist_modes[mode])}={urllib.parse.quote(identifier, safe="")}'
            )

            def parse_molecule(temp_content):
                items = resolver.parse_items_from_html(
                    temp_content,
                    None,
                    [
                        ("html", '<h1 id="Top">(.*?)</h1>', [1]),
                        ("html", NIST_Webbook_ID_regex, [0, 1]),
                        (
                            "text",
                            rf"InChI: ({resolver.InChI_regex_compiled.pattern[1:-1]})",
                            [0, 1],
                        ),
                        (
                            "text",
                            f"CAS Registry Number: {resolver.CAS_regex}",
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
                synonyms = resolver.filter_and_sort_synonyms(synonyms)
                CAS = resolver.filter_and_sort_CAS(CAS)
                SMILES = resolver.InChI_to_SMILES(inchi)

                if resolver.check_SMILES(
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
                relevant_response_text = resolver.normalize_html(response_text)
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
                            temp_result = resolver.get_molecule_from_NIST(
                                id,
                                "cas",
                                required_formula,
                                required_charge,
                                required_structure_type,
                            )
                            if temp_result is not None:
                                temp_result.mode = mode_used
                                molecules.append(temp_result)

    return resolver.filter_and_combine_molecules(
        molecules, required_formula, required_charge, required_structure_type
    )


class NISTServiceAdapter(ModeDrivenAdapter):
    name = "nist"
    supported_modes = ("formula", "name", "cas", "smiles")
    fetch_method_name = "get_molecule_from_NIST"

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
