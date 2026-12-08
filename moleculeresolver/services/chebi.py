"""ChEBI.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from functools import cache
import json
import requests
from typing import Optional
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def get_molecule_from_ChEBI(
    resolver,
    identifier: str,
    mode: str,
    required_formula: Optional[str] = None,
    required_charge: Optional[int] = None,
    required_structure_type: Optional[str] = None,
) -> Optional[Molecule]:
    """
    Retrieve a molecule from ChEBI based on the provided identifier and mode.

    Queries the ChEBI database to retrieve molecule information based on various identifiers.

    Args:
        identifier (str): The identifier to search for.
        mode (str): The type of identifier (e.g., 'name', 'cas', 'formula', 'smiles', 'inchi', 'inchikey').
        required_formula (Optional[str]): The expected molecular formula.
        required_charge (Optional[int]): The expected molecular charge.
        required_structure_type (Optional[str]): The expected structure type.

    Returns:
        Optional[Molecule]: A Molecule object if found and meets all requirements, None otherwise.

    Raises:
        ValueError: If the input parameters fail validation.

    Notes:
        - Checks a cache for previously retrieved molecules.
        - Uses the ChEBI web services API to query the database.
        - Extracts SMILES, synonyms, CAS numbers, and ChEBI ID.
        - Filters results based on required formula, charge, and structure type.
        - Combines multiple matching molecules into a single result if necessary.
        - Uses resilient network requests to handle potential connection issues.
    """
    if required_formula is None:
        if mode == "formula":
            required_formula = identifier

    resolver._check_parameters(
        services="chebi",
        modes=mode,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        required_formulas=required_formula,
    )

    with resolver.query_molecule_cache("chebi", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            ChEBI_ENDPOINT = "https://www.ebi.ac.uk/chebi/backend/api/public"

            mode_mapping_advanced_search = {
                "name": "name",
                "cas": "database_references",
                "inchi": "inchi",
                "inchikey": "inchikey",
                "formula": "formula",
            }

            if mode in mode_mapping_advanced_search:

                data = {
                    "text_search_specification": {
                        "and_specification": [
                            {
                                "text": identifier,
                                "category": mode_mapping_advanced_search[mode],
                            }
                        ]
                    }
                }
                if mode == "formula":
                    {
                        "formula_specification": {
                            "and_specification": [{"term": identifier}]
                        }
                    }
                search_response_text = resolver._resilient_request(
                    f"{ChEBI_ENDPOINT}/advanced_search/?three_star_only=false&has_structure=true&page=1&size=1&download=false",
                    request_type="post",
                    json=data,
                )
            else:
                search_response_text = resolver._resilient_request(
                    f"{ChEBI_ENDPOINT}/structure_search/?smiles=CCO&search_type=similarity&similarity=1&three_star_only=false&page=1&size=3&download=false"
                )

            if not search_response_text:
                return None
            else:
                temp_results = json.loads(search_response_text)

                if not temp_results["results"]:
                    return None

                ChEBI_ID = temp_results["results"][0]["_id"]
                entity_response_text = resolver._resilient_request(
                    f"{ChEBI_ENDPOINT}/compound/{ChEBI_ID}/?format=json"
                )
                entity = json.loads(entity_response_text)
                SMILES = entity["default_structure"]["smiles"]
                synonyms = []
                if "IUPAC NAME" in entity["names"]:
                    synonyms.extend(
                        [v["name"] for v in entity["names"]["IUPAC NAME"]]
                    )
                if "SYNONYM" in entity["names"]:
                    synonyms.extend([v["name"] for v in entity["names"]["SYNONYM"]])
                if "BRAND NAME" in entity["names"]:
                    synonyms.extend(
                        [v["name"] for v in entity["names"]["BRAND NAME"]]
                    )

                synonyms = resolver.filter_and_sort_synonyms(synonyms)

                CAS = []
                if "database_accessions" in entity:
                    if "CAS" in entity["database_accessions"]:
                        CAS = resolver.filter_and_sort_CAS(
                            [
                                v["accession_number"]
                                for v in entity["database_accessions"]["CAS"]
                            ]
                        )

                molecule = Molecule(
                    SMILES,
                    synonyms,
                    CAS,
                    str(entity["id"]),
                    mode,
                    service="chebi",
                )
                molecules.append(molecule)

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )


class ChEBIServiceAdapter(ModeDrivenAdapter):
    name = "chebi"
    supported_modes = ("name", "cas", "formula", "smiles", "inchi", "inchikey")
    fetch_method_name = "get_molecule_from_ChEBI"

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
