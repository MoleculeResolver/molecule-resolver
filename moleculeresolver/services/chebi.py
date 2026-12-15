"""ChEBI.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

import html
import json
from typing import Optional
import urllib.parse

import regex
from rdkit import Chem

from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


_HTML_TAG = regex.compile(r"<[^>]+>")


def _normalized_name(resolver, name: str) -> str:
    """A name as ChEBI may write it (HTML markup, Greek letters), for comparison."""
    name = _HTML_TAG.sub("", html.unescape(name or ""))
    name = resolver.clean_chemical_name(name, spell_out_greek_characters=True).lower()
    # optical rotation must survive the removal of punctuation below
    for sign, word in (("(+)", "plus"), ("(-)", "minus"), ("(±)", "pm"), ("(+/-)", "pm")):
        name = name.replace(sign, word)
    # dichloro(difluoro)methane == dichlorodifluoromethane, caffeine-d9 == caffeine d9
    return regex.sub(r"[\s\-‐–()\[\]{}]", "", name)


def _entity_names(entity: dict) -> list[str]:
    names = [entity.get("name") or "", entity.get("ascii_name") or ""]
    for values in (entity.get("names") or {}).values():
        names.extend(v.get("name") or "" for v in values)
    return [n for n in names if n]


def _entity_SMILES(resolver, entity: dict) -> Optional[str]:
    """The entity's SMILES, unless its InChI says otherwise.

    Some ChEBI entries have a SMILES that does not match their InChI; for
    caffeine-d9 (CHEBI:177330) the deuterium atoms were written as carbon. The
    standard InChI is then used.
    """
    structure = entity.get("default_structure") or {}
    SMILES = structure.get("smiles")
    inchi = structure.get("standard_inchi")
    inchikey = structure.get("standard_inchi_key")
    if not inchi or not inchikey:
        return SMILES
    mol = Chem.MolFromSmiles(SMILES) if SMILES else None
    if mol is not None and Chem.MolToInchiKey(mol) == inchikey:
        return SMILES
    SMILES_from_InChI = resolver.InChI_to_SMILES(inchi)
    return SMILES_from_InChI or SMILES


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
                search_response_text = resolver._resilient_request(
                    f"{ChEBI_ENDPOINT}/advanced_search/?three_star_only=false&has_structure=true&page=1&size=1&download=false",
                    request_type="post",
                    json=data,
                )
            else:
                quoted_SMILES = urllib.parse.quote(identifier, safe="")
                search_response_text = resolver._resilient_request(
                    f"{ChEBI_ENDPOINT}/structure_search/?smiles={quoted_SMILES}&search_type=similarity&similarity=1&three_star_only=false&page=1&size=3&download=false"
                )

            if not search_response_text:
                return None
            else:
                temp_results = json.loads(search_response_text)

                if not temp_results["results"]:
                    return None

                def get_entity(ChEBI_ID):
                    text = resolver._resilient_request(
                        f"{ChEBI_ENDPOINT}/compound/{ChEBI_ID}/?format=json"
                    )
                    return json.loads(text) if text is not None else None

                entity = get_entity(temp_results["results"][0]["_id"])
                if entity is None:
                    return None

                if mode == "name":
                    # the name search is a full-text search: its best hit for
                    # "Glucose" is glucose 6-monomycolate. Only an entity that has
                    # the name searched for is accepted.
                    wanted = _normalized_name(resolver, identifier)

                    def has_name(entity_):
                        return any(
                            _normalized_name(resolver, n) == wanted
                            for n in _entity_names(entity_)
                        )

                    if not has_name(entity):
                        entity = None
                        more_results_text = resolver._resilient_request(
                            f"{ChEBI_ENDPOINT}/advanced_search/?three_star_only=false&has_structure=true&page=1&size=25&download=false",
                            request_type="post",
                            json=data,
                        )
                        more_results = (
                            json.loads(more_results_text)["results"]
                            if more_results_text
                            else []
                        )
                        for hit in more_results[1:]:
                            source = hit.get("_source") or {}
                            hit_names = [source.get("name") or "", source.get("ascii_name") or ""]
                            if any(_normalized_name(resolver, n) == wanted for n in hit_names if n):
                                entity = get_entity(hit["_id"])
                                break
                        if entity is None:
                            return None

                SMILES = _entity_SMILES(resolver, entity)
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
