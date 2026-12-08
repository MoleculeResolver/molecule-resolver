"""ChEMBL REST API.

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from functools import cache
import json
from typing import Optional
import urllib.parse
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ModeDrivenAdapter, ServiceSearchResult


def get_molecule_from_ChEMBL(
    resolver,
    identifier: str,
    mode: str,
    required_formula: Optional[str] = None,
    required_charge: Optional[int] = None,
    required_structure_type: Optional[str] = None,
) -> Optional[Molecule]:
    """
    Retrieve a molecule from ChEMBL based on the provided identifier and mode.

    Uses the public ChEMBL REST API (no API key needed). Names are matched
    exactly (case-insensitive) against ChEMBL's preferred names and synonyms,
    so no fuzzy full-text hits are returned.

    Args:
        identifier (str): The chemical identifier to search for.
        mode (str): The identifier type: name, smiles or inchikey.
        required_formula (Optional[str]): The expected molecular formula.
        required_charge (Optional[int]): The expected molecular charge.
        required_structure_type (Optional[str]): The expected structure type.

    Returns:
        Optional[Molecule]: A Molecule object if found and meets all requirements, None otherwise.

    Raises:
        ValueError: If the input parameters fail validation.

    Notes:
        - Checks a cache for previously retrieved molecules.
        - Molecules without a structure (e.g. some biologics) are skipped.
        - CAS numbers are taken from the synonyms ChEMBL lists for the molecule.
    """
    resolver._check_parameters(
        identifiers=identifier,
        modes=mode,
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="chembl",
    )

    with resolver.query_molecule_cache("chembl", mode, identifier) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            endpoint = "https://www.ebi.ac.uk/chembl/api/data/molecule"
            quoted = urllib.parse.quote(identifier.strip(), safe="")

            # Only the first molecule with a structure is used, so ask for exactly
            # that and only for the fields that are read. ChEMBL ignores nested
            # selections such as molecule_structures.canonical_smiles, so the
            # molfile and InChI inside molecule_structures are still sent.
            only = (
                "only=molecule_chembl_id,pref_name,molecule_structures,"
                "molecule_synonyms"
            )
            first_with_structure = f"molecule_structures__isnull=false&limit=1&{only}"

            if mode == "inchikey":
                urls = [f"{endpoint}/{quoted}.json?{only}"]
            elif mode == "smiles":
                urls = [
                    f"{endpoint}.json?molecule_structures__canonical_smiles__flexmatch={quoted}&{first_with_structure}"
                ]
            else:
                urls = [
                    f"{endpoint}.json?molecule_synonyms__molecule_synonym__iexact={quoted}&{first_with_structure}",
                    f"{endpoint}.json?pref_name__iexact={quoted}&{first_with_structure}",
                ]

            entities = []
            for url in urls:
                response_text = resolver._resilient_request(
                    url, max_retries=3, kwargs={"timeout": 60}
                )
                if not response_text:
                    continue
                data = json.loads(response_text)
                entities = data["molecules"] if "molecules" in data else [data]
                if entities:
                    break

            for entity in entities:
                structures = entity.get("molecule_structures") or {}
                SMILES = structures.get("canonical_smiles")
                if not SMILES or not resolver.is_valid_SMILES(SMILES):
                    continue

                synonyms = [
                    s["molecule_synonym"]
                    for s in (entity.get("molecule_synonyms") or [])
                    if s.get("molecule_synonym")
                ]
                if entity.get("pref_name"):
                    synonyms.append(entity["pref_name"])
                # the cache does not allow pipe symbols in synonyms
                synonyms = [s for s in synonyms if "|" not in s]

                molecules.append(
                    Molecule(
                        SMILES,
                        resolver.filter_and_sort_synonyms(synonyms),
                        resolver.filter_and_sort_CAS(synonyms),
                        entity["molecule_chembl_id"],
                        mode,
                        service="chembl",
                        identifier=identifier,
                    )
                )
                break

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )


class ChEMBLServiceAdapter(ModeDrivenAdapter):
    name = "chembl"
    supported_modes = ("name", "smiles", "inchikey")
    fetch_method_name = "get_molecule_from_ChEMBL"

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
