"""OPSIN (local Java executable).

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from contextlib import closing
from functools import cache
import json
import os
import subprocess
import tempfile
from typing import Optional
import urllib.parse
import uuid
import warnings
import requests

from moleculeresolver.errors import ServiceRequestError
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ServiceAdapter, ServiceSearchResult


@cache
def _get_and_run_OPSIN_executable(
    resolver, names: tuple[str], allow_uninterpretable_stereo: Optional[bool] = False
) -> list[Optional[str]]:

    if not resolver._java_path:
        raise FileNotFoundError(
            "The java installation could not be found. Either it is not installed or its location has not been added to the path environment variable."
        )

    if not resolver._OPSIN_executable_path or not os.path.exists(
        resolver._OPSIN_executable_path
    ):

        # get bundled version
        possible_OPSIN_executables = sorted(
            [
                f
                for f in os.listdir(resolver._module_path)
                if f.startswith("opsin") and f.endswith(".jar")
            ]
        )
        if possible_OPSIN_executables:
            resolver._OPSIN_executable_path = os.path.join(
                resolver._module_path, possible_OPSIN_executables[-1]
            )

        # update_OPSIN_executable
        response_text = resolver._resilient_request(
            "https://api.github.com/repos/dan2097/opsin/releases/latest",
            rejected_status_codes=[403, 404],
        )

        if response_text:
            temp = json.loads(response_text)

            for asset in temp["assets"]:
                new_filename = asset["name"]
                if new_filename.startswith("opsin-cli") and new_filename.endswith(
                    ".jar"
                ):

                    download_url = asset["browser_download_url"]
                    new_filename = download_url.split("/")[-1]
                    if resolver._OPSIN_executable_path:
                        if not resolver._OPSIN_executable_path.endswith(new_filename):
                            os.remove(resolver._OPSIN_executable_path)
                            resolver._OPSIN_executable_path = None

                    if not resolver._OPSIN_executable_path:
                        resolver._OPSIN_executable_path = os.path.join(
                            resolver._module_path, new_filename
                        )
                        with closing(urllib.request.urlopen(download_url)) as r:
                            with open(resolver._OPSIN_executable_path, "wb") as f:
                                for chunk in r:
                                    f.write(chunk)
                    break
        else:
            if "OPSIN_executable_not_available" not in resolver._message_slugs_shown:
                resolver._message_slugs_shown.append("OPSIN_executable_not_available")
                warnings.warn(
                    "The newest version of the OPSIN executable could not be downloaded, "
                    "the version shipped with MoleculeResolver will be used instead."
                )

    # execute opsin
    if resolver._OPSIN_tempfolder is None or not os.path.exists(
        resolver._OPSIN_tempfolder.name
    ):
        resolver._OPSIN_tempfolder = tempfile.TemporaryDirectory(
            prefix="OPSIN_tempfolder_", ignore_cleanup_errors=True
        )

    unique_id = str(uuid.uuid4())  # needed for multiple runs in parallel
    input_file = os.path.join(resolver._OPSIN_tempfolder.name, f"input_{unique_id}.txt")
    with open(input_file, "w", encoding="utf8") as f:
        f.write("\n".join(names))

    # in the future adding the parameter -s would allow getting more structures if the stereo information opsin cannot interpret can be ignored
    cmd = [
        resolver._java_path,
        "-jar",
        resolver._OPSIN_executable_path,
        "-osmi",
        f"input_{unique_id}.txt",
        f"output_{unique_id}.txt",
    ]

    if allow_uninterpretable_stereo:
        cmd.insert(4, "--allowUninterpretableStereo")

    _ = subprocess.run(
        cmd,
        capture_output=True,
        cwd=resolver._OPSIN_tempfolder.name,
    )

    with open(
        os.path.join(resolver._OPSIN_tempfolder.name, f"output_{unique_id}.txt"), "r"
    ) as f:
        output = f.read()

    output_values = output.split("\n")
    # I don't know in what situations, but in some OPSIN adds an empty line at the end of the output file.
    if len(output_values) == len(names) + 1 and output_values[-1] == "":
        output_values = output_values[:-1]

    SMILES = [value.strip() for value in output_values]
    if len(SMILES) != len(names):
        raise RuntimeError(
            "There was a problem parsing the OPSIN offline output file."
        )

    return SMILES



def get_molecule_from_OPSIN(
    resolver,
    name: str,
    required_formula: Optional[str] = None,
    required_charge: Optional[int] = None,
    required_structure_type: Optional[str] = None,
    allow_warnings: Optional[bool] = False,
) -> Optional[Molecule]:
    """
    Retrieve a molecule from OPSIN based on its name.

    Queries the OPSIN (Open Parser for Systematic IUPAC Nomenclature) service
    to convert a chemical name into a molecular structure, with optional constraints.

    Args:
        name (str): The chemical name to be converted to a molecular structure.
        required_formula (Optional[str]): The expected molecular formula.
        required_charge (Optional[int]): The expected molecular charge.
        required_structure_type (Optional[str]): The expected structure type.
        allow_warnings (Optional[bool]): If True, accept results with warnings.

    Returns:
        Optional[Molecule]: A Molecule object if successful, None otherwise.

    Notes:
        - Checks the molecule cache before querying OPSIN.
        - Uses OPSIN's SMILES, or the SMILES from its InChI if that is not valid.
        - Results with warnings are cached too (with the warnings in
          additional_information) and dropped afterwards unless allow_warnings is True,
          so the cache does not depend on allow_warnings.
        - The required formula, charge and structure type are applied after the cache.
        - If the web service fails, the offline OPSIN is used when Java is available;
          otherwise nothing is cached and None is returned with a warning.
        - Names OPSIN cannot parse are cached as "not found".
    """
    SMILES = None
    additional_information = ""
    resolver._check_parameters(
        required_formulas=required_formula,
        required_charges=required_charge,
        required_structure_types=required_structure_type,
        services="opsin",
    )

    with resolver.query_molecule_cache("opsin", "name", name) as (
        entry_available,
        molecules,
    ):
        if not entry_available:
            # OPSIN answers names it cannot parse with 404 and a FAILURE status
            web_error = None
            try:
                response_text = resolver._resilient_request(
                    f"https://www.ebi.ac.uk/opsin/ws/{urllib.parse.quote(name)}.json",
                    accepted_status_codes=[200, 404],
                    rejected_status_codes=[],
                )
            except (ServiceRequestError, requests.exceptions.ConnectionError) as error:
                response_text, web_error = None, error
            temp = None
            if response_text is not None:
                try:
                    temp = json.loads(response_text)
                except json.JSONDecodeError:
                    temp = None

            # results with warnings are cached too and filtered below, so the
            # cache does not depend on allow_warnings; the requirements are
            # applied after the cache as well
            if temp is not None:
                if temp.get("status") in ("SUCCESS", "WARNING"):
                    if resolver.check_SMILES(temp.get("smiles"), None, None, None):
                        SMILES = temp["smiles"]
                    elif temp.get("inchi"):
                        SMILES_from_InChI = resolver.InChI_to_SMILES(temp["inchi"])
                        if resolver.check_SMILES(SMILES_from_InChI, None, None, None):
                            SMILES = SMILES_from_InChI

                    if temp["status"] == "WARNING":
                        additional_information = "WARNINGS: " + ", ".join(
                            temp.get("warnings") or ["unknown"]
                        )

            elif web_error is not None and resolver._java_path:
                # fall back to offline OPSIN
                SMILES = resolver._get_and_run_OPSIN_executable(
                    (name,), allow_uninterpretable_stereo=allow_warnings
                )
                additional_information = (
                    "allow_uninterpretable_stereo" if allow_warnings else ""
                )
                if SMILES:
                    SMILES = SMILES[0]
            elif web_error is not None:
                raise ServiceRequestError(f"OPSIN could not be reached: {web_error}")

            if SMILES:
                molecules.append(
                    Molecule(
                        SMILES,
                        synonyms=[name],
                        service="opsin",
                        mode="name",
                        additional_information=additional_information,
                    )
                )

    if not allow_warnings:
        molecules = [m for m in molecules if not m.additional_information]

    return resolver.filter_and_combine_molecules(
        molecules,
        required_formula,
        required_charge,
        required_structure_type,
    )



def get_molecule_from_OPSIN_batchmode(
    resolver, names: list[str], allow_uninterpretable_stereo: Optional[bool] = False
) -> list[Optional[list[Molecule]]]:
    """
    Convert a batch of chemical names to molecules using OPSIN in offline mode.

    Uses OPSIN to convert a list of chemical names to molecular structures in batch mode.

    Args:
        names (list[str]): A list of chemical names to be converted.
        allow_uninterpretable_stereo (Optional[bool]): Allows OPSIN to ignore uninterpretable stereochemistry.

    Returns:
        list[Optional[list[Molecule]]]: A list where each element corresponds to an input
        identifier. Each element is either a list of Molecule objects (if found) or
        None (if not found or invalid).

    Raises:
        FileNotFoundError: If the Java installation could not be found.
        RuntimeError: If there was a problem parsing the OPSIN offline output file.

    Notes:
        - Checks a cache for previously processed molecules.
        - Downloads the latest version of OPSIN if not already present.
        - Runs OPSIN in offline mode using Java, processing all names in a single batch.
        - Standardizes the SMILES strings returned by OPSIN.
        - Uses a temporary directory for OPSIN operations, cleaned up after use.
    """
    resolver._check_parameters(
        identifiers=names,
        modes="name",
        services="opsin",
        context="get_molecules_batch",
    )

    if not resolver._java_path:
        raise FileNotFoundError(
            "The java installation could not be found. Either it is not installed or its location has not been added to the path environment variable."
        )

    with resolver.query_molecule_cache_batchmode("opsin", "name", names) as (
        identifiers_to_search,
        indices_of_identifiers_to_search,
        results,
    ):
        if len(identifiers_to_search) == 0:
            return results

        SMILES = resolver._get_and_run_OPSIN_executable(
            tuple(identifiers_to_search), allow_uninterpretable_stereo
        )

        for molecule_index, name, smi in zip(
            indices_of_identifiers_to_search,
            identifiers_to_search,
            SMILES,
            strict=True,
        ):
            if smi:
                results[molecule_index] = [
                    Molecule(
                        SMILES=smi,
                        synonyms=[name],
                        mode="name",
                        service="opsin",
                        identifier=name,
                        additional_information=(
                            "allow_uninterpretable_stereo"
                            if allow_uninterpretable_stereo
                            else ""
                        ),
                    )
                ]

        return results


class OPSINServiceAdapter(ServiceAdapter):
    name = "opsin"
    supported_modes = ("name",)
    batch_method_name = "get_molecule_from_OPSIN_batchmode"

    def supports_batch(self, resolver) -> bool:
        # batch mode runs the OPSIN jar locally and therefore needs Java
        return bool(resolver._java_path)

    def fetch_batch(self, resolver, identifiers: list[str], mode: str):
        return resolver.get_molecule_from_OPSIN_batchmode(identifiers, True)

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
        cmp = resolver.get_molecule_from_OPSIN(
            identifier,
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
            additional_information=cmp.additional_information,
            current_service=self.name,
            synonyms=list(cmp.synonyms),
            cas=set(),
        )
