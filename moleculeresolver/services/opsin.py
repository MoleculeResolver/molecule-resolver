"""OPSIN (local Java executable).

Service functions take the MoleculeResolver as first argument and are
bound to it as methods of the same name.
"""

from contextlib import closing
from functools import cache
import json
import os
import re
import subprocess
import tempfile
from typing import Optional
import urllib.parse
import uuid
import warnings
import requests
from rdkit import Chem

from moleculeresolver.chem.name_claims import (
    NAME_DIAGNOSTIC_CODES,
    UNPARSED,
    NameParse,
    name_parse_from_opsin_xml,
    parse_opsin_cli_diagnostics,
    stereo_counts,
)
from moleculeresolver.errors import ServiceRequestError
from moleculeresolver.molecule import Molecule
from moleculeresolver.services.base import ServiceAdapter, ServiceSearchResult


def _ensure_OPSIN_executable(resolver) -> None:
    """Find java and the OPSIN jar (bundled, or the newest release if downloadable)."""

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


@cache
def _get_and_run_OPSIN_executable(
    resolver, names: tuple[str], allow_uninterpretable_stereo: Optional[bool] = False
) -> list[Optional[str]]:

    _ensure_OPSIN_executable(resolver)

    # execute opsin
    if resolver._OPSIN_tempfolder is None or not os.path.exists(
        resolver._OPSIN_tempfolder.name
    ):
        resolver._OPSIN_tempfolder = tempfile.TemporaryDirectory(
            prefix="OPSIN_tempfolder_", ignore_cleanup_errors=True
        )

    unique_id = str(uuid.uuid4())  # needed for multiple runs in parallel
    input_file = os.path.join(resolver._OPSIN_tempfolder.name, f"input_{unique_id}.txt")
    # OPSIN writes its diagnostics (APPEARS_AMBIGUOUS, STEREOCHEMISTRY_IGNORED) to
    # stderr without the name they belong to. An unparsable sentinel after each name
    # makes OPSIN print a line naming the sentinel, so the stderr lines between two
    # sentinels belong to the name in between. Its output line is empty and dropped.
    sentinel_tag = unique_id.replace("-", "")[:8].upper()
    interleaved = []
    for i, name in enumerate(names):
        interleaved.append(name)
        interleaved.append(f"MRSENTINEL{i}X{sentinel_tag}")
    with open(input_file, "w", encoding="utf8") as f:
        f.write("\n".join(interleaved))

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

    completed = subprocess.run(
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
    if len(output_values) == len(interleaved) + 1 and output_values[-1] == "":
        output_values = output_values[:-1]

    if len(output_values) != len(interleaved):
        raise RuntimeError(
            "There was a problem parsing the OPSIN offline output file."
        )
    SMILES = [value.strip() for value in output_values[0::2]]

    stderr = completed.stderr or b""
    if isinstance(stderr, bytes):
        stderr = stderr.decode("utf8", errors="replace")
    diagnostics = _split_OPSIN_stderr_by_sentinel(stderr, len(names), sentinel_tag)
    store = resolver.__dict__.setdefault("_OPSIN_cli_diagnostics", {})
    for name, codes in zip(names, diagnostics):
        store[name] = codes

    return SMILES


def get_OPSIN_name_parses(resolver, names: list[str]) -> dict[str, NameParse]:
    """OPSIN's parse of each name, from the parse trees ``opsin.jar -v`` prints.

    One java run for all names. Results are kept on the resolver, so each name is
    parsed once. If java or the jar is missing, or the output cannot be read, the
    names get ``UNPARSED`` and the callers fall back to regular expressions. The
    verbose output is OPSIN's debug log, not an interface, so this is read
    defensively.
    """
    store = resolver.__dict__.setdefault("_OPSIN_name_parses", {})
    missing = list(dict.fromkeys(n for n in names if n and n not in store))
    if missing:
        try:
            parses = _run_OPSIN_verbose(resolver, missing)
        except Exception:
            parses = [UNPARSED] * len(missing)
        for name, parse in zip(missing, parses):
            store[name] = parse
    return {name: store.get(name, UNPARSED) for name in names if name}


def _local_OPSIN_jar(resolver) -> Optional[str]:
    """The OPSIN jar in use, or the bundled one; never downloads."""
    path = resolver._OPSIN_executable_path
    if path and os.path.exists(path):
        return path
    jars = sorted(
        f for f in os.listdir(resolver._module_path)
        if f.startswith("opsin") and f.endswith(".jar")
    )
    return os.path.join(resolver._module_path, jars[-1]) if jars else None


def _run_OPSIN_verbose(resolver, names: list[str]) -> list[NameParse]:
    jar = _local_OPSIN_jar(resolver)
    if not resolver._java_path or not jar:
        return [UNPARSED] * len(names)
    if resolver._OPSIN_tempfolder is None or not os.path.exists(
        resolver._OPSIN_tempfolder.name
    ):
        resolver._OPSIN_tempfolder = tempfile.TemporaryDirectory(
            prefix="OPSIN_tempfolder_", ignore_cleanup_errors=True
        )
    unique_id = str(uuid.uuid4())
    sentinel_tag = unique_id.replace("-", "")[:8].upper()
    interleaved = []
    for i, name in enumerate(names):
        interleaved.append(name)
        interleaved.append(f"MRSENTINEL{i}X{sentinel_tag}")
    input_file = os.path.join(resolver._OPSIN_tempfolder.name, f"verbose_{unique_id}.txt")
    with open(input_file, "w", encoding="utf8") as f:
        f.write("\n".join(interleaved))
    completed = subprocess.run(
        [
            resolver._java_path,
            "-jar",
            jar,
            "-v",
            "-osmi",
            f"verbose_{unique_id}.txt",
            f"verbose_out_{unique_id}.txt",
        ],
        capture_output=True,
        cwd=resolver._OPSIN_tempfolder.name,
    )
    log = completed.stderr or b""
    if isinstance(log, bytes):
        log = log.decode("utf8", errors="replace")
    return _split_OPSIN_verbose_log(log, len(names), sentinel_tag)


def _split_OPSIN_verbose_log(log: str, number_of_names: int, sentinel_tag: str) -> list[NameParse]:
    """Assign the first parse tree after each name to it, using the sentinels."""
    sentinel = re.compile(rf"MRSENTINEL(\d+)X{re.escape(sentinel_tag)}")
    chunks: list[list[str]] = [[] for _ in range(number_of_names)]
    current = 0
    for line in log.splitlines():
        m = sentinel.search(line)
        if m:
            current = int(m.group(1)) + 1
            continue
        if current < number_of_names:
            chunks[current].append(line)
    parses = []
    for lines in chunks:
        text = "\n".join(lines)
        m = re.search(r"<molecule\b.*?</molecule>", text, flags=re.DOTALL)
        parses.append(name_parse_from_opsin_xml(m.group(0)) if m else UNPARSED)
    return parses


def _split_OPSIN_stderr_by_sentinel(
    stderr: str, number_of_names: int, sentinel_tag: str
) -> list[list[str]]:
    """Assign OPSIN's stderr diagnostics to the names, using the sentinels between them."""
    sentinel = re.compile(rf"MRSENTINEL(\d+)X{re.escape(sentinel_tag)}")
    lines_by_name: list[list[str]] = [[] for _ in range(number_of_names)]
    current = 0
    for line in stderr.splitlines():
        m = sentinel.search(line)
        if m:
            current = int(m.group(1)) + 1
            continue
        if current < number_of_names:
            lines_by_name[current].append(line)
    return [parse_opsin_cli_diagnostics("\n".join(lines)) for lines in lines_by_name]


def OPSIN_cli_diagnostics(resolver, name: str) -> list[str]:
    """Name diagnostics the local OPSIN reported for ``name`` in this session."""
    return list(resolver.__dict__.get("_OPSIN_cli_diagnostics", {}).get(name, []))


def _warnings_from_information(additional_information: Optional[str]) -> Optional[list[str]]:
    """The OPSIN warnings kept in additional_information, or None if there are none."""
    if not additional_information or "WARNINGS:" not in additional_information:
        return None
    text = additional_information.split("WARNINGS:", 1)[1]
    return [w.strip() for w in re.split(r"[,;]", text) if w.strip()]


def _is_acceptable_OPSIN_result(molecule: Molecule, allow_warnings: bool, allow_name_diagnostics: bool) -> bool:
    """Whether an OPSIN result is returned, given how its warnings may be used.

    A result whose only warnings say that the name does not determine the structure
    is returned when allow_name_diagnostics is True: with APPEARS_AMBIGUOUS always
    (the label position is a choice, which the flag reports), with
    STEREOCHEMISTRY_IGNORED only if the structure has no unassigned stereo elements,
    so the ignored descriptor did not carry the stereochemistry.
    """
    if allow_warnings or not molecule.additional_information:
        return True
    if molecule.additional_information == "allow_uninterpretable_stereo":
        return False
    warnings_ = _warnings_from_information(molecule.additional_information)
    if warnings_ is None or "allow_uninterpretable_stereo" in molecule.additional_information:
        return False
    if not allow_name_diagnostics or not set(warnings_) <= set(NAME_DIAGNOSTIC_CODES):
        return False
    if "STEREOCHEMISTRY_IGNORED" in warnings_:
        mol = Chem.MolFromSmiles(molecule.SMILES) if molecule.SMILES else None
        if mol is None:
            return False
        _, unassigned = stereo_counts(mol)
        return unassigned == 0
    return True



def _information_with_diagnostics(information: str, diagnostics: list[str]) -> str:
    """additional_information for an offline result, with its name diagnostics."""
    parts = [information] if information else []
    if diagnostics:
        parts.append("WARNINGS: " + ", ".join(diagnostics))
    return "; ".join(parts)


def get_molecule_from_OPSIN(
    resolver,
    name: str,
    required_formula: Optional[str] = None,
    required_charge: Optional[int] = None,
    required_structure_type: Optional[str] = None,
    allow_warnings: Optional[bool] = False,
    allow_name_diagnostics: Optional[bool] = True,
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
        allow_name_diagnostics (Optional[bool]): If True (default), accept results whose
            only warnings say that the name does not determine the structure:
            APPEARS_AMBIGUOUS (e.g. the position of an isotopic label), and
            STEREOCHEMISTRY_IGNORED when the structure has no unassigned stereo
            elements. The warnings stay in additional_information, so the choice OPSIN
            made is reported. See docs/name_diagnostics.md.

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
                additional_information = _information_with_diagnostics(
                    "allow_uninterpretable_stereo" if allow_warnings else "",
                    OPSIN_cli_diagnostics(resolver, name),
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

    molecules = [
        m
        for m in molecules
        if _is_acceptable_OPSIN_result(m, allow_warnings, allow_name_diagnostics)
    ]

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
                        additional_information=_information_with_diagnostics(
                            "allow_uninterpretable_stereo"
                            if allow_uninterpretable_stereo
                            else "",
                            OPSIN_cli_diagnostics(resolver, name),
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
