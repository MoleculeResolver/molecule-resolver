"""Interactive, prompt based resolution of single molecules."""

from typing import Optional
from prompt_toolkit import PromptSession
from prompt_toolkit.shortcuts import yes_no_dialog
from moleculeresolver.molecule import Molecule

class InteractiveMixin:
    """Mixin for MoleculeResolver: interactive, prompt based resolution of single molecules."""

    def find_single_molecule_interactively(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """Interactively searches for a single molecule based on user input.

        This method prompts the user to input various identifiers for a molecule and
        attempts to find a matching molecule that satisfies all specified requirements.
        It allows for iterative refinement of the search based on user feedback.

        Args:
            identifiers (list[str]): Initial list of identifiers for the molecule.

            modes (Optional[list[str]]): List of modes corresponding to each identifier.
            Defaults to ['name'].

            required_formula (Optional[str]): The required molecular formula.
            Defaults to None.

            required_charge (Optional[int]): The required molecular charge.
            Defaults to None.

            required_structure_type (Optional[str]): The required structure type.
            Defaults to None.

        Returns:
            Optional[Molecule]: A Molecule object if a matching molecule is found and
            confirmed by the user, None if the search is aborted or no matching
            molecule is found.

        Raises:
            Various exceptions may be raised during the molecule search process.

        Notes:
            - The method uses a combination of automated searches and user input.
            - It supports various input formats including PubChem CID, name, CAS number,
              SMILES, and InChI.
            - The user can view and confirm the molecular structure before accepting
              the result.
            - If no synonyms are found, the user is prompted to provide a name for
              the molecule.
            - The method allows the user to input or confirm the CAS number.

        """
        (
            flattened_identifiers,
            flattened_modes,
            synonyms,
            CAS,
            given_SMILES,
        ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
            context="find_single",
        )

        SMILES = None
        start_geometry_comment = None

        # print header
        print("------------------------------------")
        formula = ""
        if required_formula is not None:
            formula = " | formula: " + required_formula
        charge = ""
        if required_charge is not None:
            charge = " | charge: " + str(required_charge)
        print(f"Searching for molecule {formula} {charge}")
        print("with the following identifiers:")
        for identifier, mode in zip(
            flattened_identifiers, flattened_modes, strict=True
        ):
            print(mode + ":", identifier)
        print("")

        mode = ""
        return_value = ""
        mode_used = "interactive"
        prompt_session = PromptSession()
        # regex for inchi, inchikey, SMILES, etc.
        # https://gist.github.com/lsauer/1312860/264ae813c2bd2c27a769d261c8c6b38da34e22fb
        while SMILES is None:
            if given_SMILES is not None:
                return_value = given_SMILES
            else:
                return_value = prompt_session.prompt(
                    "Please input the pubchem cid, name, CAS, SMILES, InChI or none to skip:",
                    default=str(return_value),
                )

            if return_value.lower() == "none":
                return None

            identifier = return_value
            try:
                return_value = int(return_value)
                mode = "cid"
                identifier = str(return_value)
            except Exception:
                if self.is_valid_SMILES(return_value):
                    mode = "smiles"
                elif self.is_valid_CAS(return_value):
                    mode = "cas"
                elif self.is_valid_InChI(return_value):
                    mode = "inchi"
                else:
                    mode = "name"

            try:
                if mode == "smiles":
                    (
                        temptative_SMILES,
                        temptative_synonyms,
                        temptative_CAS,
                        temptative_start_geometry_comment,
                        mode_used,
                    ) = (identifier, synonyms, CAS, "manual geometry", "interactive")
                else:
                    cmp = self.find_single_molecule(
                        [identifier], [mode], required_formula, required_charge
                    )
                    (
                        temptative_SMILES,
                        temptative_synonyms,
                        temptative_CAS,
                        temptative_start_geometry_comment,
                        mode_used,
                    ) = (
                        (
                            cmp.SMILES,
                            cmp.synonyms,
                            cmp.CAS,
                            cmp.additional_information,
                            cmp.mode,
                        )
                        if cmp is not None
                        else (None, [], [], "", "")
                    )
            except Exception:
                if mode == "cid":
                    print(
                        "There was a problem retreiving the molecule from pubchem. Does it exist?"
                    )

            if self.check_SMILES(
                temptative_SMILES,
                required_formula,
                required_charge,
                required_structure_type,
            ):
                temptative_synonyms = self.filter_and_sort_synonyms(
                    synonyms + temptative_synonyms
                )
                if len(temptative_synonyms) == 0:
                    possible_name = ""
                    while True:
                        possible_name = prompt_session.prompt(
                            "Input one name for the molecule", default=possible_name
                        )
                        if yes_no_dialog("Is this name correct?").run():
                            break
                    temptative_synonyms = [possible_name]

                temp_mol = self.get_from_SMILES(temptative_SMILES)

                if temp_mol is not None:
                    self.show_mol_and_pause(temp_mol, temptative_synonyms[0])
                else:
                    print(
                        "Error: Image could not be gernerated from SMILES, this however does not mean always that the SMILES ist wrong."
                    )

                if yes_no_dialog(
                    title="Confirmation", text="Is the molecule structure correct?"
                ).run():
                    SMILES = temptative_SMILES
                    synonyms = temptative_synonyms
                    CAS.update(temptative_CAS)
                    temptative_CAS = CAS
                    start_geometry_comment = temptative_start_geometry_comment

                    while True:
                        temptative_CAS = prompt_session.prompt(
                            "Input valid CAS or empty:",
                            default=",".join(temptative_CAS),
                        )

                        if len(temptative_CAS) == 0 or all(
                            [
                                self.is_valid_CAS(x.strip())
                                for x in temptative_CAS.split(",")
                            ]
                        ):
                            CAS = temptative_CAS.split(",")
                            break
        SMILES = self.standardize_SMILES(SMILES)

        return Molecule(
            SMILES,
            synonyms,
            list(CAS),
            start_geometry_comment,
            mode_used,
            "interactive",
            1,
        )
