"""Splitting salts into ions with stoichiometric coefficients."""

from typing import Optional
from rdkit import Chem
from moleculeresolver.molecule import Molecule

class SaltsMixin:
    """Mixin for MoleculeResolver: splitting salts into ions with stoichiometric coefficients."""

    def find_salt_molecules_and_stoichometric_coefficients(
        self,
        identifiers: list[str],
        modes: Optional[list[str]] = ["name"],
        required_formula: Optional[str] = None,
        required_charge: Optional[int] = None,
        required_structure_type: Optional[str] = None,
        services_to_use: Optional[list[str]] = None,
        search_iupac_name: Optional[bool] = False,
        interactive: Optional[bool] = False,
        minimum_number_of_crosschecks: Optional[int] = 1,
        ignore_exceptions: Optional[bool] = False,
    ) -> tuple[list, list[int]]:
        """Finds salt molecules based on the provided identifiers and criteria.

        This method searches for salt molecules using the specified identifiers and optional parameters.
        It checks the structure type, charge, and other attributes to ensure accurate identification
        of salt compounds. If the search is unsuccessful, it attempts to derive information from
        synonyms or provided SMILES strings.

        Args:
            identifiers (list[str]): A list of identifiers for the salt to search for.

            modes (Optional[list[str]]): The modes of identification for the identifiers.
            Defaults to ['name'].

            required_formula (Optional[str]): A chemical formula that the molecules must match.
            Defaults to None, meaning no specific formula is required.

            required_charge (Optional[int]): The charge that the molecules must possess.
            Defaults to None, which sets the charge to 0.

            required_structure_type (Optional[str]): The required structure type
            (e.g., "salt"). Defaults to None, which defaults to "salt".

            services_to_use (Optional[list[str]]): Specific services to be used for
            retrieving data. Defaults to None, meaning all services are available.

            search_iupac_name (Optional[bool]): If True, attempts to search using the IUPAC name.
            Defaults to False.

            interactive (Optional[bool]): If True, allows for interactive user input if necessary.
            Defaults to False.

            minimum_number_of_crosschecks (Optional[int]): Minimum number of services
            to cross-check for validity. Defaults to 1.

            ignore_exceptions (Optional[bool]): If True, ignores exceptions that may occur during
            the search process. Defaults to False.

        Returns:
            tuple[list, list[int]]: A tuple containing:

                - A list of found molecules, where each molecule is represented as a tuple of
                  relevant information.
                - A list of stoichiometric coefficients corresponding to the found molecules.

        Raises:
            ValueError: If the provided SMILES does not represent a salt.
            NotImplementedError: If the functionality for salts with more than 2 ions is invoked.

        Example:
            >>> find_salt_molecules_and_stoichometric_coefficients(["NaCl", "sodium chloride"], modes=['name', 'name'], required_charge=0)
            ([salt_molecule, cation_molecule, anion_molecule], [...stoichiometric coefficients...])
        """
        (
            flattened_identifiers,
            flattened_modes,
            synonyms,
            CAS,
            given_SMILES,
        ) = self._check_and_flatten_identifiers_and_modes(identifiers, modes)
        CAS = list(CAS)

        if given_SMILES:
            if not self.check_structure_type(given_SMILES, "salt"):
                raise ValueError("The given SMILES is not a salt.")

        if required_charge is None:
            required_charge = 0

        if required_structure_type is None:
            required_structure_type = "salt"

        if minimum_number_of_crosschecks is None:
            minimum_number_of_crosschecks = 1

        salt_molecule = self.find_single_molecule_crosschecked(
            identifiers,
            modes=modes,
            required_formula=required_formula,
            required_charge=required_charge,
            required_structure_type=required_structure_type,
            services_to_use=services_to_use,
            search_iupac_name=search_iupac_name,
            minimum_number_of_crosschecks=minimum_number_of_crosschecks,
            ignore_exceptions=ignore_exceptions,
        )

        if not salt_molecule:
            salt_molecule = Molecule(
                given_SMILES,
                synonyms,
                CAS,
                "given identifiers: " + ", ".join(flattened_identifiers),
                ", ".join(flattened_modes),
                "automatic",
                1,
            )

            if interactive:
                salt_molecule = self.find_single_molecule(
                    identifiers,
                    modes=modes,
                    required_formula=required_formula,
                    required_charge=required_charge,
                    required_structure_type=required_structure_type,
                    services_to_use=[],
                    search_iupac_name=search_iupac_name,
                    interactive=interactive,
                    ignore_exceptions=ignore_exceptions,
                )

        all_molecules = []
        stoichometric_coefficients = []
        if salt_molecule:
            all_molecules.append(salt_molecule)
            stoichometric_coefficients.append(-1)
            SMILES = salt_molecule.SMILES

            ionic_SMILES_list = []
            if self.is_valid_SMILES(SMILES):
                if SMILES.count(".") > 0:
                    ionic_SMILES_list = SMILES.split(".")
                    ionic_SMILES_list = [
                        self.standardize_SMILES(smi) for smi in ionic_SMILES_list
                    ]
                    SMILES = ".".join(ionic_SMILES_list)
                    ionic_SMILES_set = set(ionic_SMILES_list)
                    if not len(ionic_SMILES_set) > 1:
                        raise ValueError("SMILES does not represent a salt")

                charge_sum = 0
                for ionic_SMILES in ionic_SMILES_set:

                    ionic_mol = self.get_from_SMILES(ionic_SMILES)
                    ionic_charge = Chem.rdmolops.GetFormalCharge(ionic_mol)

                    ionic_molecule = self.find_single_molecule_crosschecked(
                        ionic_SMILES,
                        modes="SMILES",
                        required_charge=ionic_charge,
                        required_structure_type="ion",
                        services_to_use=services_to_use,
                        search_iupac_name=search_iupac_name,
                        minimum_number_of_crosschecks=minimum_number_of_crosschecks,
                        ignore_exceptions=ignore_exceptions,
                    )

                    if not ionic_molecule:
                        ionic_molecule = Molecule(
                            ionic_SMILES,
                            [],
                            [],
                            "taken from salt SMILES",
                            "smiles",
                            "manual",
                            1,
                        )
                        if interactive:
                            ionic_molecule = self.find_single_molecule(
                                ionic_SMILES,
                                modes="SMILES",
                                required_charge=ionic_charge,
                                required_structure_type="ion",
                                services_to_use=[],
                                search_iupac_name=search_iupac_name,
                                interactive=interactive,
                                ignore_exceptions=ignore_exceptions,
                            )

                    if ionic_molecule:
                        stoichometric_coefficients.append(SMILES.count(ionic_SMILES))
                        charge_sum += stoichometric_coefficients[-1] * ionic_charge
                        all_molecules.append(ionic_molecule)

                if charge_sum != 0:
                    all_molecules = [salt_molecule]
                    stoichometric_coefficients = [-1]

        # not all molecules have been found
        if len(all_molecules) < 3:
            cation_molecule = None
            anion_molecule = None
            all_molecules = []
            if salt_molecule is not None:
                all_molecules.append(salt_molecule)
                stoichometric_coefficients = [-1]

            for synonym in synonyms:
                synonym_parts = synonym.split(" ")
                possible_cation_name = synonym_parts[0]

                cation_molecule = self.find_single_molecule_crosschecked(
                    possible_cation_name,
                    modes=["name"],
                    required_charge="positive",
                    required_structure_type="ion",
                    services_to_use=services_to_use,
                    search_iupac_name=search_iupac_name,
                    minimum_number_of_crosschecks=minimum_number_of_crosschecks,
                    ignore_exceptions=ignore_exceptions,
                )

                if not cation_molecule and interactive:
                    cation_molecule = self.find_single_molecule(
                        possible_cation_name,
                        modes=["name"],
                        required_charge="positive",
                        required_structure_type="ion",
                        services_to_use=[],
                        search_iupac_name=search_iupac_name,
                        interactive=interactive,
                        ignore_exceptions=ignore_exceptions,
                    )

                possible_anion_name = " ".join(synonym_parts[1:])

                anion_molecule = self.find_single_molecule_crosschecked(
                    possible_anion_name,
                    modes=["name"],
                    required_charge="negative",
                    required_structure_type="ion",
                    services_to_use=services_to_use,
                    search_iupac_name=search_iupac_name,
                    minimum_number_of_crosschecks=minimum_number_of_crosschecks,
                    ignore_exceptions=ignore_exceptions,
                )

                if not anion_molecule and interactive:
                    anion_molecule = self.find_single_molecule(
                        possible_anion_name,
                        modes=["name"],
                        required_charge="negative",
                        required_structure_type="ion",
                        services_to_use=[],
                        search_iupac_name=search_iupac_name,
                        interactive=interactive,
                        ignore_exceptions=ignore_exceptions,
                    )

                if cation_molecule and anion_molecule:
                    all_molecules.append(cation_molecule)
                    all_molecules.append(anion_molecule)

                if ionic_SMILES_list:
                    if len(all_molecules) == len(set(ionic_SMILES_list)):
                        break
                else:
                    if len(all_molecules) > 2:
                        break

            if len(all_molecules) > 2:
                if len(all_molecules) != 3:
                    raise NotImplementedError(
                        "Automatic searching for salts with more than 2 ions has not been implemented."
                    )

                cation_charge = Chem.rdmolops.GetFormalCharge(
                    self.get_from_SMILES(cation_molecule.SMILES)
                )
                anion_charge = Chem.rdmolops.GetFormalCharge(
                    self.get_from_SMILES(anion_molecule.SMILES)
                )

                if cation_charge >= abs(anion_charge):
                    if cation_charge % abs(anion_charge) == 0:
                        stoichometric_coefficients.append(1)
                        stoichometric_coefficients.append(
                            abs(int(cation_charge / anion_charge))
                        )
                    else:
                        stoichometric_coefficients.append(abs(anion_charge))
                        stoichometric_coefficients.append(abs(cation_charge))
                else:
                    if abs(anion_charge) % cation_charge == 0:
                        stoichometric_coefficients.append(
                            abs(int(anion_charge / cation_charge))
                        )
                        stoichometric_coefficients.append(1)
                    else:
                        stoichometric_coefficients.append(abs(anion_charge))
                        stoichometric_coefficients.append(abs(cation_charge))

                if stoichometric_coefficients[0] != -1:
                    temp_smiles = stoichometric_coefficients[1] * [cation_molecule[0]]
                    temp_smiles.extend(
                        stoichometric_coefficients[2] * [anion_molecule[0]]
                    )
                    salt_molecule = (
                        self.standardize_SMILES(".".join(temp_smiles)),
                        synonyms,
                        list(CAS),
                        "from consisting ions",
                        "smiles",
                        "automatic",
                        1,
                    )
                    all_molecules.insert(0, salt_molecule)
                    stoichometric_coefficients.insert(0, -1)

                if not salt_molecule.SMILES:
                    salt_SMILES_parts = []
                    for stoichometric_coefficient, molecule in zip(
                        stoichometric_coefficients, all_molecules
                    ):
                        if stoichometric_coefficient > 0:
                            salt_SMILES_parts.extend(
                                [molecule.SMILES] * stoichometric_coefficient
                            )

                    salt_molecule.SMILES = self.standardize_SMILES(
                        ".".join(salt_SMILES_parts)
                    )

        if len(all_molecules) < 3:
            stoichometric_coefficients = []

        return all_molecules, stoichometric_coefficients
