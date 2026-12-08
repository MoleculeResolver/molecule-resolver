"""Structure checks and comparisons between molecules."""

from functools import cache
from typing import Any, Generator, Optional, Union
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from moleculeresolver.molecule import Molecule

class ComparisonMixin:
    """Mixin for MoleculeResolver: structure checks and comparisons between molecules."""

    @cache
    def check_SMILES(
        self,
        SMILES: str,
        required_formula: Optional[str] = None,
        required_charge: Optional[Union[int, str]] = None,
        required_structure_type: Optional[str] = None,
    ) -> bool:
        """
        Validate a SMILES string against specified requirements.

        Checks if a given SMILES string represents a valid molecule and
        meets the optional requirements for formula, charge, and structure type.

        Args:
            SMILES (str): The SMILES string to validate.

            required_formula (Optional[str]): The expected molecular formula. Defaults to None.

            required_charge (Optional[Union[int, str]]): The expected molecular charge. Defaults to None.

            required_structure_type (Optional[str]): The expected structure type. Defaults to None.

        Returns:
            bool: True if the SMILES string is valid and meets all specified requirements,
            False otherwise.

        Notes:
            - Uses caching to improve performance for repeated calls with the same arguments.
            - Performs a quick validity check on the SMILES string.
            - If the SMILES string is valid, creates a molecule object for further checks.
            - Verifies the formula, charge, and structure type if respective requirements are provided.
        """
        self._check_parameters(
            required_formulas=required_formula,
            required_charges=required_charge,
            required_structure_types=required_structure_type,
        )

        if not self.is_valid_SMILES_fast(SMILES):
            return False

        mol = self.get_from_SMILES(SMILES)

        if mol is None:
            return False

        if not self.check_formula(mol, required_formula):
            return False

        if not self.check_charge(mol, required_charge):
            return False

        if not self.check_structure_type(SMILES, required_structure_type):
            return False

        return True


    def get_structure_type_from_SMILES(self, SMILES: str) -> Optional[str]:
        """
        Determine the structure type of a molecule from its SMILES representation.

        Analyzes the SMILES string to classify the molecule into different
        structure types based on its composition and charge distribution.

        Args:
            SMILES (str): The SMILES representation of the molecule.

        Returns:
            Optional[str]: A string representing the structure type of the molecule. Possible values are:

            - "mixture_neutrals": A mixture of neutral molecules.
            - "neutral": A single neutral molecule.
            - "salt": A salt (mixture of oppositely charged ions with total charge of 0).
            - "ionic_liquid": A salt whose cations are all organic (contain carbon and no metal).
            - "mixture_ions": A mixture of ions with non-zero total charge.
            - "ion": A single charged molecule.
            - "mixture_neutrals_salts": A mixture of neutral molecules and salts.
            - "mixture_neutrals_ions": A mixture of neutral molecules and ions.
            - None: If the SMILES cannot be parsed.

        Notes:
            - Splits the SMILES on '.' to handle mixtures.
            - Uses RDKit to calculate formal charges for each part of the SMILES.
            - Classification is based on the number of parts and their charges.
            - Returns None if any part of the SMILES fails to parse.
            - "ionic_liquid" is a stricter type of "salt"; anions are not checked.
              Use `check_structure_type` with "salt" to match both.
        """
        SMILES_parts = SMILES.split(".")
        mols = []
        for SMILES_part in SMILES_parts:
            mol = self.get_from_SMILES(SMILES_part)
            if not mol:
                return None
            mols.append(mol)
        SMILES_parts_charges = [Chem.rdmolops.GetFormalCharge(mol) for mol in mols]

        total_charge = sum(SMILES_parts_charges)

        if all([charge == 0 for charge in SMILES_parts_charges]):
            if len(SMILES_parts) > 1:
                structure_type = "mixture_neutrals"
            else:
                structure_type = "neutral"
        elif all([charge != 0 for charge in SMILES_parts_charges]):
            if len(SMILES_parts) > 1:
                if total_charge == 0:
                    structure_type = "salt"
                else:
                    structure_type = "mixture_ions"
            else:
                structure_type = "ion"
        else:
            if total_charge == 0:
                structure_type = "mixture_neutrals_salts"
            else:
                structure_type = "mixture_neutrals_ions"

        if structure_type == "salt":
            nonmetals = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I"}
            cation_symbols = [
                {atom.GetSymbol() for atom in mol.GetAtoms()}
                for mol, charge in zip(mols, SMILES_parts_charges)
                if charge > 0
            ]
            if all("C" in symbols and symbols <= nonmetals for symbols in cation_symbols):
                structure_type = "ionic_liquid"

        return structure_type


    def check_structure_type(self, SMILES: str, required_structure_type: str) -> bool:
        """
        Check if a molecule's structure type matches a required structure type.

        Compares the structure type of a molecule (determined from its SMILES)
        against a required structure type.

        Args:
            SMILES (str): The SMILES representation of the molecule to check.

            required_structure_type (str): The required structure type to match against.
            Must be one of the following:
            "mixture_neutrals", "mixture_ions", "neutral", "salt", "ionic_liquid", "ion",
            "mixture_neutrals_salts", "mixture_neutrals_ions".

        Returns:
            bool: True if the molecule's structure type matches the required type, False otherwise.

        Raises:
            ValueError: If `required_structure_type` is not one of the allowed values.

        Notes:
            - If `required_structure_type` is None, the method always returns True.
            - Uses `get_structure_type_from_SMILES` to determine the actual structure type.
            - The comparison is case-sensitive and must match exactly.
            - "ionic_liquid" is a stricter type of "salt": a required "salt" also
              matches ionic liquids.
        """
        if required_structure_type is None:
            return True

        available_structure_types = [
            "mixture_neutrals",
            "mixture_ions",
            "neutral",
            "salt",
            "ionic_liquid",
            "ion",
            "mixture_neutrals_salts",
            "mixture_neutrals_ions",
        ]
        if required_structure_type not in available_structure_types:
            raise ValueError(
                "required_structure_type must be one of 'mixture_neutrals','mixture_ions', 'neutral', 'salt', 'ionic_liquid', 'ion','mixture_neutrals_salts' or 'mixture_neutrals_ions'."
            )

        structure_type = self.get_structure_type_from_SMILES(SMILES)
        if required_structure_type == "salt":
            return structure_type in ("salt", "ionic_liquid")
        return structure_type == required_structure_type


    @cache
    def are_InChIs_equal(
        self,
        InChI1: str,
        InChI2: str,
        differentiate_isomers: Optional[bool] = None,
        differentiate_tautomers: Optional[bool] = None,
        differentiate_isotopes: Optional[bool] = None,
        check_for_resonance_structures: Optional[bool] = None,
    ) -> bool:
        """
        Compare two InChI strings for equality based on specified criteria.

        Determines if two InChI strings represent the same chemical entity,
        with options to consider or ignore various structural features.

        Args:
            InChI1 (str): The first InChI string to compare.
            InChI2 (str): The second InChI string to compare.
            differentiate_isomers (Optional[bool]): If True, considers isomers as different. Defaults to None.
            differentiate_tautomers (Optional[bool]): If True, considers tautomers as different. Defaults to None.
            differentiate_isotopes (Optional[bool]): If True, considers isotopes as different. Defaults to None.
            check_for_resonance_structures (Optional[bool]): If True, checks for resonance structures. Defaults to None.

        Returns:
            bool: True if the InChIs are considered equal based on the specified criteria, False otherwise.

        Notes:
            - Returns False if either InChI string is empty or None.
            - If the InChI strings are identical, returns True immediately.
            - Converts InChI strings to RDKit molecule objects for comparison.
            - Uses the `are_equal` method for detailed comparison based on the specified criteria.
            - This method is cached for performance optimization.
        """
        if not InChI1 or not InChI2:
            return False

        if InChI1 == InChI2:
            return True

        mol1 = self.get_from_InChI(InChI1)
        mol2 = self.get_from_InChI(InChI2)
        return self.are_equal(
            mol1,
            mol2,
            differentiate_isomers,
            differentiate_tautomers,
            differentiate_isotopes,
            check_for_resonance_structures,
        )


    @cache
    def are_SMILES_equal(
        self,
        smiles1: str,
        smiles2: str,
        differentiate_isomers: Optional[bool] = None,
        differentiate_tautomers: Optional[bool] = None,
        differentiate_isotopes: Optional[bool] = None,
        check_for_resonance_structures: Optional[bool] = None,
    ) -> bool:
        """
        Compare two SMILES strings for equality based on specified criteria.

        Determines if two SMILES strings represent the same chemical entity,
        with options to consider or ignore various structural features.

        Args:
            smiles1 (str): The first SMILES string to compare.
            smiles2 (str): The second SMILES string to compare.
            differentiate_isomers (Optional[bool]): If True, considers isomers as different. Defaults to None.
            differentiate_tautomers (Optional[bool]): If True, considers tautomers as different. Defaults to None.
            differentiate_isotopes (Optional[bool]): If True, considers isotopes as different. Defaults to None.
            check_for_resonance_structures (Optional[bool]): If True, checks for resonance structures. Defaults to None.

        Returns:
            bool: True if the SMILES are considered equal based on the specified criteria, False otherwise.

        Notes:
            - Converts SMILES strings to RDKit molecule objects for comparison.
            - Uses the `are_equal` method for detailed comparison based on the specified criteria.
            - This method is cached for performance optimization.
        """

        return self.are_equal(
            self.get_from_SMILES(smiles1),
            self.get_from_SMILES(smiles2),
            differentiate_isomers,
            differentiate_tautomers,
            differentiate_isotopes,
            check_for_resonance_structures,
        )


    def are_equal(
        self,
        mol1: Chem.rdchem.Mol,
        mol2: Chem.rdchem.Mol,
        differentiate_isomers: Optional[bool] = None,
        differentiate_tautomers: Optional[bool] = None,
        differentiate_isotopes: Optional[bool] = None,
        check_for_resonance_structures: Optional[bool] = None,
    ) -> bool:
        """
        Compare two RDKit molecule objects for equality based on specified criteria.

        Determines if two molecules are considered equal, with options to consider or ignore various structural features such as isomers, tautomers, isotopes, and resonance structures.

        Args:
            mol1: The first RDKit molecule object to compare.

            mol2: The second RDKit molecule object to compare.

            differentiate_isomers: If `True`, considers isomers as different.
            If `None`, uses the class's default setting. Defaults to `None`.

            differentiate_tautomers: If `True`, considers tautomers as different.
            If `None`, uses the class's default setting. Defaults to `None`.

            differentiate_isotopes: If `True`, considers isotopes as different.
            If `None`, uses the class's default setting. Defaults to `None`.

            check_for_resonance_structures: If `True`, checks for resonance structures.
            If `None`, uses the class's default setting. Defaults to `None`.

        Returns:
            `True` if the molecules are considered equal based on the specified criteria, `False` otherwise.

        Notes:
            - Returns `False` if either molecule is `None`.
            - Uses class default settings for unspecified comparison criteria.
            - Performs a series of checks based on the specified criteria:
              1. Compares InChI strings if all features are differentiated.
              2. Compares canonical SMILES if isotopes are not differentiated.
              3. Compares InChI strings without isotope layers if tautomers and isomers are differentiated.
              4. Compares InChI strings without stereo layers if only tautomers are differentiated.
              5. Compares InChI strings without stereo and tautomer layers if neither are differentiated.
            - Optionally checks for resonance structures if specified.
            - Uses RDKit's `MolToInchi` and `MolToSmiles` functions for conversions.
            - Handles potential RDKit exceptions during InChI generation.

        Example:
            >>> mol1 = Chem.MolFromSmiles("CC(=O)O")
            >>> mol2 = Chem.MolFromSmiles("CC(O)=O")
            >>> resolver = MoleculeResolver()
            >>> resolver.are_equal(mol1, mol2, differentiate_tautomers=False)
            True
            >>> resolver.are_equal(mol1, mol2, differentiate_tautomers=True)
            False
        """

        if mol1 is None or mol2 is None:
            return False

        if differentiate_isomers is None:
            differentiate_isomers = self._differentiate_isomers

        if differentiate_tautomers is None:
            differentiate_tautomers = self._differentiate_tautomers

        if differentiate_isotopes is None:
            differentiate_isotopes = self._differentiate_isotopes

        if check_for_resonance_structures is None:
            check_for_resonance_structures = self._check_for_resonance_structures

        if not differentiate_isotopes:
            mol1 = self.remove_isotopes(mol1)
            mol2 = self.remove_isotopes(mol2)

        mol1 = self.standardize_mol(mol1)
        mol2 = self.standardize_mol(mol2)

        if not differentiate_tautomers:
            mol1 = rdMolStandardize.CanonicalTautomer(mol1)
            mol2 = rdMolStandardize.CanonicalTautomer(mol2)

        SMILES1 = self.to_SMILES(
            mol1,
            differentiate_isomers,
            not differentiate_tautomers,
            not differentiate_tautomers,
        )
        SMILES2 = self.to_SMILES(
            mol2,
            differentiate_isomers,
            not differentiate_tautomers,
            not differentiate_tautomers,
        )

        if SMILES1 == SMILES2:
            return True

        SMILES1_structure_type = self.get_structure_type_from_SMILES(SMILES1)
        SMILES2_structure_type = self.get_structure_type_from_SMILES(SMILES2)
        if SMILES1_structure_type != SMILES2_structure_type:
            return False

        if check_for_resonance_structures is None:
            check_for_resonance_structures = SMILES1_structure_type in [
                "ion",
                "salt",
                "ionic_liquid",
            ] or SMILES2_structure_type in ["ion", "salt", "ionic_liquid"]

        def do_resonance_structures_overlap(SMILES1, SMILES2):
            unique_partial_SMILES1 = set(SMILES1.split("."))
            unique_partial_SMILES2 = set(SMILES2.split("."))

            if len(unique_partial_SMILES1) != len(unique_partial_SMILES2):
                return False

            matching_unique_partial_SMILES2_found = []
            for unique_partial_SMILES1_ in unique_partial_SMILES1:
                resonance_SMILES1 = self.get_resonance_SMILES(unique_partial_SMILES1_)
                unique_partial_SMILES2 = unique_partial_SMILES2 - set(
                    matching_unique_partial_SMILES2_found
                )
                for unique_partial_SMILES2_ in unique_partial_SMILES2:
                    resonance_SMILES2 = self.get_resonance_SMILES(
                        unique_partial_SMILES2_
                    )
                    # one would expect the resonance structures to be equal
                    # but due to a bug sometimes you do not get all of them: https://github.com/rdkit/rdkit/issues/4491
                    # this will not be a workaround for all situations
                    # but is still better than just looking at equality
                    if set(resonance_SMILES1).intersection(set(resonance_SMILES2)):
                        matching_unique_partial_SMILES2_found.append(
                            unique_partial_SMILES2_
                        )
                        break

            return len(unique_partial_SMILES1) == len(
                matching_unique_partial_SMILES2_found
            )

        if check_for_resonance_structures:
            return do_resonance_structures_overlap(SMILES1, SMILES2)
        return False


    def find_duplicates_in_molecule_dictionary(
        self, molecules: dict[Any, Molecule], clustered_molecules: Optional[dict] = None
    ) -> Generator[tuple[Any, Molecule, Any, Molecule, bool], None, None]:
        """
        Find duplicate molecules within a dictionary of molecules.

        Identifies and yields pairs of duplicate molecules from the input dictionary. It can use a pre-clustered dictionary of molecules for efficiency.

        Args:
            molecules (dict[Any, Molecule]): A dictionary of molecules to search for duplicates.
            The keys can be of any type, and the values are `Molecule` objects.

            clustered_molecules (Optional[dict]): A pre-clustered dictionary of molecules,
            grouped by molecular formula. If `None`, the method will generate this clustering.
            Defaults to `None`.

        Returns:
            tuple[Any, Molecule, Any, Molecule, bool]: Pairs of duplicate molecules found in the input dictionary.

        Notes:
            - If `clustered_molecules` is not provided, it generates the clustering using
              `group_molecule_dictionary_by_formula`.
            - Uses the `intersect_molecule_dictionaries` method to find duplicates.
            - This method is particularly useful for efficiently identifying duplicate molecules in large datasets.

        Example:
            >>> molecules = {
            ...     "mol1": Molecule("CC"),
            ...     "mol2": Molecule("CCC"),
            ...     "mol3": Molecule("CC")  # Duplicate of mol1
            ... }
            >>> resolver = MoleculeResolver()
            >>> duplicates = list(resolver.find_duplicates_in_molecule_dictionary(molecules))
            >>> print(duplicates)
            [('mol1', Molecule(...), 'mol3', Molecule(...), True)]
        """
        if not clustered_molecules:
            clustered_molecules = self.group_molecule_dictionary_by_formula(molecules)

        yield from self.intersect_molecule_dictionaries(
            molecules,
            molecules,
            clustered_molecules=clustered_molecules,
            clustered_other_molecules=clustered_molecules,
            report_same_keys=False,
        )


    def group_molecule_dictionary_by_formula(
        self, molecules: dict[Any, Molecule]
    ) -> dict[str, dict[Any, tuple[Chem.rdchem.Mol, Molecule]]]:
        """
        Group a dictionary of molecules by their molecular formulas.

        Takes a dictionary of molecules and returns a new dictionary where molecules are grouped by their molecular formulas.

        Args:
            molecules (dict[Any, Molecule]): A dictionary of molecules to be grouped.
            The keys can be of any type, and the values are `Molecule` objects.

        Returns:
            dict[str, dict[Any, tuple[Chem.rdchem.Mol, Molecule]]]: A dictionary where:
            - Keys are molecular formulas (`str`).
            - Values are dictionaries where:

              - Keys are the original keys from the input dictionary.
              - Values are tuples containing: (an RDKit `Mol` object, the original `Molecule` object)

        Notes:
            - Uses the `get_from_SMILES` method to convert SMILES to RDKit `Mol` objects.
            - Calculates molecular formulas using RDKit's `CalcMolFormula` function.
            - This grouping is useful for efficient comparison and searching of molecules with the same formula.

        Example:
            >>> molecules = {
            ...     "mol1": Molecule("CC"),
            ...     "mol2": Molecule("CCC"),
            ...     "mol3": Molecule("CCO")
            ... }
            >>> resolver = MoleculeResolver()
            >>> grouped = resolver.group_molecule_dictionary_by_formula(molecules)
            >>> for formula, mol_dict in grouped.items():
            ...     print(f"{formula}: {list(mol_dict.keys())}")
            C2H6: ['mol1']
            C3H8: ['mol2']
            C2H6O: ['mol3']
        """
        temporary = {}
        for key, molecule in molecules.items():
            if isinstance(molecule, Molecule):
                mol_molecule = self.get_from_SMILES(molecule.SMILES)
            else:
                mol_molecule = molecule
            mol_formula = rdMolDescriptors.CalcMolFormula(mol_molecule)
            if mol_formula not in temporary:
                temporary[mol_formula] = {}

            temporary[mol_formula][key] = (mol_molecule, molecule)

        return temporary


    def intersect_molecule_dictionaries(
        self,
        molecules: dict[Any, Molecule],
        other_molecules: dict[Any, Molecule],
        mode: Optional[str] = "SMILES",
        clustered_molecules: Optional[dict] = None,
        clustered_other_molecules: Optional[dict] = None,
        report_same_keys: Optional[bool] = True,
    ) -> Generator[tuple[Any, Molecule, Any, Molecule, bool], None, None]:
        """
        Intersect two dictionaries of molecules based on structural similarity.

        Compares molecules from two dictionaries and yields pairs of molecules that are structurally similar,
        along with their keys and isomer information.

        Args:
            molecules (dict[Any, Molecule]): First dictionary of molecules to compare.

            other_molecules (dict[Any, Molecule]): Second dictionary of molecules to compare.

            mode (Optional[str]): Comparison mode, either `"SMILES"` or `"inchi"`. Defaults to `"SMILES"`.

            clustered_molecules (Optional[dict]): Pre-clustered version of `molecules`.
            If `None`, clustering will be performed. Defaults to `None`.

            clustered_other_molecules (Optional[dict]): Pre-clustered version of `other_molecules`.
            If `None`, clustering will be performed. Defaults to `None`.

            report_same_keys (Optional[bool]): If `True`, report matches even if the keys are identical.
            Defaults to `True`.

        Returns:
            tuple[Any, Molecule, Any, Molecule, bool]: A tuple containing:

                - Key from the first dictionary.
                - Molecule from the first dictionary.
                - Key from the second dictionary.
                - Molecule from the second dictionary.
                - Boolean indicating if the molecules have the same isomer information.

        Raises:
            ValueError: If an unsupported mode is specified.

        Notes:
            - Molecules are first grouped by molecular formula for efficient comparison.
            - Supports comparison using either SMILES or InChI representation.
            - For SMILES mode, molecules are compared with and without considering isomer information.
            - For InChI mode, molecules are compared with and without considering stereochemistry.
            - Uses the `are_equal` and `are_InChIs_equal` methods for comparisons.
        """
        if not clustered_molecules:
            clustered_molecules = self.group_molecule_dictionary_by_formula(molecules)

        if not clustered_other_molecules:
            clustered_other_molecules = self.group_molecule_dictionary_by_formula(
                other_molecules
            )

        for mol_formula, this_formula_molecules in clustered_molecules.items():
            if mol_formula in clustered_other_molecules:
                for key, (mol_molecule, molecule) in this_formula_molecules.items():
                    for other_key, (
                        other_mol_molecule,
                        other_molecule,
                    ) in clustered_other_molecules[mol_formula].items():
                        are_equal = False
                        same_isomer_information = True
                        if mode == "SMILES":
                            if self.are_equal(mol_molecule, other_mol_molecule):
                                are_equal = True
                                same_isomer_information = True
                            elif self.are_equal(
                                mol_molecule,
                                other_mol_molecule,
                                differentiate_isomers=False,
                            ):
                                are_equal = True
                                same_isomer_information = False
                        elif mode == "inchi":
                            if self.are_InChIs_equal(
                                Chem.MolToInchi(mol_molecule),
                                Chem.MolToInchi(other_mol_molecule),
                            ):
                                are_equal = True
                                same_isomer_information = True
                            elif self.are_InChIs_equal(
                                Chem.MolToInchi(mol_molecule),
                                Chem.MolToInchi(other_mol_molecule),
                                differentiate_isomers=False,
                            ):
                                are_equal = True
                                same_isomer_information = False
                        else:
                            raise ValueError('Supported modes are ["SMILES", "inchi"].')

                        if are_equal:
                            if report_same_keys or key != other_key:
                                yield (
                                    key,
                                    molecule,
                                    other_key,
                                    other_molecule,
                                    same_isomer_information,
                                )
