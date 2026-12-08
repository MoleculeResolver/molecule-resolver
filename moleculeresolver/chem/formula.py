"""Molecular formula parsing and formula, charge and mass checks."""

from functools import cache
from typing import Optional, Union

import regex
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem import rdMolDescriptors

class FormulaMixin:
    """Mixin for MoleculeResolver: molecular formula parsing and formula, charge and mass checks."""

    def formula_to_dictionary(
        self, formula: str, allow_duplicate_atoms: Optional[bool] = True
    ) -> dict[str, Union[int, float]]:
        """
        Convert a chemical formula string to a dictionary of element counts.

        Parses a chemical formula and returns a dictionary where keys are
        element symbols and values are their respective counts in the formula.

        Args:
            formula (str): The chemical formula to parse.

            allow_duplicate_atoms (Optional[bool]): If True, allows multiple occurrences of the same
            element in the formula. If False, raises an error for duplicate elements.
            Defaults to True.

        Returns:
            dict[str, Union[int, float]]: A dictionary where keys are element symbols and
            values are their counts. Values are integers if all counts are whole numbers,
            otherwise floats.

        Raises:
            ValueError: If `allow_duplicate_atoms` is False and an element appears more than once.

        Notes:
            - Supports nested parentheses, square brackets, and curly braces in formulas.
            - Handles hydrates and solvates (formulas connected with '*').
            - Processes fractional counts (e.g., 0.5) and converts to integers when possible.
            - Uses recursion to handle nested structures in the formula.
            - Caches results for improved performance on repeated calls with the same formula.
        """
        # the parsed result is cached, so hand out a copy the caller may change
        return dict(self._formula_to_dictionary(formula, allow_duplicate_atoms))

    @cache
    def _formula_to_dictionary(
        self, formula: str, allow_duplicate_atoms: Optional[bool] = True
    ) -> dict[str, Union[int, float]]:
        """Cached implementation of formula_to_dictionary; do not change its result."""

        def merge_dictionaries(
            d1: dict[str, Union[int, float]],
            d2: dict[str, Union[int, float]],
            d2_multiplier: float = 1.0,
        ):
            d1 = d1.copy()
            for element, count in d2.items():
                if element not in d1:
                    d1[element] = 0
                d1[element] += count * d2_multiplier
            return d1

        def cast_multiplier(multiplier: str) -> float:
            if len(multiplier) > 0:
                return float(multiplier)
            else:
                return 1.0

        d = {}
        if "*" in formula:
            # hydrates and solvates, e.g. CuSO4*5H2O: each part may have a leading coefficient
            for formula_part in formula.split("*"):
                coefficient, part = regex.match(
                    r"^\s*(\d+(?:\.\d+)?)?\s*(.*?)\s*$", formula_part
                ).groups()
                d = merge_dictionaries(
                    d,
                    self._formula_to_dictionary(part, allow_duplicate_atoms),
                    cast_multiplier(coefficient or ""),
                )
            formula = ""

        formula = formula.replace("[", "(").replace("{", "(")
        formula = formula.replace("]", ")").replace("}", ")")
        brackets_match = self.formula_bracket_group_regex_compiled.search(formula)
        if not formula:
            pass
        elif brackets_match:
            rest_of_formula = (
                formula[0 : brackets_match.span()[0]]
                + formula[brackets_match.span()[1] :]
            )
            bracket_content = brackets_match.groups()[0][1:-1]
            bracket_multiplier = cast_multiplier(brackets_match.groups()[1])
            d = merge_dictionaries(
                self._formula_to_dictionary(rest_of_formula, allow_duplicate_atoms),
                self._formula_to_dictionary(bracket_content, allow_duplicate_atoms),
                bracket_multiplier,
            )
        else:
            matches = self.empirical_formula_regex_compiled.findall(formula)
            for match in matches:
                element = match[0]
                multiplier = cast_multiplier(match[1])
                if allow_duplicate_atoms:
                    if element not in d:
                        d[element] = 0
                    d[element] += multiplier
                else:
                    if element in d:
                        raise ValueError("element twice in formula")
                    d[element] = multiplier

        only_integers_available = all([float(v).is_integer() for v in d.values()])
        conversion_function = int if only_integers_available else float
        for k, v in d.items():
            d[k] = conversion_function(v)

        return d


    def to_hill_formula(
        self, mol_or_dictionary: Union[Chem.rdchem.Mol, dict[str, Union[int, float]]]
    ) -> str:
        """
        Convert a molecule or element dictionary to a Hill formula string.

        Generates a Hill formula representation of a molecule, either from
        an RDKit molecule object or a dictionary of element counts.

        Args:
            mol_or_dictionary (Union[Chem.rdchem.Mol, dict[str, Union[int, float]]]):
            Either an RDKit molecule object or a dictionary where keys are element
            symbols and values are their counts.

        Returns:
            str: The Hill formula string representation of the molecule.

        Notes:
            - If input is an RDKit molecule, hydrogens are added explicitly before processing.
            - The Hill system orders elements as follows:

              1. Carbon (C) always comes first if present.
              2. Hydrogen (H) comes second if carbon is present.
              3. All other elements follow in alphabetical order.
            - For elements with a count of 1, the number is omitted in the formula.
            - Handles both integer and float counts, though typically counts are integers.
            - If a count is a float but effectively an integer (e.g., 2.0), it's treated as an integer.

        Example:
            >>> mol = Chem.MolFromSmiles("CCO")
            >>> to_hill_formula(mol)
            'C2H6O'
            >>> to_hill_formula({"C": 2, "H": 6, "O": 1})
            'C2H6O'
        """

        if isinstance(mol_or_dictionary, dict):
            temp = dict(mol_or_dictionary)  # entries are popped below
        else:
            mol = Chem.AddHs(mol_or_dictionary)
            temp = {}
            for atom in mol.GetAtoms():
                symbol = atom.GetSymbol()
                if symbol in temp:
                    temp[symbol] += 1
                else:
                    temp[symbol] = 1

        hill_formula = ""

        if "C" in temp:
            hill_formula = hill_formula + "C"

            if temp["C"] > 1:
                hill_formula = hill_formula + str(temp["C"])

            temp.pop("C")

            if "H" in temp:
                hill_formula = hill_formula + "H"

                if temp["H"] > 1:
                    hill_formula = hill_formula + str(temp["H"])

                temp.pop("H")

        for key in sorted(temp.keys()):
            hill_formula = hill_formula + key

            if temp[key] > 1:
                hill_formula = hill_formula + str(temp[key])

        return hill_formula


    def check_formula(
        self,
        mol_or_formula: Union[Chem.rdchem.Mol, str],
        required_formula: Optional[str],
        differentiate_deuterium: bool = True,
    ) -> bool:
        """
        Check if a molecule or formula matches a required chemical formula.

        Compares the chemical formula of a given molecule or formula string
        against a required formula.

        Args:
            mol_or_formula (Union[Chem.rdchem.Mol, str]): The molecule (as an RDKit Mol object)
            or a chemical formula string to check.

            required_formula (Optional[str]): The required chemical formula to match against.
            If None, the check always returns True.

            differentiate_deuterium (bool): Whether or not to consider deuterium the 
            same as hydrogen or not. e.g. CDCl3 == CHCl3

        Returns:
            bool: True if the molecule or formula matches the required formula, False otherwise.

        Notes:
            - If `required_formula` is None, the method always returns True.
            - For RDKit Mol objects, the molecule is standardized before calculating its formula.
            - The comparison is done by converting both the input and required formulas to
              dictionaries using `formula_to_dictionary`.
        """
        if required_formula is None:
            return True

        if isinstance(mol_or_formula, str):
            mol_formula = mol_or_formula
        else:
            temp_mol = self.standardize_mol(mol_or_formula)
            mol_formula = rdMolDescriptors.CalcMolFormula(temp_mol)

        formula1 = self.formula_to_dictionary(mol_formula)
        formula2 = self.formula_to_dictionary(required_formula)

        if not differentiate_deuterium:
            if 'D' in formula2:
                if 'H' not in formula2:
                    formula2['H'] = 0
                formula2['H'] += formula2['D']
                del formula2['D']

        return formula1 == formula2


    def check_charge(
        self, mol: Chem.rdchem.Mol, required_charge: Optional[Union[int, str]]
    ) -> bool:
        """
        Check if a molecule's charge matches a required charge.

        Compares the formal charge of a given molecule against a required charge.

        Args:
            mol (Chem.rdchem.Mol): The molecule (as an RDKit Mol object) to check.

            required_charge (Optional[Union[int, str]]): The required charge to match against.
            Can be an integer or one of the strings: "zero", "non_zero", "positive", "negative".
            If None, the check always returns True.

        Returns:
            bool: True if the molecule's charge matches the required charge, False otherwise.

        Notes:
            - If `required_charge` is None, the method always returns True.
            - Uses RDKit's `GetFormalCharge` to calculate the molecule's charge.
            - String inputs for `required_charge` allow for more flexible charge requirements:
              * "zero": Charge must be exactly 0.
              * "non_zero": Charge must not be 0.
              * "positive": Charge must be greater than 0.
              * "negative": Charge must be less than 0.
        """
        if required_charge is None:
            return True

        self._check_parameters(required_charges=required_charge)
        calculated_charge = Chem.rdmolops.GetFormalCharge(mol)

        charge_correct = False
        if isinstance(required_charge, str):
            if required_charge == "zero":
                charge_correct = calculated_charge == 0
            elif required_charge == "non_zero":
                charge_correct = calculated_charge != 0
            elif required_charge == "positive":
                charge_correct = calculated_charge > 0
            elif required_charge == "negative":
                charge_correct = calculated_charge < 0
        else:
            charge_correct = int(required_charge) == calculated_charge

        return charge_correct


    def check_molecular_mass(
        self,
        mol: Chem.rdchem.Mol,
        required_molecular_mass: Union[float, int],
        percentage_deviation_allowed: Optional[float] = 0.001,
    ) -> bool:
        """
        Check if a molecule's mass matches a required molecular mass within a specified tolerance.

        Compares the calculated molecular mass of a given molecule against a
        required molecular mass, allowing for a specified percentage of deviation.

        Args:
            mol (Chem.rdchem.Mol): The molecule to check.

            required_molecular_mass (Union[float, int]): The required molecular mass to match.

            percentage_deviation_allowed (Optional[float]): Allowed percentage deviation between the
            calculated and required molecular mass. Defaults to 0.001 (0.1%).

        Returns:
            bool: True if the molecule's mass is within the allowed deviation of the required mass,
            False otherwise.

        Raises:
            TypeError: If `required_molecular_mass` is not a float or an integer.

        Notes:
            - Uses RDKit's `Descriptors.MolWt` to calculate the molecule's mass.
            - The comparison uses the absolute relative difference between the calculated and
              required mass, allowing for the specified percentage of deviation.
            - The minimum value between the required and calculated mass is used as the
              denominator when calculating the relative difference to handle cases where
              one of the values might be zero or very small.
        """
        if not isinstance(required_molecular_mass, float) and not isinstance(
            required_molecular_mass, int
        ):
            raise TypeError("required_molecular_mass must be a float or an integer.")

        molecular_mass_from_mol = Descriptors.MolWt(mol)
        minimum_value = min(required_molecular_mass, molecular_mass_from_mol)
        absolute_relative_difference = abs(
            (required_molecular_mass - molecular_mass_from_mol) / minimum_value
        )
        return absolute_relative_difference < percentage_deviation_allowed
