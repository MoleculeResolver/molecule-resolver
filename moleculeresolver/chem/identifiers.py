"""Validation of SMILES, InChI, InChIKey and CAS identifiers."""

import collections
from functools import cache
from typing import Union
import regex
from rdkit import Chem

class IdentifierMixin:
    """Mixin for MoleculeResolver: validation of SMILES, InChI, InChIKey and CAS identifiers."""

    @cache
    def is_valid_SMILES_fast(self, SMILES: str) -> bool:
        """
        Quickly check if a string is a potentially valid SMILES representation.

        Performs a fast, preliminary check on a string to determine if it
        could be a valid SMILES representation using regular expressions.

        Args:
            SMILES (str): The string to check.

        Returns:
            bool: True if the string passes the preliminary SMILES validity check, False otherwise.

        Notes:
            - Returns False for None or non-string inputs.
            - Uses a regular expression for validation.
            - This is a fast check and may not catch all invalid SMILES strings.
            - The method is cached for performance optimization.
        """
        if not SMILES:
            return False

        if not isinstance(SMILES, str):
            return False

        if not regex.search(self.non_generic_SMILES_regex_compiled, SMILES):
            return False

        return True


    @cache
    def is_valid_SMILES(self, SMILES: str) -> bool:
        """
        Thoroughly check if a string is a valid SMILES representation.

        Performs a comprehensive check to determine if a string is a valid
        SMILES representation by attempting to parse it into a molecule.

        Args:
            SMILES (str): The string to check.

        Returns:
            bool: True if the string is a valid SMILES representation, False otherwise.

        Notes:
            - First calls `is_valid_SMILES_fast` for a quick preliminary check.
            - If the fast check passes, attempts to convert the SMILES to a molecule using `get_from_SMILES`.
            - Returns True only if both the fast check passes and the conversion to a molecule succeeds.
            - This method is more thorough but slower than `is_valid_SMILES_fast`.
            - The method is cached for performance optimization.
        """
        if not self.is_valid_SMILES_fast(SMILES):
            return False

        return self.get_from_SMILES(SMILES) is not None


    @cache
    def is_valid_InChI(self, InChI: str) -> bool:
        """
        Check if a string is a valid InChI representation.

        Determines if a string is a valid InChI representation by performing a format check
        and attempting to convert it to a molecule.

        Args:
            InChI (str): The string to check.

        Returns:
            bool: True if the string is a valid InChI representation, False otherwise.

        Notes:
            - Returns False for None or non-string inputs.
            - Checks if the string matches the expected InChI format using a regular expression.
            - If the format check passes, attempts to convert the InChI to a molecule using RDKit.
            - Returns True only if both the format check passes and the conversion to a molecule succeeds.
            - The method is cached for performance optimization.
        """
        if not InChI:
            return False

        if not isinstance(InChI, str):
            return False

        if not regex.search(self.InChI_regex_compiled, InChI):
            return False

        return Chem.MolFromInchi(InChI) is not None


    @cache
    def is_valid_InChIKey(self, InChIKey: str) -> bool:
        """
        Check if a string is a valid InChIKey representation.

        Determines if a string is a valid InChIKey representation by performing a format check.

        Args:
            InChIKey (str): The string to check.

        Returns:
            bool: True if the string is a valid InChIKeyy representation, False otherwise.

        Notes:
            - Returns False for None or non-string inputs.
            - Checks if the string matches the expected InChIKey format using a regular expression.
            - If the format check passes, returns True only if the format check passes.
            - The method is cached for performance optimization.
        """
        if not InChIKey:
            return False

        if not isinstance(InChIKey, str):
            return False

        if not regex.search(self.InChIKey_regex_compiled, InChIKey):
            return False

        return True


    @cache
    def _get_close_digits_on_keyboard(self, d: str) -> list[str]:
        """
        Returns digits that are physically adjacent to d
        on a QWERTY keyboard's top number row.

        Args:
            d (str): a digit

        Returns:
            list[str]: A list of close digits on the keyboard.
        """
        KEYBOARD_ADJ = {
            "0": ["9"],
            "1": ["2"],
            "2": ["1", "3"],
            "3": ["2", "4"],
            "4": ["3", "5"],
            "5": ["4", "6"],
            "6": ["5", "7"],
            "7": ["6", "8"],
            "8": ["7", "9"],
            "9": ["8", "0"],
        }
        return KEYBOARD_ADJ.get(d, [])


    @cache
    def is_valid_CAS(self, cas: Union[str, bool, None]) -> bool:
        """
        Check if a string is a valid CAS Registry Number.

        Validates whether a string represents a valid CAS Registry Number by
        checking its format and verifying its check digit.

        Args:
            cas (Union[str, bool, None]): The string to check.

        Returns:
            bool: True if the string is a valid CAS Registry Number, False otherwise.

        Notes:
            - Returns False for None, boolean inputs, or non-string inputs.
            - Checks if the string matches the standard CAS format using a regular expression.
            - Performs the CAS check digit validation algorithm.
            - The method is cached for performance optimization.

        Example:
            >>> is_valid_CAS("7732-18-5")
            True
            >>> is_valid_CAS("7732-18-6")
            False
        """
        if not cas:
            return False

        if not isinstance(cas, str):
            return False

        # Takes into account the standard CAS formatting e.g. 7732-18-5
        cas_match = regex.search(self.CAS_regex_with_groups, cas)
        if cas_match is None:
            return False
        cas_string = cas_match.group(1) + cas_match.group(2) + cas_match.group(3)

        increment = 0
        sum_cas = 0

        # Slices the reversed number string
        for number in reversed(cas_string):
            if increment == 0:
                validate = int(number)
            else:
                sum_cas = sum_cas + (int(number) * increment)

            increment = increment + 1

        # Does the math
        if validate == sum_cas % 10:
            return True
        else:
            return False


    def expand_CAS_heuristically(
        self, CAS: Union[str, list[str]], max_swaps: int = 2
    ) -> list[str]:
        """
        Perform a BFS over keyboard-adjacent digit swaps to find valid CAS numbers
        with the lowest amount of swaps, hopefully allowing to fix a CAS.

        Each single-digit swap must replace the digit with a QWERTY-adjacent digit
        from the top row (e.g., '3' can swap with '2' or '4'). The search will stop
        once the minimal number of swaps resulting in a valid CAS is found, or
        after exceeding `max_swaps`.

        Args:
            CAS (str): The input CAS string to be modified.
            max_swaps (int, optional): The maximum number of swaps (BFS depth) to
                explore. Defaults to 2.

        Returns:
            list[str]: A list of all valid CAS strings found at the minimal swap
            distance. Returns an empty list if none are found within `max_swaps`.
        """
        if isinstance(CAS, list):
            return [self.expand_CAS_heuristically(v, max_swaps) for v in CAS]

        # the search is cached; lists are not hashable, so the cache sits below the
        # list handling and a copy is returned so callers cannot change the cache
        return list(self._expand_CAS_heuristically(CAS, max_swaps))

    @cache
    def _expand_CAS_heuristically(self, CAS: str, max_swaps: int = 2) -> list[str]:
        """Cached search of expand_CAS_heuristically for a single CAS string."""
        if self.is_valid_CAS(CAS):
            return [CAS]

        digit_positions = [i for i, ch in enumerate(CAS) if ch.isdigit()]

        queue = collections.deque([(CAS, 0)])
        visited = {CAS}

        valid_solutions = []
        found_level = None

        while queue:
            current_str, dist = queue.popleft()

            if found_level is not None and dist > found_level:
                break

            if dist >= max_swaps:
                continue

            for pos in digit_positions:
                orig_digit = current_str[pos]
                neighbors = self._get_close_digits_on_keyboard(orig_digit)

                for nd in neighbors:
                    new_str = current_str[:pos] + nd + current_str[pos + 1 :]

                    if new_str in visited:
                        continue
                    visited.add(new_str)

                    new_dist = dist + 1

                    if self.is_valid_CAS(new_str):
                        if found_level is None:
                            found_level = new_dist
                        if new_dist == found_level:
                            valid_solutions.append(new_str)

                    if found_level is None or new_dist <= found_level:
                        queue.append((new_str, new_dist))

        return valid_solutions
