"""Validation and normalization of user supplied arguments."""

from typing import Optional, Union
from moleculeresolver.options import SearchStrategy, _SEARCH_STRATEGIES

class ValidationMixin:
    """Mixin for MoleculeResolver: validation and normalization of user supplied arguments."""

    def _check_and_flatten_identifiers_and_modes(
        self,
        identifiers: Union[str, list[str], list[list[str]]],
        modes: Union[str, list[str]],
    ) -> tuple[list[str], list[str], list[str], list[str], str]:
        """
        Validate and flatten the input identifiers and modes.

        Processes the input identifiers and modes to ensure they are in the correct format
        and flattens nested structures. It also performs validation checks on the inputs.

        Args:
            identifiers (Union[str, list[str], list[list[str]]]): The input identifiers,
            which can be a single string, a list of strings, or a list of lists of strings.

            modes (Union[str, list[str]]): The input modes, which can be a single string or a list of strings.

        Returns:
            tuple[list[str], list[str], list[str], list[str], str]: A tuple containing:
                - list[str]: Flattened list of identifiers.
                - list[str]: Flattened list of modes.
                - list[str]: List of unique identifiers.
                - list[str]: List of unique modes.
                - str: A string representation of the unique modes.

        Raises:
            TypeError: If an identifier is not of type int, str, list, or tuple.
            ValueError: If the number of modes doesn't match the number of identifier groups.

        Notes:
            - Handles various input formats and normalizes them for further processing.
            - Ensures that each identifier has a corresponding mode.
            - Strips whitespace from identifiers and converts them to strings.
            - Converts modes to lowercase for consistency.
        """
        if isinstance(identifiers, str):
            identifiers = [identifiers]
        if isinstance(modes, str):
            modes = [modes]

        flattened_identifiers = []
        flattened_modes = []
        for identifier, mode in zip(identifiers, modes, strict=True):
            if all([not isinstance(identifier, t) for t in [int, str, list, tuple]]):
                raise TypeError("An identifier can only be an int, str, list or tuple.")

            temp_identifiers = identifier
            if not isinstance(identifier, tuple) and not isinstance(identifier, list):
                temp_identifiers = [identifier]

            for i in temp_identifiers:
                flattened_identifiers.append(str(i).strip())
                flattened_modes.append(mode.strip().lower())

        synonyms = []
        CAS = set()
        given_SMILES = []
        for identifier, mode in zip(
            flattened_identifiers, flattened_modes, strict=True
        ):
            if mode == "name":
                synonyms.append(identifier)
            elif mode == "cas":
                if not self.is_valid_CAS(identifier):
                    raise ValueError("You provided an invalid CAS.")
                CAS.add(identifier)
            elif mode == "inchi":
                if not self.is_valid_InChI(identifier):
                    raise ValueError("You provided an invalid InChI.")
                given_SMILES.append(self.InChI_to_SMILES(identifier))
            elif mode == "inchikey":
                if not self.is_valid_InChIKey(identifier):
                    raise ValueError("You provided an invalid InChIKey.")
            elif mode == "smiles":
                if not self.is_valid_SMILES(identifier):
                    raise ValueError("You provided an invalid SMILES.")
                given_SMILES.append(identifier)

        if not len(given_SMILES) < 2:
            raise ValueError(
                "Only one valid structure is accepted to search for (this includes SMILES and InChI)."
            )
        if len(given_SMILES) > 0:
            given_SMILES = given_SMILES[0]
        else:
            given_SMILES = None

        self._check_parameters(
            modes=flattened_modes,
            identifiers=flattened_identifiers,
            context="find_single",
        )

        return flattened_identifiers, flattened_modes, synonyms, CAS, given_SMILES


    def _expand_identifier_mode_pairs(
        self,
        flattened_identifiers: list[str],
        flattened_modes: list[str],
        search_strategy: SearchStrategy,
    ) -> list[tuple[str, str]]:
        """Expand identifier/mode pairs for single-molecule search strategies."""
        if search_strategy not in _SEARCH_STRATEGIES:
            raise ValueError(
                "search_strategy can only be one of: 'first_hit', 'exhaustive', 'all_matches'."
            )
        return list(zip(flattened_identifiers, flattened_modes, strict=True))


    def _is_list_of_list_of_str(self, value: list[list[str]]) -> bool:
        """
        Check if the input is a valid list of lists of strings.

        Verifies that the input value is a list containing only lists,
        and that each nested list contains only string elements.

        Args:
            value (list[list[str]]): The input to be checked.

        Returns:
            bool: True if the input is a valid list of lists of strings, False otherwise.

        Notes:
            - Performs a two-level deep check on the input structure.
            - First ensures that all elements of the outer list are themselves lists.
            - Then checks that all elements within each nested list are strings.
            - An empty list or a list containing empty lists will return True.
        """
        for items in value:
            if not isinstance(items, list):
                return False
            if not all([isinstance(item, str) for item in items]):
                return False
        return True


    def _check_parameters(
        self,
        *,
        modes=None,
        services=None,
        identifiers=None,
        required_formulas=None,
        required_charges=None,
        required_structure_types=None,
        context="get_molecule",
    ):
        """
        Validate input parameters for molecule retrieval and processing.

        Performs extensive validation on various input parameters used in
        molecule retrieval and processing operations. It checks for type correctness,
        value validity, and consistency across different parameters based on the context
        of the operation.

        Args:
            modes (Optional[Union[str, list[str]]]): The mode(s) of molecule identification.

            services (Optional[Union[str, list[str]]]): The service(s) to be used for retrieval.

            identifiers (Optional[Union[str, list[str], list[list[str]]]]): The molecule identifier(s).

            required_formulas (Optional[Union[str, list[str]]]): Required chemical formula(s).

            required_charges (Optional[Union[str, int, list[Union[str, int]]]]): Required charge(s).

            required_structure_types (Optional[Union[str, list[str]]]): Required structure type(s).

            context (str): The context of the operation. Defaults to "get_molecule".

        Raises:
            TypeError: If any parameter is of an incorrect type.

            ValueError: If any parameter has an invalid value or if there are inconsistencies
            between parameters.

        Notes:
            - The method's behavior varies based on the 'context' parameter.
            - For 'get_molecule' and 'get_molecules_batch' contexts, it expects single values
              for modes and services.
            - For 'batch' and 'find_single' contexts, it expects lists for modes and services.
            - Checks for compatibility between modes and services.
            - Performs specific validations for charges, structure types, and formulas.
            - Ensures consistency in the lengths of certain parameters when applicable.
        """
        if modes is not None:
            if context == "get_molecule" or context == "get_molecules_batch":
                if not isinstance(modes, str):
                    raise TypeError("The mode parameter can only be a string.")
                if modes not in self.supported_modes:
                    raise ValueError("The mode parameter can only be a supported mode.")
                if (
                    services is not None
                    and modes not in self.supported_modes_by_services[services]
                ):
                    raise ValueError(
                        f"The chosen mode ({modes}) is not compatible with the service {services}."
                    )

            if context == "batch" or context == "find_single":
                if not isinstance(modes, list):
                    raise TypeError(
                        "The modes parameter can only be a list of strings."
                    )
                if not all([isinstance(temp_mode, str) for temp_mode in modes]):
                    if not self._is_list_of_list_of_str(modes):
                        raise TypeError(
                            "The modes parameter can only be a list of strings."
                        )
                if (
                    identifiers is not None
                    and isinstance(identifiers, list)
                    and not len(modes) == len(identifiers)
                ):  # you can give several identifiers e.g. [['sodium chloride', 'NaCl']] with modes = ['name']
                    raise ValueError(
                        "The modes and identifiers parameters must be of the same length."
                    )

            if context == "find_multiple" and not all(
                [len(mode) > 0 for mode in modes]
            ):
                raise ValueError(
                    "The list of modes cannot include an empty string or an empty list."
                )

        if identifiers is not None:
            if not identifiers:
                raise ValueError("The identifiers parameter cannot be empty.")

        if services is not None:
            if context == "get_molecule" or context == "get_molecules_batch":
                if not isinstance(services, str):
                    raise TypeError("The service parameter can only be a string.")
                if services not in self._available_services:
                    raise ValueError(f"The service {services} is not supported.")

            if context == "batch" or context == "find_single":
                if not isinstance(services, list):
                    raise TypeError(
                        "The services parameter can only be a list of strings."
                    )
                if not all(
                    [isinstance(temp_service, str) for temp_service in services]
                ):
                    raise TypeError(
                        "The services parameter can only be a list of strings."
                    )
                if not all(
                    [
                        temp_service in self._available_services
                        for temp_service in services
                    ]
                ):
                    raise ValueError(
                        "The list of services can only include supported services."
                    )

        if required_formulas is not None:
            if (
                context == "find_multiple"
                and identifiers is not None
                and not len(identifiers) == len(required_formulas)
            ):
                raise ValueError(
                    "The identifiers and required_formulas parameters must be of the same length."
                )

            if context == "get_molecule" and not isinstance(required_formulas, str):
                raise TypeError("required_formula must be a string.")

        if required_charges is not None:
            if context == "get_molecule":
                if not isinstance(required_charges, str) and not isinstance(
                    required_charges, int
                ):
                    raise TypeError(
                        "required_charge can be zero, not_zero, positive, negative or any integer."
                    )
                if isinstance(required_charges, str):
                    if required_charges not in [
                        "zero",
                        "non_zero",
                        "positive",
                        "negative",
                    ]:
                        raise ValueError(
                            "required_charge can be 'zero', 'non_zero', 'positive', 'negative' or any integer."
                        )

            if context == "find_multiple":
                if not isinstance(required_charges, list):
                    raise TypeError("The required_charges must be a list.")
                if identifiers is not None and not len(identifiers) == len(
                    required_charges
                ):
                    raise ValueError(
                        "The parameters identifiers and required_charges must be of the same length."
                    )

        if required_structure_types is not None:
            if (
                context == "find_multiple"
                and identifiers is not None
                and not len(identifiers) == len(required_structure_types)
            ):
                raise ValueError(
                    "The parameters identifiers and required_structure_types must be of the same length."
                )

            if context == "get_molecule":
                if not isinstance(required_structure_types, str):
                    raise TypeError("required_structure_type must be a string.")
                if required_structure_types not in [
                    "mixture_neutrals",
                    "mixture_ions",
                    "neutral",
                    "salt",
                    "ionic_liquid",
                    "ion",
                    "mixture_neutrals_salts",
                    "mixture_neutrals_ions",
                ]:
                    raise ValueError(
                        "required_structure_type must be one of the following: 'mixture_neutrals','mixture_ions', 'neutral', 'salt', 'ionic_liquid', 'ion','mixture_neutrals_salts', 'mixture_neutrals_ions'"
                    )
