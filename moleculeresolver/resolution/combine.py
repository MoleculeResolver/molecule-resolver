"""Combining, grouping and filtering molecules returned by services."""

import collections
from typing import Generator, Optional, Union
from moleculeresolver.molecule import Molecule
from moleculeresolver.options import _MATCH_COLLECTOR


class CombineMixin:
    """Mixin for MoleculeResolver: combining, grouping and filtering molecules returned by services."""

    def chunker(self, seq: list, size: int) -> Generator[list, None, None]:
        """
        Split a sequence into chunks of a specified size.

        Args:
            seq (list): The sequence to be chunked.

            size (int): The size of each chunk.

        Returns:
            Generator[list, None, None]: The consecutive chunks of the input sequence.

        Example:
            >>> list(self.chunker([1, 2, 3, 4, 5, 6], 2))
            [(1, 2), (3, 4), (5, 6)]
        """
        return (seq[pos : pos + size] for pos in range(0, len(seq), size))


    def take_most_common(
        self, container: list, number_to_take: Optional[int] = None
    ) -> list:
        """
        Select the most common elements from a container.

        Identifies and returns the most frequently occurring elements in the given container.
        Handles both case-sensitive and case-insensitive comparisons for string elements.

        Args:
            container (list): The input list of elements to process.

            number_to_take (Optional[int]): The number of most common elements to return.
            If None, returns all elements sorted by frequency. Defaults to None.

        Returns:
            list: A list of the most common elements, preserving the original case for strings.

        Notes:
            - If the container has fewer than 2 elements, it returns the container as is.
            - For string elements, comparisons are case-insensitive, but the original case is preserved in the output.
            - The method maintains the order of elements based on their frequency,
              with ties broken by the order of appearance in the original container.
            - Whitespace is stripped from string elements before comparison.
        """
        if not number_to_take:
            number_to_take = len(container)

        if len(container) < 2:
            return container

        original_container = container

        is_str = isinstance(container[0], str)
        if is_str:
            original_container = [item.strip() for item in container]
            container = [item.strip().lower() for item in container]

        index_container = []
        items_seen = []
        for item_index, item in enumerate(container):
            if item in items_seen:
                continue
            n = container.count(item)
            for i in range(n):
                index_container.append(item_index)
            items_seen.append(item)

        counter = collections.Counter(index_container)
        sorted_item_indices_to_take = [
            item_index for item_index, _ in counter.most_common(number_to_take)
        ]

        final_container = []
        for item_index in sorted_item_indices_to_take:
            final_container.append(original_container[item_index])

        return final_container


    def combine_molecules(
        self,
        grouped_SMILES: str,
        molecules: list[Molecule],
    ) -> Optional[Molecule]:
        """
        Combine multiple Molecule objects into a single Molecule.

        Merges information from multiple Molecule objects that represent
        the same chemical structure.

        Args:
            grouped_SMILES (str): The SMILES representation of the combined molecule.

            molecules (list[Molecule]): A list of Molecule objects to combine.

        Returns:
            Optional[Molecule]: A new Molecule object combining information from all input molecules,
            or None if combination fails.

        Raises:
            ValueError: If molecules have different structures or identifiers when from the same service.

        Notes:
            - Combines synonyms, CAS numbers, and other information from all input molecules.
            - Prioritizes CAS numbers from official registry if available.
            - Handles cases where molecules are from the same or different services.
        """
        if not molecules:
            return None

        if len(molecules) == 1:
            return molecules[0]

        all_SMILES_are_equal = all(
            [
                self.are_equal(
                    self.get_from_SMILES(cmp.SMILES),
                    self.get_from_SMILES(molecules[0].SMILES),
                )
                for cmp in molecules
            ]
        )
        all_identifiers_are_equal = all(
            [cmp.identifier == molecules[0].identifier for cmp in molecules]
        )
        all_services_are_equal = all(
            [cmp.service == molecules[0].service for cmp in molecules]
        )

        if not all_SMILES_are_equal or (
            all_services_are_equal and not all_identifiers_are_equal
        ):
            raise ValueError(
                "Combining molecules is only allowed if the structures are the same and found by the same identifier in the case of the same service."
            )

        all_molecules_used_same_service = all(
            [cmp.service == molecules[0].service for cmp in molecules]
        )

        merged_synonyms = []
        merged_CAS = []
        merged_modes = []
        merged_services = []
        merged_additional_information = []

        for molecule in molecules:
            merged_additional_information.append(molecule.additional_information)
            merged_CAS.extend(molecule.CAS)
            merged_synonyms.extend(molecule.synonyms)
            merged_modes.append(molecule.mode)
            merged_services.append(molecule.service)

        merged_synonyms = self.filter_and_sort_synonyms(merged_synonyms)

        # prefer CAS from official registry
        if "cas_registry" in merged_services:
            index_cas_registry = merged_services.index("cas_registry")
            merged_CAS = molecules[index_cas_registry].CAS
        else:
            merged_CAS = self.filter_and_sort_CAS(merged_CAS)

        if all_molecules_used_same_service:
            merged_additional_information = [
                v for v in merged_additional_information if v is not None
            ]
            if merged_additional_information:
                merged_additional_information = str(
                    sorted(merged_additional_information)
                )
            else:
                merged_additional_information = ""
            merged_modes = str(sorted(merged_modes))
            merged_services = merged_services[0]
            number_of_crosschecks = 1
        else:
            merged_modes = "; ".join(merged_modes)
            merged_additional_information = "; ".join(merged_additional_information)
            number_of_crosschecks = len(merged_services)
            merged_services = "; ".join(merged_services)

        return Molecule(
            grouped_SMILES,
            merged_synonyms,
            merged_CAS,
            merged_additional_information,
            merged_modes,
            merged_services,
            number_of_crosschecks,
            molecules[0].identifier,
        )


    def group_molecules_by_structure(
        self,
        molecules: list[Molecule],
        group_also_by_services: Optional[bool] = True,
        differentiate_isomers: Optional[bool] = None,
        differentiate_tautomers: Optional[bool] = None,
        differentiate_isotopes: Optional[bool] = None,
        check_for_resonance_structures: Optional[bool] = None,
    ) -> dict[str, list[Molecule]]:
        """
        Group a list of Molecule objects by their structural similarity.

        Organizes molecules into groups based on their structural equivalence,
        optionally considering the services they come from.

        Args:
            molecules (list[Molecule]): A list of Molecule objects to group.

            group_also_by_services (Optional[bool]): If True, groups molecules by both
            structure and service. Defaults to True.

        Returns:
            dict[str, list[Molecule]]: A dictionary where keys are SMILES strings and
            values are lists of structurally equivalent Molecule objects.

        Raises:
            ValueError: If input contains molecules from different sources that were
            previously combined.

        Notes:
            - Uses structural comparison to group molecules.
            - Can handle molecules from primary sources (not previously combined).
            - When all molecules are from the same service and mode, it may select
              the most common structure as the representative.
        """
        if len(molecules) == 1:
            return {molecules[0].SMILES: molecules}

        # if all molecules given are from a primary service, combine them for each service if needed
        all_molecules_from_primary_source = all(
            [
                cmp.service in self._available_services
                and cmp.number_of_crosschecks == 1
                for cmp in molecules
            ]
        )
        if all_molecules_from_primary_source:
            grouped_molecules = {}
            grouped_molecules_SMILES = {}
            grouped_molecules_molecules = {}
            all_keys = []
            for cmp in molecules:
                cmp_mol = self.get_from_SMILES(cmp.SMILES)
                equal_SMILES = None
                old_key = None
                for key, grouped_molecule_mol in grouped_molecules_molecules.items():
                    if self.are_equal(
                        cmp_mol,
                        grouped_molecule_mol,
                        differentiate_isomers,
                        differentiate_tautomers,
                        differentiate_isotopes,
                        check_for_resonance_structures,
                    ):
                        if equal_SMILES is None:
                            equal_SMILES = grouped_molecules_SMILES[key]
                        equal_SMILES = sorted(
                            [equal_SMILES, grouped_molecules_SMILES[key]]
                        )[0]
                        old_key = key
                        break

                if equal_SMILES is None:
                    equal_SMILES = cmp.SMILES

                if group_also_by_services:
                    key = f"{cmp.service}_{equal_SMILES}"
                else:
                    key = equal_SMILES

                # equal_SMILES is the SMILES of the matching group (old_key). With
                # group_also_by_services the key differs only when another service
                # found the structure, and that service keeps its own group.

                if key not in grouped_molecules:
                    grouped_molecules[key] = []
                    grouped_molecules_SMILES[key] = equal_SMILES
                    grouped_molecules_molecules[key] = self.get_from_SMILES(
                        equal_SMILES
                    )

                grouped_molecules[key].append(cmp)
                all_keys.append(key)

            # if all where searched with same service, mode and are a primary source
            # take the most common structure
            if len(grouped_molecules) > 1:
                all_molecules_used_same_service_and_mode = all(
                    [
                        cmp.mode == molecules[0].mode
                        and cmp.service == molecules[0].service
                        for cmp in molecules
                    ]
                )
                if all_molecules_used_same_service_and_mode:
                    smiles_count = collections.Counter(all_keys).most_common()
                    if smiles_count[0][1] > smiles_count[1][1]:
                        key = smiles_count[0][0]
                        return {grouped_molecules_SMILES[key]: grouped_molecules[key]}

            # groups of different services with the same structure are merged here
            merged_groups = {}
            for key in dict.fromkeys(all_keys):
                merged_groups.setdefault(grouped_molecules_SMILES[key], []).extend(
                    grouped_molecules[key]
                )
            grouped_molecules = merged_groups
        else:
            raise ValueError(
                "This function only takes molecules that were not previously combined from different sources."
            )

        return grouped_molecules


    def filter_molecules(
        self,
        molecules: list[Molecule],
        required_formula: Optional[str] = None,
        required_charge: Optional[Union[int, str]] = None,
        required_structure_type: Optional[str] = None,
    ) -> list[Molecule]:
        """
        Filter a list of Molecule objects based on specified criteria.

        Filters molecules based on their chemical formula, charge,
        and structure type.

        Args:
            molecules (list[Molecule]): A list of Molecule objects to filter.

            required_formula (Optional[str]): The required chemical formula.

            required_charge (Optional[Union[int, str]]): The required molecular charge.

            required_structure_type (Optional[str]): The required structure type.

        Returns:
            list[Molecule]: A list of Molecule objects that meet the specified criteria.

        Notes:
            - Filters out molecules with invalid or None SMILES.
            - Applies standardization to SMILES strings of valid molecules.
            - For 'salt' structure type, attempts to disconnect more metals if initial check fails.
            - Uses the `check_SMILES` method to validate molecules against criteria.
        """
        filtered_molecules = []

        if not isinstance(molecules, list):
            molecules = [molecules]
        if len(molecules) == 0:
            return None

        for cmp in molecules:
            if cmp is None:
                continue
            if cmp.SMILES is None:
                continue

            mol = self.get_from_SMILES(cmp.SMILES)
            if mol is None:
                continue

            if self.check_SMILES(
                cmp.SMILES, required_formula, required_charge, required_structure_type
            ):
                cmp.SMILES = self.standardize_SMILES(cmp.SMILES)
                filtered_molecules.append(cmp)
            elif required_structure_type == "salt":
                if self._standardization_options.disconnect_more_metals_for_salts:
                    new_SMILES = self.try_disconnect_more_metals(cmp.SMILES)
                    if self.check_SMILES(
                        new_SMILES,
                        required_formula,
                        required_charge,
                        required_structure_type,
                    ):
                        cmp.SMILES = new_SMILES
                        filtered_molecules.append(cmp)

        return filtered_molecules


    def filter_and_combine_molecules(
        self,
        molecules: Union[list[Optional[Molecule]], Optional[Molecule]],
        required_formula: Optional[str] = None,
        required_charge: Optional[Union[int, str]] = None,
        required_structure_type: Optional[str] = None,
    ) -> Optional[Molecule]:
        """
        Filter and combine a list of molecules based on specified criteria.

        Processes a list of molecules (or a single molecule) by applying
        filters and then combining the filtered results into a single molecule.

        Args:
            molecules (Union[list[Molecule], Molecule]): A list of Molecule objects or a single Molecule object to process.

            required_formula (Optional[str]): The required chemical formula to filter by. Defaults to None.

            required_charge (Optional[Union[int, str]]): The required molecular charge to filter by. Defaults to None.

            required_structure_type (Optional[str]): The required structure type to filter by. Defaults to None.

        Returns:
            Optional[Molecule]: A single Molecule object that results from filtering and combining the input molecules.
            Returns None if no molecules pass the filtering process or if the combination process fails.

        Notes:
            - If a single Molecule is provided, it's converted to a list for processing.
            - First filters the molecules using `filter_molecules`.
            - Filtered molecules are then grouped by structure using `group_molecules_by_structure`.
            - For each group of structurally similar molecules, `combine_molecules` is called.
            - If only one final molecule remains after combining, it is returned.
            - If no molecules pass the filters or if multiple distinct molecules remain after combining,
              the method returns None.
        """
        filtered_molecules = self.filter_molecules(
            molecules,
            required_formula,
            required_charge,
            required_structure_type,
        )

        if not filtered_molecules:
            return None

        collector = _MATCH_COLLECTOR.get()
        if collector is not None:
            collector.extend(filtered_molecules)

        grouped_molecules = self.group_molecules_by_structure(filtered_molecules)

        final_molecules = []
        for grouped_SMILES, cmps_to_combine in grouped_molecules.items():
            final_molecules.append(
                self.combine_molecules(grouped_SMILES, cmps_to_combine)
            )

        # until I have a better algorithm, take first molecule whenever
        # one service returns more than one molecules
        all_molecules_from_same_service = all(
            [m.service == filtered_molecules[0].service for m in filtered_molecules]
        )

        if len(final_molecules) == 1 or all_molecules_from_same_service:
            return final_molecules[0]
        else:
            return None
